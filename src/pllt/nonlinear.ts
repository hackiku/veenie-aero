/**
 * pllt/nonlinear.ts
 *
 * Nonlinear Lifting-Line Theory (NL-LLT).
 *
 * The linear PLLT assumes Cl = a0·(α − α₀) everywhere — a straight line that
 * never stalls. NL-LLT replaces that assumption with an iterative loop that
 * looks up the actual Cl from a polar function at each station's effective AoA.
 *
 * This correctly predicts:
 *   - Root-first stall on washed-out wings (the safe design pattern)
 *   - Tip-first stall on washed-in designs (dangerous — causes roll departure)
 *   - Cl_max of the full wing (not just a section estimate)
 *   - Load redistribution as sections approach stall
 *
 * ── Algorithm ────────────────────────────────────────────────────────────────
 * Gallay & Laurendeau (2015) iterative scheme, adapted from their open-source
 * implementation. Reuses the proven linear PLLT matrix at each iteration
 * rather than building a separate Biot-Savart influence matrix.
 *
 *   At each iteration:
 *   1. Look up (Cl, Cd) from polar at each station's current effective AoA.
 *   2. Invert the polar: alpha_eff(j) = Cl(j)/a0(j) + aZL(j)
 *      This is the AoA that thin-airfoil theory would need to produce the
 *      same Cl — i.e., the AoA "seen" by the section ignoring finite-wing effects.
 *   3. Build the PLLT matrix (same as solvePLLT) with alpha_eff as the RHS.
 *      Solving gives Fourier coefficients A_n consistent with the current load.
 *   4. Extract alpha_induced at each station from A_n:
 *      αᵢ(j) = Σ_n n·Aₙ·sin(n·θⱼ)/sin(θⱼ)
 *   5. Update effective AoA: alpha_eff_new = alpha_geo - alpha_induced.
 *   6. Repeat until convergence.
 *
 * This guarantees mutual-induction consistency across all stations (Biot-Savart
 * is enforced through the PLLT matrix, not approximated by a separate kernel),
 * and converges to the linear PLLT result when polar is linear.
 *
 * Relaxation factor ω=0.5 prevents oscillation near stall.
 * O(N³) per iteration (one Gaussian elimination) — ~0.1ms per solve.
 *
 * Reference: Gallay & Laurendeau, "Nonlinear Generalized Lifting-Line Coupling
 * Algorithms for Pre/Post-Stall Flows", AIAA Journal 53(7), 2015.
 *
 * ── Polar plug point ─────────────────────────────────────────────────────────
 * The AirfoilPolarFn interface is the extension point. Default: thinAirfoilPolar().
 * Swap in NeuralFoil, XFOIL lookup tables, or precomputed JSON polars without
 * changing this solver.
 */

import type { AirfoilParams, AirfoilPolarFn } from '../airfoil/types';
import { solveLinearSystem } from './math';
import { atmosphere } from '../atmosphere';

export interface NLWingDef {
	span: number;           // projected span (wrapper handles dihedral projection)
	rootChord: number;
	tipChord: number;
	twistDeg: number;
	/** Polar function for root section */
	rootPolar: AirfoilPolarFn;
	/** Polar function for tip section (can be same as root for uniform wings) */
	tipPolar: AirfoilPolarFn;
	/**
	 * Airfoil params at root and tip — needed for:
	 *   - Step 2 (polar inversion): a0 and aZL per station
	 *   - Per-station clMax for stall margin reporting
	 * If omitted, a0=2π and aZL=0 are assumed (pure thin-airfoil fallback).
	 */
	rootParams?: AirfoilParams;
	tipParams?: AirfoilParams;
}

export interface NLStation {
	y: number;
	chord: number;
	cl: number;
	cd: number;
	alphaEffDeg: number;
	alphaInducedDeg: number;
	/** Cl_max − cl at this station. Negative = stalled. */
	stallMargin: number;
}

export interface NLLTResult {
	CL: number;
	CDi: number;
	CD_profile: number;
	CD_total: number;
	oswald: number;
	stations: NLStation[];
	converged: boolean;
	iterations: number;
	firstStallStation: number | null;
	/** Minimum stall margin across all stations. Negative if any station stalled. */
	minStallMargin: number;
}

const DEG = Math.PI / 180;

/** Linearly interpolate root→tip by spanwise fraction (1=root, 0=tip). */
function lerp(root: number, tip: number, sf: number): number {
	return tip + (root - tip) * sf;
}

/**
 * Solve NL-LLT for a tapered twisted wing using the Gallay-Laurendeau
 * iterative polar coupling scheme.
 *
 * @param wing        Wing definition with polar functions per section
 * @param alphaDeg    Root geometric AoA, degrees
 * @param airspeedMs  Freestream speed (needed for Re per station)
 * @param altitudeM   Altitude for ISA atmosphere
 * @param N           Spanwise stations (default 16, must match linear solver convention)
 * @param maxIter     Max iterations (default 50)
 * @param tol         Convergence tolerance on max alpha_eff change, rad (default 1e-6)
 * @param relaxation  Under-relaxation factor ω ∈ (0,1]. 0.5 is stable near stall.
 */
export function solveNLLT(
	wing: NLWingDef,
	alphaDeg: number,
	airspeedMs: number,
	altitudeM: number,
	N = 16,
	maxIter = 50,
	tol = 1e-6,
	relaxation = 0.5,
): NLLTResult {
	const { span: b } = wing;
	const { rho, mu } = atmosphere(altitudeM);
	const alphaRootRad = alphaDeg * DEG;
	const twistRad = wing.twistDeg * DEG;
	const halfSpan = b / 2;

	// ── Cosine-spaced stations (same convention as solvePLLT) ────────────────
	// θ ∈ [π/(2N), π/2], running from near-tip to root.
	// y = (b/2)·cosθ, measured from the centreline: y=0 at the root (θ=π/2),
	// y→b/2 at the tip (θ→0).
	const thetas = Array.from({ length: N }, (_, j) => ((j + 1) * Math.PI) / (2 * N));
	const ys = thetas.map(th => halfSpan * Math.cos(th));

	// Spanwise fraction: 1 at root, 0 at tip
	const spanFracs = ys.map(y => 1 - y / halfSpan);

	// Chord: linear taper
	const chords = spanFracs.map(sf => lerp(wing.rootChord, wing.tipChord, sf));

	// Geometric AoA at each station: washout increases linearly toward tip
	const alphaGeom = spanFracs.map(sf => alphaRootRad + twistRad * (1 - sf));

	// Interpolated a0, aZL, clMax at each station
	const a0_root = wing.rootParams?.a0 ?? 2 * Math.PI;
	const aZL_root = wing.rootParams?.alphaZeroLiftRad ?? 0;
	const a0_tip = wing.tipParams?.a0 ?? 2 * Math.PI;
	const aZL_tip = wing.tipParams?.alphaZeroLiftRad ?? 0;
	const clMax_root = wing.rootParams?.clMax ?? 1.5;
	const clMax_tip = wing.tipParams?.clMax ?? 1.5;

	const a0PerStation = spanFracs.map(sf => lerp(a0_root, a0_tip, sf));
	const aZLPerStation = spanFracs.map(sf => lerp(aZL_root, aZL_tip, sf));
	const clMaxPerStation = spanFracs.map(sf => lerp(clMax_root, clMax_tip, sf));

	// Reynolds at each station
	const Re = chords.map(c => (rho * airspeedMs * c) / mu);

	// ── Iterative solve ───────────────────────────────────────────────────────
	// Initial guess: no induced angle → effective AoA = geometric AoA
	let alphaEff = alphaGeom.slice(); // current effective AoA at each station
	let cls = new Array<number>(N).fill(0);
	let cds = new Array<number>(N).fill(0);
	let alphaInduced = new Array<number>(N).fill(0);
	let converged = false;
	let iter = 0;

	for (; iter < maxIter; iter++) {
		// ── Step 1: polar lookup at current effective AoA ─────────────────────
		const polars = alphaEff.map((a, j) => {
			const sf = spanFracs[j];
			// Blend root/tip polar continuously by spanwise fraction
			const pr = wing.rootPolar(a, Re[j]);
			const pt = wing.tipPolar(a, Re[j]);
			return {
				Cl: lerp(pr.Cl, pt.Cl, sf),
				Cd: lerp(pr.Cd, pt.Cd, sf),
			};
		});
		cls = polars.map(p => p.Cl);
		cds = polars.map(p => p.Cd);



		// ── Step 2 & 3: Stabilized Pseudo-Linear Matrix Solve ─────────────────
		// Instead of a direct Fourier transform (which oscillates), we use the full 
		// PLLT matrix but set the RHS to (Cl_polar / a0 + alpha_ind_old).
		// This forces LHS (Cl_new/a0 + alpha_ind_new) to converge to the polar.
		const rhs = cls.map((cl, j) => cl / a0PerStation[j] + alphaInduced[j]);

		const A_mat: number[][] = [];
		const B_vec: number[] = [];

		for (let j = 0; j < N; j++) {
			const row: number[] = [];
			for (let k = 1; k <= N; k++) {
				const n = 2 * k - 1;
				row.push(Math.sin(n * thetas[j]) * (
					(4 * b) / (a0PerStation[j] * chords[j]) + n / Math.sin(thetas[j])
				));
			}
			A_mat.push(row);
			B_vec.push(rhs[j]);
		}


		// ── Step 2: polar inversion → section "effective AoA" ─────────────────
		// Given cl at each station, what alpha_eff does thin-airfoil theory give?
		// alpha_eff = cl / a0 + aZL
		// This is the AoA at which the local section (in isolation) would produce
		// the same cl. It encodes the local aerodynamic state without finite-wing effects.
		// const alphaEffFromCl = cls.map((cl, j) => cl / a0PerStation[j] + aZLPerStation[j]);

		// const alphaEffFromCl = cls.map((cl, j) => {
		// 	const a = cl / a0PerStation[j] + aZLPerStation[j];
		// 	// Clamp to prevent runaway on near-zero cl stations
		// 	return Math.max(-0.3, Math.min(0.5, a));
		// });


		// ── Step 3: solve PLLT matrix with alphaEffFromCl as the RHS ──────────
		// Build the same matrix as solvePLLT (linear.ts), but using alphaEffFromCl
		// instead of the geometric AoA. This gives Fourier coefficients A_n that
		// are consistent with the current load distribution AND mutual induction.

		// const A_mat: number[][] = [];
		// const B_vec: number[] = [];

		// for (let j = 0; j < N; j++) {
		// 	const row: number[] = [];
		// 	for (let k = 1; k <= N; k++) {
		// 		const n = 2 * k - 1;
		// 		row.push(Math.sin(n * thetas[j]) * (
		// 			(4 * b) / (a0PerStation[j] * chords[j]) + n / Math.sin(thetas[j])
		// 		));
		// 	}
		// 	A_mat.push(row);
		// 	B_vec.push(alphaEffFromCl[j]);
		// }

		const An = solveLinearSystem(A_mat, B_vec);

		// ── Step 4: extract alpha_induced from Fourier coefficients ───────────
		// αᵢ(j) = Σ_n (2n−1)·Aₙ·sin((2n−1)·θⱼ) / sin(θⱼ)
		// This is the PLLT downwash formula — exact Glauert result.
		const alphaInducedNew = thetas.map((theta, j) => {
			let sum = 0;
			for (let k = 0; k < N; k++) {
				const n = 2 * k + 1;
				sum += n * An[k] * Math.sin(n * theta) / Math.sin(theta);
			}
			return sum;
		});

		// ── Step 5: update effective AoA with relaxation ──────────────────────
		// alpha_eff_new = alpha_geo - alpha_induced
		// Under-relaxation (ω=0.5) prevents oscillation near stall where the
		// polar is highly nonlinear. Full step (ω=1) can diverge above stall.
		const alphaEffNew = alphaGeom.map((ag, j) => ag - alphaInducedNew[j]);
		const maxDelta = Math.max(...alphaEffNew.map((a, j) => Math.abs(a - alphaEff[j])));

		alphaEff = alphaEff.map((a, j) => a + relaxation * (alphaEffNew[j] - a));
		alphaInduced = alphaInducedNew;

		if (maxDelta < tol) {
			converged = true;
			iter++;
			break;
		}
	}

	// ── Global coefficients ───────────────────────────────────────────────────
	const area = b * (wing.rootChord + wing.tipChord) / 2;
	const AR = b ** 2 / area;

	// CL: trapezoidal integration of the spanwise load.
	// CL = (2/S) ∫ cl·c dy, factor 2 for symmetry. No V — cl is dimensionless.
	let CL = 0;
	for (let j = 0; j < N - 1; j++) {
		CL += 0.5 * (cls[j] * chords[j] + cls[j + 1] * chords[j + 1]) * Math.abs(ys[j] - ys[j + 1]);
	}
	CL += cls[N - 1] * chords[N - 1] * ys[N - 1]; // last half-strip to y=0
	CL = (2 / area) * CL;

	// CDi: Trefftz-plane induced drag (cl · αᵢ integrated spanwise)
	let CDi = 0;
	for (let j = 0; j < N - 1; j++) {
		CDi += 0.5 * (cls[j] * alphaInduced[j] * chords[j] + cls[j + 1] * alphaInduced[j + 1] * chords[j + 1]) * Math.abs(ys[j] - ys[j + 1]);
	}
	CDi += cls[N - 1] * alphaInduced[N - 1] * chords[N - 1] * ys[N - 1];
	CDi = (2 / area) * CDi;

	// CD_profile: spanwise-integrated section drag
	let CD_profile = 0;
	for (let j = 0; j < N - 1; j++) {
		CD_profile += 0.5 * (cds[j] * chords[j] + cds[j + 1] * chords[j + 1]) * Math.abs(ys[j] - ys[j + 1]);
	}
	CD_profile += cds[N - 1] * chords[N - 1] * ys[N - 1];
	CD_profile = (2 / area) * CD_profile;

	const CD_total = CDi + CD_profile;
	const oswald = (CDi > 0 && CL > 0) ? CL ** 2 / (Math.PI * AR * CDi) : 1.0;

	// ── Spanwise stations (root → tip order) ─────────────────────────────────
	const stations: NLStation[] = ys.map((y, j) => ({
		y,
		chord: chords[j],
		cl: cls[j],
		cd: cds[j],
		alphaEffDeg: alphaEff[j] / DEG,
		alphaInducedDeg: alphaInduced[j] / DEG,
		stallMargin: clMaxPerStation[j] - cls[j],
	})).sort((a, b_) => a.y - b_.y);

	// Stations run root (y = 0) → tip. The first station to stall is the one
	// with the least margin; null while every station is below its Cl_max.
	const minStallMargin = Math.min(...stations.map(s => s.stallMargin));
	const firstStallStation = minStallMargin < 0
		? stations.findIndex(s => s.stallMargin === minStallMargin)
		: -1;

	return {
		CL,
		CDi,
		CD_profile,
		CD_total,
		oswald,
		stations,
		converged,
		iterations: iter,
		firstStallStation: firstStallStation === -1 ? null : firstStallStation,
		minStallMargin,
	};
}