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
 * The polar function (AirfoilPolarFn) is the plug point. Default: thinAirfoilPolar().
 * Swap in NeuralFoil, XFOIL lookup tables, or precomputed JSON polars without
 * changing this solver.
 *
 * Algorithm: Phillips & Snyder (2000), "Modern Adaptation of Prandtl's Classic
 * Lifting-Line Theory". Iterates on induced angle until convergence.
 *
 * Influence matrix: discrete Biot-Savart on the cosine mesh (de l'Hôpital
 * limit for the self-induction term). This is the standard Weissinger-style
 * discretisation for the straight-wing case.
 *
 *   W[j][k]:  induced angle at station j from unit circulation at station k
 *   Self-term (j=k):  lim_{y→y'} of −(dΓ/dy)/(4π(y−y')) → −1/(4·(b/2)·dθ·sinθj)
 *   Off-diagonal:     −sinθk / (2·(cosθk − cosθj))     [discrete Biot-Savart]
 *
 * Convergence: typically 8–20 iterations for clean attached flow; up to 50 near
 * stall. Does not guarantee convergence in deep stall — caller should check
 * `converged` flag on the result.
 *
 * Reference: Phillips & Snyder, J. Aircraft 37(4), 2000.
 *            Anderson "Fundamentals of Aerodynamics" §5.3–5.4.
 */

import type { AirfoilParams, AirfoilPolarFn } from '../airfoil/types';
import { atmosphere } from '../atmosphere';

export interface NLWingDef {
	span: number;           // projected span (after dihedral) — wrapper handles projection
	rootChord: number;
	tipChord: number;
	twistDeg: number;
	/** Polar function for root section */
	rootPolar: AirfoilPolarFn;
	/** Polar function for tip section (can be same as root for uniform wings) */
	tipPolar: AirfoilPolarFn;
	/**
	 * Airfoil params at root and tip — needed for per-station clMax evaluation
	 * and stall margin reporting. If omitted, stall detection falls back to
	 * the crude Cl > 1.4 heuristic.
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

/**
 * Build the Biot-Savart influence matrix on the cosine mesh.
 *
 * W[j][k] = induced angle (rad) at enforcement point j from unit
 * non-dimensional circulation (Γ / (V·chord)) at panel k.
 *
 * The cosine spacing θ ∈ (0, π/2] maps y = (b/2)·cosθ, so:
 *   dy/dθ = −(b/2)·sinθ
 *
 * Off-diagonal entry is the Biot-Savart kernel integrated over one panel,
 * approximated by the midpoint rule in θ-space with Jacobian sinθ absorbed:
 *   W[j][k] = −sinθk / (2·(cosθk − cosθj))
 *
 * Self-induction (j = k): de l'Hôpital limit as y_k → y_j gives the
 * standard cosine-mesh self-term:
 *   W[j][j] = −1 / (4·(b/2)·Δθ·sinθj)   where Δθ = π/(2N)
 *
 * The matrix is in units of 1/(b/2) — circulations must be multiplied
 * by (b/2) when computing induced velocities.
 */
function buildInfluenceMatrix(N: number, b: number, thetas: number[]): number[][] {
	const W: number[][] = Array.from({ length: N }, () => new Array(N).fill(0));
	const dTheta = Math.PI / (2 * N);
	const halfSpan = b / 2;

	for (let j = 0; j < N; j++) {
		for (let k = 0; k < N; k++) {
			if (j === k) {
				// Self-induction: de l'Hôpital limit of the Biot-Savart kernel
				// on the cosine mesh. Sign: induced velocity opposes freestream
				// (downwash), so negative for positive circulation.
				W[j][k] = -1 / (4 * halfSpan * dTheta * Math.sin(thetas[j]));
			} else {
				// Discrete Biot-Savart: −sinθk / (2·(cosθk − cosθj))
				// Negative sign: downwash from a trailing vortex is directed
				// downward (reducing effective AoA) at all other stations.
				W[j][k] = -Math.sin(thetas[k]) / (2 * (Math.cos(thetas[k]) - Math.cos(thetas[j])));
			}
		}
	}
	return W;
}

/**
 * Linearly interpolate a quantity between root (spanFrac=1) and tip (spanFrac=0).
 * spanFrac = y / (b/2): 1.0 at root, 0.0 at tip.
 */
function lerp(root: number, tip: number, spanFrac: number): number {
	return tip + (root - tip) * spanFrac;
}

/**
 * Solve NL-LLT for a tapered twisted wing.
 *
 * @param wing        Wing definition with polar functions per section
 * @param alphaDeg    Root geometric AoA, degrees
 * @param airspeedMs  Freestream speed (needed for Re at each station)
 * @param altitudeM   Altitude for ISA atmosphere
 * @param N           Spanwise stations (default 16)
 * @param maxIter     Max iterations before giving up (default 50)
 * @param tol         Convergence tolerance on induced angle, rad (default 1e-6)
 */
export function solveNLLT(
	wing: NLWingDef,
	alphaDeg: number,
	airspeedMs: number,
	altitudeM: number,
	N = 16,
	maxIter = 50,
	tol = 1e-6,
): NLLTResult {
	const { span: b, rootPolar, tipPolar } = wing;
	const { rho, mu } = atmosphere(altitudeM);
	const alphaRootRad = alphaDeg * DEG;
	const twistRad = wing.twistDeg * DEG;
	const halfSpan = b / 2;

	// Cosine-spaced stations: θ from π/(2N) to π/2
	// θ = π/2 → y = 0 (tip); θ → 0 → y = b/2 (root).
	// We use θ ∈ (0, π/2] so stations run tip → root.
	const thetas = Array.from({ length: N }, (_, j) => ((j + 1) * Math.PI) / (2 * N));
	const ys = thetas.map(th => halfSpan * Math.cos(th));

	// Spanwise fraction: 1 at root (y = b/2), 0 at tip (y = 0)
	const spanFracs = ys.map(y => y / halfSpan);

	// Chord: linear taper root → tip
	const chords = spanFracs.map(sf => lerp(wing.rootChord, wing.tipChord, sf));

	// Geometric AoA at each station: twist is 0 at root, full at tip
	// twistDeg is defined as tip washout relative to root (negative = washout)
	const alphaGeom = spanFracs.map(sf => alphaRootRad + twistRad * (1 - sf));

	// Per-station clMax from interpolated params (for stall detection)
	// Falls back to a generous 1.5 if params not provided (old behaviour)
	const clMaxPerStation = spanFracs.map(sf => {
		if (wing.rootParams && wing.tipParams) {
			return lerp(wing.rootParams.clMax, wing.tipParams.clMax, sf);
		}
		return 1.5; // conservative fallback
	});

	// Reynolds number at each station
	const Re = chords.map(c => (rho * airspeedMs * c) / mu);

	// Build the influence matrix (one-time cost, O(N²))
	const W = buildInfluenceMatrix(N, b, thetas);

	// ── Iterative solve ───────────────────────────────────────────────────────
	// Initial guess: zero induced angle (= thin-airfoil theory operating point)
	let alphaInduced = new Array<number>(N).fill(0);
	let cls = new Array<number>(N).fill(0);
	let cds = new Array<number>(N).fill(0);
	let converged = false;
	let iter = 0;

	for (; iter < maxIter; iter++) {
		// Effective AoA at each station = geometric − induced (downwash reduces AoA)
		const alphaEff = alphaGeom.map((ag, j) => ag - alphaInduced[j]);

		// Look up Cl, Cd from the section polar at each station.
		// Polar is blended continuously between root and tip using spanFrac,
		// rather than a hard cutoff. This avoids a discontinuity in the
		// load distribution that can stall the iterative convergence.
		const polars = alphaEff.map((a, j) => {
			const sf = spanFracs[j];
			const clCd_root = rootPolar(a, Re[j]);
			const clCd_tip = tipPolar(a, Re[j]);
			// Linear blend: sf=1 (root) → pure root polar; sf=0 (tip) → pure tip polar
			return {
				Cl: lerp(clCd_root.Cl, clCd_tip.Cl, sf),
				Cd: lerp(clCd_root.Cd, clCd_tip.Cd, sf),
			};
		});

		cls = polars.map(p => p.Cl);
		cds = polars.map(p => p.Cd);

		// Non-dimensional circulation: Γ̃ = cl × chord / (2 × halfSpan)
		// (dimensionless form that matches the W matrix scaling)
		const circulations = cls.map((cl, j) => (cl * chords[j]) / (2 * halfSpan));

		// Induced angle: αᵢ(j) = Σ_k W[j][k] × Γ̃(k) × halfSpan / V
		// The halfSpan factor converts the dimensionless circulation back to
		// physical units before dividing by airspeed.
		const newAlphaInduced = W.map((row, j) =>
			row.reduce((sum, wjk, k) => sum + wjk * circulations[k], 0) * halfSpan / airspeedMs
		);

		// Check convergence on max change in induced angle (rad)
		const maxDelta = Math.max(...newAlphaInduced.map((a, j) => Math.abs(a - alphaInduced[j])));
		alphaInduced = newAlphaInduced;

		if (maxDelta < tol) {
			converged = true;
			iter++;
			break;
		}
	}

	// ── Global coefficients ───────────────────────────────────────────────────
	const area = b * (wing.rootChord + wing.tipChord) / 2;
	const AR = b ** 2 / area;

	// CL: trapezoidal integration of the spanwise load distribution.
	// Load per unit span = Cl × chord; integrate over half-span, multiply by 2.
	let CL = 0;
	for (let j = 0; j < N - 1; j++) {
		const load_j = cls[j] * chords[j];
		const load_jp1 = cls[j + 1] * chords[j + 1];
		const dy = Math.abs(ys[j] - ys[j + 1]);
		CL += 0.5 * (load_j + load_jp1) * dy;
	}
	// Include the last strip to the root (y[N-1] to 0)
	CL += cls[N - 1] * chords[N - 1] * ys[N - 1];
	CL = (2 / area) * CL;

	// CDi: Trefftz-plane induced drag (exact Prandtl result for attached flow).
	// CDi = (2/S) ∫ cl · αᵢ · chord dy over half-span, ×2 for symmetry.
	let CDi = 0;
	for (let j = 0; j < N - 1; j++) {
		const di_j = cls[j] * alphaInduced[j] * chords[j];
		const di_jp1 = cls[j + 1] * alphaInduced[j + 1] * chords[j + 1];
		const dy = Math.abs(ys[j] - ys[j + 1]);
		CDi += 0.5 * (di_j + di_jp1) * dy;
	}
	CDi += cls[N - 1] * alphaInduced[N - 1] * chords[N - 1] * ys[N - 1];
	CDi = (2 / area) * CDi;

	// CD_profile: spanwise-integrated section drag, same trapezoidal scheme
	let CD_profile = 0;
	for (let j = 0; j < N - 1; j++) {
		const dp_j = cds[j] * chords[j];
		const dp_jp1 = cds[j + 1] * chords[j + 1];
		const dy = Math.abs(ys[j] - ys[j + 1]);
		CD_profile += 0.5 * (dp_j + dp_jp1) * dy;
	}
	CD_profile += cds[N - 1] * chords[N - 1] * ys[N - 1];
	CD_profile = (2 / area) * CD_profile;

	const CD_total = CDi + CD_profile;
	const oswald = (CDi > 0 && CL > 0) ? CL ** 2 / (Math.PI * AR * CDi) : 1.0;

	// ── Spanwise stations ─────────────────────────────────────────────────────
	const stations: NLStation[] = ys.map((y, j) => ({
		y,
		chord: chords[j],
		cl: cls[j],
		cd: cds[j],
		alphaEffDeg: (alphaGeom[j] - alphaInduced[j]) / DEG,
		alphaInducedDeg: alphaInduced[j] / DEG,
		stallMargin: clMaxPerStation[j] - cls[j],
	})).sort((a, b) => b.y - a.y); // root → tip order

	const firstStallStation = stations.findIndex(s => s.stallMargin < 0);
	const minStallMargin = Math.min(...stations.map(s => s.stallMargin));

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