/**
 * pllt/linear.ts
 *
 * Classical Prandtl lifting-line solve (Glauert Fourier series, N odd terms,
 * cosine-spaced collocation on one semi-span). Chord, twist and section
 * properties vary linearly from root (y = 0) to tip (y = b/2).
 */

import { solveLinearSystem } from './math';
import type { AirfoilParams } from '../airfoil/types';

export interface WingSection {
	/** Spanwise position from centreline, m */
	y: number;
	chord: number;
	/** Local section Cl */
	cl: number;
	/** Local section Cl_max (interpolated root→tip, used for stall margin) */
	clMax: number;
	/** Induced angle of attack at this station, deg */
	alphaInducedDeg: number;
	/** Local Cdi = cl × sin(αi) ≈ cl × αi */
	cdiLocal: number;
	/** Margin to stall: clMax − cl. Negative = stalled. */
	stallMargin: number;
	/** Local lift per unit span, N/m (requires q to be passed) */
	loadingNpm?: number;
}

export interface PLLTResult {
	CL: number;
	CDi: number;
	oswald: number;
	liftSlope: number;
	stations: WingSection[];
	firstStallStation: number | null;
	minStallMargin: number;
}

export interface LinearWingDef {
	span: number;
	rootChord: number;
	tipChord: number;
	twistDeg: number;
	root: AirfoilParams;
	tip: AirfoilParams;
}

export function solvePLLT(wing: LinearWingDef, alphaDeg: number, N = 16): PLLTResult {
	const { span: b, root, tip } = wing;
	const alphaRad = alphaDeg * (Math.PI / 180);
	const twistRad = wing.twistDeg * (Math.PI / 180);

	const A_mat: number[][] = [];
	const B_vec: number[] = [];
	const stData: { y: number; theta: number; chord: number; clMax: number }[] = [];

	for (let j = 1; j <= N; j++) {
		const theta = (j * Math.PI) / (2 * N);
		const y = (b / 2) * Math.cos(theta);
		// y is measured from the centreline (θ=π/2 → y=0 is the root, θ→0 is the tip).
		// spanFrac is 1 at the root and 0 at the tip.
		const spanFrac = 1 - y / (b / 2);

		const chordLocal = wing.tipChord + (wing.rootChord - wing.tipChord) * spanFrac;
		const a0Local = tip.a0 + (root.a0 - tip.a0) * spanFrac;
		const aZL_Local = tip.alphaZeroLiftRad + (root.alphaZeroLiftRad - tip.alphaZeroLiftRad) * spanFrac;
		const clMaxLocal = tip.clMax + (root.clMax - tip.clMax) * spanFrac;

		const twistLocal = twistRad * (1 - spanFrac);
		const alphaEffective = alphaRad + twistLocal - aZL_Local;

		const row: number[] = [];
		for (let k = 1; k <= N; k++) {
			const n = 2 * k - 1;
			const coef = Math.sin(n * theta) * (
				(4 * b) / (a0Local * chordLocal) + (n / Math.sin(theta))
			);
			row.push(coef);
		}

		A_mat.push(row);
		B_vec.push(alphaEffective);
		stData.push({ y, theta, chord: chordLocal, clMax: clMaxLocal });
	}

	const An = solveLinearSystem(A_mat, B_vec);

	const area = b * (wing.rootChord + wing.tipChord) / 2;
	const AR = b ** 2 / area;

	// Glauert's closed-form results for the Fourier series:
	//   CL  = π·AR·A₁
	//   CDi = π·AR·Σ n·Aₙ²      (always ≥ 0, also for negative lift)
	//   e   = A₁² / Σ n·Aₙ²
	let sumNAn2 = 0;
	for (let k = 0; k < N; k++) sumNAn2 += (2 * k + 1) * An[k] ** 2;
	const CL = Math.PI * AR * An[0];
	const CDi = Math.PI * AR * sumNAn2;
	const oswald = sumNAn2 > 0 ? An[0] ** 2 / sumNAn2 : 1;

	const liftSlope = (root.a0 * Math.PI * AR) / (root.a0 + Math.PI * AR);

	const stations: WingSection[] = stData.map((st) => {
		let sumCl = 0, sumAi = 0;
		for (let k = 1; k <= N; k++) {
			const n = 2 * k - 1;
			const an = An[k - 1];
			sumCl += an * Math.sin(n * st.theta);
			sumAi += n * an * (Math.sin(n * st.theta) / Math.sin(st.theta));
		}
		const cl = (4 * b / st.chord) * sumCl;
		const alphaInducedRad = sumAi;
		const cdiLocal = cl * Math.sin(alphaInducedRad);

		return {
			y: st.y,
			chord: st.chord,
			cl,
			clMax: st.clMax,       // ← now exposed
			alphaInducedDeg: alphaInducedRad * (180 / Math.PI),
			cdiLocal,
			stallMargin: st.clMax - cl,
		};
	});

	stations.sort((a, b) => a.y - b.y);

	// Stations run root (y = 0) → tip. The first station to stall is the one
	// with the least margin; null while every station is below its Cl_max.
	const minStallMargin = Math.min(...stations.map(s => s.stallMargin));
	const firstStallStation = minStallMargin < 0
		? stations.findIndex(s => s.stallMargin === minStallMargin)
		: -1;

	return {
		CL,
		CDi,
		oswald,
		liftSlope,
		stations,
		firstStallStation: firstStallStation === -1 ? null : firstStallStation,
		minStallMargin,
	};
}