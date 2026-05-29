/**
 * pllt/linear.ts — WingSection now exposes clMax for downstream use.
 *
 * The only interface change: WingSection gains `clMax` field.
 * SpanwisePanel, StallMap, and CirculationArc all read it.
 * Everything else identical to original.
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
		const spanFrac = y / (b / 2);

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

	// CL via spanwise numerical integration
	const thetaArr = Array.from({ length: N }, (_, j) => ((j + 1) * Math.PI) / (2 * N));
	let CL_num = 0;
	for (let j = 0; j < N; j++) {
		let sumG = 0;
		for (let k = 0; k < N; k++) sumG += An[k] * Math.sin((2 * k + 1) * thetaArr[j]);
		const cl_j = (4 * b / stData[j].chord) * sumG;
		const dy = j < N - 1
			? Math.abs((b / 2) * Math.cos(thetaArr[j]) - (b / 2) * Math.cos(thetaArr[j + 1]))
			: (b / 2) * Math.cos(thetaArr[j]);
		CL_num += cl_j * stData[j].chord * dy;
	}
	const CL = (2 / area) * CL_num;

	const a0ref = wing.root.a0;
	let sumNAn2 = 0;
	for (let k = 0; k < N; k++) sumNAn2 += (2 * k + 1) * An[k] ** 2;
	const oswaldFourier = An[0] ** 2 / sumNAn2;
	const CDi = CL > 0 ? CL ** 2 / (Math.PI * AR * oswaldFourier) : 0;
	const oswald = oswaldFourier;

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

	stations.sort((a, b) => b.y - a.y);

	const firstStallStation = stations.findIndex(s => s.stallMargin < 0);
	const minStallMargin = Math.min(...stations.map(s => s.stallMargin));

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