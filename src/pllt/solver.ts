// src/pllt/solver.ts

// Prandtl Lifting-Line Theory

import { solveLinearSystem } from './math';
import { parseNACA4 } from '../geometry/naca';

export interface AirfoilParams {
	a0: number;
	alphaZeroLiftRad: number;
	clMax: number;
}

export interface WingDefinition {
	span: number;
	rootChord: number;
	tipChord: number;
	rootNaca: string;
	tipNaca: string;
	twistDeg: number;
	// Optional: pre-computed from actual loaded profile (non-NACA4 airfoils)
	rootParams?: AirfoilParams;
	tipParams?: AirfoilParams;
}

// Derive airfoil aerodynamic params from a loaded AirfoilProfile geometry
export function paramsFromProfile(profile: { maxCamber: number; thickness: number }): AirfoilParams {
	const a0 = 2 * Math.PI;
	const alphaZeroLiftRad = -2 * profile.maxCamber; // thin airfoil result
	const stallDeg = Math.max(8, 14 - profile.maxCamber * 100 * 0.4 - Math.abs((profile.thickness - 0.12) * 15));
	const clMax = a0 * ((stallDeg * Math.PI / 180) - alphaZeroLiftRad);
	return { a0, alphaZeroLiftRad, clMax };
}

export interface SpanwiseStation {
	y: number;            // Distance from root (m)
	chord: number;
	cl: number;
	alphaInduced: number;
	stallMargin: number;
}

export interface PLLTResult {
	CL_wing: number;
	CDi_wing: number;
	oswald: number;
	stations: SpanwiseStation[];
}

function estimateAirfoilParams(naca: string): AirfoilParams {
	const params = parseNACA4(naca);
	if (!params) {
		// Non-NACA4 code — return generic moderate-camber profile params
		// Caller should prefer passing rootParams/tipParams from the loaded profile instead
		return { a0: 2 * Math.PI, alphaZeroLiftRad: -0.04, clMax: 1.2 };
	}

	const a0 = 2 * Math.PI;
	const alphaZeroLiftDeg = -params.m * 100;
	const alphaZeroLiftRad = alphaZeroLiftDeg * Math.PI / 180;
	const stallDeg = Math.max(8, 14 - params.m * 100 * 0.4 - Math.abs((params.t - 0.12) * 15));
	const clMax = a0 * ((stallDeg * Math.PI / 180) - alphaZeroLiftRad);

	return { a0, alphaZeroLiftRad, clMax };
}

export function solvePLLT(wing: WingDefinition, alphaRootDeg: number, N: number = 16): PLLTResult {
	const b = wing.span;
	const rootParams = estimateAirfoilParams(wing.rootNaca);
	const tipParams = estimateAirfoilParams(wing.tipNaca);

	const alphaRootRad = alphaRootDeg * Math.PI / 180;
	const twistRad = wing.twistDeg * Math.PI / 180;

	const A: number[][] = [];
	const B: number[] = [];
	const stationsData: { y: number, theta: number, chord: number, clMax: number }[] = [];

	for (let j = 1; j <= N; j++) {
		const theta = (j * Math.PI) / (2 * N);
		const y = (b / 2) * Math.cos(theta); // 0 at tip, b/2 at root (theta=pi/2)
		const spanFrac = y / (b / 2);        // 1 at root, 0 at tip

		// Because spanFrac is 1 at root and 0 at tip, we lerp accordingly:
		const cLocal = wing.tipChord + (wing.rootChord - wing.tipChord) * spanFrac;
		const a0Local = tipParams.a0 + (rootParams.a0 - tipParams.a0) * spanFrac;
		const aZL_Local = tipParams.alphaZeroLiftRad + (rootParams.alphaZeroLiftRad - tipParams.alphaZeroLiftRad) * spanFrac;
		const clMaxLocal = tipParams.clMax + (rootParams.clMax - tipParams.clMax) * spanFrac;

		// Twist is defined at the tip relative to the root.
		// If spanFrac=1 (root), twist is 0. If spanFrac=0 (tip), twist is full twistRad.
		const twistLocal = twistRad * (1 - spanFrac);

		const alphaLocal = alphaRootRad + twistLocal - aZL_Local;

		const row: number[] = [];
		for (let k = 1; k <= N; k++) {
			const n = 2 * k - 1;
			// FIXED MATRIX MATH
			const coef = Math.sin(n * theta) * ((4 * b) / (a0Local * cLocal) + (n / Math.sin(theta)));
			row.push(coef);
		}

		A.push(row);
		B.push(alphaLocal);
		stationsData.push({ y, theta, chord: cLocal, clMax: clMaxLocal });
	}

	const An = solveLinearSystem(A, B);

	const AR = (b * b) / (b * (wing.rootChord + wing.tipChord) / 2);
	const CL_wing = An[0] * Math.PI * AR;

	let sum_nAn2 = 0;
	for (let k = 1; k <= N; k++) {
		const n = 2 * k - 1;
		sum_nAn2 += n * Math.pow(An[k - 1], 2);
	}

	const CDi_wing = Math.PI * AR * sum_nAn2;
	const e = Math.pow(An[0], 2) / sum_nAn2;

	const stations: SpanwiseStation[] = stationsData.map((st) => {
		let sumCl = 0;
		let sumAlphaI = 0;

		for (let k = 1; k <= N; k++) {
			const n = 2 * k - 1;
			const A_n = An[k - 1];
			sumCl += A_n * Math.sin(n * st.theta);
			sumAlphaI += n * A_n * (Math.sin(n * st.theta) / Math.sin(st.theta));
		}

		const cl = (4 * b / st.chord) * sumCl;

		return {
			y: st.y,
			chord: st.chord,
			cl: cl,
			alphaInduced: sumAlphaI * 180 / Math.PI,
			stallMargin: st.clMax - cl
		};
	});

	return { CL_wing, CDi_wing, oswald: e, stations };
}