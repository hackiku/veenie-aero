/**
 * pllt/wrapper.ts
 *
 * High-level wing analysis functions that AeroSheet and the CLI consume.
 * Adds ISA atmosphere, profile drag, forces, and Re warnings on top of the
 * raw PLLT result.
 *
 * The WingResults type is the public output surface — stable across solver
 * changes. AeroSheet's wing-state.svelte.ts depends on this shape.
 */

import { atmosphere } from '../atmosphere';
import { solvePLLT, type LinearWingDef, type PLLTResult } from './linear';
import { solveNLLT, type NLWingDef } from './nonlinear';
import { thinAirfoilPolar } from '../airfoil/polar';
import type { AirfoilParams, AirfoilPolarFn } from '../airfoil/types';
import type { WingSection } from './linear';

export type { WingSection };

export interface WingResults {
	// Inputs echoed for downstream convenience
	alphaDeg: number;
	airspeedMs: number;
	altitudeM: number;
	// Planform
	span: number;
	chord: number;  // mean aerodynamic chord
	area: number;
	AR: number;
	// Coefficients
	CL: number;
	CDi: number;
	CD_profile: number;
	CD_total: number;
	CM: number;
	LD: number;
	oswald: number;
	// Flow conditions
	Reynolds: number;  // at MAC
	dynamicPressure: number; // Pa
	Mach: number;
	// Forces
	lift: number;  // N
	drag: number;  // N
	// Stall
	isStalled: boolean;
	stallAngleDeg: number;  // estimated from root params
	minStallMargin: number;
	firstStallStation: number | null;
	// Spanwise
	stations: WingSection[];
	// Flags
	lowReynoldsWarning: boolean; // Re < 150k → profile drag model unreliable
}

export interface WingDef {
	span: number;
	rootChord: number;
	tipChord: number;
	twistDeg: number;
	root: AirfoilParams;
	tip: AirfoilParams;
}

/**
 * Full wing analysis: PLLT → profile drag → forces → Re warning.
 * This is the primary function AeroSheet calls.
 */
export function calcWing(
	wing: WingDef,
	alphaDeg: number,
	airspeedMs: number,
	altitudeM: number,
): WingResults {
	const { rho, mu, speedOfSound } = atmosphere(altitudeM);
	const area = wing.span * (wing.rootChord + wing.tipChord) / 2;
	const AR = wing.span ** 2 / area;
	const MAC = (2 / 3) * wing.rootChord * (1 + (wing.tipChord / wing.rootChord) + (wing.tipChord / wing.rootChord) ** 2) / (1 + wing.tipChord / wing.rootChord);
	const q = 0.5 * rho * airspeedMs ** 2;
	const Re = (rho * airspeedMs * MAC) / mu;
	const Ma = airspeedMs / speedOfSound;

	const linDef: LinearWingDef = {
		span: wing.span,
		rootChord: wing.rootChord,
		tipChord: wing.tipChord,
		twistDeg: wing.twistDeg,
		root: wing.root,
		tip: wing.tip,
	};

	const pllt = solvePLLT(linDef, alphaDeg, 16);

	// Profile drag: area-weighted average of section Cd at mean Cl
	const polar = thinAirfoilPolar(wing.root);
	const secCd = polar(alphaDeg * Math.PI / 180, Re);
	const CD_profile = secCd.Cd;
	const CD_total = pllt.CDi + CD_profile;

	// CM about leading edge from thin airfoil (root params, constant with AoA)
	const CM = -Math.PI * (wing.root.alphaZeroLiftRad / (-2 * Math.PI)); // ≈ −πm

	const isStalled = pllt.firstStallStation !== null;

	return {
		alphaDeg,
		airspeedMs,
		altitudeM,
		span: wing.span,
		chord: MAC,
		area,
		AR,
		CL: pllt.CL,
		CDi: pllt.CDi,
		CD_profile,
		CD_total,
		CM,
		LD: isStalled ? 2 : pllt.CL / CD_total,
		oswald: pllt.oswald,
		Reynolds: Re,
		dynamicPressure: q,
		Mach: Ma,
		lift: q * area * pllt.CL,
		drag: q * area * CD_total,
		isStalled,
		stallAngleDeg: wing.root.stallAngleDeg,
		minStallMargin: pllt.minStallMargin,
		firstStallStation: pllt.firstStallStation,
		stations: pllt.stations,
		lowReynoldsWarning: Re < 150_000,
	};
}

/**
 * AoA sweep: returns WingResults at each alpha step.
 * Default range −4° to 20° matches AeroSheet's slider.
 */
export function polarSweep(
	wing: WingDef,
	airspeedMs: number,
	altitudeM: number,
	alphaMin = -4,
	alphaMax = 20,
	steps = 48,
): WingResults[] {
	return Array.from({ length: steps }, (_, i) => {
		const alpha = alphaMin + (i / (steps - 1)) * (alphaMax - alphaMin);
		return calcWing(wing, alpha, airspeedMs, altitudeM);
	});
}

/**
 * Best glide point: maximum L/D in pre-stall regime.
 */
export function bestGlidePoint(polar: WingResults[]): WingResults | null {
	const preStall = polar.filter(p => !p.isStalled);
	if (!preStall.length) return null;
	return preStall.reduce((best, p) => p.LD > best.LD ? p : best);
}

/**
 * Cl_max point: highest Cl before stall.
 */
export function clMaxPoint(polar: WingResults[]): WingResults | null {
	const preStall = polar.filter(p => !p.isStalled);
	if (!preStall.length) return null;
	return preStall.reduce((best, p) => p.CL > best.CL ? p : best);
}

/**
 * Nonlinear variant: uses NL-LLT with thin-airfoil polars by default.
 * Pass custom polarFn to use NeuralFoil or lookup tables.
 */
export function calcWingNL(
	wing: WingDef,
	alphaDeg: number,
	airspeedMs: number,
	altitudeM: number,
	rootPolarFn?: AirfoilPolarFn,
	tipPolarFn?: AirfoilPolarFn,
): Omit<WingResults, 'stations'> & { stations: import('./nonlinear').NLStation[] } {
	const { rho, mu, speedOfSound } = atmosphere(altitudeM);
	const area = wing.span * (wing.rootChord + wing.tipChord) / 2;
	const AR = wing.span ** 2 / area;
	const MAC = (2 / 3) * wing.rootChord * (1 + (wing.tipChord / wing.rootChord) + (wing.tipChord / wing.rootChord) ** 2) / (1 + wing.tipChord / wing.rootChord);
	const q = 0.5 * rho * airspeedMs ** 2;
	const Re = (rho * airspeedMs * MAC) / mu;
	const Ma = airspeedMs / speedOfSound;

	const rootPolar = rootPolarFn ?? thinAirfoilPolar(wing.root);
	const tipPolar = tipPolarFn ?? thinAirfoilPolar(wing.tip);

	const nlDef: NLWingDef = {
		span: wing.span,
		rootChord: wing.rootChord,
		tipChord: wing.tipChord,
		twistDeg: wing.twistDeg,
		rootPolar,
		tipPolar,
	};

	const nllt = solveNLLT(nlDef, alphaDeg, airspeedMs, altitudeM, 16);
	const CM = -Math.PI * (wing.root.alphaZeroLiftRad / (-2 * Math.PI));

	return {
		alphaDeg,
		airspeedMs,
		altitudeM,
		span: wing.span,
		chord: MAC,
		area,
		AR,
		CL: nllt.CL,
		CDi: nllt.CDi,
		CD_profile: nllt.CD_profile,
		CD_total: nllt.CD_total,
		CM,
		LD: nllt.CD_total > 0 ? nllt.CL / nllt.CD_total : 0,
		oswald: nllt.oswald,
		Reynolds: Re,
		dynamicPressure: q,
		Mach: Ma,
		lift: q * area * nllt.CL,
		drag: q * area * nllt.CD_total,
		isStalled: nllt.firstStallStation !== null,
		stallAngleDeg: wing.root.stallAngleDeg,
		minStallMargin: 0, // NL result doesn't use the linear stall margin
		firstStallStation: nllt.firstStallStation,
		stations: nllt.stations,
		lowReynoldsWarning: Re < 150_000,
	};
}