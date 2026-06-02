/**
 * pllt/wrapper.ts — Re-stall correction added.
 *
 * The only change from the previous version:
 *   - Import reStallCorrection from airfoil/params
 *   - Apply it to stallAngleDeg in the returned WingResults
 *   - isStalled now uses the Re-corrected angle
 *
 * Everything else (dihedral, sweep, DATCOM, forces) unchanged.
 * See the original wrapper.ts for full documentation.
 */

import { atmosphere } from '../atmosphere';
import { solvePLLT, type LinearWingDef, type PLLTResult } from './linear';
import { solveNLLT, type NLWingDef } from './nonlinear';
import { thinAirfoilPolar } from '../airfoil/polar';
import { reStallCorrection } from '../airfoil/params';
import type { AirfoilParams, AirfoilPolarFn } from '../airfoil/types';
import type { WingSection } from './linear';

export type { WingSection };

export interface WingResults {
	alphaDeg: number;
	airspeedMs: number;
	altitudeM: number;
	span: number;
	projectedSpan: number;
	chord: number;
	area: number;
	AR: number;
	CL: number;
	CDi: number;
	CD_profile: number;
	CD_total: number;
	CM: number;
	LD: number;
	oswald: number;
	Reynolds: number;
	dynamicPressure: number;
	Mach: number;
	lift: number;
	drag: number;
	isStalled: boolean;
	stallAngleDeg: number;    // ← now Re-corrected
	minStallMargin: number;
	firstStallStation: number | null;
	stations: WingSection[];
	lowReynoldsWarning: boolean;
	highSweepWarning: boolean;
}

export interface WingDef {
	span: number;
	rootChord: number;
	tipChord: number;
	twistDeg: number;
	dihedralDeg?: number;
	sweepDeg?: number;
	root: AirfoilParams;
	tip: AirfoilParams;
}

function projectSpan(span: number, dihedralDeg: number): number {
	return span * Math.cos(dihedralDeg * Math.PI / 180);
}

function sweepCorrectionFactor(AR: number, sweepDeg: number, a0: number): number {
	if (Math.abs(sweepDeg) < 0.5) return 1.0;
	const lambdaRad = sweepDeg * Math.PI / 180;
	const cosL = Math.cos(lambdaRad);
	const clAlphaDatcom = (2 * Math.PI * AR) / (2 + Math.sqrt(4 + AR ** 2 * cosL ** 2));
	const clAlphaPllt = (a0 * Math.PI * AR) / (a0 + Math.PI * AR);
	return clAlphaDatcom / clAlphaPllt;
}

function calcMAC(rootChord: number, tipChord: number): number {
	const taper = tipChord / rootChord;
	return (2 / 3) * rootChord * (1 + taper + taper ** 2) / (1 + taper);
}


export function calcWing(
	wing: WingDef,
	alphaDeg: number,
	airspeedMs: number,
	altitudeM: number,
): WingResults {
	const { rho, mu, speedOfSound } = atmosphere(altitudeM);

	const dihedralDeg = wing.dihedralDeg ?? 0;
	const sweepDeg = wing.sweepDeg ?? 0;

	const projectedSpan = projectSpan(wing.span, dihedralDeg);
	const area = projectedSpan * (wing.rootChord + wing.tipChord) / 2;
	const AR = projectedSpan ** 2 / area;
	const MAC = calcMAC(wing.rootChord, wing.tipChord);

	const q = 0.5 * rho * airspeedMs ** 2;
	const Re = (rho * airspeedMs * MAC) / mu;
	const Ma = airspeedMs / speedOfSound;

	const linDef: LinearWingDef = {
		span: projectedSpan,
		rootChord: wing.rootChord,
		tipChord: wing.tipChord,
		twistDeg: wing.twistDeg,
		root: wing.root,
		tip: wing.tip,
	};

	const pllt = solvePLLT(linDef, alphaDeg, 16);

	const k = sweepCorrectionFactor(AR, sweepDeg, wing.root.a0);
	const CL = pllt.CL * k;
	const CDi = pllt.CDi * k ** 2;

	const polar = thinAirfoilPolar(wing.root);
	const secCd = polar(alphaDeg * Math.PI / 180, Re);
	const CD_profile = secCd.Cd;
	const CD_total = CDi + CD_profile;

	const CM = wing.root.alphaZeroLiftRad / 4;

	const dihedralRad = dihedralDeg * Math.PI / 180;
	const liftTotal = q * area * CL;
	const liftVertical = liftTotal * Math.cos(dihedralRad);
	const dragForce = q * area * CD_total;

	// ── Re-corrected stall angle (the new bit) ─────────────────────────────────
	const stallGeometric = wing.root.stallAngleDeg;
	const stallCorrected = stallGeometric + reStallCorrection(Re);
	// isStalled uses the Re-corrected threshold so altitude+speed affect it
	const isStalled = alphaDeg >= stallCorrected || pllt.firstStallStation !== null;

	return {
		alphaDeg,
		airspeedMs,
		altitudeM,
		span: wing.span,
		projectedSpan,
		chord: MAC,
		area,
		AR,
		CL,
		CDi,
		CD_profile,
		CD_total,
		CM,
		LD: isStalled ? CL / Math.max(CD_total, 0.05) : CL / CD_total,
		oswald: pllt.oswald,
		Reynolds: Re,
		dynamicPressure: q,
		Mach: Ma,
		lift: liftVertical,
		drag: dragForce,
		isStalled,
		stallAngleDeg: stallCorrected,   // ← Re-corrected, not raw geometry
		minStallMargin: pllt.minStallMargin,
		firstStallStation: pllt.firstStallStation,
		stations: pllt.stations,
		lowReynoldsWarning: Re < 150_000,
		highSweepWarning: Math.abs(sweepDeg) > 25,
	};
}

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

export function bestGlidePoint(polar: WingResults[]): WingResults | null {
	const preStall = polar.filter(p => !p.isStalled);
	if (!preStall.length) return null;
	return preStall.reduce((best, p) => p.LD > best.LD ? p : best);
}

export function clMaxPoint(polar: WingResults[]): WingResults | null {
	const preStall = polar.filter(p => !p.isStalled);
	if (!preStall.length) return null;
	return preStall.reduce((best, p) => p.CL > best.CL ? p : best);
}

export function calcWingNL(
	wing: WingDef,
	alphaDeg: number,
	airspeedMs: number,
	altitudeM: number,
	rootPolarFn?: AirfoilPolarFn,
	tipPolarFn?: AirfoilPolarFn,
): Omit<WingResults, 'stations'> & { stations: import('./nonlinear').NLStation[], converged: boolean, iterations: number } {

	const { rho, mu, speedOfSound } = atmosphere(altitudeM);

	const dihedralDeg = wing.dihedralDeg ?? 0;
	const sweepDeg = wing.sweepDeg ?? 0;

	const projectedSpan = projectSpan(wing.span, dihedralDeg);
	const area = projectedSpan * (wing.rootChord + wing.tipChord) / 2;
	const AR = projectedSpan ** 2 / area;
	const MAC = calcMAC(wing.rootChord, wing.tipChord);

	const q = 0.5 * rho * airspeedMs ** 2;
	const Re = (rho * airspeedMs * MAC) / mu;
	const Ma = airspeedMs / speedOfSound;

	const rootPolar = rootPolarFn ?? thinAirfoilPolar(wing.root);
	const tipPolar = tipPolarFn ?? thinAirfoilPolar(wing.tip);

	const nlDef: NLWingDef = {
		span: projectedSpan,
		rootChord: wing.rootChord,
		tipChord: wing.tipChord,
		twistDeg: wing.twistDeg,
		rootPolar,
		tipPolar,
		rootParams: wing.root,
		tipParams: wing.tip,
	};

	const nllt = solveNLLT(nlDef, alphaDeg, airspeedMs, altitudeM, 16);

	const k = sweepCorrectionFactor(AR, sweepDeg, wing.root.a0);
	const CL = nllt.CL * k;
	const CDi = nllt.CDi * k ** 2;
	const CD_profile = nllt.CD_profile;
	const CD_total = CDi + CD_profile;

	const CM = wing.root.alphaZeroLiftRad / 4;

	const dihedralRad = dihedralDeg * Math.PI / 180;
	const liftVertical = q * area * CL * Math.cos(dihedralRad);

	const stallCorrected = wing.root.stallAngleDeg + reStallCorrection(Re);
	const isStalled = alphaDeg >= stallCorrected || nllt.firstStallStation !== null;

	return {
		alphaDeg,
		airspeedMs,
		altitudeM,
		span: wing.span,
		projectedSpan,
		chord: MAC,
		area,
		AR,
		CL,
		CDi,
		CD_profile,
		CD_total,
		CM,
		LD: CD_total > 0 ? CL / CD_total : 0,
		oswald: nllt.oswald,
		Reynolds: Re,
		dynamicPressure: q,
		Mach: Ma,
		lift: liftVertical,
		drag: q * area * CD_total,
		isStalled,
		stallAngleDeg: stallCorrected,
		minStallMargin: nllt.minStallMargin,
		firstStallStation: nllt.firstStallStation,
		stations: nllt.stations,
		lowReynoldsWarning: Re < 150_000,
		highSweepWarning: Math.abs(sweepDeg) > 25,
		converged: nllt.converged,
		iterations: nllt.iterations,
	};
}