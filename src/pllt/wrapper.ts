/**
 * pllt/wrapper.ts
 *
 * High-level wing analysis functions that AeroSheet and the CLI consume.
 * Adds ISA atmosphere, profile drag, forces, dihedral projection, sweep
 * correction, and Re warnings on top of the raw PLLT result.
 *
 * The WingResults type is the public output surface — stable across solver
 * changes. AeroSheet's wing-state.svelte.ts depends on this shape.
 *
 * ── Dihedral handling ────────────────────────────────────────────────────────
 * PLLT only cares about the aerodynamically effective span — the horizontal
 * projection of the wing. Dihedral rotates lift inboard and reduces the
 * effective span by cos(Γ). The correction is applied here before calling the
 * solver, so the solver always receives a flat-wing equivalent:
 *
 *   projectedSpan = span × cos(Γ)
 *   area          = projectedSpan × (rootChord + tipChord) / 2
 *   AR            = projectedSpan² / area
 *
 * The physical span (for structural/display purposes) is preserved in
 * WingResults.span; the projected span used by the solver is in projectedSpan.
 *
 * Vertical force loss from dihedral: lift_effective = lift × cos(Γ).
 * Roll stability contribution (not modelled here — requires full 6-DOF).
 *
 * Reference: Raymer, "Aircraft Design: A Conceptual Approach", §12.6.
 *
 * ── Sweep handling ───────────────────────────────────────────────────────────
 * Classical PLLT assumes a straight bound vortex line. For swept wings the
 * induced velocity field is wrong by O(sin²Λ)) — negligible below ~8°,
 * significant above 15°, invalid above 30°.
 *
 * We apply the DATCOM semi-empirical lift-slope correction (ref: USAF DATCOM
 * §4.1.3.2) which adjusts CLα for sweep:
 *
 *   CLα_swept = (π·AR) / (1 + √(1 + (AR/2·cosΛ)² · (1 − (V·tanΛ/a)²)))
 *
 * For subsonic incompressible (Ma → 0, our regime):
 *   CLα_swept ≈ (2π·AR) / (2 + √(4 + AR²·cos²Λ / (1 + tan²Λ)))
 *
 * Applied as a scalar correction to the PLLT output: CL_corrected = CL × k_sweep.
 * Valid for Λ ≤ ~35° quarter-chord. A warning flag is set above 25°.
 *
 * For full correctness at high sweep, Weissinger's method (1947) should
 * replace solvePLLT. That's a future extension — same matrix solve, denser
 * influence coefficients computed by Biot-Savart along the swept geometry.
 *
 * Reference: DATCOM §4.1.3.2; Raymer §12.5; Schlichting & Truckenbrodt §III.3.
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
	// Planform — physical vs. projected
	span: number;           // physical span, m (structural dimension)
	projectedSpan: number;  // horizontal projection after dihedral, m (aerodynamic)
	chord: number;          // mean aerodynamic chord, m
	area: number;           // projected reference area, m²
	AR: number;             // aspect ratio based on projected span and area
	// Coefficients (all based on projected area)
	CL: number;
	CDi: number;
	CD_profile: number;
	CD_total: number;
	CM: number;
	LD: number;
	oswald: number;
	// Flow conditions
	Reynolds: number;       // at MAC
	dynamicPressure: number;// Pa
	Mach: number;
	// Forces (projected — vertical component only for dihedral wings)
	lift: number;           // N, vertical component (×cos Γ from PLLT result)
	drag: number;           // N
	// Stall
	isStalled: boolean;
	stallAngleDeg: number;  // estimated from root params
	minStallMargin: number;
	firstStallStation: number | null;
	// Spanwise
	stations: WingSection[];
	// Flags
	lowReynoldsWarning: boolean;  // Re < 150k → profile drag model unreliable
	highSweepWarning: boolean;    // Λ > 25° → DATCOM correction losing accuracy
}

export interface WingDef {
	span: number;           // physical (structural) span, m
	rootChord: number;
	tipChord: number;
	twistDeg: number;
	dihedralDeg?: number;   // Γ, degrees. Default 0.
	sweepDeg?: number;      // Λ quarter-chord, degrees. Default 0. Positive = aft sweep.
	root: AirfoilParams;
	tip: AirfoilParams;
}

// ── Internal helpers ──────────────────────────────────────────────────────────

/**
 * Project the physical span to the aerodynamically effective span.
 * PLLT integrates over the projected planform — the solver must receive
 * projectedSpan, not the physical span.
 */
function projectSpan(span: number, dihedralDeg: number): number {
	return span * Math.cos(dihedralDeg * Math.PI / 180);
}

/**
 * DATCOM semi-empirical lift-slope correction for quarter-chord sweep.
 * Returns a scalar k such that CL_corrected = CL_straight × k.
 *
 * Derivation: the DATCOM formula for CLα of a swept finite wing in
 * incompressible flow, divided by the PLLT straight-wing CLα.
 *
 *   CLα_DATCOM = (2π·AR) / (2 + √(4 + AR²·cos²Λ))     [Λ in rad]
 *   CLα_PLLT   = (a0·π·AR) / (a0 + π·AR)               [thin airfoil]
 *
 * Their ratio gives the correction applied to the PLLT output.
 *
 * Valid range: Λ < ~35°. Above 25° accuracy degrades; flag is set.
 * At Λ = 0, k = 1.000 exactly (PLLT is exact for straight wings).
 *
 * @param AR    Aspect ratio (projected)
 * @param sweepDeg  Quarter-chord sweep angle, degrees
 * @param a0    Root-section lift slope, rad⁻¹ (used for PLLT CLα baseline)
 */
function sweepCorrectionFactor(AR: number, sweepDeg: number, a0: number): number {
	if (Math.abs(sweepDeg) < 0.5) return 1.0; // no correction needed
	const lambdaRad = sweepDeg * Math.PI / 180;
	const cosL = Math.cos(lambdaRad);

	// DATCOM CLα
	const clAlphaDatcom = (2 * Math.PI * AR) / (2 + Math.sqrt(4 + AR ** 2 * cosL ** 2));

	// PLLT CLα (what the solver produces for a straight wing)
	const clAlphaPllt = (a0 * Math.PI * AR) / (a0 + Math.PI * AR);

	return clAlphaDatcom / clAlphaPllt;
}

/**
 * Mean aerodynamic chord for a linearly tapered wing.
 * Exact for trapezoidal planform. (Raymer §4.3)
 */
function calcMAC(rootChord: number, tipChord: number): number {
	const taper = tipChord / rootChord;
	return (2 / 3) * rootChord * (1 + taper + taper ** 2) / (1 + taper);
}

// ── Primary export ────────────────────────────────────────────────────────────

/**
 * Full wing analysis: dihedral projection → PLLT solve → sweep correction
 * → profile drag → forces → warnings.
 *
 * This is the primary function AeroSheet calls. Pass `dihedralDeg` and/or
 * `sweepDeg` on the WingDef and they are handled transparently.
 */
export function calcWing(
	wing: WingDef,
	alphaDeg: number,
	airspeedMs: number,
	altitudeM: number,
): WingResults {
	const { rho, mu, speedOfSound } = atmosphere(altitudeM);

	const dihedralDeg = wing.dihedralDeg ?? 0;
	const sweepDeg = wing.sweepDeg ?? 0;

	// ── Projected planform (what the aerodynamics sees) ─────────────────────
	const projectedSpan = projectSpan(wing.span, dihedralDeg);
	const area = projectedSpan * (wing.rootChord + wing.tipChord) / 2;
	const AR = projectedSpan ** 2 / area;
	const MAC = calcMAC(wing.rootChord, wing.tipChord);

	const q = 0.5 * rho * airspeedMs ** 2;
	const Re = (rho * airspeedMs * MAC) / mu;
	const Ma = airspeedMs / speedOfSound;

	// ── PLLT solve (straight-wing equivalent, uses projectedSpan) ───────────
	const linDef: LinearWingDef = {
		span: projectedSpan,      // ← projected, not physical
		rootChord: wing.rootChord,
		tipChord: wing.tipChord,
		twistDeg: wing.twistDeg,
		root: wing.root,
		tip: wing.tip,
	};

	const pllt = solvePLLT(linDef, alphaDeg, 16);

	// ── Sweep correction ─────────────────────────────────────────────────────
	// Applied as a scalar to CL, CDi. CDi ~ CL², so CDi_corrected = CDi × k².
	// Profile drag is geometry-driven and not corrected here (conservative).
	const k = sweepCorrectionFactor(AR, sweepDeg, wing.root.a0);
	const CL = pllt.CL * k;
	const CDi = pllt.CDi * k ** 2;

	// ── Profile drag ─────────────────────────────────────────────────────────
	// Area-weighted section Cd at the operating point, using root polar.
	// Future: integrate spanwise with tip polar blending.
	const polar = thinAirfoilPolar(wing.root);
	const secCd = polar(alphaDeg * Math.PI / 180, Re);
	const CD_profile = secCd.Cd;
	const CD_total = CDi + CD_profile;

	// ── Pitching moment about aerodynamic centre (quarter-chord) ─────────────
	// Thin airfoil theory gives two moment results depending on reference point:
	//
	//   Cm_LE  = −(π/4)·(2α + m_camber)   [about leading edge, varies with α]
	//   Cm_ac  = −π·m / 2                  [about quarter-chord (AC), constant with α]
	//
	// where m is the max camber fraction = −alphaZeroLiftRad / (2π).
	// Substituting: Cm_ac = −π × (−aZL / (2π)) / 2 = aZL / 4
	//
	// The aerodynamic centre (AC) is the correct reference for stability analysis
	// — Cm_ac is constant with AoA (thin airfoil result) and is what textbooks
	// tabulate. Negative for cambered airfoils (nose-down moment, as expected).
	//
	// Previous version used aZL/2 which was Cm_LE without the α-dependent term —
	// off by a factor of 2 and wrong reference point.
	//
	// Note: this is the 2D section result applied at the root. A full wing CM
	// requires spanwise integration including induced drag contributions.
	// Reference: Abbott & von Doenhoff §5, Anderson "Fundamentals" §4.8.
	const CM = wing.root.alphaZeroLiftRad / 4; // Cm_ac = aZL/4, negative for camber

	// ── Forces — dihedral splits lift into vertical + horizontal components ──
	// PLLT gives total lift on the swept/projected planform. For a dihedralled
	// wing the lift vector tilts inboard; vertical component = lift × cos(Γ).
	const dihedralRad = dihedralDeg * Math.PI / 180;
	const liftTotal = q * area * CL;
	const liftVertical = liftTotal * Math.cos(dihedralRad);
	const dragForce = q * area * CD_total;

	const isStalled = pllt.firstStallStation !== null;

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
		stallAngleDeg: wing.root.stallAngleDeg,
		minStallMargin: pllt.minStallMargin,
		firstStallStation: pllt.firstStallStation,
		stations: pllt.stations,
		lowReynoldsWarning: Re < 150_000,
		highSweepWarning: Math.abs(sweepDeg) > 25,
	};
}

// ── Sweep helpers ─────────────────────────────────────────────────────────────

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
 * Cl_max point: highest CL before stall.
 */
export function clMaxPoint(polar: WingResults[]): WingResults | null {
	const preStall = polar.filter(p => !p.isStalled);
	if (!preStall.length) return null;
	return preStall.reduce((best, p) => p.CL > best.CL ? p : best);
}

// ── Nonlinear variant ─────────────────────────────────────────────────────────

/**
 * Nonlinear variant: uses NL-LLT with thin-airfoil polars by default.
 * Applies the same dihedral projection and sweep correction as calcWing.
 * Pass custom polarFn to use NeuralFoil or lookup tables.
 *
 * Note: NL-LLT iteration works on the projected (flat-wing equivalent) span.
 * Sweep correction is applied post-solve, same as the linear path.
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
		span: projectedSpan,   // ← projected, not physical
		rootChord: wing.rootChord,
		tipChord: wing.tipChord,
		twistDeg: wing.twistDeg,
		rootPolar,
		tipPolar,
		// Pass airfoil params for proper per-station clMax evaluation
		rootParams: wing.root,
		tipParams: wing.tip,
	};

	const nllt = solveNLLT(nlDef, alphaDeg, airspeedMs, altitudeM, 16);

	// Sweep correction (same logic as linear path)
	const k = sweepCorrectionFactor(AR, sweepDeg, wing.root.a0);
	const CL = nllt.CL * k;
	const CDi = nllt.CDi * k ** 2;
	const CD_profile = nllt.CD_profile;
	const CD_total = CDi + CD_profile;

	const CM = wing.root.alphaZeroLiftRad / 4; // Cm_ac, see calcWing for full derivation
	const dihedralRad = dihedralDeg * Math.PI / 180;
	const liftVertical = q * area * CL * Math.cos(dihedralRad);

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
		isStalled: nllt.firstStallStation !== null,
		stallAngleDeg: wing.root.stallAngleDeg,
		minStallMargin: nllt.minStallMargin,
		firstStallStation: nllt.firstStallStation,
		stations: nllt.stations,
		lowReynoldsWarning: Re < 150_000,
		highSweepWarning: Math.abs(sweepDeg) > 25,
	};
}