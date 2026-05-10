/**
 * src/geometry/airfoil.ts
 *
 * Thin airfoil theory + Prandtl lifting-line finite-wing correction.
 * All functions are pure: primitives in, results out.
 *
 * Physics scope:
 *   - Subsonic, attached flow (thin airfoil theory valid for |α| < ~12°)
 *   - Empirical stall and post-stall model (not CFD-accurate)
 *   - Prandtl correction for finite AR (elliptic spanload assumed)
 *
 * References:
 *   Anderson, "Introduction to Flight", Ch. 4
 *   Raymer, "Aircraft Design: A Conceptual Approach", Ch. 12
 */

import { atmosphere } from '../atmosphere';
import type { AirfoilProfile } from './naca';

// ── Result types ─────────────────────────────────────────────────────────────

export interface AirfoilResults {
	// Inputs (echoed for downstream convenience)
	alphaRad: number;
	alphaDeg: number;
	airspeedMs: number;
	altitudeM: number;
	// 2D section coefficients
	Cl: number;
	Cd: number;           // profile drag (empirical)
	Cm: number;           // pitching moment about LE
	LD: number;           // 2D lift-to-drag
	// Flow conditions
	Reynolds: number;
	dynamicPressure: number; // Pa
	Mach: number;
	// Stall
	stallAngleDeg: number;
	isStalled: boolean;
}

export interface WingResults extends AirfoilResults {
	// Planform
	span: number;
	chord: number;        // mean aerodynamic chord used in calculation
	area: number;
	AR: number;
	// Finite-wing (Prandtl + Oswald)
	Cl_wing: number;
	Cd_induced: number;
	Cd_total: number;
	LD_wing: number;
	// Forces
	lift: number;         // N
	drag: number;         // N
	oswald: number;
}

// ── Internal helpers ─────────────────────────────────────────────────────────

/**
 * Stall angle estimate.
 * Empirical — correct order of magnitude for NACA 4-digit family.
 * More camber → marginally earlier stall (corrected from previous sign error).
 * Thickness sweet-spot ~12%; deviating either way reduces stall margin.
 */
function stallAngleDeg(camber: number, thickness: number): number {
	const base = 14.0;
	const camberPenalty  = camber * 100 * 0.4;        // ~−0.4°/% camber
	const thicknessDelta = (thickness - 0.12) * 15;   // penalty away from 12%
	return Math.max(8, base - camberPenalty - Math.abs(thicknessDelta));
}

/**
 * Profile drag: turbulent flat-plate + form factor + lift-dependent term.
 * Rough but correct magnitude for Re 1e4–1e7.
 */
function profileDrag(Cl: number, thickness: number, Re: number): number {
	const Cf = 0.074 / Math.max(Re, 1) ** 0.2;           // turbulent skin friction
	const formFactor = 1 + 2 * thickness + 60 * thickness ** 4;
	const Cd0 = 2 * Cf * formFactor;                      // wetted area ratio ≈ 2
	return Cd0 + 0.006 * Cl ** 2;                         // parabolic polar
}

// ── Public API ───────────────────────────────────────────────────────────────

/**
 * 2D airfoil aerodynamics via thin airfoil theory.
 *
 * @param profile   NACA profile from generateNACA4()
 * @param alphaDeg  angle of attack, degrees
 * @param airspeedMs  freestream speed, m/s
 * @param altitudeM   geometric altitude, m (ISA)
 * @param chord     reference chord for Re calculation, m (default 0.3)
 */
export function calcAirfoil(
	profile: AirfoilProfile,
	alphaDeg: number,
	airspeedMs: number,
	altitudeM: number,
	chord = 0.3,
): AirfoilResults {
	const { rho, mu, speedOfSound } = atmosphere(altitudeM);
	const alphaRad = (alphaDeg * Math.PI) / 180;

	// Thin airfoil: Cl = 2π(α − α₀), α₀ = −2πm (TE camber term)
	const alpha0 = -2 * profile.maxCamber;
	const Cl_attached = 2 * Math.PI * (alphaRad - alpha0);

	const Re = (rho * airspeedMs * chord) / mu;
	const q  = 0.5 * rho * airspeedMs ** 2;
	const Ma = airspeedMs / speedOfSound;

	const Cd = profileDrag(Cl_attached, profile.thickness, Re);
	const Cm = -Math.PI * profile.maxCamber; // about LE, thin airfoil result

	const stallDeg = stallAngleDeg(profile.maxCamber, profile.thickness);
	const isStalled = Math.abs(alphaDeg) > stallDeg;

	// Crude post-stall model: Cl drops ~60%, Cd triples
	const Cl = isStalled ? Cl_attached * 0.4 : Cl_attached;
	const CdFinal = isStalled ? Cd * 3 : Cd;

	return {
		alphaRad,
		alphaDeg,
		airspeedMs,
		altitudeM,
		Cl,
		Cd: CdFinal,
		Cm,
		LD: isStalled ? 2 : Cl / CdFinal,
		Reynolds: Re,
		dynamicPressure: q,
		Mach: Ma,
		stallAngleDeg: stallDeg,
		isStalled,
	};
}

/**
 * Finite wing: Prandtl lifting-line correction over a 2D section result.
 *
 * @param oswald  Oswald efficiency factor (use oswaldEfficiency() from geometry.ts)
 */
export function calcWing(
	profile: AirfoilProfile,
	alphaDeg: number,
	airspeedMs: number,
	altitudeM: number,
	span: number,
	chord: number,      // mean aerodynamic chord
	oswald = 0.85,
): WingResults {
	const section = calcAirfoil(profile, alphaDeg, airspeedMs, altitudeM, chord);
	const area = span * chord;
	const AR   = span ** 2 / area;
	const q    = section.dynamicPressure;

	// Prandtl: Cl_finite = Cl_2D / (1 + 2/AR)
	const Cl_wing    = section.Cl / (1 + 2 / AR);
	const Cd_induced = Cl_wing ** 2 / (Math.PI * oswald * AR);
	const Cd_total   = section.Cd + Cd_induced;
	const LD_wing    = Cl_wing / Cd_total;

	return {
		...section,
		span,
		chord,
		area,
		AR,
		Cl_wing,
		Cd_induced,
		Cd_total,
		LD_wing,
		lift: q * area * Cl_wing,
		drag: q * area * Cd_total,
		oswald,
	};
}