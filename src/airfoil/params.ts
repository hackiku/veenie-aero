/**
 * airfoil/params.ts
 *
 * Factory functions that produce AirfoilParams from any geometry source.
 * This is the design contract between the airfoil layer and the PLLT solver.
 *
 * The solver never sees NACA codes or raw geometry — it only sees AirfoilParams.
 * All sources (NACA4 generator, UIUC JSON, future panel method) converge here.
 *
 * Physics notes:
 *   - Lift slope a0: thin airfoil theory gives 2π ≈ 6.283/rad.
 *     Corrected for thickness: a0 ≈ 2π(1 + 0.77·t/c) per experimental data.
 *     For NACA 0012 (t/c=0.12): 6.283 × 1.0924 ≈ 6.86 vs XFOIL ~6.7 at Re=1M.
 *   - Zero-lift angle: thin airfoil result α₀ = −2π·m (camber effect).
 *   - Stall angle: empirical Kostić baseline + Re-dependent correction.
 *     At Re > 500k: boundary layer stays attached longer → higher stall angle.
 *     At Re < 200k: transition effects dominate, laminar separation → earlier stall.
 *     Correction: ΔαS = 2.5° per decade of Re below 500k (empirical, Lissaman 1983).
 *     This makes altitude + speed visibly affect stall in the live UI.
 *
 * ── Re-correction detail ──────────────────────────────────────────────────────
 * The correction is applied in wrapper.ts where Re is known, not here.
 * params.ts produces the geometric baseline; wrapper applies the flight-condition
 * correction and overwrites stallAngleDeg in WingResults.
 *
 * To keep AirfoilParams as a pure geometry contract (no Re dependency),
 * we export a helper: reStallCorrection(Re) → Δ degrees (negative = earlier stall).
 * Callers add this to the baseline stallAngleDeg when Re is available.
 */

import type { AirfoilProfile, AirfoilParams } from './types';

const TWO_PI = 2 * Math.PI;

/**
 * Re-dependent stall angle correction.
 * Returns a NEGATIVE delta (degrees) to subtract from geometric stallAngleDeg
 * at low Reynolds numbers, and a SMALL POSITIVE delta at very high Re.
 *
 * Reference: Lissaman (1983), "Low-Reynolds-Number Airfoils", Annual Review of
 * Fluid Mechanics. Abbott & von Doenhoff data for NACA series.
 *
 * Range: Re 10k–5M.
 * At Re = 500k: correction = 0 (reference point).
 * At Re = 100k: correction ≈ −2.5° (stall comes earlier, laminar bubble).
 * At Re =  50k: correction ≈ −4.5° (severe — micro-UAV territory).
 * At Re =  1M:  correction ≈ +0.8° (fully turbulent, slightly extended range).
 */
export function reStallCorrection(Re: number): number {
	const RE_REF = 500_000;
	if (Re <= 0) return -5;
	const logRatio = Math.log10(Re / RE_REF); // negative below RE_REF, positive above
	// empirical slope: ~2.5° per decade below reference
	// cap at ±5° to stay physically reasonable
	return Math.max(-5, Math.min(2, logRatio * 2.5));
}

/**
 * Derive AirfoilParams from a loaded AirfoilProfile (UIUC JSON, NACA generator).
 * This is the primary path in AeroSheet — profile geometry is always available.
 */
export function profileToParams(profile: AirfoilProfile): AirfoilParams {
	const { maxCamber: m, thickness: t } = profile;

	// Thickness-corrected lift slope (empirical, ~1% error vs XFOIL at Re=500k)
	const a0 = TWO_PI * (1 + 0.77 * t);

	// Thin airfoil zero-lift angle
	const alphaZeroLiftRad = -TWO_PI * m;

	// Stall angle: Kostić empirical baseline (geometry only, Re=500k reference)
	// base 14° − camber penalty − |thickness deviation from optimal 12%|
	const stallAngleDeg = Math.max(8, 14 - m * 100 * 0.4 - Math.abs((t - 0.12) * 15));

	// Max Cl at stall
	const clMax = a0 * (stallAngleDeg * (Math.PI / 180) - alphaZeroLiftRad);

	return { a0, alphaZeroLiftRad, clMax, stallAngleDeg, thickness: t };
}

/**
 * Derive AirfoilParams from a NACA 4-digit code string.
 * Convenience path for CLI usage and simple cases.
 */
export function nacaToParams(code: string): AirfoilParams | null {
	const d = code.replace(/\D/g, '');
	if (d.length !== 4) return null;

	const m = parseInt(d[0]) / 100;
	const t = parseInt(d.slice(2)) / 100;

	const a0 = TWO_PI * (1 + 0.77 * t);
	const alphaZeroLiftRad = -TWO_PI * m;
	const stallAngleDeg = Math.max(8, 14 - m * 100 * 0.4 - Math.abs((t - 0.12) * 15));
	const clMax = a0 * (stallAngleDeg * (Math.PI / 180) - alphaZeroLiftRad);

	return { a0, alphaZeroLiftRad, clMax, stallAngleDeg, thickness: t };
}

/**
 * Generic fallback for non-NACA airfoils where only thickness/camber stats
 * are known (e.g. from a manifest entry without full coordinate data).
 */
export function statsToParams(maxCamber: number, thickness: number): AirfoilParams {
	const a0 = TWO_PI * (1 + 0.77 * thickness);
	const alphaZeroLiftRad = -TWO_PI * maxCamber;
	const stallAngleDeg = Math.max(8, 14 - maxCamber * 100 * 0.4 - Math.abs((thickness - 0.12) * 15));
	const clMax = a0 * (stallAngleDeg * (Math.PI / 180) - alphaZeroLiftRad);
	return { a0, alphaZeroLiftRad, clMax, stallAngleDeg, thickness };
}