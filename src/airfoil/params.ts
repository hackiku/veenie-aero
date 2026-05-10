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
 *     Correction applied here; callers wanting pure thin-airfoil can pass a0=2π.
 *   - Zero-lift angle: thin airfoil result α₀ = −2πm (camber effect).
 *   - Stall angle: empirical, Kostić formulation from orig.f baseline.
 */

import type { AirfoilProfile, AirfoilParams } from './types';

const TWO_PI = 2 * Math.PI;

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

	// Stall angle: Kostić empirical baseline from orig.f
	// base 14° − camber penalty − |thickness deviation from optimal 12%|
	const stallAngleDeg = Math.max(8, 14 - m * 100 * 0.4 - Math.abs((t - 0.12) * 15));

	// Max Cl at stall
	const clMax = a0 * (stallAngleDeg * (Math.PI / 180) - alphaZeroLiftRad);

	return { a0, alphaZeroLiftRad, clMax, stallAngleDeg, thickness: t };
}

/**
 * Derive AirfoilParams from a NACA 4-digit code string.
 * Convenience path for CLI usage and simple cases.
 * Internally generates the profile and calls profileToParams.
 */
export function nacaToParams(code: string): AirfoilParams | null {
	// Parse directly rather than generating full geometry — no coordinates needed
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