/**
 * src/engine/polar.ts
 *
 * AoA sweep — generates the full polar curve dataset.
 * Extracted from airfoil.ts so the core stays small.
 */

import { calcWing } from './airfoil';
import type { AirfoilProfile } from './naca';
import type { WingResults } from './airfoil';

export type { WingResults };

/**
 * Sweep angle of attack from alphaMin to alphaMax and collect WingResults.
 * Default range −4° to 20° matches the Analysis tab AoA slider maximum.
 *
 * @param steps  number of sample points (more = smoother polar chart)
 */
export function polarSweep(
	profile: AirfoilProfile,
	airspeedMs: number,
	altitudeM: number,
	span: number,
	chord: number,        // mean aerodynamic chord
	oswald = 0.85,
	alphaMin = -4,
	alphaMax = 20,        // matches slider max
	steps = 48,
): WingResults[] {
	return Array.from({ length: steps }, (_, i) => {
		const alpha = alphaMin + (i / (steps - 1)) * (alphaMax - alphaMin);
		return calcWing(profile, alpha, airspeedMs, altitudeM, span, chord, oswald);
	});
}

/**
 * Find the alpha that maximises L/D (best glide point).
 * Simple scan over the sweep result — fast enough for UI use.
 */
export function bestGlidePoint(polar: WingResults[]): WingResults | null {
	if (!polar.length) return null;
	return polar.reduce((best, p) =>
		!p.isStalled && p.LD_wing > best.LD_wing ? p : best
	);
}

/**
 * Find Cl_max point (last pre-stall entry).
 */
export function clMaxPoint(polar: WingResults[]): WingResults | null {
	const preStall = polar.filter(p => !p.isStalled);
	if (!preStall.length) return null;
	return preStall.reduce((best, p) => p.Cl_wing > best.Cl_wing ? p : best);
}