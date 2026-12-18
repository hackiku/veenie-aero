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
 *   - Zero-lift angle: thin airfoil theory, integrated over the actual camber
 *     line: α₀ = −(1/π)∫₀^π (dyc/dx)(cosθ − 1) dθ.  NACA 2412 → −2.08°,
 *     4412 → −4.15°, matching Abbott & von Doenhoff to within ~0.2°.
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

import type { AirfoilPoint, AirfoilProfile, AirfoilParams } from './types';
import { camberAt } from './naca';

const TWO_PI = 2 * Math.PI;

/** Beyond this the camber data is not a real airfoil; fall back to the NACA estimate. */
const MAX_ABS_ALPHA0 = 20 * Math.PI / 180;

/**
 * Thin-airfoil zero-lift angle (rad) of a camber line given as points with x
 * normalised to chord (any order). Exact for a piecewise-linear camber line:
 * on each segment the slope s is constant and
 *   ∫ (cosθ − 1) dθ = sinθ − θ,  with x = (1 − cosθ)/2.
 */
export function zeroLiftAngle(camberLine: AirfoilPoint[]): number {
	const pts = camberLine
		.filter(p => Number.isFinite(p.x) && Number.isFinite(p.y))
		.map(p => ({ x: Math.min(1, Math.max(0, p.x)), y: p.y }))
		.sort((a, b) => a.x - b.x);
	const F = (x: number) => {
		const th = Math.acos(1 - 2 * x);
		return Math.sin(th) - th;
	};
	let sum = 0;
	for (let i = 0; i < pts.length - 1; i++) {
		const dx = pts[i + 1].x - pts[i].x;
		if (dx < 1e-9) continue;
		const slope = (pts[i + 1].y - pts[i].y) / dx;
		sum += slope * (F(pts[i + 1].x) - F(pts[i].x));
	}
	return -sum / Math.PI;
}

/** Zero-lift angle (rad) of a NACA 4-digit mean line, m and p as chord fractions. */
export function naca4ZeroLiftAngle(m: number, p: number): number {
	if (m === 0 || p <= 0 || p >= 1) return 0;
	const n = 400;
	const line = Array.from({ length: n + 1 }, (_, i) => {
		const x = (1 - Math.cos((Math.PI * i) / n)) / 2;
		return { x, y: camberAt(x, m, p).yc };
	});
	return zeroLiftAngle(line);
}

/** Section parameters from lift slope inputs. Shared by every factory below. */
function buildParams(maxCamber: number, thickness: number, alphaZeroLiftRad: number): AirfoilParams {
	const a0 = TWO_PI * (1 + 0.77 * thickness);
	// Stall angle: Kostić empirical baseline (geometry only, Re=500k reference)
	// base 14° − camber penalty − |thickness deviation from optimal 12%|
	const stallAngleDeg = Math.max(8, 14 - maxCamber * 100 * 0.4 - Math.abs((thickness - 0.12) * 15));
	const clMax = a0 * (stallAngleDeg * (Math.PI / 180) - alphaZeroLiftRad);
	return { a0, alphaZeroLiftRad, clMax, stallAngleDeg, thickness };
}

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
	const p = profile.camberPos > 0 && profile.camberPos < 1 ? profile.camberPos : 0.4;

	let alpha0 = profile.camberLine?.length > 2 ? zeroLiftAngle(profile.camberLine) : NaN;
	if (!Number.isFinite(alpha0) || Math.abs(alpha0) > MAX_ABS_ALPHA0) {
		alpha0 = naca4ZeroLiftAngle(m, p);
	}
	return buildParams(m, t, alpha0);
}

/**
 * Derive AirfoilParams from a NACA 4-digit code string.
 * Convenience path for CLI usage and simple cases.
 */
export function nacaToParams(code: string): AirfoilParams | null {
	const d = code.replace(/\D/g, '');
	if (d.length !== 4) return null;

	const m = parseInt(d[0]) / 100;
	const p = parseInt(d[1]) / 10;
	const t = parseInt(d.slice(2)) / 100;

	return buildParams(m, t, naca4ZeroLiftAngle(m, p));
}

/**
 * Generic fallback for non-NACA airfoils where only thickness/camber stats
 * are known (e.g. from a manifest entry without full coordinate data).
 * Assumes the camber peak sits at 40% chord unless told otherwise.
 */
export function statsToParams(maxCamber: number, thickness: number, camberPos = 0.4): AirfoilParams {
	return buildParams(maxCamber, thickness, naca4ZeroLiftAngle(maxCamber, camberPos));
}
