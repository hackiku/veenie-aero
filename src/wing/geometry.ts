/**
 * wing/geometry.ts
 *
 * Wing planform geometry for trapezoidal wings.
 * Pure functions, no solver imports.
 *
 * Reference: Raymer, "Aircraft Design: A Conceptual Approach", Ch. 4 & 12
 */

export interface WingGeometry {
	span: number;
	rootChord: number;
	tipChord: number;
	sweep: number; // deg, quarter-chord
	dihedral: number; // deg
	// Derived
	area: number; // m²
	AR: number;
	taper: number; // λ = tip/root
	MAC: number; // mean aerodynamic chord, m
	MACposition: number; // spanwise position from root, m
	wingLoading?: number; // N/m², only when mass provided
}

export function calcWingGeometry(
	span: number,
	rootChord: number,
	tipChord: number,
	sweep = 0,
	dihedral = 0,
	massKg?: number,
): WingGeometry {
	const taper = tipChord / rootChord;
	const area = (span / 2) * (rootChord + tipChord);
	const AR = span ** 2 / area;
	const MAC = (2 / 3) * rootChord * (1 + taper + taper ** 2) / (1 + taper);
	const MACposition = (span / 6) * (1 + 2 * taper) / (1 + taper);
	const wingLoading = massKg != null ? (massKg * 9.81) / area : undefined;

	return { span, rootChord, tipChord, sweep, dihedral, area, AR, taper, MAC, MACposition, wingLoading };
}

/**
 * Raymer empirical Oswald efficiency for straight tapered wings.
 * Optimal taper λ ≈ 0.3–0.4 for minimum induced drag.
 *
 * Note: this formula is conservative — real clean designs achieve e ≈ 0.80–0.90.
 * The PLLT solver computes e analytically from the Fourier coefficients; this
 * is only used as a quick estimate for display or pre-solve checks.
 */
export function oswaldEfficiency(AR: number, taper: number): number {
	const base = 1.78 * (1 - 0.045 * AR ** 0.68) - 0.64;
	const taperPenalty = Math.abs(taper - 0.35) * 0.15;
	return Math.max(0.5, Math.min(0.95, base - taperPenalty));
}