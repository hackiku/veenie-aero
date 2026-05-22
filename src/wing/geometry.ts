/**
 * wing/geometry.ts
 *
 * Wing planform geometry for trapezoidal wings.
 * Pure functions, no solver imports.
 *
 * ── Coordinate conventions ───────────────────────────────────────────────────
 * span:          physical (structural) tip-to-tip, m
 * projectedSpan: horizontal projection after dihedral, m  = span × cos(Γ)
 * area:          reference area = projectedSpan × (cr + ct) / 2
 * AR:            aspect ratio = projectedSpan² / area
 *
 * The PLLT solver receives projectedSpan as its span. Physical span is
 * preserved for structural/display purposes.
 *
 * ── Sweep conventions ────────────────────────────────────────────────────────
 * sweepDeg: quarter-chord sweep angle, degrees. Positive = aft sweep (typical).
 * The MAC spanwise position shifts aft with sweep; MAClePosition gives the
 * leading-edge x-offset of the MAC from the root leading edge.
 *
 * Reference: Raymer, "Aircraft Design: A Conceptual Approach", Ch. 4 & 12.
 *            DATCOM §4.1.3.2 for sweep effects on aerodynamics.
 */

export interface WingGeometry {
	// Input echo
	span: number;           // physical tip-to-tip span, m
	rootChord: number;
	tipChord: number;
	sweepDeg: number;       // quarter-chord sweep, degrees
	dihedralDeg: number;    // dihedral, degrees
	// Derived planform
	projectedSpan: number;  // = span × cos(dihedralDeg)
	area: number;           // reference area, m²
	AR: number;             // aspect ratio (uses projectedSpan)
	taper: number;          // λ = ct/cr
	MAC: number;            // mean aerodynamic chord, m
	MACposition: number;    // spanwise position of MAC from centreline, m (projected)
	MAClePosition: number;  // chordwise position of MAC leading edge from root LE, m
	// (non-zero only with sweep)
	wingLoading?: number;   // N/m², only when massKg provided
}

export function calcWingGeometry(
	span: number,
	rootChord: number,
	tipChord: number,
	sweepDeg = 0,
	dihedralDeg = 0,
	massKg?: number,
): WingGeometry {
	const dihedralRad = dihedralDeg * Math.PI / 180;
	const sweepRad = sweepDeg * Math.PI / 180;

	const projectedSpan = span * Math.cos(dihedralRad);
	const taper = tipChord / rootChord;

	// Reference area: projected planform shadow
	const area = projectedSpan * (rootChord + tipChord) / 2;
	const AR = projectedSpan ** 2 / area;

	// Mean aerodynamic chord (exact for linear taper, Raymer §4.3)
	const MAC = (2 / 3) * rootChord * (1 + taper + taper ** 2) / (1 + taper);

	// Spanwise position of MAC from centreline (projected), Raymer §4.3
	const MACposition = (projectedSpan / 6) * (1 + 2 * taper) / (1 + taper);

	// Chordwise position of MAC leading edge from root LE, due to sweep.
	// The quarter-chord sweep means the quarter-chord line runs aft at angle Λ.
	// MAC LE = MAC QC position − MAC/4   where QC_x(y) = y × tan(Λ)
	// At the MAC spanwise position: QC_x = MACposition × tan(Λ)
	// So MAC LE from root LE = MACposition × tan(Λ) − MAC/4 + rootChord/4
	// Simplified (common form): MAClePosition = MACposition × tan(Λ)
	const MAClePosition = MACposition * Math.tan(sweepRad);

	const wingLoading = massKg != null ? (massKg * 9.81) / area : undefined;

	return {
		span,
		rootChord,
		tipChord,
		sweepDeg,
		dihedralDeg,
		projectedSpan,
		area,
		AR,
		taper,
		MAC,
		MACposition,
		MAClePosition,
		wingLoading,
	};
}

/**
 * Raymer empirical Oswald efficiency for straight tapered wings.
 * Optimal taper λ ≈ 0.3–0.4 for minimum induced drag.
 *
 * Note: this formula is conservative — real clean designs achieve e ≈ 0.80–0.90.
 * The PLLT solver computes e analytically from the Fourier coefficients; this
 * is only used as a quick estimate for display or pre-solve checks.
 *
 * For swept wings, e degrades roughly as cos(Λ); this formula does not
 * account for sweep — apply manually if needed.
 */
export function oswaldEfficiency(AR: number, taper: number): number {
	const base = 1.78 * (1 - 0.045 * AR ** 0.68) - 0.64;
	const taperPenalty = Math.abs(taper - 0.35) * 0.15;
	return Math.max(0.5, Math.min(0.95, base - taperPenalty));
}