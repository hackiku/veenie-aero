/**
 * airfoil/types.ts
 *
 * Domain types for the airfoil layer. These are the shared currency between
 * geometry sources (NACA generator, UIUC JSON loader, future panel method)
 * and the PLLT solver. The solver only ever sees AirfoilParams — it has no
 * knowledge of where the data came from.
 */

// ── Geometry ─────────────────────────────────────────────────────────────────

export interface AirfoilPoint {
	x: number; // normalised to chord = 1
	y: number;
}

/** Full surface geometry — coordinates + derived stats. */
export interface AirfoilProfile {
	upper: AirfoilPoint[];
	lower: AirfoilPoint[];
	camberLine: AirfoilPoint[];
	code: string;
	/** Fraction of chord (e.g. 0.04 for 4% camber) */
	maxCamber: number;
	/** Fraction of chord (x position of max camber) */
	camberPos: number;
	/** Fraction of chord (e.g. 0.12 for 12% thickness) */
	thickness: number;
}

// ── Aerodynamic parameters ────────────────────────────────────────────────────

/**
 * Everything the PLLT solver needs to describe a section aerodynamically.
 * This is the primary contract between geometry sources and the solver.
 *
 * Derived from an AirfoilProfile via `profileToParams()`, or from a NACA code
 * via `nacaToParams()`. Both return this same type.
 */
export interface AirfoilParams {
	/** 2D lift-curve slope, rad⁻¹. Thin airfoil theory: 2π ≈ 6.283. */
	a0: number;
	/** Zero-lift angle, rad. Negative for cambered airfoils. */
	alphaZeroLiftRad: number;
	/** Maximum 2D section Cl before stall (empirical). */
	clMax: number;
	/** Stall angle, degrees (used for stall margin reporting). */
	stallAngleDeg: number;
	/** Thickness ratio t/c (used for profile drag calculation). */
	thickness: number;
}

// ── Polar function interface ──────────────────────────────────────────────────

/**
 * A callable that returns section Cl and Cd at a given AoA and Reynolds number.
 *
 * This is the plug point for future data sources:
 *   - `thinAirfoilPolar(params)`  → fast, good for linear regime
 *   - `lookupTablePolar(data)`    → precomputed XFOIL/NeuralFoil data
 *   - `neuralFoilPolar(profile)`  → NeuralFoil wrapper (external dep, user's choice)
 *
 * The nonlinear solver (NLLT) accepts this interface. The linear solver
 * uses AirfoilParams directly (no polar lookup needed).
 */
export type AirfoilPolarFn = (alphaRad: number, Re: number) => {
	Cl: number;
	Cd: number;
};