/**
 * @veenie/aero — public API
 *
 * Prandtl Lifting-Line Theory & Aerodynamic Physics Engine
 * Descended from Kostić, "Primenjena aerodinamika", MF Beograd 2008.
 *
 * Quick start:
 *
 *   import { nacaToParams, calcWing } from '@veenie/aero'
 *
 *   const root = nacaToParams('4412')!
 *   const tip  = nacaToParams('0012')!
 *
 *   const result = calcWing(
 *     { span: 1.5, rootChord: 0.25, tipChord: 0.12, twistDeg: -3, root, tip },
 *     6,   // AoA, degrees
 *     15,  // airspeed, m/s
 *     0,   // altitude, m
 *   )
 *
 *   console.log(result.CL, result.LD, result.lift)
 */

// ── Atmosphere ────────────────────────────────────────────────────────────────
export { atmosphere, reynolds, dynamicPressure, mach } from './atmosphere';
export type { AtmosphereState } from './atmosphere';

// ── Airfoil geometry ──────────────────────────────────────────────────────────
export { generateNACA4, parseNACA4, NACA_PRESETS } from './airfoil/naca';
export type { AirfoilProfile, AirfoilPoint } from './airfoil/naca';

// ── Aerodynamic types (the design contract) ───────────────────────────────────
export type { AirfoilParams, AirfoilPolarFn } from './airfoil/types';

// ── Param factories ───────────────────────────────────────────────────────────
export { profileToParams, nacaToParams, statsToParams } from './airfoil/params';

// ── Polar builder ─────────────────────────────────────────────────────────────
export { thinAirfoilPolar, pitchingMoment } from './airfoil/polar';

// ── Wing geometry ─────────────────────────────────────────────────────────────
export { calcWingGeometry, oswaldEfficiency } from './wing/geometry';
export type { WingGeometry } from './wing/geometry';

// ── PLLT solvers (advanced use) ───────────────────────────────────────────────
export { solvePLLT } from './pllt/linear';
export { solveNLLT } from './pllt/nonlinear';
export type { LinearWingDef, PLLTResult, WingSection } from './pllt/linear';
export type { NLWingDef, NLLTResult, NLStation } from './pllt/nonlinear';

// ── High-level wrappers (what most callers want) ──────────────────────────────
export { calcWing, calcWingNL, polarSweep, bestGlidePoint, clMaxPoint } from './pllt/wrapper';
export type { WingDef, WingResults } from './pllt/wrapper';