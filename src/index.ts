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
 *     {
 *       span: 1.5, rootChord: 0.25, tipChord: 0.12, twistDeg: -3,
 *       dihedralDeg: 5,   // optional — projects span, splits lift vector
 *       sweepDeg: 10,     // optional — DATCOM lift-slope correction applied
 *       root, tip,
 *     },
 *     6,   // AoA, degrees
 *     15,  // airspeed, m/s
 *     0,   // altitude, m
 *   )
 *
 *   console.log(result.CL, result.LD, result.lift)
 *   // result.projectedSpan — horizontal span after dihedral
 *   // result.highSweepWarning — true if sweepDeg > 25° (DATCOM losing accuracy)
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
export { profileToParams, nacaToParams, statsToParams, zeroLiftAngle, naca4ZeroLiftAngle } from './airfoil/params';

// ── Polar builder ─────────────────────────────────────────────────────────────
export { thinAirfoilPolar, pitchingMoment } from './airfoil/polar';

// ── Wing geometry (planform math, no solver) ──────────────────────────────────
export { calcWingGeometry, oswaldEfficiency } from './wing/geometry';
export type { WingGeometry } from './wing/geometry';

// ── PLLT solvers (advanced use — most callers want calcWing below) ────────────
export { solvePLLT } from './pllt/linear';
export { solveNLLT } from './pllt/nonlinear';
export type { LinearWingDef, PLLTResult, WingSection } from './pllt/linear';
export type { NLWingDef, NLLTResult, NLStation } from './pllt/nonlinear';

// ── High-level wrappers ───────────────────────────────────────────────────────
// calcWing / calcWingNL handle dihedral projection, sweep correction, profile
// drag, forces, and warnings. Pass dihedralDeg and sweepDeg on WingDef.
export { calcWing, calcWingNL, polarSweep, bestGlidePoint, clMaxPoint } from './pllt/wrapper';
export type { WingDef, WingResults } from './pllt/wrapper';