// src/index.ts

// 1. Atmosphere Models
export { atmosphere, reynolds, dynamicPressure, mach } from './atmosphere/index';

// 2. Airfoil & NACA Math
export { generateNACA4, parseNACA4, NACA_PRESETS } from './geometry/naca';
export type { AirfoilProfile, AirfoilPoint } from './geometry/naca';

// 3. Wing Geometry
export { calcWingGeometry, oswaldEfficiency } from './geometry/geometry';
export type { WingGeometry } from './geometry/geometry';

// 4. Prandtl Lifting-Line Theory Solver
export { solvePLLT, paramsFromProfile } from './pllt/solver';
export type { WingDefinition, SpanwiseStation, PLLTResult, AirfoilParams } from './pllt/solver';

// 5. High-Level Wrappers (Optional, if you kept them)
export { calcWingFromPLLT, polarSweepPLLT } from './pllt/wrapper';