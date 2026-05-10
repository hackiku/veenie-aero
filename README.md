# @veenie/aero

[![npm](https://img.shields.io/npm/v/@veenie/aero?color=fe4100&labelColor=171d27)](https://www.npmjs.com/package/@veenie/aero)
[![license](https://img.shields.io/npm/l/@veenie/aero?color=fe4100&labelColor=171d27)](LICENSE)
[![bundle size](https://img.shields.io/bundlephobia/minzip/@veenie/aero?color=fe4100&labelColor=171d27)](https://bundlephobia.com/package/@veenie/aero)

Prandtl Lifting-Line Theory solver and aerodynamics physics engine in TypeScript. Zero dependencies, 5kb, runs in the browser or Node.

Used in [AeroSheet](https://veenie.space/tools/aerosheet) — a wing aerodynamics designer that runs inside Google Sheets.

## Quick start

```bash
npm install @veenie/aero
```

```typescript
import { nacaToParams, calcWing } from '@veenie/aero'

const root = nacaToParams('4412')!
const tip  = nacaToParams('0012')!

const result = calcWing(
  { span: 1.5, rootChord: 0.25, tipChord: 0.12, twistDeg: -3, root, tip },
  6,   // AoA, degrees
  15,  // airspeed, m/s
  0,   // altitude, m (ISA)
)

console.log(result.CL, result.LD, result.lift)
// 0.4331  14.2  10.9 N
```

Or from the CLI:

```bash
npx @veenie/aero --span 1.5 --rootNaca 4412 --tipNaca 0012 --aoa 6
npx @veenie/aero --span 1.5 --rootNaca 4412 --sweep --json
```

## What it does

16-station Prandtl Lifting-Line Theory matrix solve. The full spanwise circulation distribution, not just a wing-average Cl. Root vs tip stall, washout effects, induced drag via Oswald efficiency — all in about 1ms.

```
=== Veenie Aero Engine ===
Wing: Span=1.5m  Root=4412 (0.25m)  Tip=0012 (0.12m)
Twist: -3°  AoA: 6°

Global Results (0.69ms):
  CL         0.4331
  CDi        0.0120
  CD_total   0.0281
  L/D        15.4
  Oswald e   0.6649
  Lift       10.9 N

Spanwise Distribution (root to tip):
   y (m)  chord    Cl      αi (°)  Stall margin
  ──────────────────────────────────────────────
    0.75  0.250  0.4086   -0.73°   1.127
    0.68  0.260  0.4256    0.09°   1.135
    ...
    0.00  0.120  0.1071    7.00°   1.559
```

## API

The design is layered. Most callers want `calcWing`. The raw solver is there if you need it.

### High level

```typescript
// Single operating point
calcWing(wing: WingDef, alphaDeg, airspeedMs, altitudeM): WingResults

// AoA sweep from -4 to 20 degrees
polarSweep(wing, airspeedMs, altitudeM): WingResults[]

// Find best L/D point on a polar
bestGlidePoint(polar: WingResults[]): WingResults | null

// Nonlinear variant — iterative, polar-fed, catches stall correctly
calcWingNL(wing, alphaDeg, airspeedMs, altitudeM, rootPolar?, tipPolar?): WingResults
```

### Airfoil params

```typescript
// From a NACA 4-digit code
nacaToParams('2412'): AirfoilParams | null

// From a loaded geometry profile (UIUC JSON, etc.)
profileToParams(profile: AirfoilProfile): AirfoilParams

// From thickness/camber stats only
statsToParams(maxCamber, thickness): AirfoilParams
```

The solver takes `AirfoilParams` at root and tip, not NACA code strings. This is intentional — it means you can feed it any airfoil source (NACA generator, UIUC database, NeuralFoil polars) without touching the solver.

### Raw solver

```typescript
solvePLLT(wing: LinearWingDef, alphaDeg, N?): PLLTResult
// Returns: CL, CDi, oswald, liftSlope, stations[], firstStallStation, minStallMargin

solveNLLT(wing: NLWingDef, alphaDeg, airspeedMs, altitudeM, N?): NLLTResult
// Iterative — uses AirfoilPolarFn per section, converges on induced angle
```

### Atmosphere

```typescript
atmosphere(altitudeM): AtmosphereState  // ISA troposphere, 0-11000m
reynolds(chord, airspeedMs, altitudeM): number
dynamicPressure(airspeedMs, altitudeM): number
mach(airspeedMs, altitudeM): number
```

### NACA geometry

```typescript
generateNACA4('2412'): AirfoilProfile | null
// Returns upper/lower surface coordinates + camber line, normalized to chord=1
```

## Physics scope

**Works well for:** subsonic attached flow, straight tapered wings, high aspect ratio, RC/UAV scale (Re 50k-5M).

**Not suited for:** swept wings, low AR (below ~4), post-stall accuracy, transonic or supersonic flight.

The linear solver assumes Cl = a0(alpha - alpha0) everywhere — it never stalls by itself. Stall is detected by comparing local Cl to section Cl_max at each spanwise station. The nonlinear solver (`solveNLLT`) feeds actual polar data into the iteration, so it captures load redistribution near stall correctly.

Profile drag uses turbulent flat-plate skin friction with a form factor. Below Re ~150k, transitional flow dominates and actual Cd can be 2-3x higher — `WingResults.lowReynoldsWarning` flags this.

## Lineage

The PLLT matrix formulation descends from Kostić, "Primenjena aerodinamika" (Applied Aerodynamics), Faculty of Mechanical Engineering Belgrade, 2008 — which extended Kuethe & Chow (University of Michigan, 1986) from 8 to 16 sections with real airfoil parameters at root and tip. Kuethe & Chow implemented Glauert's 1926 Fourier series solution to Prandtl's 1918 lifting-line equation.

The original Fortran used Cramer's Rule for the linear system (O(N!) complexity). This implementation uses Gaussian elimination with partial pivoting (O(N³)). The physics is identical.

## Contributing

If you spot wrong physics, open an issue with a reference. If you know better values for the stall model, submit a PR. If you have NeuralFoil or XFOIL polar data you want to plug in via `AirfoilPolarFn`, that's exactly what the interface is for.

If you work on Venus atmospheric aerobots, we should probably talk: [ivan@veenie.space](mailto:ivan@veenie.space)

## License

MIT. See [LICENSE](LICENSE).