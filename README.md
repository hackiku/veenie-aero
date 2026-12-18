# @veenie/aero

Prandtl Lifting-Line Theory solver and aerodynamics physics engine in TypeScript. Zero dependencies, runs in the browser or Node.

Used in [AeroSheet](https://veenie.space/tools/aerosheet) — a wing aerodynamics designer that runs inside Google Sheets.

## Install

Not on npm yet. Build it and link it into the project that uses it:

```bash
git clone https://github.com/hackiku/veenie-aero && cd veenie-aero
bun install && bun run build && bun link
```

```bash
# in the consuming project (AeroSheet declares "@veenie/aero": "link:@veenie/aero")
bun link @veenie/aero
```

## Quick start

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
// 0.6606  15.0  25.3 N
```

Or from the CLI (after `bun run build`):

```bash
node dist/cli.js --span 1.5 --root 0.25 --tip 0.12 --rootNaca 4412 --tipNaca 0012 --twist -3 --aoa 6
node dist/cli.js --span 1.5 --rootNaca 4412 --sweep --json
bun src/cli.ts --span 2 --solver nl --aoa 8
```

## What it does

16-station Prandtl Lifting-Line Theory matrix solve. The full spanwise circulation distribution, not just a wing-average Cl. Root vs tip stall, washout effects, induced drag via Oswald efficiency — all in about 1ms.

```
=== Veenie Aero Engine (Linear PLLT) ===
Wing: Span=1.5m  Root=4412 (0.25m)  Tip=0012 (0.12m)
Twist: -3°  AoA: 6°  V: 15 m/s  Alt: 0 m

Global Results:
  CL         0.6606
  CDi        0.0189
  CD_total   0.0440
  L/D        15.03
  Oswald e   0.9059
  Lift       25.3 N

Spanwise Distribution (root → tip):
   y (m)  chord       Cl   αi (°)  Stall margin
  ────────────────────────────────────────────────────
    0.00  0.250   0.7938     3.53  1.189
    0.07  0.237   0.8044     2.74  1.149
    ...
    0.75  0.121   0.1067     2.14  1.572
```

### Conventions

- `y` is measured from the centreline: `y = 0` is the root, `y = b/2` the tip. Stations come back ordered root → tip.
- `CL = π·AR·A₁`, `CDi = π·AR·Σ n·Aₙ²`, `e = A₁² / Σ n·Aₙ²` (Glauert's closed forms).
- Zero-lift angle comes from thin-airfoil theory integrated over the actual camber line, so UIUC profiles get their own value, not a NACA estimate.
- `firstStallStation` is the index of the station with the least stall margin, or `null` while none is past `Cl_max`.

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
calcWingNL(wing, alphaDeg, airspeedMs, altitudeM, rootPolar?, tipPolar?): WingResults & { converged, iterations }
```

### Airfoil params

```typescript
// From a NACA 4-digit code
nacaToParams('2412'): AirfoilParams | null

// From a loaded geometry profile (UIUC JSON, etc.)
profileToParams(profile: AirfoilProfile): AirfoilParams

// From thickness/camber stats only (camber peak at 40% unless given)
statsToParams(maxCamber, thickness, camberPos?): AirfoilParams

// Thin-airfoil zero-lift angle, rad
zeroLiftAngle(camberLine: AirfoilPoint[]): number
naca4ZeroLiftAngle(m, p): number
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

If you spot wrong physics, open an issue with a reference. Run the suite with `bunx vitest run`. If you know better values for the stall model, submit a PR. If you have NeuralFoil or XFOIL polar data you want to plug in via `AirfoilPolarFn`, that's exactly what the interface is for.

If you work on Venus atmospheric aerobots, we should probably talk: [ivan@veenie.space](mailto:ivan@veenie.space)

## License

MIT. See [LICENSE](LICENSE).