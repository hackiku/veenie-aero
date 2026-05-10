/**
 * NACA 4-digit airfoil profile generator
 * Returns upper and lower surface coordinates normalized to chord = 1
 */

export interface AirfoilPoint {
  x: number;
  y: number;
}

export interface AirfoilProfile {
  upper: AirfoilPoint[];
  lower: AirfoilPoint[];
  camberLine: AirfoilPoint[];
  code: string;
  maxCamber: number;       // fraction of chord
  camberPos: number;       // fraction of chord
  thickness: number;       // fraction of chord
}

/**
 * Parse a NACA 4-digit code string like "2412" into parameters
 */
export function parseNACA4(code: string): { m: number; p: number; t: number } | null {
  const digits = code.replace(/[^0-9]/g, '');
  if (digits.length !== 4) return null;

  const m = parseInt(digits[0]) / 100;   // max camber
  const p = parseInt(digits[1]) / 10;    // camber position
  const t = parseInt(digits.slice(2)) / 100; // thickness

  return { m, p, t };
}

/**
 * NACA 4-digit thickness distribution (half-thickness)
 */
function thicknessAt(x: number, t: number): number {
  return (t / 0.2) * (
    0.2969 * Math.sqrt(x)
    - 0.1260 * x
    - 0.3516 * x ** 2
    + 0.2843 * x ** 3
    - 0.1015 * x ** 4
  );
}

/**
 * Mean camber line y-value and slope at x
 */
function camberAt(x: number, m: number, p: number): { yc: number; dyc_dx: number } {
  if (m === 0 || p === 0) return { yc: 0, dyc_dx: 0 };

  if (x < p) {
    const yc = (m / p ** 2) * (2 * p * x - x ** 2);
    const dyc_dx = (2 * m / p ** 2) * (p - x);
    return { yc, dyc_dx };
  } else {
    const yc = (m / (1 - p) ** 2) * (1 - 2 * p + 2 * p * x - x ** 2);
    const dyc_dx = (2 * m / (1 - p) ** 2) * (p - x);
    return { yc, dyc_dx };
  }
}

/**
 * Generate full airfoil profile coordinates
 * @param code NACA 4-digit code e.g. "2412"
 * @param n number of points per surface (default 60)
 */
export function generateNACA4(code: string, n = 60): AirfoilProfile | null {
  const params = parseNACA4(code);
  if (!params) return null;

  const { m, p, t } = params;

  // cosine spacing for better LE/TE resolution
  const betas = Array.from({ length: n }, (_, i) => (Math.PI * i) / (n - 1));
  const xs = betas.map(b => (1 - Math.cos(b)) / 2);

  const upper: AirfoilPoint[] = [];
  const lower: AirfoilPoint[] = [];
  const camberLine: AirfoilPoint[] = [];

  for (const x of xs) {
    const yt = thicknessAt(x, t);
    const { yc, dyc_dx } = camberAt(x, m, p);
    const theta = Math.atan(dyc_dx);

    upper.push({
      x: x - yt * Math.sin(theta),
      y: yc + yt * Math.cos(theta),
    });
    lower.push({
      x: x + yt * Math.sin(theta),
      y: yc - yt * Math.cos(theta),
    });
    camberLine.push({ x, y: yc });
  }

  return {
    upper,
    lower,
    camberLine,
    code: code.toUpperCase(),
    maxCamber: m,
    camberPos: p,
    thickness: t,
  };
}

/** Common NACA presets with descriptions */
export const NACA_PRESETS = [
  { code: '0012', label: 'NACA 0012', desc: 'Symmetric — control surfaces, tails' },
  { code: '2412', label: 'NACA 2412', desc: 'General purpose — trainers, gliders' },
  { code: '4412', label: 'NACA 4412', desc: 'High lift — slow flyers, UAVs' },
  { code: '6412', label: 'NACA 6412', desc: 'Max camber — slow/high-lift designs' },
  { code: '2415', label: 'NACA 2415', desc: 'Thicker — structural applications' },
  { code: '0009', label: 'NACA 0009', desc: 'Thin symmetric — fast RC, jets' },
] as const;