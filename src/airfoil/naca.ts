/**
 * airfoil/naca.ts
 *
 * NACA 4-digit airfoil profile generator.
 * Returns upper/lower surface + camber line, normalised to chord = 1.
 *
 * Reference: Abbott & von Doenhoff, "Theory of Wing Sections", Ch. 6
 */

import type { AirfoilPoint, AirfoilProfile } from './types';

export { AirfoilPoint, AirfoilProfile };

/** Parse "2412" → { m: 0.02, p: 0.4, t: 0.12 } */
export function parseNACA4(code: string): { m: number; p: number; t: number } | null {
	const d = code.replace(/\D/g, '');
	if (d.length !== 4) return null;
	return {
		m: parseInt(d[0]) / 100,
		p: parseInt(d[1]) / 10,
		t: parseInt(d.slice(2)) / 100,
	};
}

function thicknessAt(x: number, t: number): number {
	return (t / 0.2) * (
		0.2969 * Math.sqrt(x)
		- 0.1260 * x
		- 0.3516 * x ** 2
		+ 0.2843 * x ** 3
		- 0.1015 * x ** 4
	);
}

export function camberAt(x: number, m: number, p: number): { yc: number; dyc_dx: number } {
	if (m === 0 || p === 0) return { yc: 0, dyc_dx: 0 };
	if (x < p) {
		return {
			yc: (m / p ** 2) * (2 * p * x - x ** 2),
			dyc_dx: (2 * m / p ** 2) * (p - x),
		};
	}
	return {
		yc: (m / (1 - p) ** 2) * (1 - 2 * p + 2 * p * x - x ** 2),
		dyc_dx: (2 * m / (1 - p) ** 2) * (p - x),
	};
}

/**
 * Generate NACA 4-digit profile coordinates.
 * @param n Points per surface (default 60). Cosine-spaced for LE/TE resolution.
 */
export function generateNACA4(code: string, n = 60): AirfoilProfile | null {
	const params = parseNACA4(code);
	if (!params) return null;
	const { m, p, t } = params;

	const xs = Array.from({ length: n }, (_, i) => {
		const beta = (Math.PI * i) / (n - 1);
		return (1 - Math.cos(beta)) / 2;
	});

	const upper: AirfoilPoint[] = [];
	const lower: AirfoilPoint[] = [];
	const camberLine: AirfoilPoint[] = [];

	for (const x of xs) {
		const yt = thicknessAt(x, t);
		const { yc, dyc_dx } = camberAt(x, m, p);
		const theta = Math.atan(dyc_dx);
		upper.push({ x: x - yt * Math.sin(theta), y: yc + yt * Math.cos(theta) });
		lower.push({ x: x + yt * Math.sin(theta), y: yc - yt * Math.cos(theta) });
		camberLine.push({ x, y: yc });
	}

	// Reverse upper so it goes TE -> LE. 
	// This matches the standard UIUC continuous loop: TE -> LE -> TE
	return {
		upper: upper.reverse(),
		lower,
		camberLine,
		code: code.toUpperCase(),
		maxCamber: m,
		camberPos: p,
		thickness: t
	};
}

export const NACA_PRESETS = [
	{ code: '0012', label: 'NACA 0012', desc: 'Symmetric — control surfaces, tails' },
	{ code: '2412', label: 'NACA 2412', desc: 'General purpose — trainers, gliders' },
	{ code: '4412', label: 'NACA 4412', desc: 'High lift — slow flyers, UAVs' },
	{ code: '6412', label: 'NACA 6412', desc: 'Max camber — slow/high-lift designs' },
	{ code: '2415', label: 'NACA 2415', desc: 'Thicker — structural applications' },
	{ code: '0009', label: 'NACA 0009', desc: 'Thin symmetric — fast RC, jets' },
] as const;