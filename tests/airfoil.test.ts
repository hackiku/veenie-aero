/**
 * tests/airfoil.test.ts
 *
 * Airfoil layer and atmosphere: NACA geometry, section parameters, ISA.
 * Reference values: Abbott & von Doenhoff, "Theory of Wing Sections" (1959);
 * U.S. Standard Atmosphere (1976).
 */

import { describe, it, expect } from 'vitest';
import { generateNACA4, parseNACA4 } from '../src/airfoil/naca';
import {
	nacaToParams,
	profileToParams,
	statsToParams,
	zeroLiftAngle,
	naca4ZeroLiftAngle,
} from '../src/airfoil/params';
import { atmosphere, dynamicPressure, mach } from '../src/atmosphere';

const DEG = Math.PI / 180;

describe('NACA 4-digit geometry', () => {
	it('parses codes and rejects bad ones', () => {
		expect(parseNACA4('2412')).toEqual({ m: 0.02, p: 0.4, t: 0.12 });
		expect(parseNACA4('241')).toBeNull();
		expect(parseNACA4('abcd')).toBeNull();
	});

	it('0012 is symmetric with 12% max thickness', () => {
		const p = generateNACA4('0012', 120)!;
		const tmax = Math.max(...p.upper.map(u => {
			const l = p.lower.reduce((best, q) => Math.abs(q.x - u.x) < Math.abs(best.x - u.x) ? q : best);
			return u.y - l.y;
		}));
		expect(tmax).toBeCloseTo(0.12, 2);
		for (const c of p.camberLine) expect(Math.abs(c.y)).toBeLessThan(1e-12);
	});

	it('2412 camber line peaks at 2% around 40% chord', () => {
		const p = generateNACA4('2412', 200)!;
		const peak = p.camberLine.reduce((a, b) => (b.y > a.y ? b : a));
		expect(peak.y).toBeCloseTo(0.02, 3);
		expect(peak.x).toBeGreaterThan(0.37);
		expect(peak.x).toBeLessThan(0.43);
	});
});

describe('section parameters', () => {
	it('zero-lift angle matches thin airfoil theory for NACA 4-digit', () => {
		// Thin airfoil theory: 2412 → −2.08°, 4412 → −4.15°. Wind tunnel ≈ −2.0° / −4.0°.
		expect(nacaToParams('0012')!.alphaZeroLiftRad).toBeCloseTo(0, 6);
		expect(nacaToParams('2412')!.alphaZeroLiftRad / DEG).toBeCloseTo(-2.08, 1);
		expect(nacaToParams('4412')!.alphaZeroLiftRad / DEG).toBeCloseTo(-4.15, 1);
	});

	it('zero-lift angle scales linearly with camber', () => {
		const a2 = naca4ZeroLiftAngle(0.02, 0.4);
		const a6 = naca4ZeroLiftAngle(0.06, 0.4);
		expect(a6 / a2).toBeCloseTo(3, 3);
	});

	it('profileToParams agrees with nacaToParams for generated profiles', () => {
		for (const code of ['0012', '2412', '4415', '6409']) {
			const fromCode = nacaToParams(code)!;
			const fromProfile = profileToParams(generateNACA4(code)!);
			expect(fromProfile.alphaZeroLiftRad).toBeCloseTo(fromCode.alphaZeroLiftRad, 3);
			expect(fromProfile.a0).toBeCloseTo(fromCode.a0, 6);
		}
	});

	it('zeroLiftAngle ignores point order (UIUC camber lines run TE → LE)', () => {
		const line = generateNACA4('4412', 80)!.camberLine;
		expect(zeroLiftAngle([...line].reverse())).toBeCloseTo(zeroLiftAngle(line), 10);
	});

	it('falls back to the NACA estimate when camber data is missing', () => {
		const p = generateNACA4('4412')!;
		const stripped = { ...p, camberLine: [] };
		expect(profileToParams(stripped).alphaZeroLiftRad)
			.toBeCloseTo(nacaToParams('4412')!.alphaZeroLiftRad, 3);
		expect(statsToParams(0.04, 0.12).alphaZeroLiftRad)
			.toBeCloseTo(nacaToParams('4412')!.alphaZeroLiftRad, 3);
	});

	it('Cl_max stays in a realistic range for common sections', () => {
		for (const code of ['0012', '2412', '4412', '4415']) {
			const p = nacaToParams(code)!;
			expect(p.clMax).toBeGreaterThan(1.2);
			expect(p.clMax).toBeLessThan(2.2);
		}
	});

	it('lift slope includes the thickness correction', () => {
		expect(nacaToParams('0012')!.a0).toBeCloseTo(2 * Math.PI * (1 + 0.77 * 0.12), 6);
	});
});

describe('ISA atmosphere', () => {
	it('sea level: T 288.15 K, p 101325 Pa, a ≈ 340.3 m/s', () => {
		const s = atmosphere(0);
		expect(s.rho).toBeCloseTo(1.225, 3);
		expect(s.speedOfSound).toBeCloseTo(340.3, 0);
	});

	it('2000 m: rho ≈ 1.0066 kg/m³', () => {
		expect(atmosphere(2000).rho).toBeCloseTo(1.0066, 2);
	});

	it('dynamic pressure and Mach at sea level', () => {
		expect(dynamicPressure(20, 0)).toBeCloseTo(0.5 * 1.225 * 400, 0);
		expect(mach(34.03, 0)).toBeCloseTo(0.1, 3);
	});
});
