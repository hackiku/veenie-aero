/**
 * atmosphere/index.ts
 *
 * ISA (International Standard Atmosphere) troposphere model, valid 0–11 000 m.
 * Reference: ICAO Doc 7488, Anderson "Introduction to Flight" App. B
 */

export interface AtmosphereState {
	/** kg/m³ */
	rho: number;
	/** Pa·s */
	mu: number;
	/** Pa */
	pressure: number;
	/** K */
	temperature: number;
	/** m/s */
	speedOfSound: number;
}

const T0 = 288.15;   // K   sea-level temperature
const P0 = 101325;   // Pa  sea-level pressure
const L = 0.0065;   // K/m lapse rate (troposphere)
const R_AIR = 287.05;   // J/(kg·K)
const MU0 = 1.789e-5; // Pa·s reference dynamic viscosity
const GAMMA = 1.4;

/** ISA state at geometric altitude (clamped to tropopause at 11 000 m). */
export function atmosphere(altitudeM: number): AtmosphereState {
	const h = Math.max(0, Math.min(altitudeM, 11_000));
	const T = T0 - L * h;
	const P = P0 * (T / T0) ** 5.2561;
	const rho = P / (R_AIR * T);
	const mu = MU0 * (T / T0) ** 1.5 * (T0 + 110.4) / (T + 110.4);
	const a = Math.sqrt(GAMMA * R_AIR * T);
	return { rho, mu, pressure: P, temperature: T, speedOfSound: a };
}

/** Reynolds number Re = ρVc/μ */
export function reynolds(chord: number, airspeedMs: number, altitudeM: number): number {
	const { rho, mu } = atmosphere(altitudeM);
	return (rho * airspeedMs * chord) / mu;
}

/** Dynamic pressure q = ½ρV² [Pa] */
export function dynamicPressure(airspeedMs: number, altitudeM: number): number {
	const { rho } = atmosphere(altitudeM);
	return 0.5 * rho * airspeedMs ** 2;
}

/** Mach number */
export function mach(airspeedMs: number, altitudeM: number): number {
	const { speedOfSound } = atmosphere(altitudeM);
	return airspeedMs / speedOfSound;
}