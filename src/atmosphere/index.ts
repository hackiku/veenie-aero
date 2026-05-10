/**
 * engine/atmosphere.ts
 *
 * ISA (International Standard Atmosphere) troposphere model.
 * Valid 0–11 000 m. Pure functions, no imports, no side effects.
 *
 * Reference: ICAO Doc 7488, Anderson "Introduction to Flight" App. B
 */

export interface AtmosphereState {
	/** Air density, kg/m³ */
	rho: number;
	/** Dynamic viscosity, Pa·s */
	mu: number;
	/** Static pressure, Pa */
	pressure: number;
	/** Temperature, K */
	temperature: number;
	/** Speed of sound, m/s */
	speedOfSound: number;
}

const T0  = 288.15;   // K   sea-level temperature
const P0  = 101325;   // Pa  sea-level pressure
const L   = 0.0065;   // K/m lapse rate (troposphere)
const R   = 287.05;   // J/(kg·K) specific gas constant air
const MU0 = 1.789e-5; // Pa·s reference dynamic viscosity
const GAMMA = 1.4;    // ratio of specific heats

/**
 * Return ISA atmosphere state at a given geometric altitude.
 * Altitude is clamped to 11 000 m (tropopause).
 */
export function atmosphere(altitudeM: number): AtmosphereState {
	const h = Math.max(0, Math.min(altitudeM, 11_000));
	const T = T0 - L * h;
	const P = P0 * (T / T0) ** 5.2561;
	const rho = P / (R * T);
	// Sutherland's law for viscosity
	const mu = MU0 * (T / T0) ** 1.5 * (T0 + 110.4) / (T + 110.4);
	const a = Math.sqrt(GAMMA * R * T);
	return { rho, mu, pressure: P, temperature: T, speedOfSound: a };
}

/** Reynolds number for given chord, speed, altitude */
export function reynolds(chord: number, airspeedMs: number, altitudeM: number): number {
	const { rho, mu } = atmosphere(altitudeM);
	return (rho * airspeedMs * chord) / mu;
}

/** Dynamic pressure, Pa */
export function dynamicPressure(airspeedMs: number, altitudeM: number): number {
	const { rho } = atmosphere(altitudeM);
	return 0.5 * rho * airspeedMs ** 2;
}

/** Mach number */
export function mach(airspeedMs: number, altitudeM: number): number {
	const { speedOfSound } = atmosphere(altitudeM);
	return airspeedMs / speedOfSound;
}