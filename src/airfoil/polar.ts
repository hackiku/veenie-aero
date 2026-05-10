/**
 * airfoil/polar.ts
 *
 * Builds an AirfoilPolarFn from AirfoilParams.
 * This is the default polar source for the nonlinear solver when no external
 * data (XFOIL, NeuralFoil) is available.
 *
 * The returned function is the plug point: swap in a NeuralFoil wrapper later
 * without touching the solver.
 *
 * Profile drag model: turbulent flat-plate + form factor + parabolic polar.
 * Valid roughly Re 1e4–1e7. Conservative (slightly overpredicts Cd).
 * Low-Re warning: below Re~150k transition effects dominate and Cd can be
 * 2-3x higher than this predicts. The caller (wrapper.ts) emits a flag.
 */

import type { AirfoilParams, AirfoilPolarFn } from './types';

/**
 * Profile drag coefficient.
 * Cf: turbulent flat-plate skin friction (Schlichting).
 * Form factor accounts for thickness-induced pressure drag.
 */
function profileDrag(Cl: number, thickness: number, Re: number): number {
	const Cf = 0.074 / Math.max(Re, 1000) ** 0.2;
	const formFactor = 1 + 2 * thickness + 60 * thickness ** 4;
	const Cd0 = 2 * Cf * formFactor; // wetted area ratio ≈ 2 for thin airfoil
	return Cd0 + 0.006 * Cl ** 2;           // parabolic polar (induced term at section level)
}

/**
 * Build a thin-airfoil polar function from AirfoilParams.
 *
 * The returned function is suitable for plugging into solveNLLT as the
 * section polar. Post-stall: crude 60% Cl dropoff, 3× Cd — physically rough
 * but prevents the nonlinear solver from converging on nonsense.
 */
export function thinAirfoilPolar(params: AirfoilParams): AirfoilPolarFn {
	return (alphaRad: number, Re: number) => {
		const Cl_linear = params.a0 * (alphaRad - params.alphaZeroLiftRad);
		const alphaDeg = alphaRad * (180 / Math.PI);
		const stalled = Math.abs(alphaDeg) > params.stallAngleDeg;

		const Cl = stalled ? Cl_linear * 0.4 : Cl_linear;
		const Cd = stalled
			? profileDrag(Cl_linear, params.thickness, Re) * 3
			: profileDrag(Cl_linear, params.thickness, Re);

		return { Cl, Cd };
	};
}

/**
 * Pitching moment coefficient about LE (thin airfoil theory).
 * Cm = −π·m where m is max camber fraction.
 * Note: this is constant with AoA in thin airfoil theory (not true post-stall).
 */
export function pitchingMoment(maxCamber: number): number {
	return -Math.PI * maxCamber;
}