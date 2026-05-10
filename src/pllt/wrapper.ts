// src/pllt/wrapper.ts
import { atmosphere } from '../atmosphere';
import { solvePLLT, type WingDefinition } from './solver';
import type { WingResults } from '../geometry/airfoil'; 

export function calcWingFromPLLT(
	wing: WingDefinition,
	alphaDeg: number,
	airspeedMs: number,
	altitudeM: number,
	mac: number,
	area: number
): WingResults {  // <--- Enforce the return type here
	const { rho, mu, speedOfSound } = atmosphere(altitudeM);
	const q = 0.5 * rho * airspeedMs ** 2;
	const Re = (rho * airspeedMs * mac) / mu;

	const pllt = solvePLLT(wing, alphaDeg, 16);

	const tRoot = parseInt(wing.rootNaca.slice(2)) / 100;
	const tTip = parseInt(wing.tipNaca.slice(2)) / 100;
	const tAvg = (tRoot + tTip) / 2 || 0.12;

	const Cf = 0.074 / Math.max(Re, 1) ** 0.2;
	const formFactor = 1 + 2 * tAvg + 60 * tAvg ** 4;
	const Cd0 = 2 * Cf * formFactor + 0.006 * Math.pow(pllt.CL_wing, 2);

	const Cd_total = Cd0 + pllt.CDi_wing;
	const isStalled = pllt.stations.some(st => st.stallMargin < 0);

	// Reconstruct the missing AR and Cm values
	const AR = wing.span ** 2 / area;
	const Cm = -Math.PI * (parseFloat(wing.rootNaca[0]) / 100 || 0);

	return {
		alphaRad: alphaDeg * Math.PI / 180,
		alphaDeg,
		airspeedMs,
		altitudeM,
		Cl: pllt.CL_wing,
		Cd: Cd0,
		Cm,
		LD: isStalled ? 2 : pllt.CL_wing / Cd_total,
		Reynolds: Re,
		dynamicPressure: q,
		Mach: airspeedMs / speedOfSound,
		stallAngleDeg: 15,
		isStalled,
		span: wing.span,
		chord: mac,
		area: area,
		AR: AR,
		Cl_wing: pllt.CL_wing,
		Cd_induced: pllt.CDi_wing,
		Cd_total: Cd_total,
		LD_wing: pllt.CL_wing / Cd_total,
		lift: q * area * pllt.CL_wing,
		drag: q * area * Cd_total,
		oswald: pllt.oswald,
		// We can attach stations as an extra hidden property via casting if needed, 
		// but WingResults doesn't strictly define it. For now, we drop it or define it in WingResults.
	} as WingResults & { stations: any[] };
}

export function polarSweepPLLT(
	wing: WingDefinition, airspeedMs: number, altitudeM: number, mac: number, area: number
): WingResults[] {
	const steps = 44;
	const min = -4;
	const max = 20;
	return Array.from({ length: steps }, (_, i) => {
		const alpha = min + (i / (steps - 1)) * (max - min);
		return calcWingFromPLLT(wing, alpha, airspeedMs, altitudeM, mac, area);
	});
}