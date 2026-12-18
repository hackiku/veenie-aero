#!/usr/bin/env node
/**
 * src/cli.ts
 *
 * @veenie/aero CLI — wing analysis from the terminal.
 *
 * Examples:
 *   bun src/cli.ts --span 1.5 --rootNaca 2412 --aoa 6
 *   bun src/cli.ts --span 1.5 --rootNaca 4412 --tipNaca 0012 --sweep --json
 *   bun src/cli.ts --span 2 --root 0.3 --tip 0.15 --dihedral 5 --sweep-angle 10 --aoa 8
 *   node dist/cli.js --span 2 --root 0.3 --tip 0.15 --aoa 8 --solver nl
 */

import { parseArgs } from 'node:util';
import { nacaToParams } from './airfoil/params';
import { calcWing, calcWingNL, polarSweep } from './pllt/wrapper';
import type { WingDef } from './pllt/wrapper';

// node:util parseArgs reads "--twist -3" as a missing value. Join a flag with a
// following negative number ("--twist=-3") so the natural form works.
function joinNegativeValues(argv: string[]): string[] {
	const out: string[] = [];
	for (let i = 0; i < argv.length; i++) {
		const a = argv[i], next = argv[i + 1];
		if (a.startsWith('--') && !a.includes('=') && next !== undefined && /^-\d/.test(next)) {
			out.push(`${a}=${next}`);
			i++;
		} else {
			out.push(a);
		}
	}
	return out;
}

const { values } = parseArgs({
	args: joinNegativeValues(process.argv.slice(2)),
	options: {
		span: { type: 'string', default: '2.0' },
		root: { type: 'string', default: '0.3' },
		tip: { type: 'string', default: '0.15' },
		rootNaca: { type: 'string', default: '2412' },
		tipNaca: { type: 'string', default: '0012' },
		twist: { type: 'string', default: '-3.0' },
		dihedral: { type: 'string', default: '0' },  // degrees
		'sweep-angle': { type: 'string', default: '0' },  // quarter-chord sweep, degrees
		aoa: { type: 'string', default: '6.0' },
		speed: { type: 'string', default: '15.0' },
		alt: { type: 'string', default: '0' },
		solver: { type: 'string', default: 'linear' },  // linear | nl
		sweep: { type: 'boolean', default: false },  // AoA sweep (different from sweep-angle!)
		json: { type: 'boolean', default: false },
	},
	strict: true,
	allowPositionals: false,
});

const rootParams = nacaToParams(values.rootNaca!);
const tipParams = nacaToParams(values.tipNaca!);

if (!rootParams || !tipParams) {
	console.error('Invalid NACA code. Use 4-digit codes e.g. 2412, 0012.');
	process.exit(1);
}

const dihedralDeg = parseFloat(values.dihedral!);
const sweepDeg = parseFloat(values['sweep-angle']!);

const wing: WingDef = {
	span: parseFloat(values.span!),
	rootChord: parseFloat(values.root!),
	tipChord: parseFloat(values.tip!),
	twistDeg: parseFloat(values.twist!),
	dihedralDeg,
	sweepDeg,
	root: rootParams,
	tip: tipParams,
};

const aoaDeg = parseFloat(values.aoa!);
const airspeed = parseFloat(values.speed!);
const altitude = parseFloat(values.alt!);
const useNL = values.solver === 'nl';
const doSweep = values.sweep;   // AoA polar sweep
const asJson = values.json;

// ── AoA polar sweep ───────────────────────────────────────────────────────────
if (doSweep) {
	const polar = polarSweep(wing, airspeed, altitude);
	if (asJson) {
		console.log(JSON.stringify(polar.map(r => ({
			alphaDeg: r.alphaDeg, CL: r.CL, CDi: r.CDi, CD_total: r.CD_total, LD: r.LD, isStalled: r.isStalled,
		})), null, 2));
	} else {
		console.log('\n=== Veenie Aero Engine — AoA Sweep ===');
		console.log(` ${'AoA'.padStart(5)}  ${'CL'.padStart(7)}  ${'CDi'.padStart(7)}  ${'CD_tot'.padStart(7)}  ${'L/D'.padStart(6)}  Stall`);
		console.log(' ' + '─'.repeat(55));
		for (const r of polar) {
			const stall = r.isStalled ? '⚠' : '';
			console.log(
				` ${r.alphaDeg.toFixed(1).padStart(5)}  ` +
				`${r.CL.toFixed(4).padStart(7)}  ` +
				`${r.CDi.toFixed(4).padStart(7)}  ` +
				`${r.CD_total.toFixed(4).padStart(7)}  ` +
				`${r.LD.toFixed(2).padStart(6)}  ${stall}`
			);
		}
	}
	process.exit(0);
}

// ── Single operating point ────────────────────────────────────────────────────
const t0 = performance.now();
const result = useNL
	? calcWingNL(wing, aoaDeg, airspeed, altitude)
	: calcWing(wing, aoaDeg, airspeed, altitude);
const dt = performance.now() - t0;

if (asJson) {
	console.log(JSON.stringify({ ...result, stations: result.stations }, null, 2));
	process.exit(0);
}

const sweepLabel = sweepDeg ? `  Sweep=${sweepDeg}°` : '';
const dihedralLabel = dihedralDeg ? `  Dihedral=${dihedralDeg}°` : '';

console.log(`\n=== Veenie Aero Engine (${useNL ? 'NL-LLT' : 'Linear PLLT'}) ===`);
console.log(`Wing: Span=${wing.span}m  Root=${values.rootNaca} (${wing.rootChord}m)  Tip=${values.tipNaca} (${wing.tipChord}m)`);
console.log(`Twist: ${wing.twistDeg}°${dihedralLabel}${sweepLabel}  AoA: ${aoaDeg}°  V: ${airspeed} m/s  Alt: ${altitude} m`);

if (dihedralDeg) {
	console.log(`  Projected span: ${result.projectedSpan.toFixed(3)}m (physical: ${wing.span}m)`);
}
if (result.highSweepWarning) {
	console.log(`  ⚠  Sweep ${sweepDeg}° > 25° — DATCOM correction losing accuracy; consider Weissinger method`);
}

console.log(`\nGlobal Results (${dt.toFixed(2)}ms):`);
console.log(`  CL         ${result.CL.toFixed(4)}`);
console.log(`  CDi        ${result.CDi.toFixed(4)}`);
console.log(`  CD_total   ${result.CD_total.toFixed(4)}`);
console.log(`  L/D        ${result.LD.toFixed(2)}`);
console.log(`  Oswald e   ${result.oswald.toFixed(4)}`);
console.log(`  Lift       ${result.lift.toFixed(1)} N  ${dihedralDeg ? '(vertical component)' : ''}`);
console.log(`  Drag       ${result.drag.toFixed(1)} N`);
console.log(`  Re (MAC)   ${(result.Reynolds / 1000).toFixed(0)}k`);

if (result.lowReynoldsWarning) {
	console.log(`  ⚠  Re < 150k — profile drag estimate unreliable (laminar/transitional flow)`);
}

console.log(`\nSpanwise Distribution (root → tip):`);
console.log(`  ${'y (m)'.padStart(6)}  ${'chord'.padStart(5)}  ${'Cl'.padStart(7)}  ${'αi (°)'.padStart(7)}  Stall margin`);
console.log('  ' + '─'.repeat(52));

const stations = 'stations' in result ? result.stations : [];
for (const st of stations) {
	const margin = 'stallMargin' in st && st.stallMargin !== undefined
		? (st.stallMargin < 0 ? '⚠ STALLED' : st.stallMargin.toFixed(3))
		: '—';
	const ai = 'alphaInducedDeg' in st ? st.alphaInducedDeg.toFixed(2) : '—';
	console.log(
		`  ${st.y.toFixed(2).padStart(6)}  ` +
		`${st.chord.toFixed(3).padStart(5)}  ` +
		`${st.cl.toFixed(4).padStart(7)}  ` +
		`${ai.padStart(7)}  ` +
		`${margin}`
	);
}
console.log('');