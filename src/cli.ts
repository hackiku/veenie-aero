#!/usr/bin/env node
// src/cli.ts

// bun src/engine/api/cli.ts --span 4 --root 0.4 --tip 0.1 --rootNaca 2412 --tipNaca 0009 --twist=-5 --aoa=8


import { parseArgs } from 'node:util';
import { solvePLLT, type WingDefinition } from './pllt/solver';

const { values } = parseArgs({
	args: process.argv.slice(2),
	options: {
		span: { type: 'string', default: '2.0' },
		root: { type: 'string', default: '0.3' },
		tip: { type: 'string', default: '0.15' },
		rootNaca: { type: 'string', default: '4412' },
		tipNaca: { type: 'string', default: '0012' },
		twist: { type: 'string', default: '-3.0' },
		aoa: { type: 'string', default: '6.0' },
		stations: { type: 'string', default: '16' },
	},
	strict: true,
	allowPositionals: true,
});

const wing: WingDefinition = {
	span: parseFloat(values.span!),
	rootChord: parseFloat(values.root!),
	tipChord: parseFloat(values.tip!),
	rootNaca: values.rootNaca!,
	tipNaca: values.tipNaca!,
	twistDeg: parseFloat(values.twist!)
};

const aoa = parseFloat(values.aoa!);
const N = parseInt(values.stations!);

console.log(`\n=== Veenie Aero Engine ===`);
console.log(`Wing: Span=${wing.span}m, Root=${wing.rootNaca} (${wing.rootChord}m), Tip=${wing.tipNaca} (${wing.tipChord}m)`);
console.log(`Twist: ${wing.twistDeg}° | AoA: ${aoa}° | Stations: ${N}\n`);

const t0 = performance.now();
const result = solvePLLT(wing, aoa, N);
const t1 = performance.now();

console.log(`Global Results (Solved in ${(t1 - t0).toFixed(2)}ms):`);
console.log(`CL (Wing):    ${result.CL_wing.toFixed(4)}`);
console.log(`CDi (Wing):   ${result.CDi_wing.toFixed(4)}`);
console.log(`Oswald (e):   ${result.oswald.toFixed(4)}\n`);

console.log(`Spanwise Distribution (Root to Tip):`);
console.log(` Y (m)  | Chord | Cl local | Alpha i | Stall Margin`);
console.log(`----------------------------------------------------`);

const sorted = [...result.stations].sort((a, b) => a.y - b.y);

for (const st of sorted) {
	// Y is in meters from the root. Since span is e.g. 2m, max Y is 1.0m.
	const y = st.y.toFixed(2).padStart(5);
	const c = st.chord.toFixed(3).padStart(5);
	const cl = st.cl.toFixed(4).padStart(8);
	const ai = st.alphaInduced.toFixed(2).padStart(7);

	const stall = st.stallMargin < 0 ? '⚠️ STALLED' : st.stallMargin.toFixed(3).padStart(7);

	console.log(`${y}   | ${c} | ${cl} | ${ai}° | ${stall}`);
}
console.log('\n');