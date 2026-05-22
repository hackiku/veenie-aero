// tsup.config.ts
import { defineConfig } from 'tsup';

export default defineConfig([
	// ── ESM + CJS for npm consumers and the Svelte sidebar ──────────────────────
	{
		entry: ['src/index.ts', 'src/cli.ts'],
		format: ['cjs', 'esm'],
		dts: true,
		splitting: false,
		sourcemap: true,
		clean: true,
		minify: true,
	},

	// ── GAS bundle — consumed by AeroSheet's bundle.js ──────────────────────────
	// Produces dist/index.gas.js — a self-contained CJS file that bundle.js
	// wraps in an IIFE and writes to gas/Engine.js before clasp push.
	// Must be fully self-contained: noExternal bundles everything in.
	{
		entry: { 'index.gas': 'src/index.ts' },
		format: ['cjs'],
		dts: false,
		splitting: false,
		sourcemap: false,
		clean: false,   // don't wipe the ESM/CJS builds above
		minify: true,
		outDir: 'dist',
		noExternal: [/.*/],
	},
]);