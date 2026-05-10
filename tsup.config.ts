// tsup.config.ts
import { defineConfig } from 'tsup';

export default defineConfig({
	entry: ['src/index.ts', 'src/cli.ts'],
	format: ['cjs', 'esm'], // Build for Node (CLI) and Browser (SvelteKit)
	dts: true,              // Generate TypeScript declaration files
	splitting: false,
	sourcemap: true,
	clean: true,
	minify: true,           // Minify the output
});