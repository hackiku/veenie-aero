/**
 * pllt/math.ts
 *
 * Gaussian elimination with partial pivoting.
 * Solves Ax = B for x, O(N³).
 *
 * Replaces the Cramer's Rule subroutine from Kostić's orig.f
 * (which was O(N! × N²) — correct but catastrophically slow for N > 8).
 */

export function solveLinearSystem(A: number[][], B: number[]): number[] {
	const n = B.length;
	const M = A.map((row, i) => [...row, B[i]]);

	for (let i = 0; i < n; i++) {
		// Partial pivoting
		let maxRow = i;
		for (let k = i + 1; k < n; k++) {
			if (Math.abs(M[k][i]) > Math.abs(M[maxRow][i])) maxRow = k;
		}
		[M[i], M[maxRow]] = [M[maxRow], M[i]];

		const diag = M[i][i];
		if (Math.abs(diag) < 1e-10) throw new Error('Matrix is singular or nearly singular');

		for (let j = i; j <= n; j++) M[i][j] /= diag;

		for (let k = i + 1; k < n; k++) {
			const factor = M[k][i];
			for (let j = i; j <= n; j++) M[k][j] -= factor * M[i][j];
		}
	}

	const x = new Array(n).fill(0);
	for (let i = n - 1; i >= 0; i--) {
		x[i] = M[i][n];
		for (let j = i + 1; j < n; j++) x[i] -= M[i][j] * x[j];
	}
	return x;
}