// src/engine/washout/math.ts

/**
 * Solves a system of linear equations Ax = B using Gaussian Elimination with partial pivoting.
 * @param A N x N matrix
 * @param B N x 1 vector
 * @returns Array of length N (the solution vector x)
 */
export function solveLinearSystem(A: number[][], B: number[]): number[] {
	const n = B.length;
	// Create augmented matrix
	const M = A.map((row, i) => [...row, B[i]]);

	for (let i = 0; i < n; i++) {
		// Partial pivoting
		let maxRow = i;
		for (let k = i + 1; k < n; k++) {
			if (Math.abs(M[k][i]) > Math.abs(M[maxRow][i])) {
				maxRow = k;
			}
		}

		// Swap rows
		[M[i], M[maxRow]] = [M[maxRow], M[i]];

		// Make diagonal 1
		const diag = M[i][i];
		if (Math.abs(diag) < 1e-10) throw new Error("Matrix is singular or nearly singular");

		for (let j = i; j <= n; j++) {
			M[i][j] /= diag;
		}

		// Eliminate column i below diagonal
		for (let k = i + 1; k < n; k++) {
			const factor = M[k][i];
			for (let j = i; j <= n; j++) {
				M[k][j] -= factor * M[i][j];
			}
		}
	}

	// Back substitution
	const x = new Array(n).fill(0);
	for (let i = n - 1; i >= 0; i--) {
		x[i] = M[i][n];
		for (let j = i + 1; j < n; j++) {
			x[i] -= M[i][j] * x[j];
		}
	}

	return x;
}