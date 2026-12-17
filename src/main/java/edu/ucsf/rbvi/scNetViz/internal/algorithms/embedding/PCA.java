package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import java.util.Random;

/**
 * Principal component analysis of a sparse matrix, by using subspace iteration to find only the first
 * few components.  This never makes a dense copy of the matrix.
 */
class PCA {
	// Using some extra components makes it converge much faster
	private static final int EXTRA = 20;
	private static final int MAX_ITERATIONS = 100;
	private static final double TOLERANCE = 1e-6;

	/**
	 * @param components how many components to find
	 * @return the position of each row on each component, one row after another.  If there are fewer
	 * components than that, the others are 0.
	 */
	static double[] getScores(SparseMatrix matrix, int components) {
		int n = matrix.rows;
		int columns = matrix.columns;
		int k = Math.min(components+EXTRA, Math.min(n, columns));
		double[] means = matrix.getMeans();
		Random random = new Random(1);
		double[] v = new double[columns*k];
		for (int i = 0; i < v.length; i++) v[i] = random.nextGaussian();
		orthogonalize(v, columns, k);

		double[] u = new double[n*k];
		double[] vectors = null;
		double[] previous = null;
		for (int iteration = 0; iteration < MAX_ITERATIONS; iteration++) {
			matrix.multiply(means, v, k, u);
			double[] product = new double[k*k];
			for (int row = 0; row < n; row++)
				for (int a = 0; a < k; a++)
					for (int b = a; b < k; b++) product[a*k+b] += u[row*k+a]*u[row*k+b];
			for (int a = 0; a < k; a++)
				for (int b = 0; b < a; b++) product[a*k+b] = product[b*k+a];
			vectors = new double[k*k];
			double[] eigenvalues = getEigenvectors(product, k, vectors);
			boolean done = previous != null;
			for (int c = 0; c < Math.min(components, k) && done; c++)
				done = Math.abs(eigenvalues[c]-previous[c]) <= TOLERANCE*eigenvalues[0];
			if (done) break;
			previous = eigenvalues;
			v = matrix.transposeMultiply(means, u, k);
			orthogonalize(v, columns, k);
		}

		double[] scores = new double[n*components];
		for (int c = 0; c < Math.min(components, k); c++) {
			for (int row = 0; row < n; row++) {
				double sum = 0.0;
				for (int a = 0; a < k; a++) sum += u[row*k+a]*vectors[a*k+c];
				scores[row*components+c] = sum;
			}
		}
		return scores;
	}

	/** Make the columns of a matrix perpendicular, with a length of 1 */
	private static void orthogonalize(double[] v, int rows, int k) {
		for (int c = 0; c < k; c++) {
			double original = getProduct(v, rows, k, c, c);
			// Doing this twice avoids rounding errors
			for (int pass = 0; pass < 2; pass++) {
				for (int b = 0; b < c; b++) {
					double product = getProduct(v, rows, k, b, c);
					for (int row = 0; row < rows; row++) v[row*k+c] -= product*v[row*k+b];
				}
			}
			double length = getProduct(v, rows, k, c, c);
			// If it depends on the others, there are fewer than k components
			double scale = length > 1e-24*original ? 1/Math.sqrt(length) : 0.0;
			for (int row = 0; row < rows; row++) v[row*k+c] *= scale;
		}
	}

	private static double getProduct(double[] v, int rows, int k, int a, int b) {
		double sum = 0.0;
		for (int row = 0; row < rows; row++) sum += v[row*k+a]*v[row*k+b];
		return sum;
	}

	/**
	 * Find the eigenvectors of a small symmetric matrix, by using the Jacobi method.
	 *
	 * @param a the matrix, which is changed
	 * @param vectors set to the eigenvectors, in columns, from the largest eigenvalue to the smallest
	 * @return the eigenvalues
	 */
	static double[] getEigenvectors(double[] a, int k, double[] vectors) {
		double[] v = new double[k*k];
		double total = 0.0;
		for (int i = 0; i < k; i++) v[i*k+i] = 1.0;
		for (double value: a) total += value*value;
		for (int sweep = 0; sweep < 60; sweep++) {
			double rest = 0.0;
			for (int p = 0; p < k; p++)
				for (int q = p+1; q < k; q++) rest += a[p*k+q]*a[p*k+q];
			if (rest <= 1e-28*total) break;
			for (int p = 0; p < k; p++) {
				for (int q = p+1; q < k; q++) {
					double value = a[p*k+q];
					if (value == 0.0) continue;
					double theta = (a[q*k+q]-a[p*k+p]) / (2*value);
					double t = (theta >= 0 ? 1 : -1) / (Math.abs(theta) + Math.hypot(theta, 1));
					double cos = 1/Math.sqrt(t*t+1);
					double sin = t*cos;
					for (int i = 0; i < k; i++) {
						double x = a[i*k+p], y = a[i*k+q];
						a[i*k+p] = cos*x - sin*y;
						a[i*k+q] = sin*x + cos*y;
					}
					for (int i = 0; i < k; i++) {
						double x = a[p*k+i], y = a[q*k+i];
						a[p*k+i] = cos*x - sin*y;
						a[q*k+i] = sin*x + cos*y;
					}
					for (int i = 0; i < k; i++) {
						double x = v[i*k+p], y = v[i*k+q];
						v[i*k+p] = cos*x - sin*y;
						v[i*k+q] = sin*x + cos*y;
					}
				}
			}
		}
		Integer[] order = new Integer[k];
		for (int i = 0; i < k; i++) order[i] = i;
		java.util.Arrays.sort(order, (x, y) -> Double.compare(a[y*k+y], a[x*k+x]));
		double[] result = new double[k];
		for (int c = 0; c < k; c++) {
			result[c] = a[order[c]*k+order[c]];
			for (int i = 0; i < k; i++) vectors[i*k+c] = v[i*k+order[c]];
		}
		return result;
	}
}
