package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import java.util.Arrays;
import java.util.function.DoubleBinaryOperator;

/**
 * Connects each point to its neighbors, and to the points that it is a neighbor of.
 */
class SparseGraph {
	/** Where each point starts in the other arrays, followed by the total */
	final int[] starts;
	/** The points that each one is connected to */
	final int[] others;
	final double[] weights;

	/**
	 * @param n the number of points
	 * @param k the number of neighbors of each one
	 * @param indices the neighbors, one point after another
	 * @param values how strongly each point is connected to each neighbor
	 * @param combine how to combine the values in both directions.  The second can be 0.
	 */
	SparseGraph(int n, int k, int[] indices, double[] values, DoubleBinaryOperator combine) {
		// The points that have each point as a neighbor
		int[] reverseStarts = new int[n+1];
		for (int j: indices) reverseStarts[j+1]++;
		for (int i = 0; i < n; i++) reverseStarts[i+1] += reverseStarts[i];
		int[] next = Arrays.copyOf(reverseStarts, n);
		int[] sources = new int[indices.length];
		double[] sourceValues = new double[indices.length];
		for (int i = 0; i < n; i++) {
			for (int e = i*k; e < (i+1)*k; e++) {
				sources[next[indices[e]]] = i;
				sourceValues[next[indices[e]]++] = values[e];
			}
		}

		if (2L*indices.length > Integer.MAX_VALUE-8)
			throw new IllegalArgumentException("There are too many cells for this many neighbors");
		starts = new int[n+1];
		int[] to = new int[2*indices.length];
		double[] result = new double[to.length];
		double[] reverse = new double[n];
		boolean[] isNeighbor = new boolean[n];
		int count = 0;
		for (int i = 0; i < n; i++) {
			for (int e = reverseStarts[i]; e < reverseStarts[i+1]; e++) reverse[sources[e]] = sourceValues[e];
			for (int e = i*k; e < (i+1)*k; e++) {
				isNeighbor[indices[e]] = true;
				to[count] = indices[e];
				result[count++] = combine.applyAsDouble(values[e], reverse[indices[e]]);
			}
			for (int e = reverseStarts[i]; e < reverseStarts[i+1]; e++) {
				reverse[sources[e]] = 0.0;
				if (isNeighbor[sources[e]]) continue;
				to[count] = sources[e];
				result[count++] = combine.applyAsDouble(sourceValues[e], 0.0);
			}
			for (int e = i*k; e < (i+1)*k; e++) isNeighbor[indices[e]] = false;
			starts[i+1] = count;
		}
		others = Arrays.copyOf(to, count);
		weights = Arrays.copyOf(result, count);
	}
}
