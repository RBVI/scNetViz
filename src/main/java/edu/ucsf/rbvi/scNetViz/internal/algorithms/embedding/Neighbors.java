package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import java.util.Arrays;
import java.util.function.BooleanSupplier;

/**
 * Finds the exact nearest neighbors of each point.
 */
class Neighbors {
	/** The number of neighbors of each point, not including the point itself */
	final int count;
	/** The neighbors of each point, closest first, one point after another */
	final int[] indices;
	/** The distance to each of the neighbors */
	final double[] distances;

	private Neighbors(int count, int[] indices, double[] distances) {
		this.count = count;
		this.indices = indices;
		this.distances = distances;
	}

	/**
	 * @param data the coordinates of each point, one point after another
	 * @param count how many neighbors to find
	 * @return the neighbors, or null if it was cancelled
	 */
	static Neighbors find(double[] data, int dimensions, int count, Metric metric, BooleanSupplier cancelled) {
		int n = data.length/dimensions;
		int k = Math.min(count, n-1);
		if ((long)n*k > Integer.MAX_VALUE-8)
			throw new IllegalArgumentException("There are too many cells for this many neighbors");
		// The distance for these is half of the squared Euclidean distance between rows with a length of 1
		boolean angular = metric == Metric.COSINE || metric == Metric.CORRELATION;
		double[] points = angular ? normalizeRows(data, dimensions, metric == Metric.CORRELATION) : data;
		int[] indices = new int[n*k];
		double[] distances = new double[n*k];
		Parallel.forEach(n, point -> {
			if (cancelled.getAsBoolean()) return;
			double[] nearest = new double[k];
			int[] result = new int[k];
			int found = 0;
			double limit = Double.POSITIVE_INFINITY;
			for (int i = 0; i < n; i++) {
				double distance = metric == Metric.MANHATTAN || metric == Metric.CHEBYSHEV ?
					getDistance(points, point*dimensions, i*dimensions, dimensions, metric) :
					getSquaredDistance(points, point*dimensions, i*dimensions, dimensions, limit);
				if (distance >= limit || i == point) continue;
				int j = found < k ? found++ : k-1;
				for (; j > 0 && nearest[j-1] > distance; j--) {
					nearest[j] = nearest[j-1];
					result[j] = result[j-1];
				}
				nearest[j] = distance;
				result[j] = i;
				if (found == k) limit = nearest[k-1];
			}
			for (int j = 0; j < k; j++) {
				indices[point*k+j] = result[j];
				distances[point*k+j] = angular ? nearest[j]/2 :
					metric == Metric.EUCLIDEAN ? Math.sqrt(nearest[j]) : nearest[j];
			}
		});
		return cancelled.getAsBoolean() ? null : new Neighbors(k, indices, distances);
	}

	/** This may stop early if it is more than the limit.  PCA puts the largest differences first. */
	private static double getSquaredDistance(double[] points, int a, int b, int dimensions, double limit) {
		double sum = 0.0;
		int i = 0;
		for (; i+4 <= dimensions; i += 4) {
			double d0 = points[a+i]-points[b+i];
			double d1 = points[a+i+1]-points[b+i+1];
			double d2 = points[a+i+2]-points[b+i+2];
			double d3 = points[a+i+3]-points[b+i+3];
			sum += d0*d0 + d1*d1 + d2*d2 + d3*d3;
			if (sum >= limit) return sum;
		}
		for (; i < dimensions; i++) sum += (points[a+i]-points[b+i])*(points[a+i]-points[b+i]);
		return sum;
	}

	private static double getDistance(double[] points, int a, int b, int dimensions, Metric metric) {
		double result = 0.0;
		for (int i = 0; i < dimensions; i++) {
			double difference = Math.abs(points[a+i]-points[b+i]);
			result = metric == Metric.MANHATTAN ? result+difference : Math.max(result, difference);
		}
		return result;
	}

	/** Make all of the rows have a length of 1 */
	private static double[] normalizeRows(double[] data, int dimensions, boolean center) {
		double[] result = Arrays.copyOf(data, data.length);
		for (int start = 0; start < result.length; start += dimensions) {
			double mean = 0.0;
			for (int j = start; j < start+dimensions && center; j++) mean += data[j]/dimensions;
			double length = 0.0;
			for (int j = start; j < start+dimensions; j++) {
				result[j] -= mean;
				length += result[j]*result[j];
			}
			length = Math.sqrt(length);
			for (int j = start; j < start+dimensions && length > 1e-100; j++) result[j] /= length;
		}
		return result;
	}
}
