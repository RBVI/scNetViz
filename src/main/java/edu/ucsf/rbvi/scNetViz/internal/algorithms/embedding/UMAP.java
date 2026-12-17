package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import java.util.SplittableRandom;
import java.util.Random;
import java.util.function.BooleanSupplier;
import java.util.function.DoubleConsumer;
import java.util.function.DoubleUnaryOperator;

/**
 * Uniform Manifold Approximation and Projection (UMAP).
 *
 * See: McInnes L, Healy J, Melville J (2018). UMAP: Uniform Manifold Approximation and Projection for
 * Dimension Reduction. arXiv:1802.03426
 *
 * This is based on the local UMAP in clusterMaker2.  It finds the exact nearest neighbors, and starts from the
 * first two principal components (so the same data and seed always give the same result).
 */
public class UMAP {
	private static final int NEGATIVE_SAMPLES = 5;
	private static final double MAX_GRADIENT = 4.0;

	private final double[] data;
	private final int dimensions;
	private final double[] initial;
	private final int n;
	private final int neighbors;
	private final double minDist;
	private final Metric metric;
	private final int epochs;
	private final long seed;
	private final BooleanSupplier cancelled;
	private final DoubleConsumer progress;

	/**
	 * @param data the coordinates of each cell, one cell after another
	 * @param initial two coordinates for each cell, to use for the initial layout
	 * @param neighbors including the cell itself
	 * @param epochs 0 to choose it based on the number of cells
	 */
	public UMAP(double[] data, int dimensions, double[] initial, int neighbors, double minDist, Metric metric,
	            int epochs, long seed, BooleanSupplier cancelled, DoubleConsumer progress) {
		this.data = data;
		this.dimensions = dimensions;
		this.initial = initial;
		n = data.length/dimensions;
		this.neighbors = Math.min(neighbors, n);
		this.minDist = minDist;
		this.metric = metric;
		this.epochs = epochs > 0 ? epochs : n <= 10000 ? 500 : 200;
		this.seed = seed;
		this.cancelled = cancelled;
		this.progress = progress;
	}

	/**
	 * @return the x and y coordinates of each cell, one cell after another, or null if it was cancelled
	 */
	public double[] run() {
		Neighbors nearest = Neighbors.find(data, dimensions, neighbors-1, metric, cancelled);
		if (nearest == null) return null;
		int k = nearest.count;
		double[] weights = new double[n*k];
		Parallel.forEach(n, i -> setMemberships(nearest.distances, i*k, k, weights));
		progress.accept(0.1);

		// Two points are connected if either of them is connected to the other
		SparseGraph graph = new SparseGraph(n, k, nearest.indices, weights, (a, b) -> a + b - a*b);
		double[] y = getInitialLayout();
		double[] ab = fitCurve(minDist);
		return optimize(y, graph, ab[0], ab[1]) ? y : null;
	}

	/**
	 * Set how strongly a point is connected to its neighbors.  The closest one is always 1, and the total is
	 * log2(k+1), so this is relative to the density around the point.
	 */
	static void setMemberships(double[] distances, int start, int k, double[] result) {
		double target = Math.log(k+1) / Math.log(2);
		double closest = 0.0;
		double mean = 0.0;
		for (int i = start; i < start+k; i++) {
			if (closest == 0.0) closest = distances[i];
			mean += distances[i] / (k+1);
		}
		double low = 0.0;
		double high = Double.POSITIVE_INFINITY;
		double sigma = 1.0;
		for (int attempt = 0; attempt < 64; attempt++) {
			double sum = 0.0;
			for (int i = start; i < start+k; i++)
				sum += distances[i] > closest ? Math.exp(-(distances[i]-closest)/sigma) : 1.0;
			if (Math.abs(sum-target) < 1e-5) break;
			if (sum > target) {
				high = sigma;
				sigma = (low+high) / 2;
			} else {
				low = sigma;
				sigma = Double.isInfinite(high) ? sigma*2 : (low+high) / 2;
			}
		}
		sigma = Math.max(sigma, 1e-3*mean);
		for (int i = start; i < start+k; i++)
			result[i] = distances[i] <= closest || sigma == 0.0 ? 1.0 : Math.exp(-(distances[i]-closest)/sigma);
	}

	/** Use the principal components, with a little noise so that identical points can separate */
	private double[] getInitialLayout() {
		Random random = new Random(seed);
		double max = 0.0;
		for (double value: initial) max = Math.max(max, Math.abs(value));
		double[] y = new double[2*n];
		for (int i = 0; i < y.length; i++)
			y[i] = (max > 0.0 ? initial[i]*10.0/max : 0.0) + 1e-4*random.nextGaussian();
		return y;
	}

	/**
	 * Find a and b so that 1/(1 + a*x^(2b)) is close to 1 when x is less than minDist, and then
	 * exp(-(x-minDist)), by using the Levenberg-Marquardt algorithm
	 */
	static double[] fitCurve(double minDist) {
		double a = 1.0;
		double b = 1.0;
		double damping = 1e-3;
		double error = curveError(a, b, minDist);
		for (int i = 0; i < 500 && damping < 1e12; i++) {
			double aa = 0, ab = 0, bb = 0, ga = 0, gb = 0;
			for (int k = 1; k < 300; k++) {
				double x = 3.0*k/299;
				double power = Math.pow(x, 2*b);
				double value = 1 / (1 + a*power);
				double residual = curveTarget(x, minDist) - value;
				double da = -power*value*value;
				double db = -2*a*Math.log(x)*power*value*value;
				aa += da*da;
				ab += da*db;
				bb += db*db;
				ga += da*residual;
				gb += db*residual;
			}
			double m = aa*(1+damping);
			double q = bb*(1+damping);
			double determinant = m*q - ab*ab;
			double nextA = a + (q*ga - ab*gb)/determinant;
			double nextB = b + (m*gb - ab*ga)/determinant;
			double nextError = nextA > 0 && nextB > 0 ? curveError(nextA, nextB, minDist) : Double.POSITIVE_INFINITY;
			if (nextError < error) {
				boolean done = error-nextError < 1e-14*error;
				a = nextA;
				b = nextB;
				error = nextError;
				damping /= 10;
				if (done) break;
			} else {
				damping *= 10;
			}
		}
		return new double[] {a, b};
	}

	private static double curveTarget(double x, double minDist) {
		return x < minDist ? 1.0 : Math.exp(-(x-minDist));
	}

	private static double curveError(double a, double b, double minDist) {
		double error = 0.0;
		for (int k = 1; k < 300; k++) {
			double x = 3.0*k/299;
			double residual = curveTarget(x, minDist) - 1/(1 + a*Math.pow(x, 2*b));
			error += residual*residual;
		}
		return error;
	}

	/**
	 * A function of a positive number, from a table.  This is much faster than using Math.pow, and the relative
	 * error is less than 1e-5.
	 */
	static class Table {
		// The table has this many values for each power of 2, from 2^-100 to 2^100
		private static final int BITS = 8;
		private static final int SHIFT = 52-BITS;
		private static final int MAX_EXPONENT = 100;
		private static final long FIRST = (1023L-MAX_EXPONENT) << BITS;
		private final double[] values = new double[(2*MAX_EXPONENT << BITS) + 2];

		Table(DoubleUnaryOperator function) {
			for (int i = 0; i < values.length; i++)
				values[i] = function.applyAsDouble(Double.longBitsToDouble((FIRST+i) << SHIFT));
		}

		double get(double x) {
			long bits = Double.doubleToRawLongBits(x);
			int i = (int)((bits >>> SHIFT) - FIRST);
			if (i < 0) return values[0];
			if (i >= values.length-1) return values[values.length-1];
			double fraction = (bits & ((1L << SHIFT)-1)) * (1.0/(1L << SHIFT));
			return values[i] + fraction*(values[i+1]-values[i]);
		}
	}

	/**
	 * Move connected points together, and random points apart.
	 * This isn't done in parallel, because the result would be different every time.
	 */
	private boolean optimize(double[] y, SparseGraph graph, double a, double b) {
		double[] weights = graph.weights;
		double maxWeight = 0.0;
		for (double weight: weights) maxWeight = Math.max(maxWeight, weight);
		// Use each edge every this many epochs
		double[] interval = new double[weights.length];
		double[] next = new double[weights.length];
		for (int i = 0; i < weights.length; i++) {
			interval[i] = maxWeight / weights[i];
			next[i] = interval[i];
		}
		// These are for the square of the distance
		Table attraction = new Table(x -> {
			double power = Math.pow(x, b);
			return -2*a*b*power / (x*(1 + a*power));
		});
		Table repulsion = new Table(x -> 2*b / ((0.001+x) * (1 + a*Math.pow(x, b))));
		SplittableRandom random = new SplittableRandom(seed);

		for (int epoch = 0; epoch < epochs; epoch++) {
			if (cancelled.getAsBoolean()) return false;
			double rate = 1.0 - (double)epoch/epochs;
			for (int point = 0; point < n; point++) {
				int i = 2*point;
				for (int e = graph.starts[point]; e < graph.starts[point+1]; e++) {
					if (next[e] > epoch) continue;
					next[e] += interval[e];
					int j = 2*graph.others[e];
					double dx = y[i] - y[j];
					double dy = y[i+1] - y[j+1];
					double distance = dx*dx + dy*dy;
					if (distance > 0.0) {
						double gradient = attraction.get(distance);
						double moveX = rate*clip(gradient*dx);
						double moveY = rate*clip(gradient*dy);
						y[i] += moveX;
						y[i+1] += moveY;
						y[j] -= moveX;
						y[j+1] -= moveY;
					}
					for (int s = 0; s < NEGATIVE_SAMPLES; s++) {
						int k = 2*random.nextInt(n);
						if (k == i) continue;
						dx = y[i] - y[k];
						dy = y[i+1] - y[k+1];
						distance = dx*dx + dy*dy;
						if (distance == 0.0) continue;
						double gradient = repulsion.get(distance);
						y[i] += rate*clip(gradient*dx);
						y[i+1] += rate*clip(gradient*dy);
					}
				}
			}
			progress.accept(0.1 + 0.9*(epoch+1)/epochs);
		}
		return true;
	}

	private static double clip(double value) {
		return Math.max(-MAX_GRADIENT, Math.min(MAX_GRADIENT, value));
	}
}
