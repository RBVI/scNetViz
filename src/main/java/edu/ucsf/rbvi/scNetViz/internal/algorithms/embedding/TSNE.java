package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import java.util.Arrays;
import java.util.function.BooleanSupplier;
import java.util.function.Consumer;
import java.util.function.DoubleConsumer;

/**
 * t-Distributed Stochastic Neighbor Embedding (t-SNE) in two dimensions.
 *
 * See: van der Maaten L (2014). Accelerating t-SNE using Tree-Based Algorithms. J Mach Learn Res 15:3221-3245
 *
 * The same data always gives the same result.  This starts from the first two principal components, and uses
 * a learning rate that depends on the number of cells, which preserves more of the overall structure: see
 * Kobak D, Berens P (2019). The art of using t-SNE for single-cell transcriptomics. Nat Commun 10:5416
 */
public class TSNE {
	private static final double EXAGGERATION = 12;
	private static final int EXAGGERATION_ITERATIONS = 250;
	private static final int CHUNKS = 64;
	private static final int REPORT_INTERVAL = 100;

	private final double[] data;
	private final int dimensions;
	private final int n;
	private final double perplexity;
	private final int iterations;
	private final double theta;
	private final BooleanSupplier cancelled;
	private final DoubleConsumer progress;
	private final Consumer<String> log;
	private final double[] y;

	// How strongly each point is attracted to others
	private int[] starts;
	private int[] others;
	private double[] p;

	/**
	 * @param data the coordinates of each cell, one cell after another
	 * @param initial two coordinates for each cell, to use for the initial layout
	 * @param theta the accuracy of the approximation, or 0 for an exact result
	 */
	public TSNE(double[] data, int dimensions, double[] initial, double perplexity, int iterations, double theta,
	            BooleanSupplier cancelled, DoubleConsumer progress, Consumer<String> log) {
		this.data = data;
		this.dimensions = dimensions;
		n = data.length/dimensions;
		// The number of neighbors is three times the perplexity
		this.perplexity = Math.min(perplexity, (n-1)/3.0);
		this.iterations = iterations;
		this.theta = theta;
		this.cancelled = cancelled;
		this.progress = progress;
		this.log = log;
		y = getInitialLayout(initial);
	}

	/**
	 * @return the x and y coordinates of each cell, one cell after another, or null if it was cancelled
	 */
	public double[] run() {
		Neighbors neighbors = Neighbors.find(data, dimensions, (int)Math.round(3*perplexity), Metric.EUCLIDEAN, cancelled);
		if (neighbors == null) return null;
		setAttraction(neighbors);

		double[] gradient = new double[2*n];
		double[] velocity = new double[2*n];
		double[] gains = new double[2*n];
		Arrays.fill(gains, 1.0);
		double rate = Math.max(200, n/EXAGGERATION);
		SpaceTree tree = new SpaceTree(n, theta);
		int exaggerated = Math.min(EXAGGERATION_ITERATIONS, iterations/2);
		for (int iteration = 0; iteration < iterations; iteration++) {
			if (cancelled.getAsBoolean()) return null;
			boolean early = iteration < exaggerated;
			tree.build(y);
			double total = setGradient(tree, early ? EXAGGERATION : 1, gradient);
			if ((iteration+1) % REPORT_INTERVAL == 0 || iteration == iterations-1)
				log.accept(String.format("Iteration %d: error is %.4f", iteration+1, getError(total)));

			double momentum = early ? 0.5 : 0.8;
			double meanX = 0.0, meanY = 0.0;
			for (int i = 0; i < 2*n; i++) {
				gains[i] = (gradient[i] > 0) != (velocity[i] > 0) ? gains[i]+0.2 : Math.max(0.01, gains[i]*0.8);
				velocity[i] = momentum*velocity[i] - rate*gains[i]*gradient[i];
				y[i] += velocity[i];
				if (i % 2 == 0) meanX += y[i]/n;
				else meanY += y[i]/n;
			}
			for (int i = 0; i < n; i++) {
				y[2*i] -= meanX;
				y[2*i+1] -= meanY;
			}
			progress.accept((iteration+1.0)/iterations);
		}
		return y;
	}

	/** Make it very small, so that the points can easily pass each other */
	private double[] getInitialLayout(double[] initial) {
		double sum = 0.0;
		for (int i = 0; i < n; i++) sum += initial[2*i]*initial[2*i];
		double scale = sum > 0.0 ? 1e-4/Math.sqrt(sum/n) : 0.0;
		double[] layout = new double[2*n];
		// Identical points need a small difference, or they can't separate
		java.util.Random random = new java.util.Random(1);
		for (int i = 0; i < 2*n; i++) layout[i] = initial[i]*scale + 1e-6*random.nextGaussian();
		return layout;
	}

	/** Set the probabilities based on how close the neighbors are */
	private void setAttraction(Neighbors neighbors) {
		int k = neighbors.count;
		double[] probabilities = new double[n*k];
		Parallel.forEach(n, i -> setProbabilities(neighbors.distances, i*k, k, Math.log(perplexity), probabilities));
		SparseGraph graph = new SparseGraph(n, k, neighbors.indices, probabilities, (a, b) -> a+b);
		starts = graph.starts;
		others = graph.others;
		p = graph.weights;
		double sum = 0.0;
		for (double value: p) sum += value;
		for (int i = 0; i < p.length; i++) p[i] /= sum;
	}

	/** Use a normal distribution with the variance that gives the right perplexity */
	static void setProbabilities(double[] distances, int start, int k, double entropy, double[] result) {
		double closest = distances[start]*distances[start];
		double mean = 0.0;
		for (int i = start; i < start+k; i++) mean += (distances[i]*distances[i]-closest)/k;
		if (mean == 0.0) {
			Arrays.fill(result, start, start+k, 1.0/k);
			return;
		}
		double beta = 1/mean;
		double low = 0.0;
		double high = Double.POSITIVE_INFINITY;
		double sum = 0.0;
		for (int attempt = 0; attempt < 100; attempt++) {
			sum = 0.0;
			double weighted = 0.0;
			for (int i = start; i < start+k; i++) {
				double distance = distances[i]*distances[i]-closest;
				result[i] = Math.exp(-beta*distance);
				sum += result[i];
				weighted += distance*result[i];
			}
			double difference = beta*weighted/sum + Math.log(sum) - entropy;
			if (Math.abs(difference) < 1e-5) break;
			if (difference > 0) {
				low = beta;
				beta = Double.isInfinite(high) ? beta*2 : (low+high)/2;
			} else {
				high = beta;
				beta = (low+high)/2;
			}
		}
		for (int i = start; i < start+k; i++) result[i] /= sum;
	}

	/** @return the total of 1/(1+d^2) for all pairs of points */
	private double setGradient(SpaceTree tree, double exaggeration, double[] gradient) {
		double[] repulsion = new double[2*n];
		double[] totals = new double[CHUNKS];
		Parallel.forChunks(n, CHUNKS, (chunk, start, end) -> {
			double[] result = new double[3];
			for (int i = start; i < end; i++) {
				tree.getRepulsion(i, result);
				repulsion[2*tree.points[i]] = result[0];
				repulsion[2*tree.points[i]+1] = result[1];
				totals[chunk] += result[2];
			}
		});
		double total = 0.0;
		for (double value: totals) total += value;
		double scale = 1/total;
		Parallel.forChunks(n, CHUNKS, (chunk, start, end) -> {
			for (int i = start; i < end; i++) {
				double x = y[2*i], y1 = y[2*i+1];
				double fx = 0.0, fy = 0.0;
				for (int e = starts[i]; e < starts[i+1]; e++) {
					double dx = x-y[2*others[e]];
					double dy = y1-y[2*others[e]+1];
					double force = p[e]/(1 + dx*dx + dy*dy);
					fx += force*dx;
					fy += force*dy;
				}
				gradient[2*i] = exaggeration*fx - scale*repulsion[2*i];
				gradient[2*i+1] = exaggeration*fy - scale*repulsion[2*i+1];
			}
		});
		return total;
	}

	/** @return the Kullback-Leibler divergence */
	private double getError(double total) {
		double[] errors = new double[CHUNKS];
		Parallel.forChunks(n, CHUNKS, (chunk, start, end) -> {
			for (int i = start; i < end; i++) {
				for (int e = starts[i]; e < starts[i+1]; e++) {
					double dx = y[2*i]-y[2*others[e]];
					double dy = y[2*i+1]-y[2*others[e]+1];
					if (p[e] > 0.0) errors[chunk] += p[e]*Math.log(p[e]*total*(1 + dx*dx + dy*dy));
				}
			}
		});
		double error = 0.0;
		for (double value: errors) error += value;
		return error;
	}
}
