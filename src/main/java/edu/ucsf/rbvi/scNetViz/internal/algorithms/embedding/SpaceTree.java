package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import java.util.Arrays;

/**
 * A quadtree for the Barnes-Hut approximation, which treats a group of points that are far away as a single one.
 * <p>
 * The points are sorted along a Z-order curve, so each square is a range of them, and the nodes are in the
 * order that they are visited.  Skipping a square just means jumping to a later node.
 */
class SpaceTree {
	// The number of times that the area can be divided.  The sorted keys have 2 bits for each one, and the point.
	private static final int LEVELS = 20;
	private static final int POINT_BITS = 23;
	static final int MAX_POINTS = 1 << POINT_BITS;
	private static final int LEAF_SIZE = 4;

	private final int n;
	private final double threshold;
	private final long[] keys;
	private final double[] x;
	private final double[] y;
	/** The original index of each of the sorted points */
	final int[] points;

	private int nodes;
	private final double[] centerX;
	private final double[] centerY;
	private final int[] sizes;
	private final double[] minDistances; // Squared
	private final int[] skips;
	private final int[] leafStarts; // -1 if it isn't a leaf
	private double width;

	/**
	 * @param theta how large a square can be, relative to how far away it is.  0 to never use the approximation.
	 */
	SpaceTree(int n, double theta) {
		if (n > MAX_POINTS) throw new IllegalArgumentException("There are too many cells");
		this.n = n;
		threshold = 1/(theta*theta);
		keys = new long[n];
		x = new double[n];
		y = new double[n];
		points = new int[n];
		int size = 2*n+1;
		centerX = new double[size];
		centerY = new double[size];
		sizes = new int[size];
		minDistances = new double[size];
		skips = new int[size];
		leafStarts = new int[size];
	}

	/** @param layout the x and y coordinates of each point */
	void build(double[] layout) {
		double minX = Double.POSITIVE_INFINITY, maxX = Double.NEGATIVE_INFINITY;
		double minY = Double.POSITIVE_INFINITY, maxY = Double.NEGATIVE_INFINITY;
		for (int i = 0; i < n; i++) {
			minX = Math.min(minX, layout[2*i]);
			maxX = Math.max(maxX, layout[2*i]);
			minY = Math.min(minY, layout[2*i+1]);
			maxY = Math.max(maxY, layout[2*i+1]);
		}
		width = Math.max(Math.max(maxX-minX, maxY-minY), 1e-300);
		int last = (1 << LEVELS)-1;
		double scale = last/width;
		for (int i = 0; i < n; i++) {
			long code = spread((int)((layout[2*i]-minX)*scale)) | spread((int)((layout[2*i+1]-minY)*scale)) << 1;
			keys[i] = code << POINT_BITS | i;
		}
		Arrays.parallelSort(keys);
		for (int i = 0; i < n; i++) {
			int point = (int)keys[i] & (MAX_POINTS-1);
			points[i] = point;
			x[i] = layout[2*point];
			y[i] = layout[2*point+1];
			keys[i] >>>= POINT_BITS;
		}
		nodes = 0;
		addNode(0, n);
	}

	/** Put a 0 before each bit */
	private static long spread(long value) {
		value = (value | value << 16) & 0x0000FFFF0000FFFFL;
		value = (value | value << 8) & 0x00FF00FF00FF00FFL;
		value = (value | value << 4) & 0x0F0F0F0F0F0F0F0FL;
		value = (value | value << 2) & 0x3333333333333333L;
		return (value | value << 1) & 0x5555555555555555L;
	}

	private void addNode(int start, int end) {
		int node = nodes++;
		int size = end-start;
		sizes[node] = size;
		// Use the smallest square with all of them
		long difference = keys[start] ^ keys[end-1];
		int level = difference == 0 ? LEVELS : LEVELS-1 - (63-Long.numberOfLeadingZeros(difference))/2;
		double squareWidth = width/(1L << level);
		minDistances[node] = squareWidth*squareWidth*threshold;
		if (size <= LEAF_SIZE || level == LEVELS) {
			leafStarts[node] = start;
			double sumX = 0.0, sumY = 0.0;
			for (int i = start; i < end; i++) {
				sumX += x[i];
				sumY += y[i];
			}
			centerX[node] = sumX/size;
			centerY[node] = sumY/size;
		} else {
			leafStarts[node] = -1;
			int shift = 2*(LEVELS-1-level);
			double sumX = 0.0, sumY = 0.0;
			for (int childStart = start; childStart < end;) {
				int childEnd = findEnd(childStart, end, shift);
				int child = nodes;
				addNode(childStart, childEnd);
				sumX += centerX[child]*sizes[child];
				sumY += centerY[child]*sizes[child];
				childStart = childEnd;
			}
			centerX[node] = sumX/size;
			centerY[node] = sumY/size;
		}
		skips[node] = nodes;
	}

	/** Find the end of the points in the same part of the square */
	private int findEnd(int start, int end, int shift) {
		long part = keys[start] >>> shift;
		int low = start+1;
		while (low < end) {
			int middle = (low+end) >>> 1;
			if (keys[middle] >>> shift == part) low = middle+1;
			else end = middle;
		}
		return low;
	}

	/**
	 * Add up q = 1/(1+d^2) for all of the other points, where d is the distance, and q^2 times the direction
	 *
	 * @param point the index in the sorted points
	 * @param result set to the x and y directions, and the total of q
	 */
	void getRepulsion(int point, double[] result) {
		double px = x[point];
		double py = y[point];
		double fx = 0.0, fy = 0.0, total = 0.0;
		for (int node = 0; node < nodes;) {
			double dx = px-centerX[node];
			double dy = py-centerY[node];
			double distance = dx*dx + dy*dy;
			if (distance > minDistances[node]) {
				double q = 1/(1+distance);
				double sum = sizes[node]*q;
				total += sum;
				fx += sum*q*dx;
				fy += sum*q*dy;
				node = skips[node];
			} else {
				int start = leafStarts[node];
				if (start >= 0) {
					for (int i = start; i < start+sizes[node]; i++) {
						if (i == point) continue;
						dx = px-x[i];
						dy = py-y[i];
						double q = 1/(1 + dx*dx + dy*dy);
						total += q;
						fx += q*q*dx;
						fy += q*q*dy;
					}
				}
				node++;
			}
		}
		result[0] = fx;
		result[1] = fy;
		result[2] = total;
	}
}
