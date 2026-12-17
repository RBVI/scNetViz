package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

/**
 * A matrix that only has the values that aren't 0, with one row for each cell.
 */
class SparseMatrix {
	final int rows;
	final int columns;
	private final int[] starts;
	private final int[] indices;
	private final double[] values;

	SparseMatrix(int columns, int[] starts, int[] indices, double[] values) {
		rows = starts.length-1;
		this.columns = columns;
		this.starts = starts;
		this.indices = indices;
		this.values = values;
	}

	double[] getMeans() {
		double[] means = new double[columns];
		for (int i = 0; i < values.length; i++) means[indices[i]] += values[i];
		for (int j = 0; j < columns; j++) means[j] /= rows;
		return means;
	}

	/** Make the standard deviation of each column 1.  PCA centers them. */
	void scaleColumns() {
		double[] means = getMeans();
		double[] sums = new double[columns];
		int[] counts = new int[columns];
		for (int i = 0; i < values.length; i++) {
			double difference = values[i]-means[indices[i]];
			sums[indices[i]] += difference*difference;
			counts[indices[i]]++;
		}
		for (int j = 0; j < columns; j++)
			sums[j] = Math.sqrt((sums[j] + (rows-counts[j])*means[j]*means[j]) / (rows-1));
		for (int i = 0; i < values.length; i++)
			if (sums[indices[i]] > 0.0) values[i] /= sums[indices[i]];
	}

	double[] toDense() {
		if ((long)rows*columns > Integer.MAX_VALUE-8)
			throw new IllegalArgumentException("There are too many genes to use without PCA");
		double[] result = new double[rows*columns];
		for (int row = 0; row < rows; row++)
			for (int i = starts[row]; i < starts[row+1]; i++) result[row*columns+indices[i]] = values[i];
		return result;
	}

	/** Set result (rows x k) to (this - means) * v (columns x k) */
	void multiply(double[] means, double[] v, int k, double[] result) {
		double[] offset = new double[k];
		for (int j = 0; j < columns; j++)
			for (int c = 0; c < k; c++) offset[c] += means[j]*v[j*k+c];
		Parallel.forEach(rows, row -> {
			double[] sum = new double[k];
			for (int i = starts[row]; i < starts[row+1]; i++) {
				double value = values[i];
				int start = indices[i]*k;
				for (int c = 0; c < k; c++) sum[c] += value*v[start+c];
			}
			for (int c = 0; c < k; c++) result[row*k+c] = sum[c]-offset[c];
		});
	}

	/** Get the transpose of (this - means), multiplied by u (rows x k) */
	double[] transposeMultiply(double[] means, double[] u, int k) {
		int chunks = 16;
		double[][] parts = new double[chunks][];
		Parallel.forChunks(rows, chunks, (chunk, start, end) -> {
			double[] part = new double[columns*k];
			double[] sum = new double[k];
			for (int row = start; row < end; row++) {
				for (int i = starts[row]; i < starts[row+1]; i++) {
					double value = values[i];
					int to = indices[i]*k;
					for (int c = 0; c < k; c++) part[to+c] += value*u[row*k+c];
				}
				for (int c = 0; c < k; c++) sum[c] += u[row*k+c];
			}
			for (int j = 0; j < columns; j++)
				for (int c = 0; c < k; c++) part[j*k+c] -= means[j]*sum[c];
			parts[chunk] = part;
		});
		double[] result = parts[0];
		for (int chunk = 1; chunk < chunks; chunk++)
			for (int i = 0; i < result.length; i++) result[i] += parts[chunk][i];
		return result;
	}
}
