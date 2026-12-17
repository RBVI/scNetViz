package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.BitSet;
import java.util.Random;

import org.junit.Test;

public class EmbeddingTest {
	private static double[] runTSNE(double[] data, int dimensions, double theta, boolean cancelled) {
		return new TSNE(data, dimensions, getInitial(data, dimensions), 20, 500, theta, () -> cancelled,
		                progress -> {}, message -> {}).run();
	}

	private static double[] runUMAP(double[] data, int dimensions, Metric metric, boolean cancelled) {
		return new UMAP(data, dimensions, getInitial(data, dimensions), 15, 0.1, metric, 0, 1, () -> cancelled,
		                progress -> {}).run();
	}

	private static double[] getInitial(double[] data, int dimensions) {
		int n = data.length/dimensions;
		double[] initial = new double[2*n];
		for (int i = 0; i < n; i++)
			for (int j = 0; j < Math.min(2, dimensions); j++) initial[2*i+j] = data[i*dimensions+j];
		return initial;
	}

	/** @return 5 dimensions for each point, where every third point is in the same group */
	private static double[] getGroups(int n) {
		Random random = new Random(1);
		double[] data = new double[n*5];
		for (int i = 0; i < n; i++)
			for (int j = 0; j < 5; j++)
				data[i*5+j] = random.nextGaussian() + (i%3 == j ? 15 : 0);
		return data;
	}

	/** Check that every point is closer to one in its own group than any of the groups are to each other */
	private static void checkGroups(String name, double[] layout) {
		double same = 0.0;
		double different = Double.POSITIVE_INFINITY;
		for (int i = 0; i < layout.length/2; i++) {
			double closest = Double.POSITIVE_INFINITY;
			for (int j = 0; j < layout.length/2; j++) {
				double distance = Math.hypot(layout[2*i]-layout[2*j], layout[2*i+1]-layout[2*j+1]);
				if (i%3 != j%3) different = Math.min(different, distance);
				else if (i != j) closest = Math.min(closest, distance);
			}
			same = Math.max(same, closest);
		}
		assertTrue(name+": "+same+" "+different, same < different);
	}

	@Test
	public void testTSNE() {
		double[] data = getGroups(300);
		for (double theta: new double[] {0.0, 0.5}) {
			double[] layout = runTSNE(data, 5, theta, false);
			checkGroups("theta "+theta, layout);
			assertArrayEquals(layout, runTSNE(data, 5, theta, false), 0.0);
		}
	}

	@Test
	public void testUMAP() {
		double[] data = getGroups(150);
		for (Metric metric: Metric.values()) {
			double[] layout = runUMAP(data, 5, metric, false);
			checkGroups(metric.toString(), layout);
			assertArrayEquals(layout, runUMAP(data, 5, metric, false), 0.0);
		}
	}

	@Test
	public void testUnusualData() {
		// All the same, fewer points than neighbors, and repeated points
		double[][] all = {new double[30], {1, 1, 0, 2, 1, 5, 3, 3, 3, 10, 2, 2}, {1, 5, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1}};
		for (double[] data: all) {
			for (double theta: new double[] {0.0, 0.5})
				for (double value: runTSNE(data, 3, theta, false)) assertTrue(Double.isFinite(value));
			for (Metric metric: Metric.values())
				for (double value: runUMAP(data, 3, metric, false)) assertTrue(Double.isFinite(value));
		}
		assertNull(runTSNE(getGroups(30), 5, 0.5, true));
		assertNull(runUMAP(getGroups(30), 5, Metric.EUCLIDEAN, true));
	}

	/** These are the values that umap-learn uses */
	@Test
	public void testCurve() {
		assertArrayEquals(new double[] {1.577, 0.895}, UMAP.fitCurve(0.1), 1e-3);
		assertArrayEquals(new double[] {0.583, 1.334}, UMAP.fitCurve(0.5), 1e-3);
	}

	@Test
	public void testPCA() {
		// Compare the variance and the distances to the original data, since it uses every dimension
		Random random = new Random(2);
		int rows = 40, columns = 6;
		double[] dense = new double[rows*columns];
		int[] starts = new int[rows+1];
		int[] indices = new int[dense.length];
		double[] values = new double[dense.length];
		int count = 0;
		for (int row = 0; row < rows; row++) {
			for (int column = 0; column < columns; column++) {
				if (random.nextInt(3) == 0) continue;
				indices[count] = column;
				values[count++] = dense[row*columns+column] = random.nextDouble()*(column+1);
			}
			starts[row+1] = count;
		}
		double[] scores = PCA.getScores(new SparseMatrix(columns, starts, java.util.Arrays.copyOf(indices, count),
		                                                 java.util.Arrays.copyOf(values, count)), columns);
		double previous = Double.POSITIVE_INFINITY;
		for (int c = 0; c < columns; c++) {
			double variance = 0.0;
			for (int row = 0; row < rows; row++) variance += scores[row*columns+c]*scores[row*columns+c];
			assertTrue(variance <= previous);
			previous = variance;
			for (int d = 0; d < c; d++) {
				double product = 0.0;
				for (int row = 0; row < rows; row++) product += scores[row*columns+c]*scores[row*columns+d];
				assertEquals(0.0, product, 1e-6);
			}
		}
		for (int a = 0; a < rows; a++)
			for (int b = 0; b < a; b++)
				assertEquals(getDistance(dense, a, b, columns), getDistance(scores, a, b, columns), 1e-6);
	}

	private static double getDistance(double[] data, int a, int b, int columns) {
		double sum = 0.0;
		for (int i = 0; i < columns; i++) sum += Math.pow(data[a*columns+i]-data[b*columns+i], 2);
		return Math.sqrt(sum);
	}

	/** Cells without enough genes aren't included, and neither are genes without enough cells */
	@Test
	public void testPreparation() {
		int nCells = 20, nGenes = 30;
		int[] starts = new int[nCells+1];
		int[] genes = new int[nCells*nGenes];
		double[] values = new double[nCells*nGenes];
		int count = 0;
		for (int cell = 0; cell < nCells; cell++) {
			// Every fifth cell has 3 genes, and the last gene is only in one cell
			for (int gene = 0; gene < (cell%5 == 0 ? 3 : cell == 7 ? nGenes : nGenes-1); gene++) {
				genes[count] = gene;
				values[count++] = (cell*gene)%7 + 1;
			}
			starts[cell+1] = count;
		}
		PreparationContext context = new PreparationContext();
		context.minGenes = 10;
		context.minCells = 2;
		context.dimensions = -1;
		BitSet exclude = new BitSet();
		exclude.set(4);
		CellPreparation result = CellPreparation.prepare(nGenes, starts, genes, values, exclude, context, message -> {});
		assertArrayEquals(new int[] {1, 2, 3, 4, 6, 7, 8, 9, 11, 12, 13, 14, 16, 17, 18, 19}, result.cells);
		assertEquals(nGenes-2, result.dimensions);
		double total = 0.0;
		for (int gene = 0; gene < result.dimensions; gene++) total += Math.expm1(result.data[gene]);
		assertEquals(10000, total, 1e-6);

		context.dimensions = 5;
		result = CellPreparation.prepare(nGenes, starts, genes, values, exclude, context, message -> {});
		assertEquals(5, result.dimensions);
		assertEquals(16*5, result.data.length);

		context.minGenes = 100;
		boolean failed = false;
		try {
			CellPreparation.prepare(nGenes, starts, genes, values, exclude, context, message -> {});
		} catch (IllegalArgumentException e) {
			failed = true;
		}
		assertTrue(failed);
	}
}
