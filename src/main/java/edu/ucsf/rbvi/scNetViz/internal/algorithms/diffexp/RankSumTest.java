package edu.ucsf.rbvi.scNetViz.internal.algorithms.diffexp;

import java.util.Arrays;
import java.util.stream.IntStream;

import org.hipparchus.distribution.continuous.NormalDistribution;
import org.hipparchus.stat.inference.MannWhitneyUTest;

/**
 * Mann-Whitney U (Wilcoxon rank-sum) tests between each group of cells and all
 * of the other groups, for many genes.
 * <p>
 * The cells that are compared are the same, whichever group is being tested, so
 * the values for a gene only have to be ranked once.  All of the cells where the
 * gene wasn't detected are tied at 0, so only the detected values have to be sorted.
 * <p>
 * The p-values are two-sided, and use the normal approximation with corrections
 * for ties and continuity.  As in Hipparchus, there is an exact test when there
 * are no ties and at most {@value #MAX_EXACT} cells.
 */
public class RankSumTest {
	private static final int MAX_EXACT = 50;

	/** Genes are tested in blocks with about this many values, to limit the memory needed */
	private static final int BLOCK_VALUES = 1_000_000;

	private static final NormalDistribution NORMAL = new NormalDistribution(0, 1);

	private final int[] columnStarts;
	private final int[] rowIndices;
	private final double[] values;
	private final int[] groups;
	private final int[] sizes;
	/** The number of cells that are in a group */
	private final int cells;

	/**
	 * @param columnStarts where the values for each cell start in {@code rowIndices} and {@code values}
	 * @param rowIndices the gene for each value, in increasing order for each cell
	 * @param values the values.  Anything that isn't there, 0 or NaN is "not detected"
	 * @param groups the group that each cell is in, or -1 to leave the cell out
	 * @param nGroups the number of groups
	 */
	public RankSumTest(int[] columnStarts, int[] rowIndices, double[] values, int[] groups, int nGroups) {
		this.columnStarts = columnStarts;
		this.rowIndices = rowIndices;
		this.values = values;
		this.groups = groups;
		sizes = new int[nGroups];
		for (int group: groups)
			if (group >= 0) sizes[group]++;
		cells = Arrays.stream(sizes).sum();
	}

	/** @return true if the value counts as detected */
	public static boolean isDetected(double value) {
		return value != 0.0 && !Double.isNaN(value);
	}

	/**
	 * Run the tests.
	 *
	 * @param tested for each group, which genes to test; null for a group with nothing to test
	 * @param nRows the number of genes
	 * @return the p-value for each group and gene, NaN for those that weren't tested
	 */
	public double[][] test(boolean[][] tested, int nRows) {
		double[][] pValues = new double[sizes.length][nRows];
		for (double[] p: pValues) Arrays.fill(p, Double.NaN);

		boolean[] needed = new boolean[nRows];
		for (boolean[] rows: tested) {
			if (rows == null) continue;
			for (int row = 0; row < nRows; row++) needed[row] |= rows[row];
		}

		// Find how many values there are for each gene, and divide the genes into blocks
		int[] counts = new int[nRows];
		for (int col = 0; col < groups.length; col++) {
			if (groups[col] < 0) continue;
			for (int i = columnStarts[col]; i < columnStarts[col+1]; i++)
				if (isDetected(values[i])) counts[rowIndices[i]]++;
		}
		int[] blocks = new int[nRows+1];
		int nBlocks = 0;
		long size = 0;
		for (int row = 0; row < nRows; row++) {
			int count = needed[row] ? counts[row] : 0;
			if (size > 0 && size+count > BLOCK_VALUES) {
				blocks[++nBlocks] = row;
				size = 0;
			}
			size += count;
		}
		if (nRows > 0) blocks[++nBlocks] = nRows;

		IntStream.range(0, nBlocks).parallel().forEach(block ->
			testBlock(blocks[block], blocks[block+1], needed, counts, tested, pValues));
		return pValues;
	}

	private void testBlock(int firstRow, int endRow, boolean[] needed, int[] counts,
	                       boolean[][] tested, double[][] pValues) {
		// Collect the values for each gene
		int[] starts = new int[endRow-firstRow+1];
		int longest = 0;
		for (int row = firstRow; row < endRow; row++) {
			int count = needed[row] ? counts[row] : 0;
			starts[row-firstRow+1] = starts[row-firstRow]+count;
			longest = Math.max(longest, count);
		}
		int total = starts[endRow-firstRow];
		double[] rowValues = new double[total];
		int[] rowGroups = new int[total];
		int[] next = Arrays.copyOf(starts, endRow-firstRow);
		for (int col = 0; col < groups.length; col++) {
			if (groups[col] < 0) continue;
			int end = columnStarts[col+1];
			int index = Arrays.binarySearch(rowIndices, columnStarts[col], end, firstRow);
			if (index < 0) index = -index-1;
			for (; index < end && rowIndices[index] < endRow; index++) {
				int row = rowIndices[index];
				if (!needed[row] || !isDetected(values[index])) continue;
				int position = next[row-firstRow]++;
				rowValues[position] = values[index];
				rowGroups[position] = groups[col];
			}
		}

		double[] sorted = new double[longest];
		double[] distinct = new double[longest];
		double[] ranks = new double[longest];
		double[] rankSums = new double[sizes.length];
		int[] detected = new int[sizes.length];
		for (int row = firstRow; row < endRow; row++) {
			if (!needed[row]) continue;
			int start = starts[row-firstRow];
			int count = counts[row];
			int missing = cells-count;

			// Rank the values that are there.  The rest are 0, so they come after any negative values
			System.arraycopy(rowValues, start, sorted, 0, count);
			Arrays.sort(sorted, 0, count);
			int negative = 0;
			while (negative < count && sorted[negative] < 0.0) negative++;
			double missingRank = negative+(missing+1.0)/2.0;
			int nDistinct = 0;
			double ties = tieTerm(missing);
			for (int i = 0; i < count; ) {
				int end = i+1;
				while (end < count && sorted[end] == sorted[i]) end++;
				distinct[nDistinct] = sorted[i];
				ranks[nDistinct++] = (i < negative ? 0 : missing)+(i+1.0+end)/2.0;
				ties += tieTerm(end-i);
				i = end;
			}

			Arrays.fill(rankSums, 0.0);
			Arrays.fill(detected, 0);
			for (int i = start; i < start+count; i++) {
				rankSums[rowGroups[i]] += ranks[Arrays.binarySearch(distinct, 0, nDistinct, rowValues[i])];
				detected[rowGroups[i]]++;
			}
			for (int group = 0; group < sizes.length; group++) {
				if (tested[group] == null || !tested[group][row]) continue;
				double rankSum = rankSums[group]+(sizes[group]-detected[group])*missingRank;
				pValues[group][row] = getPValue(rankSum, sizes[group], cells-sizes[group], ties);
			}
		}
	}

	/** This is done with doubles, because the cube of the number of cells is too large for an integer */
	private static double tieTerm(double count) {
		return count*count*count-count;
	}

	private static double getPValue(double rankSum, int size1, int size2, double ties) {
		if (size1 == 0 || size2 == 0) return Double.NaN;
		double pairs = (double)size1*size2;
		double u1 = rankSum-(double)size1*(size1+1.0)/2.0;
		double u = Math.min(u1, pairs-u1);
		double mean = pairs/2.0;
		if (u == mean) return 1.0;
		double n = (double)size1+size2;
		if (ties == 0.0 && n <= MAX_EXACT) return getExactPValue(u, size1, size2);
		double variance = pairs/12.0*(n+1.0-ties/(n*(n-1.0)));
		double z = -Math.abs(u-mean+0.5)/Math.sqrt(variance);
		return 2.0*NORMAL.cumulativeProbability(z);
	}

	/** Only the ranks matter for the exact test, so any two samples with this U will do */
	private static double getExactPValue(double u, int size1, int size2) {
		double[] x = new double[size1];
		double[] y = new double[size2];
		for (int i = 0; i < size2; i++) y[i] = i+1.0;
		// Each value in x is greater than some number of the values in y, and those add up to u
		long left = (long)u;
		for (int i = size1-1; i >= 0; i--) {
			long below = Math.min(left, size2);
			x[i] = below+(i+1.0)/(size1+1.0);
			left -= below;
		}
		return Math.min(1.0, new MannWhitneyUTest().mannWhitneyUTest(x, y));
	}
}
