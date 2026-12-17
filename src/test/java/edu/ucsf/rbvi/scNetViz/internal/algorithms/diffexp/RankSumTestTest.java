package edu.ucsf.rbvi.scNetViz.internal.algorithms.diffexp;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.Arrays;
import java.util.Random;
import java.util.stream.IntStream;

import org.hipparchus.stat.inference.MannWhitneyUTest;
import org.junit.Test;

public class RankSumTestTest {
	/** Test group 0 against the rest for one gene, where the values are for each cell in turn */
	private static double[] test(double[] values, int[] groups, int nGroups) {
		int[] starts = new int[values.length+1];
		for (int i = 0; i < starts.length; i++) starts[i] = i;
		boolean[][] tested = new boolean[nGroups][1];
		for (boolean[] group: tested) group[0] = true;
		double[][] p = new RankSumTest(starts, new int[values.length], values, groups, nGroups).test(tested, 1);
		return Arrays.stream(p).mapToDouble(x -> x[0]).toArray();
	}

	/** With few enough cells, this should be the same as Hipparchus, which overflows with more than 1,290 ties */
	@Test
	public void testSameAsHipparchus() {
		Random random = new Random(1);
		int[] sizes = {12, 49, 400};
		for (int trial = 0; trial < 150; trial++) {
			int cells = sizes[trial%3];
			boolean distinct = trial%2 == 0;
			double[] values = new double[cells];
			int[] groups = new int[cells];
			for (int i = 0; i < cells; i++) {
				groups[i] = i < 4 ? i%4-1 : random.nextInt(4)-1;
				values[i] = distinct ? random.nextGaussian() : Math.max(0, random.nextInt(9)-4+groups[i]);
			}
			double[] p = test(values, groups, 3);
			for (int group = 0; group < 3; group++) {
				int g = group;
				double[] x = IntStream.range(0, cells).filter(i -> groups[i] == g)
					.mapToDouble(i -> values[i]).toArray();
				double[] y = IntStream.range(0, cells).filter(i -> groups[i] >= 0 && groups[i] != g)
					.mapToDouble(i -> values[i]).toArray();
				MannWhitneyUTest test = new MannWhitneyUTest();
				// Its exact test is wrong when there's no difference at all
				boolean same = test.mannWhitneyU(x, y) == x.length*y.length/2.0;
				assertEquals(same ? 1.0 : test.mannWhitneyUTest(x, y), p[group], 1e-12);
			}
		}
	}

	/** The expected value is from scipy.stats.mannwhitneyu(x, y, method='asymptotic') */
	@Test
	public void testManyTies() {
		double[] values = new double[5000];
		int[] groups = new int[5000];
		for (int i = 0; i < 5000; i++) {
			groups[i] = i < 1000 ? 0 : 1;
			values[i] = i%10 == 0 || (i < 1000 && i%10 == 1 && i < 300) ? 1+i%3 : 0;
		}
		double[] p = test(values, groups, 2);
		assertEquals(0.006053347603557824, p[0], 0.006053347603557824*1e-9);
		assertEquals(p[0], p[1], p[0]*1e-9);
	}

	/** Only the genes that were asked for should be tested, and they can be in different blocks */
	@Test
	public void testBlocks() {
		int genes = 1500;
		int cells = 2000;
		int[] starts = new int[cells+1];
		int[] rows = new int[genes*cells];
		double[] values = new double[genes*cells];
		int[] groups = new int[cells];
		Random random = new Random(2);
		for (int cell = 0; cell < cells; cell++) {
			groups[cell] = cell%2;
			starts[cell+1] = starts[cell]+genes;
			for (int gene = 0; gene < genes; gene++) {
				rows[starts[cell]+gene] = gene;
				values[starts[cell]+gene] = 1+random.nextInt(20)+(gene%100 == 0 ? 5*groups[cell] : 0);
			}
		}
		boolean[][] tested = new boolean[2][genes];
		for (int gene = 0; gene < genes; gene += 50) tested[1][gene] = true;
		double[][] p = new RankSumTest(starts, rows, values, groups, 2).test(tested, genes);
		for (int gene = 0; gene < genes; gene++) {
			assertTrue(Double.isNaN(p[0][gene]));
			assertEquals(gene%50 != 0, Double.isNaN(p[1][gene]));
			if (gene%100 == 0) assertTrue(p[1][gene] < 1e-50);
			else if (gene%50 == 0) assertTrue(p[1][gene] > 1e-6);
		}
	}
}
