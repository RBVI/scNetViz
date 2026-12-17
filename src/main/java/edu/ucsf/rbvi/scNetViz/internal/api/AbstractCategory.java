package edu.ucsf.rbvi.scNetViz.internal.api;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.IntStream;

import edu.ucsf.rbvi.scNetViz.internal.algorithms.diffexp.RankSumTest;
import edu.ucsf.rbvi.scNetViz.internal.api.Category;
import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.api.Matrix;
import edu.ucsf.rbvi.scNetViz.internal.model.MatrixMarket;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.model.SimpleMatrix;
import edu.ucsf.rbvi.scNetViz.internal.utils.CSVWriter;

/**
 * Base implementation of {@link Category} that holds the statistics needed for
 * differential expression.
 * <p>
 * For a given category row, {@link #getMeans} groups the experiment's cells by
 * category value and computes, for every (non-control) gene, the mean expression,
 * the number of cells in which the gene was detected, and the mean of the
 * detected values.  These results are cached until a different category row is
 * requested.  {@link #getDr} and the {@code getLogGER} methods build on those
 * cached values.  The work goes directly through the detected values in the
 * matrix, and is spread over the available processors.
 */
public abstract class AbstractCategory extends SimpleMatrix implements Category {
	final protected Experiment experiment;

	Map<Object, Integer> sizes = null;
	Map<Object, double[]> means = null;
	Map<Object, int[]> countMap = null;
	Map<Object, double[]> mtdcMap = null;
	Map<Object, double[]> drMap = null;
	// Add pct1 and pct2 maps?
	Map<Object, List<Integer>> catMap = null;

	protected final String name;

	protected int selectedRow = -1;
	protected int lastCategory = -1;
	protected BitSet excludeRows = null;
	protected int geneRows = 0;

	/**
	 * @param scManager the scNetViz manager
	 * @param exp the experiment this category describes
	 * @param name the name of the category
	 * @param nRows the number of category rows
	 * @param nCols the number of columns (cells)
	 */
	public AbstractCategory(final ScNVManager scManager, final Experiment exp,
	                        final String name, int nRows, int nCols) {
		super(scManager);
		super.nRows = nRows;
		super.nCols = nCols;
		this.experiment = exp;
		this.name = name;

		// XXX - should this be Matrix api?
		updateMatrixInfo();
	}

	@Override
	public int getSelectedRow() { return selectedRow; }

	@Override
	public void setSelectedRow(int selectedRow) {
		if (lastCategory != selectedRow)
			lastCategory = -1;
		this.selectedRow = selectedRow;
	}

	@Override
	public Map<Object, double[]> getMTDC(int category) {
		if (means != null && category == lastCategory)
			return mtdcMap;
		getMeans(category);
		return mtdcMap;
	}

	@Override
	public Map<Object, double[]> getMeans(int category) {
		updateMatrixInfo();
		if (means != null && category == lastCategory) {
			return means;
		}

		if (sizes == null || category != lastCategory) {
			getSizes(category);
		}

		means = new HashMap<>();
		countMap = new HashMap<>();
		mtdcMap = new HashMap<>();

		drMap = null;

		// Skip over the unused categories -- they probably didn't pass QC
		List<Object> keys = new ArrayList<>(catMap.keySet());
		keys.removeIf(key -> UNUSED_CAT.equals(String.valueOf(key)));

		double[][] sums = new double[keys.size()][geneRows];
		int[][] counts = new int[keys.size()][geneRows];
		double[][] mtdcs = new double[keys.size()][geneRows];
		IntStream.range(0, keys.size()).parallel().forEach(i ->
			calculateMeans(catMap.get(keys.get(i)), sums[i], counts[i], mtdcs[i]));

		int[] totalCount = new int[geneRows];
		for (int i = 0; i < keys.size(); i++) {
			means.put(keys.get(i), sums[i]);
			countMap.put(keys.get(i), counts[i]);
			mtdcMap.put(keys.get(i), mtdcs[i]);
			for (int gene = 0; gene < geneRows; gene++)
				totalCount[gene] += counts[i][gene];
		}

		countMap.put("Total", totalCount); // Remember the total counts for each gene
		lastCategory = category;
		return means;
	}

	/**
	 * Calculate the per-gene statistics for the cells that have one category value.
	 * Control rows (spike-ins) are skipped.
	 *
	 * @param columns the cells
	 * @param mean filled in with the mean of all of the cells
	 * @param count filled in with the number of cells where the gene was detected
	 * @param mtdc filled in with the mean of the cells where the gene was detected
	 */
	private void calculateMeans(List<Integer> columns, double[] mean, int[] count, double[] mtdc) {
		MatrixMarket mtx = (MatrixMarket)experiment.getMatrix();
		int[] columnStarts = mtx.getColumnStarts();
		int[] rowIndices = mtx.getRowIndices();
		double[] values = mtx.getValues();
		int[] geneIndices = getGeneIndices();

		for (int col: columns) {
			for (int i = columnStarts[col]; i < columnStarts[col+1]; i++) {
				int gene = geneIndices[rowIndices[i]];
				if (gene < 0 || !RankSumTest.isDetected(values[i])) continue;
				mean[gene] += values[i];
				count[gene]++;
			}
		}
		for (int gene = 0; gene < mean.length; gene++) {
			mtdc[gene] = mean[gene]/count[gene];
			mean[gene] /= columns.size();
		}
	}

	/** @return the index among the genes for each row of the experiment matrix, or -1 for the controls */
	private int[] getGeneIndices() {
		int[] indices = new int[experiment.getMatrix().getNRows()];
		int gene = 0;
		for (int row = 0; row < indices.length; row++)
			indices[row] = excludeRows.get(row) ? -1 : gene++;
		return indices;
	}

	@Override
	public Map<Object, int[]> getCounts(int category) {
		if (means != null && category == lastCategory)
			return countMap;
		getMeans(category);
		return countMap;
	}

	@Override
	public Map<Object, double[]> getDr(int category) {
		updateMatrixInfo();
		if (drMap != null && category == lastCategory)
			return drMap;
		if (means == null || category != lastCategory)
			getMeans(category);

		Matrix mtx = experiment.getMatrix();

		drMap = new HashMap<>();
		int totalAssays = mtx.getNCols();

		for (Object cat: means.keySet()) {
			calculateDr(cat, totalAssays);
		}
		return drMap;
	}

	/**
	 * Calculate the detection rate of each gene for one category value and store it in the dr map.
	 *
	 * @param cat the category value
	 * @param totalAssays the total number of cells in the experiment
	 */
	public void calculateDr(Object cat, int totalAssays) {
		double dr[] = new double[geneRows];
		for (int row = 0; row < geneRows; row++) {
			double pct1 = (double)countMap.get(cat)[row]/(double)sizes.get(cat);
			double pct2 = (double)(countMap.get("Total")[row]-countMap.get(cat)[row])/(double)(totalAssays-sizes.get(cat));
			dr[row] = Math.max(pct1,pct2);
		}
		drMap.put(cat, dr);
	}

	@Override
	public Map<Object, Integer> getSizes(int category) {
		if (sizes == null || category != lastCategory) {
			// This creates the sizes map as a by-product
			getUniqValues(category);
		}
		return sizes;
	}

	@Override
	public Map<Object, List<Integer>> getCatMap(int category) {
		if (sizes == null || category != lastCategory) {
			// This creates the sizes map as a by-product
			getUniqValues(category);
		}
		return catMap;
	}

	@Override
	public Map<Object, Map<String,double[]>> getLogGER(int category, double dDRthreshold, double log2FCCutoff) {
		return calculateLogGER(category, null, dDRthreshold, log2FCCutoff);
	}

	@Override
	public Map<String, double[]> getLogGER(int category, Object category1, double dDRthreshold, double log2FCCutoff) {
		return calculateLogGER(category, category1, dDRthreshold, log2FCCutoff).get(category1);
	}

	/**
	 * Compare category values with all of the others.
	 *
	 * @param category1 the category value to compare, or null for each of them
	 */
	private Map<Object, Map<String,double[]>> calculateLogGER(int category, Object category1,
	                                                          double dDRthreshold, double log2FCCutoff) {
		// This also calculates the means, if necessary
		Map<Object, double[]> drs = getDr(category);
		List<Object> keys = new ArrayList<>(means.keySet());
		if (keys.size() < 2)
			throw new IllegalArgumentException("There must be at least two groups of cells to compare");

		MatrixMarket mtx = (MatrixMarket)experiment.getMatrix();
		int[] groups = new int[mtx.getNCols()];
		Arrays.fill(groups, -1);
		int cells = 0;
		for (int group = 0; group < keys.size(); group++) {
			for (int col: catMap.get(keys.get(group)))
				groups[col] = group;
			cells += sizes.get(keys.get(group));
		}
		int totalCells = cells;

		// Calculate the fold changes, and find the genes to test
		int[] geneIndices = getGeneIndices();
		double[][] logFC = new double[keys.size()][];
		boolean[][] tested = new boolean[keys.size()][];
		IntStream.range(0, keys.size()).parallel().forEach(group -> {
			Object key = keys.get(group);
			if (category1 != null && !category1.equals(key)) return;

			// Get the mean of all of the other cells
			double[] otherMean = new double[geneRows];
			for (Object other: keys) {
				if (other.equals(key)) continue;
				double[] thisMean = means.get(other);
				int thisSize = sizes.get(other);
				for (int gene = 0; gene < geneRows; gene++)
					otherMean[gene] += thisMean[gene]*thisSize;
			}

			int size = sizes.get(key);
			int otherSize = totalCells-size;
			double[] mean = means.get(key);
			double[] dr = drs.get(key);
			double log2 = Math.log(2.0);
			logFC[group] = new double[geneRows];
			tested[group] = new boolean[geneIndices.length];
			for (int row = 0; row < geneIndices.length; row++) {
				int gene = geneIndices[row];
				if (gene < 0) continue;
				if (dr[gene] < dDRthreshold) {
					logFC[group][gene] = Double.NaN;
					continue;
				}
				logFC[group][gene] = calcLogFC(mean[gene], size, otherMean[gene]/otherSize, otherSize)/log2;
				tested[group][row] = Math.abs(logFC[group][gene]) > log2FCCutoff;
			}
		});

		double[][] rowPValues = new RankSumTest(mtx.getColumnStarts(), mtx.getRowIndices(), mtx.getValues(),
		                                        groups, keys.size()).test(tested, geneIndices.length);

		Map<Object, Map<String,double[]>> logGER = new HashMap<>();
		for (int group = 0; group < keys.size(); group++) {
			if (logFC[group] == null) continue;
			double[] pValue = new double[geneRows];
			for (int row = 0; row < geneIndices.length; row++)
				if (geneIndices[row] >= 0) pValue[geneIndices[row]] = rowPValues[group][row];
			Map<String, double[]> returnMap = new HashMap<>();
			returnMap.put("logFC", logFC[group]);
			returnMap.put("pValue", pValue);
			logGER.put(keys.get(group), returnMap);
		}
		return logGER;
	}

	@Override
	public double[] getLogGER(int category, Object category1, Object category2,
	                          double dDRthreshold, double log2FCCutoff) {
		if (means == null || category != lastCategory)
			getMeans(category);

		updateMatrixInfo();

		double[] logFC = new double[geneRows];
		double[] catMean = means.get(category1);
		double[] otherMean = means.get(category2);
		double[] thisDr = drMap.get(category1);
		int cat1Size = sizes.get(category1);
		int cat2Size = sizes.get(category2);

		double log2 = Math.log(2.0);

		// Calculate the log2 fold change
		for (int row = 0; row < geneRows; row++) {
			if (thisDr[row] < dDRthreshold)
				continue;

			logFC[row] = calcLogFC(catMean[row], cat1Size, otherMean[row]/cat2Size, cat2Size)/log2;

			if (Math.abs(logFC[row]) <= log2FCCutoff)
				logFC[row] = Double.NaN;
		}
		return logFC;
	}

	/**
	 * Write this category as a tab-delimited file.
	 *
	 * @param file the file to write
	 * @throws IOException if the file can't be written
	 */
	public void saveFile(File file) throws IOException {
		CSVWriter.writeCSV(file, this, "\t");
	}

	/**
	 * Natural log of the ratio of two means.  If either mean is zero it is replaced
	 * by one over the size of its group, so the ratio stays finite.
	 */
	double calcLogFC(double mean1, int size1, double mean2, int size2) {
		if (mean1 != 0.0 && mean2 != 0.0)
			return Math.log(mean1/mean2);

		if (mean2 == 0.0) {
			return Math.log(mean1/(1.0/size2));
		}
		return Math.log((1.0/size1)/mean2);
	}

	/**
	 * Build the map of category value to cell indices (and the sizes map) for a category row.
	 * Note this returns an array of indices in the *experiment* matrix,
	 * not in the category matrix.  This makes it much easier later on
	 * to use this.  Cells in the experiment that do not appear in the category
	 * are collected under {@link Category#UNUSED_CAT}.
	 *
	 * @param row the category row
	 * @return the number of unique category values
	 */
	protected int getUniqValues(int row) {
		// We'll use the column names to map to the experiment matrix
		Matrix mtx = experiment.getMatrix();
		HashMap<String, Integer> colLabelMap = new HashMap<>();
		List<String[]> colLabels = mtx.getColLabels();
		int tpmHeaderCols = 1;
		for (int colIndex = tpmHeaderCols; colIndex < colLabels.size(); colIndex++) {
			// Note that we're basing the uniqueness off of the first value
			colLabelMap.put(colLabels.get(colIndex)[0], colIndex);
		}

		catMap = new HashMap<>();
		sizes = new HashMap<>();

		// Some categories include the header in nCols and others don't, so use the labels instead
		List<String[]> categoryLabels = getColLabels();
		for (int col = hdrCols; col < categoryLabels.size(); col++) {
			if (categoryLabels.get(col) == null) continue;
			// Get the corresponding mtx column first
			int mtxCol = mapColumn(col, tpmHeaderCols, colLabelMap);
			if (mtxCol < 0) continue;
			Object v = getValue(row, col-hdrCols);
			if (v != null && v.toString().length() == 0) {
				v = "Unspecified";
			}
			if (!catMap.containsKey(v)) {
				catMap.put(v, new ArrayList<>());
				sizes.put(v, 0);
			}
			catMap.get(v).add(mtxCol-tpmHeaderCols);
			sizes.put(v, sizes.get(v)+1);
		}

		if (colLabelMap.size() > 0) {
			// OK, now, any keys available in colLabelMap are unused.  Create a new category for them
			catMap.put(UNUSED_CAT, new ArrayList<>());
			sizes.put(UNUSED_CAT, 0);
			for (String key: colLabelMap.keySet()) {
				catMap.get(UNUSED_CAT).add(colLabelMap.get(key)-tpmHeaderCols);
				sizes.put(UNUSED_CAT, sizes.get(UNUSED_CAT)+1);
			}
		}

		return catMap.keySet().size();
	}

	/**
	 * Find the experiment matrix column for a category column, matching on the
	 * column label.  Each matched label is removed from {@code colLabelMap} so that
	 * what is left over are the unused cells.
	 *
	 * @return the experiment column, or -1 if the label isn't in the experiment
	 */
	private int mapColumn(int col, int tpmHeaders, Map<String, Integer> colLabelMap) {
		String lbl = getColumnLabel(col);
		if (colLabelMap.get(lbl) == null) {
			System.out.println("Can't find column label: "+lbl);
			return -1;
		}
		int mtxCol =  colLabelMap.get(lbl);
		colLabelMap.remove(lbl);
		return mtxCol;
	}

	protected int[][] getIntegerMatrix(boolean transpose) {
		if (transpose)
			return new int[nCols][nRows];
		else
			return new int[nRows][nCols];
	}

	protected String[][] getStringMatrix(boolean transpose) {
		if (transpose)
			return new String[nCols][nRows];
		else
			return new String[nRows][nCols];
	}

	/**
	 * Refresh the set of control rows and the number of gene rows from the experiment matrix.
	 */
	protected void updateMatrixInfo() {
		if (experiment.getMatrix() == null) return;
		excludeRows = ((MatrixMarket)experiment.getMatrix()).findControls();
		geneRows = experiment.getMatrix().getNRows() - excludeRows.cardinality();
	}
}
