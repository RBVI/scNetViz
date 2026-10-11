package edu.ucsf.rbvi.scNetViz.internal.api;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.Callable;
import java.util.concurrent.Executors;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Future;

import org.hipparchus.stat.inference.MannWhitneyUTest;
import org.hipparchus.stat.ranking.NaNStrategy;
import org.hipparchus.stat.ranking.TiesStrategy;

import edu.ucsf.rbvi.scNetViz.internal.api.Category;
import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.api.DoubleMatrix;
import edu.ucsf.rbvi.scNetViz.internal.api.IntegerMatrix;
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
 * cached values; the per-value work is spread over a thread pool.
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

		Matrix mtx = experiment.getMatrix();
		DoubleMatrix dMat = null;
		IntegerMatrix iMat = null;
		if (mtx instanceof DoubleMatrix) {
			dMat = (DoubleMatrix)mtx;
		} else if (mtx instanceof IntegerMatrix) {
			iMat = (IntegerMatrix)mtx;
		}

		int [] totalCount = new int[geneRows];
		Arrays.fill(totalCount, 0);

		ExecutorService threadPool = Executors.newFixedThreadPool(Runtime.getRuntime().availableProcessors()-1);
		List<Callable<Map<Object,Map<String, Object>>>> processes = new ArrayList<>();
		for (Object key: catMap.keySet()) {
			// Skip over the unused categories -- they probably didn't pass QC
			if (key.toString().equals(Category.UNUSED_CAT))
				continue;

			processes.add(new GetMeans(key, dMat, iMat, mtx.getNRows(), totalCount));
		}

		try {
			List<Future<Map<Object, Map<String, Object>>>> futures = threadPool.invokeAll(processes);
			for (Future<Map<Object, Map<String, Object>>> future: futures) {
				Map<Object, Map<String, Object>> meansMap = future.get();
				for (Object key: meansMap.keySet()) {
					means.put(key, (double[])meansMap.get(key).get("mean"));
					countMap.put(key, (int[])meansMap.get(key).get("count"));
					mtdcMap.put(key, (double[])meansMap.get(key).get("mtdc"));
				}
			}
		} catch (Exception e) {
			e.printStackTrace();
		}

		countMap.put("Total", totalCount); // Remember the total counts for each gene
		lastCategory = category;
		return means;
	}

	/**
	 * Calculate the per-gene statistics for the cells that have one category value.
	 * Control rows (spike-ins) are skipped.
	 *
	 * @param key the category value
	 * @param dMat the experiment matrix if it holds doubles, otherwise null
	 * @param iMat the experiment matrix if it holds integers, otherwise null
	 * @param rowCount the number of rows in the experiment matrix
	 * @param totalCount running per-gene detection counts across all categories; updated in place
	 * @return a map with "mean", "count", and "mtdc" arrays
	 */
	public Map<String, Object> calculateMeans(Object key, DoubleMatrix dMat, IntegerMatrix iMat,
	                                          int rowCount, int[] totalCount) {
		List<Integer> arrays = catMap.get(key);
		double[] catMean = new double[geneRows];
		int[] catCount = new int[geneRows];
		double[] catMTDC = new double[geneRows];

		int rowNumber = 0;
		for (int row = 0; row < rowCount; row++) {
			if (excludeRows.get(row))
				continue;

			double mean = 0.0;
			int foundCount = 0;
			for (Integer col: arrays) {
				double v = 0.0;
				if (dMat != null) {
					v = dMat.getDoubleValue(row, col);
				} else if (iMat != null) {
					v = (double)iMat.getIntegerValue(row, col);
				}
				if (!Double.isNaN(v)) {
					mean += v;
					foundCount++;
				}
			}
			catMean[rowNumber] = mean/(double)arrays.size();
			catCount[rowNumber] = foundCount;
			synchronized (totalCount) {
				totalCount[rowNumber] += foundCount;
			}
			catMTDC[rowNumber] = mean/(double)foundCount;
			rowNumber++;
		}

		Map<String, Object> returnMap = new HashMap<>();
		returnMap.put("mean", catMean);
		returnMap.put("count", catCount);
		returnMap.put("mtdc", catMTDC);
		return returnMap;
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
		if (means == null || category != lastCategory)
			getMeans(category);

		Map<Object, Map<String,double[]>> logGER = new HashMap<>();
		ExecutorService threadPool = Executors.newFixedThreadPool(Runtime.getRuntime().availableProcessors()-1);
		List<Callable <Map <Object, Map <String, double[]>>>> processes = new ArrayList<>();
		for (Object cat: means.keySet()) {
			processes.add(new GetLogGER(category, cat, dDRthreshold, log2FCCutoff));
		}

		try {
			List<Future<Map<Object, Map<String, double[]>>>> futures = threadPool.invokeAll(processes);
			for (Future<Map<Object, Map<String, double[]>>> future: futures) {
				Map<Object, Map<String, double[]>> ger = future.get();
				for (Object key: ger.keySet())
					logGER.put(key, ger.get(key));
			}
		} catch (Exception e) {}

		return logGER;

	}

	@Override
	public Map<String, double[]> getLogGER(int category, Object category1, double dDRthreshold, double log2FCCutoff) {
		if (means == null || category != lastCategory)
			getMeans(category);

		updateMatrixInfo();

		double[] logFC = new double[geneRows];
		double[] catMean = means.get(category1);
		double[] otherMean = new double[geneRows];
		double[] pValue = new double[geneRows];
		int[] thisCount = countMap.get(category1);
		int cat1Size = sizes.get(category1);
		int otherSize = 0;

		List<Integer> cat1Columns = catMap.get(category1);
		List<Integer> otherCatColumns = new ArrayList<>();

		MannWhitneyUTest mwTest = new MannWhitneyUTest(NaNStrategy.MINIMAL, TiesStrategy.AVERAGE);

		for (Object cat2: means.keySet()) {
			if (category1.equals(cat2))
				continue;

			otherCatColumns.addAll(catMap.get(cat2));

			int thisSize = sizes.get(cat2);
			double[] thisMean = means.get(cat2);
			int[] cat2Counts = countMap.get(cat2);
			otherSize += thisSize;

			// Calculate the mean of all other values
			for (int row = 0; row < geneRows; row++) {
				otherMean[row] += thisMean[row]*thisSize;
			}
		}

		// Now calculate our actual dr

		// System.out.println("cat1Columns.length = "+cat1Columns.size()+", otherCatColumns.length = "+otherCatColumns.size()+
		//                    " Matrix columns = "+experiment.getMatrix().getNCols());

		double log2 = Math.log(2.0);

		// Calculate the log2 fold change
		double[] dr = drMap.get(category1);
		for (int row = 0; row < geneRows; row++) {
			if (dr[row] < dDRthreshold) {
				logFC[row] = Double.NaN;
				pValue[row] = Double.NaN;
				continue;
			}

			logFC[row] = calcLogFC(catMean[row], cat1Size, otherMean[row]/otherSize, otherSize)/log2;

			// Calculate the MannWhitneyUTest
			if (Math.abs(logFC[row]) > log2FCCutoff)
				pValue[row] = mannWhitney(mwTest, row, cat1Columns, otherCatColumns);
			else
				pValue[row] = Double.NaN;
		}
		Map<String, double[]> returnMap = new HashMap<>();
		returnMap.put("logFC", logFC);
		returnMap.put("pValue", pValue);
		return returnMap;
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
		int colIndex = 0;
		for (String[] str: colLabels) {
			colLabelMap.put(str[0], colIndex);  // Note that we're basing the uniqueness off of the first value
			colIndex++;
		}

		catMap = new HashMap<>();
		sizes = new HashMap<>();

		int tpmHeaderCols = 1;

		for (int col = hdrCols; col < nCols; col++) {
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
			catMap.get(v).add(mtxCol-1);
			sizes.put(v, sizes.get(v)+1);
		}

		if (colLabelMap.size() > 0) {
			// OK, now, any keys available in colLabelMap are unused.  Create a new category for them
			catMap.put(UNUSED_CAT, new ArrayList<>());
			sizes.put(UNUSED_CAT, 0);
			for (String key: colLabelMap.keySet()) {
				catMap.get(UNUSED_CAT).add(colLabelMap.get(key));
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

	/**
	 * Run a Mann-Whitney U test for one gene between two groups of cells.
	 *
	 * @param test the test instance to use
	 * @param row the gene (row) in the experiment matrix
	 * @param category1 experiment columns of the first group
	 * @param category2 experiment columns of the second group
	 * @return the p-value
	 */
	protected double mannWhitney(MannWhitneyUTest test, int row, List<Integer> category1,
	                             List<Integer> category2) {
		int assays = experiment.getMatrix().getNCols();

		double[] x = new double[category1.size()];
		double[] y = new double[category2.size()];

		Matrix mtx = experiment.getMatrix();
		DoubleMatrix dMat = null;
		IntegerMatrix iMat = null;
		if (mtx instanceof DoubleMatrix) {
			dMat = (DoubleMatrix)mtx;
		} else if (mtx instanceof IntegerMatrix) {
			iMat = (IntegerMatrix)mtx;
		}

		int index = 0;
		for (Integer col: category1) {
			double v = 0.0;
			if (dMat != null) {
				v = dMat.getDoubleValue(row, col);
			} else if (iMat != null) {
				v = (double)iMat.getIntegerValue(row, col);
			}
			x[index++] = v;
		}

		index = 0;
		for (Integer col: category2) {
			double v = 0.0;
			if (dMat != null) {
				v = dMat.getDoubleValue(row, col);
			} else if (iMat != null) {
				v = (double)iMat.getIntegerValue(row, col);
			}
			y[index++] = v;
		}

		double pValue = test.mannWhitneyUTest(x, y);
		return pValue;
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

	/**
	 * Callable that computes {@link #calculateMeans} for one category value.
	 */
	class GetMeans implements Callable <Map <Object, Map <String, Object>>> {
		Object cat;
		IntegerMatrix iMat;
		DoubleMatrix dMat;
		int rowCount;
		int[] totalCount;

		public GetMeans(Object cat, DoubleMatrix dMat, IntegerMatrix iMat, int rowCount, int[] totalCount) {
			this.cat = cat;
			this.dMat = dMat;
			this.iMat = iMat;
			this.rowCount = rowCount;
			this.totalCount = totalCount;
		}

		public Map <Object, Map <String, Object>> call() {
			Map<Object, Map<String, Object>> returnMap = new HashMap<>();;
			returnMap.put(cat, calculateMeans(cat, dMat, iMat, rowCount, totalCount));
			return returnMap;
		}
	}

	/**
	 * Callable that computes the one-vs-rest logGER for one category value.
	 */
	class GetLogGER implements Callable <Map <Object, Map <String, double[]>>> {
		int category;
		Object cat;
		double dDRthreshold;
		double log2FCCutoff;
		public GetLogGER(int category, Object cat, double dDRthreshold, double log2FCCutoff) {
			this.category = category;
			this.cat = cat;
			this.dDRthreshold = dDRthreshold;
			this.log2FCCutoff = log2FCCutoff;
		}

		public Map <Object, Map <String, double[]>> call() {
			Map<Object, Map<String, double[]>> returnMap = new HashMap<>();;
			try {
			returnMap.put(cat, getLogGER(category, cat, dDRthreshold, log2FCCutoff));
			} catch (Exception e) { e.printStackTrace(); }
			return returnMap;
		}
	}

}
