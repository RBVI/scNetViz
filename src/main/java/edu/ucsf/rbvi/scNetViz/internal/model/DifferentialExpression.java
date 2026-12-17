package edu.ucsf.rbvi.scNetViz.internal.model;

import java.io.File;
import java.io.IOException;
import java.util.Arrays;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.json.simple.JSONObject;

import edu.ucsf.rbvi.scNetViz.internal.api.Category;
import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.api.DoubleMatrix;
import edu.ucsf.rbvi.scNetViz.internal.api.Matrix;
import edu.ucsf.rbvi.scNetViz.internal.api.MyDouble;
import edu.ucsf.rbvi.scNetViz.internal.api.PercentDouble;
import edu.ucsf.rbvi.scNetViz.internal.api.PValueDouble;
import edu.ucsf.rbvi.scNetViz.internal.utils.CSVReader;
import edu.ucsf.rbvi.scNetViz.internal.utils.CSVWriter;
import edu.ucsf.rbvi.scNetViz.internal.utils.MatrixUtils;
import edu.ucsf.rbvi.scNetViz.internal.view.SortableTableModel;

/**
 * Differential expression results for one category row of an experiment.
 * <p>
 * Approach to calculating differential expression:
 * <ol>
 * <li>Filter all genes to remove all genes that don't have at least a 10% dDR
 * (difference in detection rate).</li>
 * <li>Calculate the differential expression between each gene in each cluster and every other cluster.
 * This is done by testing for differential gene expression for all genes above the dDR threshold in
 * every combination of clusters, then finding genes that have a positive gene expression ratio and
 * pass FDR threshold (default FDR &lt; 1%) for a cluster in every comparison.</li>
 * <li>Calculate the differential expression between genes in each cluster and /all/ other clusters.
 * This is the value that will be reported as the logGER.</li>
 * </ol>
 * The result is a matrix with one row per gene and six columns per category
 * value: mean (MTC), detection rate (Min.pct), mean of detected values (MDTC),
 * log2 fold change, p-value (Mann-Whitney U) and FDR (Benjamini-Hochberg).
 */
public class DifferentialExpression extends SimpleMatrix implements DoubleMatrix {
	final Category category;
	final Experiment experiment;
	int categoryRow;
	double dDRCutoff;
	double log2FCCutoff;
	Map<Object, Map<String, double[]>> logGERMap = null;
	final double[][] matrix;

	Map<String, Integer> colLabelCache = null;
	Map<String, Integer> rowLabelCache = null;

	SortableTableModel tableModel = null;

	int nGenes;
	int nCategories;

	/**
	 * Re-create differential expression results that were saved in a session.
	 *
	 * @param manager the scNetViz manager
	 * @param experiment the experiment the results belong to
	 * @param json the JSON written by {@link #toJSON}
	 * @param file the saved results table
	 */
	public DifferentialExpression(final ScNVManager manager, final Experiment experiment,
	                              JSONObject json, File file) {
		super(manager);
		this.experiment = experiment;

		String catName = (String)json.get("category");
		Category catTemp = null;
		for (Category cat: experiment.getCategories()) {
			if (cat.toString().equals(catName)) {
				catTemp = cat;
				break;
			}
		}
		this.category = catTemp;
		if (json.get("row") instanceof Number)
			this.categoryRow = ((Number)json.get("row")).intValue();
		if (json.get("ddrCutoff") instanceof Number)
			this.dDRCutoff = ((Number)json.get("ddrCutoff")).doubleValue();
		if (json.get("log2FCCutoff") instanceof Number)
			this.log2FCCutoff = ((Number)json.get("log2FCCutoff")).doubleValue();

		List<String[]> matrixLines = null;
		try {
			matrixLines = CSVReader.readCSV(null, file);
		} catch (Exception e) {
			throw new RuntimeException(e);
		}

		super.nCols = matrixLines.get(0).length-1;
		super.setColLabels(Arrays.asList(matrixLines.get(0)),0);
		super.nRows = matrixLines.size()-1;
		matrix = new double[nRows][nCols];
		List<String> rowLabels = new ArrayList<>();
		for (int row = 1; row < matrixLines.size(); row++) {
			String[] line = matrixLines.get(row);
			rowLabels.add(line[0]);
			for (int col = 1; col < line.length; col++) {
				try {
					if (line[col].length() == 0)
						matrix[row-1][col-1] = Double.NaN;
					else
						matrix[row-1][col-1] = Double.parseDouble(line[col]);
				} catch (NumberFormatException nfe) {
					throw new RuntimeException("Unable to read line: "+line[col]);
				}
			}
		}
		super.setRowLabels(rowLabels, 0);

		// Now, built our logGERMap
		logGERMap = new HashMap<>();
		for (Object cat: category.getMeans(categoryRow).keySet()) {
			double[] logGer = new double[nRows];
			double[] pValue = new double[nRows];
			double[] FDR = new double[nRows];

			int gerColumn = getColumn(cat, "log2FC");
			int pVColumn = getColumn(cat, "pValue");
			int fdrColumn = getColumn(cat, "FDR");

			for (int row = 0; row < nRows; row++) {
				logGer[row] = getDoubleValue(row, gerColumn-1);
				pValue[row] = getDoubleValue(row, pVColumn-1);
				FDR[row] = getDoubleValue(row, fdrColumn-1);
			}

			HashMap<String, double[]> logCatMap = new HashMap<>();
			logCatMap.put("logFC", logGer);
			logCatMap.put("pValue", pValue);
			logCatMap.put("FDR", FDR);
			logGERMap.put(cat, logCatMap);

		}
	}

	/**
	 * Calculate differential expression for a category row.
	 *
	 * @param manager the scNetViz manager
	 * @param category the category whose values define the groups of cells
	 * @param categoryRow the category row to use
	 * @param dDRCutoff minimum detection rate for a gene to be tested
	 * @param log2FCCutoff minimum absolute log2 fold change for a gene to be tested
	 */
	public DifferentialExpression(final ScNVManager manager, final Category category, int categoryRow,
	                              double dDRCutoff, double log2FCCutoff) {
		super(manager);
		this.category = category;
		this.categoryRow = categoryRow;
		this.dDRCutoff = dDRCutoff;
		this.log2FCCutoff = log2FCCutoff;
		this.experiment = category.getExperiment();
		Matrix mtx = experiment.getMatrix();
		super.nRows = experiment.getMatrix().getNRows();
		if (mtx instanceof MatrixMarket) {
			super.nRows = super.nRows - ((MatrixMarket)mtx).findControls().cardinality();
		}

		long start = System.currentTimeMillis();

		Map<Object, double[]> means = category.getMeans(categoryRow);
		System.out.println("getMeans took "+(System.currentTimeMillis()-start));
		long mid = System.currentTimeMillis();
		Map<Object, double[]> drMap = category.getDr(categoryRow);
		System.out.println("getDr took "+(System.currentTimeMillis()-mid));
		mid = System.currentTimeMillis();
		Map<Object, double[]> mtdcMap = category.getMTDC(categoryRow);
		System.out.println("mtdcMap took "+(System.currentTimeMillis()-mid));

		mid = System.currentTimeMillis();
		logGERMap = category.getLogGER(categoryRow, dDRCutoff-.001, log2FCCutoff);
		System.out.println("getLogGER took "+(System.currentTimeMillis()-mid));
		super.nCols = means.keySet().size()*6; // 6 columns for each category/cluster
		if (means.containsKey(Category.UNUSED_CAT))
			super.nCols = super.nCols - 6;  // We don't want to show the "unused" category

		List<String> labels = new ArrayList<String>(nRows);
		for (int row = 0; row < mtx.getNRows(); row++) {
			if (mtx instanceof MatrixMarket && ((MatrixMarket)mtx).isControl(row))
				continue;
			labels.add(mtx.getRowLabels().get(row)[0]);
		}
		setRowLabels(labels, 0);

		// Get the column headers
		List<String> colHeaders = new ArrayList<>();
		colHeaders.add("Gene");
		for (Object cat: means.keySet()) {
			if (cat.equals(Category.UNUSED_CAT))
				continue;
			colHeaders.add(category.mkLabel(cat)+" MTC");
			colHeaders.add(category.mkLabel(cat)+" Min.pct");
			colHeaders.add(category.mkLabel(cat)+" MDTC");
			colHeaders.add(category.mkLabel(cat)+" log2FC");
			colHeaders.add(category.mkLabel(cat)+" pValue");
			colHeaders.add(category.mkLabel(cat)+" FDR");
		}
		setColLabels(colHeaders, 0);

		// Initialize the matrix
		matrix = new double[nRows][nCols];
		int col = 0;
		for (Object cat: means.keySet()) {
			if (cat.equals(Category.UNUSED_CAT))
				continue;

			double[] mean = means.get(cat);
			double[] drs = drMap.get(cat);
			double[] mtdc = mtdcMap.get(cat);
			double[] logGER = logGERMap.get(cat).get("logFC");
			double[] pValue = logGERMap.get(cat).get("pValue");
			double[] FDR = adjustPValues(pValue);
			logGERMap.get(cat).put("FDR", FDR);

			for (int row = 0; row < nRows; row++) {
				matrix[row][col] = mean[row];
				matrix[row][col+1] = drs[row];
				matrix[row][col+2] = mtdc[row];
				matrix[row][col+3] = logGER[row];
				matrix[row][col+4] = pValue[row];
				matrix[row][col+5] = FDR[row];
			}
			col += 6;
		}
		System.out.println("Total time: "+(System.currentTimeMillis()-start));
	}

	public Experiment getExperiment() { return experiment; }

	public int getCategoryRow() { return categoryRow; }
	public Category getCategory() { return category; }

	public SortableTableModel getTableModel() {
		if (tableModel == null) {
			tableModel = new DiffExpTableModel(this, category, categoryRow);
		}
		return tableModel;
	}

	public String toJSON() {
		StringBuilder builder = new StringBuilder();
		builder.append("{");
		builder.append("\"category\": \""+category.toString()+"\",");
		builder.append("\"row\": "+categoryRow+",");
		builder.append("\"ddrCutoff\": "+dDRCutoff+",");
		builder.append("\"log2FCCutoff\": "+log2FCCutoff+"}");
		return builder.toString();
	}

	public List<String> getRowLabels(int lbl) {
		return super.getRowLabels(lbl);
	}

	public double getLog2FCCutoff() { return log2FCCutoff; }

	public String toString() {
		return "Differential expression for category "+category+" row "+categoryRow;
	}

	public Map<Object,Map<String, double[]>> getLogGERMap() {
		return logGERMap;
	}

	/**
	 * @param cat the category value
	 * @return a map with the "logFC", "pValue", and "FDR" arrays for that value
	 */
	public Map<String, double[]> getLogGERMap(Object cat) {
		return logGERMap.get(cat);
	}

	/**
	 * @param cat the category value
	 * @param positiveOnly if true, negative fold changes are returned as NaN
	 * @return the log2 fold change for each gene, or null if there are no results for {@code cat}
	 */
	public double[] getLogGER(Object cat, boolean positiveOnly) {
		if (logGERMap.containsKey(cat)) {
			double[] allGER = logGERMap.get(cat).get("logFC");

			if (positiveOnly) {
				double[] posGER = Arrays.copyOf(allGER, allGER.length);
				for (int i = 0; i < posGER.length; i++) {
					if (!Double.isNaN(posGER[i]) && posGER[i] < 0.0)
						posGER[i] = Double.NaN;
				}
				return posGER;
			} else {
				return allGER;
			}
		}
		return null;
	}

	public double[] getLogGER(Object cat) {
		if (logGERMap.containsKey(cat))
			return logGERMap.get(cat).get("logFC");
		return null;
	}

	public List<String> getMarkerGenes(Object cat, double ddRCutoff, double log2FCCutoff, int minCells) {
		return null;
	}

	/**
	 * Find the genes that pass the FDR and fold change cutoffs for one category value.
	 *
	 * @param cat the category value
	 * @param fdrCutoff maximum FDR
	 * @param log2FCCutoff minimum log2 fold change (absolute value unless positiveOnly)
	 * @param nGenes unused
	 * @param positiveOnly only consider positive fold changes
	 * @param maxGenes the maximum number of genes to return
	 * @param geneList filled in with the passing genes, sorted by decreasing fold change
	 * @return the fold changes for the genes in {@code geneList}
	 */
	public double[] getGeneList(Object cat, double fdrCutoff, double log2FCCutoff, int nGenes,
                                  boolean positiveOnly, int maxGenes, final List<String> geneList) {
		double[] logGER = logGERMap.get(cat).get("logFC");
		double[] fdr = logGERMap.get(cat).get("FDR");
		//
		// System.out.println("getGeneList: nGenes = "+nGenes+", maxGenes = "+maxGenes+", positiveOnly = "+positiveOnly);

		double fc[] = new double[nRows];
		Arrays.fill(fc, Double.NaN);
		int count = 0;

		for (int row = 0; row < nRows; row++) {
			double thisfc = logGER[row];
			if (!positiveOnly)
				thisfc = Math.abs(thisfc);

			if (thisfc > log2FCCutoff && fdr[row] < fdrCutoff) {
				geneList.add(getRowLabel(row));
				fc[count++] = logGER[row];
			}
		}
		if (count > maxGenes) {
			return getTopGenes(geneList, fc, maxGenes);
		} else {
			return getTopGenes(geneList, fc, count);
		}
	}

	public Category getCurrentCategory() {
		return category;
	}

	/**
	 * @return the category values, without the "unused" category
	 */
	public Set<Object> getCategoryValues() {
		// Make sure we exclude our "unused" category
		if (category.getMeans(categoryRow).containsKey(Category.UNUSED_CAT)) {
			Set<Object> set = new HashSet<>(category.getMeans(categoryRow).keySet());
			set.remove(Category.UNUSED_CAT);
			return set;
		}
		return category.getMeans(categoryRow).keySet();
	}

	/**
	 * Write the results as a tab-delimited file.
	 *
	 * @param file the file to write
	 * @throws IOException if the file can't be written
	 */
	public void saveFile(File file) throws IOException {
		CSVWriter.writeCSV(file, this, "\t");
	}

	/**
	 * @return the (1-based) column for a category value and statistic, or -1
	 */
	private int getColumn(Object cat, String lbl) {
		String colName = category.mkLabel(cat)+" "+lbl;
		for (int col = 1; col <= nCols; col++) {
			if (colName.equals(getColumnLabel(col)))
				return col;
		}
		return -1;
	}

	private int countValues(double[] array) {
		int count = 0;
		for (int index = 0; index < array.length; index++) {
			if (!Double.isNaN(array[index]))
				count++;
		}
		return count;
	}

	/**
	 * Sort the genes by decreasing fold change and keep the first {@code nGenes}.
	 * {@code geneList} is replaced by the sorted, truncated list.
	 *
	 * @return the fold changes for the genes kept
	 */
	private double[] getTopGenes(List<String> geneList, double[] fc, int nGenes) {
		// Sort
		Integer[] sortedFC = MatrixUtils.indexSort(fc, fc.length, true);

		double[] returnFC = new double[nGenes];
		List<String> newGeneList = new ArrayList<String>();
		for (int topGene = 0; topGene < nGenes; topGene++) {
			newGeneList.add(geneList.get(sortedFC[sortedFC.length-topGene-1]));
			returnFC[topGene] = fc[sortedFC[sortedFC.length-topGene-1]];
		}
		geneList.clear();
		geneList.addAll(newGeneList);
		return returnFC;
	}

	/**
	 * Calculate the FDR using Benjamini Hochberg.
	 *
	 * @param pValues the p-values; NaN values are ignored
	 * @return the adjusted p-values
	 */
	private double[] adjustPValues(double[] pValues) {
		double[] adjustedPvalues = new double[pValues.length];
		Arrays.fill(adjustedPvalues, Double.NaN);
		int testCount = countValues(pValues);
		Integer[] sortIndex = MatrixUtils.indexSort(pValues, pValues.length);

		for (int i = pValues.length-1; i >=(pValues.length-testCount); i--) {
			int index = sortIndex[i];
			if (i == pValues.length-1) {
				adjustedPvalues[index] = pValues[index];
			} else {
				double unadjustedPvalue = pValues[index];
				int divideByM = i+1-pValues.length+testCount;
				double left = adjustedPvalues[sortIndex[i+1]];
				double right = (testCount / (double) divideByM) * unadjustedPvalue;
				adjustedPvalues[index] = Math.min(left, right);
			}
		}

		return adjustedPvalues;
	}

	@Override
	public String getMatrixType() { return "Simple String Matrix";}

	@Override
	public double getDoubleValue(int row, int column) {
		return matrix[row][column];
	}

	@Override
	public double getDoubleValue(String row, String column) {
		if (colLabelCache == null) {
			colLabelCache = getIndices(getColLabels(columnKey));
		}
		int col = colLabelCache.getOrDefault(column, -1);
		if (rowLabelCache == null) {
			rowLabelCache = getIndices(getRowLabels(rowKey));
		}
		int intRow = rowLabelCache.getOrDefault(row, -1);
		if (col < 0 || intRow < 0) {
			System.out.println("Got negative index for "+row+","+column);
		}
		return getDoubleValue(intRow, col-1);
	}

	/** @return the (first) position of each label */
	private static Map<String, Integer> getIndices(List<String> labels) {
		Map<String, Integer> indices = new HashMap<>();
		for (int i = 0; i < labels.size(); i++) indices.putIfAbsent(labels.get(i), i);
		return indices;
	}

	@Override
	public double[][] getDoubleMatrix(double missingValue) {
		return getDoubleMatrix(missingValue, false);
	}

	@Override
	public double[][] getDoubleMatrix(double missingValue, boolean transpose) {
		return getDoubleMatrix(missingValue, transpose, true);
	}

	// Note: we've already excluded controls
	@Override
	public double[][] getDoubleMatrix(double missingValue, boolean transpose, boolean excludeControls) {
		if (transpose && transposed)
			transpose = false;
		if (!transpose)
			return matrix;

		double[][] newArray;
		if (transpose)
			newArray = new double[nCols][nRows];
		else
			newArray = new double[nRows][nCols];

		for (int row = 0; row < nRows; row++) {
			for (int col = 0; col < nCols; col++) {
				if (transpose)
					newArray[col][row] = matrix[row][col];
				else
					newArray[row][col] = matrix[row][col];
			}
		}
		return newArray;
	}

	@Override
	public Double getValue(int row, int column) {
		double v = getDoubleValue(row, column);
		if (Double.isNaN(v)) return null;
		return v;
	}

	/**
	 * Table model for showing the differential expression results for one category row.
	 */
	public class DiffExpTableModel extends SortableTableModel {
		final DifferentialExpression diffExp;
		final Category category;
		final Experiment experiment;
		int categoryRow;
		String sortedRow;

		DiffExpTableModel(final DifferentialExpression diffexp,
		                  final Category category, int categoryRow) {
			super(1);
			this.category = category;
			this.experiment = category.getExperiment();
			this.categoryRow = categoryRow;
			this.diffExp = diffexp;
		}

		@Override
		public int getColumnCount() { return diffExp.getNCols()+1; }

		@Override
		public String getColumnName(int column) {
			if (columnIndex == null)
				return strip(diffExp.getColumnLabel(column));
			else
				return strip(diffExp.getColumnLabel(columnIndex[column]));
		}

		@Override
		public int getRowCount() {
			return diffExp.getNRows();
		}

		@Override
		public Class<?> getColumnClass(int column) {
			if (column == 0)
				return String.class;

			int col = column%6;
			switch(col) {
				case 1:
				case 3:
				case 4:
					return MyDouble.class;
				case 2:
					return PercentDouble.class;
				case 5:
				case 0:
					return PValueDouble.class;
				default:
					return Double.class;
			}
		}

		@Override
		public Object getValueAt(int row, int column) {
			if (column == 0) {
				return strip(diffExp.getRowLabel(row));
			}

			if (columnIndex != null)
				column = columnIndex[column];

			Double v = diffExp.getValue(row, column-1);
			return v;
		}

		@Override
		public void sortColumns(int row) {
			sortedRow = strip(diffExp.getRowLabel(row));
			super.sortColumns(row);
		}

		@Override
		public int getSelectedRow() { return category.getSelectedRow(); }

		@Override
		public void setSelectedRow(int selectedRow) { category.setSelectedRow(selectedRow); }

		public String strip(String str) {
			return str.replaceAll("^\"|\"$", "");
		}
	}

}
