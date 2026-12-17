package edu.ucsf.rbvi.scNetViz.internal.sources.file.readers;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import edu.ucsf.rbvi.scNetViz.internal.model.MatrixMarket;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;

/**
 * Expression data that was read from a file: a sparse matrix with a row for each gene and a column for each cell.
 */
public class ExpressionData {
	/** The type of the features that are genes, in files from 10x Genomics */
	private static final String GENE_EXPRESSION = "Gene Expression";

	int nGenes;
	/** Where each cell starts in the next two arrays, followed by the total */
	int[] starts;
	int[] genes;
	double[] values;
	/** The labels for each gene, with the one to use at index 1 */
	List<String[]> geneTable;
	/** The label of each cell */
	List<String[]> cellTable;
	/** The name of each grouping of the cells, and the group that each one is in */
	final Map<String, String[]> annotations = new LinkedHashMap<>();

	public List<String[]> getGeneTable() { return geneTable; }
	public List<String[]> getCellTable() { return cellTable; }
	public Map<String, String[]> getAnnotations() { return annotations; }

	/** Remove characters that have a meaning in the files that we save, or in the plots */
	private static void clean(String[] labels) {
		for (int i = 0; i < labels.length; i++)
			labels[i] = labels[i].replaceAll("[\\t\\r\\n\"\\\\]", " ").trim();
	}

	public MatrixMarket createMatrix(ScNVManager manager, String name) {
		geneTable.forEach(ExpressionData::clean);
		cellTable.forEach(ExpressionData::clean);
		annotations.values().forEach(ExpressionData::clean);
		return MatrixMarket.create(manager, name, nGenes, starts, genes, values, geneTable, cellTable);
	}

	/**
	 * Switch between having the values for each cell together, and the values for each gene.
	 *
	 * @param nTo the number of genes (or cells), which the values will be grouped by
	 * @param starts where each cell (or gene) starts in the other arrays, followed by the total
	 * @param indices the gene (or cell) for each value
	 * @param newIndices set to the cell (or gene) for each value
	 * @param newValues set to the values in the new order
	 * @return where each gene (or cell) starts in the new arrays, followed by the total
	 */
	static int[] transpose(int nTo, int[] starts, int[] indices, double[] values, int[] newIndices, double[] newValues) {
		int count = starts[starts.length-1];
		int[] newStarts = new int[nTo+1];
		for (int i = 0; i < count; i++) newStarts[indices[i]+1]++;
		for (int i = 0; i < nTo; i++) newStarts[i+1] += newStarts[i];
		int[] next = Arrays.copyOf(newStarts, nTo);
		for (int from = 0; from < starts.length-1; from++) {
			for (int i = starts[from]; i < starts[from+1]; i++) {
				int position = next[indices[i]]++;
				newIndices[position] = from;
				newValues[position] = values[i];
			}
		}
		return newStarts;
	}

	/** Remove zeros, and missing values */
	void removeZeros() {
		int count = 0;
		int start = 0;
		for (int cell = 0; cell < starts.length-1; cell++) {
			int end = starts[cell+1];
			for (int i = start; i < end; i++) {
				if (values[i] == 0.0 || Double.isNaN(values[i])) continue;
				genes[count] = genes[i];
				values[count++] = values[i];
			}
			start = end;
			starts[cell+1] = count;
		}
		if (count < values.length) {
			genes = Arrays.copyOf(genes, count);
			values = Arrays.copyOf(values, count);
		}
	}

	/** @return true if these are all whole numbers, and none of them are negative */
	boolean isCounts() {
		for (double value: values)
			if (value < 0.0 || value != Math.rint(value)) return false;
		return true;
	}

	/** Scale the values so that each cell has the same total */
	void normalize(double total) {
		for (int cell = 0; cell < starts.length-1; cell++) {
			double sum = 0.0;
			for (int i = starts[cell]; i < starts[cell+1]; i++) sum += values[i];
			if (sum <= 0.0) continue;
			for (int i = starts[cell]; i < starts[cell+1]; i++) values[i] *= total/sum;
		}
	}

	/** Remove cells that don't have any values, such as empty droplets */
	void removeEmptyCells() {
		int count = 0;
		int[] newStarts = new int[starts.length];
		List<String[]> newTable = new ArrayList<>();
		for (int cell = 0; cell < starts.length-1; cell++) {
			if (starts[cell+1] == starts[cell]) continue;
			newStarts[++count] = starts[cell+1];
			newTable.add(cellTable.get(cell));
		}
		starts = Arrays.copyOf(newStarts, count+1);
		cellTable = newTable;
	}

	/** Remove antibodies and other features that aren't genes */
	void removeOtherFeatures(String[] types) {
		boolean[] keep = getGenes(types);
		if (keep == null) return;
		int[] newGenes = new int[nGenes];
		List<String[]> newTable = new ArrayList<>();
		for (int gene = 0; gene < nGenes; gene++) {
			newGenes[gene] = keep[gene] ? newTable.size() : 0;
			if (keep[gene]) newTable.add(geneTable.get(gene));
		}
		for (int i = 0; i < values.length; i++) {
			if (!keep[genes[i]]) values[i] = 0.0;
			genes[i] = newGenes[genes[i]];
		}
		removeZeros();
		geneTable = newTable;
		nGenes = newTable.size();
	}

	/** @return which of the features are genes, or null if all (or none) of them are */
	private static boolean[] getGenes(String[] types) {
		boolean[] result = new boolean[types.length];
		int count = 0;
		for (int i = 0; i < types.length; i++) {
			result[i] = types[i].equals(GENE_EXPRESSION);
			if (result[i]) count++;
		}
		return count == 0 || count == types.length ? null : result;
	}

	/**
	 * Clean up a matrix that was read from 10x Genomics' Matrix Market files, the same as for their HDF5 files.
	 *
	 * @param matrix the matrix
	 * @param types the type of each feature, or null if the file doesn't have them
	 */
	public static ExpressionData from10x(MatrixMarket matrix, List<String[]> geneTable, List<String[]> cellTable,
	                                     String[] types) {
		ExpressionData data = new ExpressionData();
		data.nGenes = matrix.getNRows();
		data.starts = matrix.getColumnStarts();
		data.genes = matrix.getRowIndices();
		data.values = matrix.getValues();
		data.geneTable = geneTable;
		data.cellTable = cellTable;
		if (types != null) data.removeOtherFeatures(types);
		data.removeZeros();
		data.removeEmptyCells();
		return data;
	}
}
