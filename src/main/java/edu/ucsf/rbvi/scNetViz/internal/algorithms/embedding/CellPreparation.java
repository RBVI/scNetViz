package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import java.util.Arrays;
import java.util.BitSet;
import java.util.function.Consumer;

/**
 * Prepares an expression matrix for an embedding: leaves out cells and genes without enough data, normalizes
 * the values, finds the variable genes (like the original Seurat method), and then uses principal component
 * analysis.  The data stays sparse until it has been reduced to a few dimensions.
 */
public class CellPreparation {
	private static final double SCALE_FACTOR = 10000;
	// Genes must have a mean (in log space) between these, and a dispersion at least this
	// many standard deviations above other genes with a similar mean
	private static final double MIN_MEAN = 0.0125;
	private static final double MAX_MEAN = 3;
	private static final double MIN_DISPERSION = 0.5;
	private static final int BINS = 20;
	/** Use all of the genes if there aren't more than this */
	private static final int MAX_PANEL_GENES = 2000;

	/** The index of each cell that is included, in order */
	public final int[] cells;
	/** The number of dimensions for each cell */
	public final int dimensions;
	/** The coordinates of each cell, one cell after another */
	public final double[] data;
	/** The first two principal components of each cell, for the initial layout */
	public final double[] initial;

	private CellPreparation(int[] cells, int dimensions, double[] data, double[] initial) {
		this.cells = cells;
		this.dimensions = dimensions;
		this.data = data;
		this.initial = initial;
	}

	/**
	 * @param nGenes the number of genes
	 * @param starts where each cell starts in the next two arrays, followed by the total
	 * @param genes the gene for each value
	 * @param values the values
	 * @param exclude genes to leave out
	 * @param context the settings
	 * @param log messages about what was done
	 * @return the prepared data
	 * @throws IllegalArgumentException if there isn't enough data
	 */
	public static CellPreparation prepare(int nGenes, int[] starts, int[] genes, double[] values, BitSet exclude,
	                                      PreparationContext context, Consumer<String> log) {
		// Find the cells with enough genes
		int nCells = 0;
		int[] cells = new int[starts.length-1];
		for (int cell = 0; cell < cells.length; cell++) {
			int count = 0;
			for (int i = starts[cell]; i < starts[cell+1]; i++)
				if (values[i] > 0.0 && !exclude.get(genes[i])) count++;
			if (count >= context.minGenes) cells[nCells++] = cell;
		}
		cells = Arrays.copyOf(cells, nCells);

		// Find the genes with enough cells
		int[] cellCounts = new int[nGenes];
		for (int cell: cells)
			for (int i = starts[cell]; i < starts[cell+1]; i++)
				if (values[i] > 0.0) cellCounts[genes[i]]++;
		BitSet included = new BitSet(nGenes);
		for (int gene = 0; gene < nGenes; gene++)
			if (cellCounts[gene] >= Math.max(1, context.minCells) && !exclude.get(gene)) included.set(gene);
		log.accept("Using "+nCells+" of "+(starts.length-1)+" cells and "+included.cardinality()+" of "+nGenes+" genes");
		if (nCells < 4)
			throw new IllegalArgumentException("Only "+nCells+" cells have at least "+context.minGenes+
			                                   " genes, and at least 4 are necessary");

		double[] factors = new double[nCells];
		for (int c = 0; c < nCells; c++) {
			double sum = 0.0;
			for (int i = starts[cells[c]]; i < starts[cells[c]+1]; i++)
				if (included.get(genes[i])) sum += values[i];
			factors[c] = sum > 0.0 ? SCALE_FACTOR/sum : 0.0;
		}

		BitSet variable = included;
		// If there aren't many, they were probably chosen already.  Each of them is also a large part of the total
		// for the cell, so the limit for the mean would leave out the most useful ones.
		if (included.cardinality() > MAX_PANEL_GENES) {
			variable = findVariableGenes(nGenes, starts, genes, values, cells, factors, included, context.logNormalize);
			log.accept("Found "+variable.cardinality()+" variable genes");
			if (variable.cardinality() < 3) {
				log.accept("Using all of the genes, because there aren't enough variable genes");
				variable = included;
			}
		}

		// Copy only those genes
		int[] newGenes = new int[nGenes];
		Arrays.fill(newGenes, -1);
		int nVariable = 0;
		for (int gene = variable.nextSetBit(0); gene >= 0; gene = variable.nextSetBit(gene+1))
			newGenes[gene] = nVariable++;
		int[] newStarts = new int[nCells+1];
		for (int c = 0; c < nCells; c++) {
			int count = 0;
			for (int i = starts[cells[c]]; i < starts[cells[c]+1]; i++)
				if (newGenes[genes[i]] >= 0) count++;
			newStarts[c+1] = newStarts[c] + count;
		}
		int[] columns = new int[newStarts[nCells]];
		double[] newValues = new double[columns.length];
		int[] finalCells = cells;
		Parallel.forEach(nCells, c -> {
			int next = newStarts[c];
			for (int i = starts[finalCells[c]]; i < starts[finalCells[c]+1]; i++) {
				int gene = newGenes[genes[i]];
				if (gene < 0) continue;
				columns[next] = gene;
				newValues[next++] = context.logNormalize ? Math.log1p(values[i]*factors[c]) : values[i];
			}
		});
		SparseMatrix matrix = new SparseMatrix(nVariable, newStarts, columns, newValues);
		if (context.centerAndScale) matrix.scaleColumns();

		int dimensions = context.dimensions;
		if (dimensions > 0 && dimensions < nVariable) {
			// It needs at least 2 for the layout
			int components = Math.min(Math.max(2, dimensions), nCells-1);
			dimensions = Math.min(dimensions, components);
			double[] scores = PCA.getScores(matrix, components);
			log.accept("Used PCA to reduce "+nVariable+" genes to "+dimensions+" dimensions");
			return new CellPreparation(cells, dimensions, getColumns(scores, components, dimensions),
			                           getColumns(scores, components, 2));
		}
		return new CellPreparation(cells, nVariable, matrix.toDense(), PCA.getScores(matrix, 2));
	}

	private static double[] getColumns(double[] matrix, int columns, int count) {
		if (count == columns) return matrix;
		int rows = matrix.length/columns;
		double[] result = new double[rows*count];
		for (int row = 0; row < rows; row++)
			System.arraycopy(matrix, row*columns, result, row*count, count);
		return result;
	}

	/**
	 * Find genes with more dispersion (the variance divided by the mean) than others with a similar mean.
	 */
	private static BitSet findVariableGenes(int nGenes, int[] starts, int[] genes, double[] values, int[] cells,
	                                        double[] factors, BitSet included, boolean normalize) {
		int nCells = cells.length;
		double[] means = new double[nGenes];
		int[] counts = new int[nGenes];
		for (int c = 0; c < nCells; c++) {
			for (int i = starts[cells[c]]; i < starts[cells[c]+1]; i++) {
				means[genes[i]] += normalize ? values[i]*factors[c] : Math.expm1(values[i]);
				counts[genes[i]]++;
			}
		}
		for (int gene = 0; gene < nGenes; gene++) means[gene] /= nCells;
		double[] dispersions = new double[nGenes];
		for (int c = 0; c < nCells; c++) {
			for (int i = starts[cells[c]]; i < starts[cells[c]+1]; i++) {
				int gene = genes[i];
				double difference = (normalize ? values[i]*factors[c] : Math.expm1(values[i])) - means[gene];
				dispersions[gene] += difference*difference;
			}
		}

		double min = Double.POSITIVE_INFINITY;
		double max = 0.0;
		for (int gene = included.nextSetBit(0); gene >= 0; gene = included.nextSetBit(gene+1)) {
			double mean = means[gene];
			double variance = (dispersions[gene] + (nCells-counts[gene])*mean*mean) / (nCells-1);
			dispersions[gene] = mean == 0.0 ? 0.0 : Math.log(variance/mean);
			means[gene] = Math.log1p(mean);
			min = Math.min(min, means[gene]);
			max = Math.max(max, means[gene]);
		}

		// Compare them to the other genes in the same bin
		int[] bins = new int[nGenes];
		int[] binCounts = new int[BINS];
		double[] binMeans = new double[BINS];
		double[] binDeviations = new double[BINS];
		for (int gene = included.nextSetBit(0); gene >= 0; gene = included.nextSetBit(gene+1)) {
			if (!Double.isFinite(dispersions[gene]) || !Double.isFinite(means[gene])) {
				bins[gene] = -1;
				continue;
			}
			int bin = max > min ? (int)Math.ceil((means[gene]-min)/(max-min)*BINS)-1 : 0;
			bins[gene] = Math.max(0, Math.min(BINS-1, bin));
			binCounts[bins[gene]]++;
			binMeans[bins[gene]] += dispersions[gene];
		}
		for (int bin = 0; bin < BINS; bin++) binMeans[bin] /= binCounts[bin];
		for (int gene = included.nextSetBit(0); gene >= 0; gene = included.nextSetBit(gene+1)) {
			if (bins[gene] < 0) continue;
			double difference = dispersions[gene]-binMeans[bins[gene]];
			binDeviations[bins[gene]] += difference*difference/(binCounts[bins[gene]]-1);
		}
		BitSet result = new BitSet(nGenes);
		for (int gene = included.nextSetBit(0); gene >= 0; gene = included.nextSetBit(gene+1)) {
			if (bins[gene] < 0 || !(means[gene] > MIN_MEAN && means[gene] < MAX_MEAN)) continue;
			// This is false if it is the only one in the bin
			if ((dispersions[gene]-binMeans[bins[gene]]) / Math.sqrt(binDeviations[bins[gene]]) > MIN_DISPERSION)
				result.set(gene);
		}
		return result;
	}
}
