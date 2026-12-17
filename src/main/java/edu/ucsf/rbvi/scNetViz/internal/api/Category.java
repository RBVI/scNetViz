package edu.ucsf.rbvi.scNetViz.internal.api;

import java.io.File;
import java.io.IOException;
import java.util.List;
import java.util.Map;
import javax.swing.table.TableModel;

/**
 * A Category groups the cells (assays) of an {@link Experiment}, for example by
 * cluster assignment or by an experimental design factor.  It is itself a matrix:
 * each row is one way of categorizing the cells (e.g. one value of k for a
 * clustering, or one design factor), the leading header column(s) hold the row
 * label, and each remaining column holds the categorical value for one cell.
 * <p>
 * Most of the statistics used for differential expression (means, detection
 * rates, log fold changes) are computed per category row and cached by the
 * implementation, see {@link AbstractCategory}.
 */
public interface Category {

	/**
	 * Name of the synthetic category value that collects cells that are present in
	 * the experiment matrix but have no value in this category (typically cells
	 * that did not pass QC).
	 */
	public static String UNUSED_CAT = "unused";

	/**
	 * Return the category "type", which is actually just
	 * a string description of the category.
	 *
	 * @return category type
	 */
	public String getCategoryType();

	/**
	 * Get the Matrix for this category.
	 *
	 * @return category matrix
	 */
	public Matrix getMatrix();

	/**
	 * Return the Experiment that this category refers to
	 *
	 * @return the Experiment for this category
	 */
	public Experiment getExperiment();

	/**
	 * Return the category "source".
	 *
	 * @return category source
	 */
	public Source getSource();

	/**
	 * Return a table model suitable for visualizing this category
	 * in a JTable
	 *
	 * @return the table model for this category
	 */
	public TableModel getTableModel();

	/**
	 * Return the number of header columns.
	 *
	 * @return the number of header columns
	 */
	public int getHeaderCols();

	/**
	 * Get the currently selected row (if any)
	 *
	 * @return the row number of the selected row
	 */
	public int getSelectedRow();

	/**
	 * Get the default row
	 *
	 * @return the row number of the default row
	 */
	public int getDefaultRow();

	/**
	 * Set the currently selected row
	 *
	 * @param selectedRow the row number to select
	 */
	public void setSelectedRow(int selectedRow);

	/**
	 * Get the map of category names to column indices
	 *
	 * @param categoryRow the row in the category to return the catmap for
	 * @return the catmap
	 */
	public Map<Object, List<Integer>> getCatMap(int categoryRow);

	/**
	 * Return a user-readable label from a category value
	 *
	 * @param cat the category value
	 * @return the label to show the user (by default {@code cat.toString()})
	 */
	default public String mkLabel(Object cat)  {return cat.toString();}

	/**
	 * Return the mean values for every gene and each unique value
	 * for a category.
	 *
	 * @param category this is the category row we're using to get the means
	 * @return a Map with the category value as the key and a double array of
	 * means for each gene across that category
	 */
	public Map<Object, double[]> getMeans(int category);

	/**
	 * Return the dr values for every gene and each unique value
	 * for a category.
	 *
	 * @param category this is the category row we're using to get the means
	 * @return a Map with the category value as the key and an int array of
	 * the number of cells that have non-zero values for each gene in this category
	 */
	public Map<Object, int[]> getCounts(int category);

	/**
	 * Return the detection rate for every gene and each unique value of a category:
	 * the larger of the fraction of cells in that category value with a non-zero
	 * value and the fraction of all other cells with a non-zero value.
	 *
	 * @param category the category row to use
	 * @return a Map with the category value as the key and the detection rate for each gene
	 */
	public Map<Object, double[]> getDr(int category);

	/**
	 * Return the mean expression of each gene computed over only the cells in which
	 * the gene was detected (mean of the detected counts, MTDC/MDTC) for each unique
	 * value of a category.
	 *
	 * @param category the category row to use
	 * @return a Map with the category value as the key and the per-gene means as the value
	 */
	public Map<Object, double[]> getMTDC(int category);

	/**
	 * Return the sizes (number of assays) for each unique value
	 * for a category.
	 *
	 * @param category this is the category row we're using to get the sizes
	 * @return a Map with the category value as the key and the size as the value
	 */
	public Map<Object, Integer> getSizes(int category);

	/**
	 * Filter the category using a difference-in-detection-rate threshold.
	 *
	 * @param category the category row to filter
	 * @param dDRthreshold the cutoff for the minimum difference between clusters
	 */
	public void filter(int category, double dDRthreshold);

	/**
	 * Calculate the log gene expression ratio (logGER) between each category value
	 * and all of the other category values.  This triggers the calculation of the
	 * means and sizes if they have not already been calculated.
	 *
	 * @param category the category row to use
	 * @param dDRthreshold minimum detection rate a gene must have to be tested
	 * @param log2FCCutoff genes with an absolute log2 fold change at or below this are not tested
	 * @return a map from category value to a map with "logFC" and "pValue" arrays
	 */
	public Map<Object, Map<String, double[]>> getLogGER(int category, double dDRthreshold, double log2FCCutoff);

	/**
	 * Calculate the logGER between one category value and all other category values.
	 * This triggers the calculation of the means and sizes if they have not already
	 * been calculated.
	 *
	 * @param category the category row to use
	 * @param category1 the category value to compare against everything else
	 * @param dDRthreshold minimum detection rate a gene must have to be tested
	 * @param log2FCCutoff genes with an absolute log2 fold change at or below this are not tested
	 * @return a map with "logFC" and "pValue" arrays, one entry per gene
	 */
	public Map<String, double[]> getLogGER(int category, Object category1, double dDRthreshold, double log2FCCutoff);

	/**
	 * Calculate the logGER between two category values.  This triggers the
	 * calculation of the means and sizes if they have not already been calculated.
	 *
	 * @param category the category row to use
	 * @param category1 the first category value
	 * @param category2 the second category value
	 * @param dDRthreshold minimum detection rate a gene must have to be included
	 * @param log2FCCutoff fold changes at or below this are reported as NaN
	 * @return the log2 fold change for each gene
	 */
	public double[] getLogGER(int category, Object category1, Object category2, double dDRthreshold, double log2FCCutoff);

	public String toString();

	/**
	 * Serialize the description of this category (not its data) as JSON.  This is
	 * stored in the session and passed back to
	 * {@link Source#loadCategoryFromSession} when the session is restored.
	 *
	 * @return the JSON string
	 */
	public String toJSON();

	/**
	 * Write the category data to a file; used to save the category in the session.
	 *
	 * @param exportFile the file to write
	 * @throws IOException if the file can't be written
	 */
	public void saveFile(File exportFile) throws IOException;
}
