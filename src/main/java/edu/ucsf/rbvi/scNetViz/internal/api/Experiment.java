package edu.ucsf.rbvi.scNetViz.internal.api;

import java.io.File;
import java.util.List;
import java.util.Map;
import javax.swing.table.TableModel;

// TODO: move this to API?
import edu.ucsf.rbvi.scNetViz.internal.model.DifferentialExpression;

/**
 * A single-cell experiment: an expression matrix (genes by cells) together with
 * the {@link Category} objects that describe the cells, the metadata from the
 * {@link Source} it came from, and any results computed from it (differential
 * expression and a 2-D cell embedding such as t-SNE or UMAP).
 */
public interface Experiment {
	public Source getSource();
	public Matrix getMatrix();
	public List<Category> getCategories();
	/**
	 * @param categoryName the name returned by the category's toString()
	 * @return the matching category, or null
	 */
	public Category getCategory(String categoryName);
	public Metadata getMetadata();
	public void addCategory(Category category);
	public String getSpecies();

	/**
	 * @return the category to use when the user hasn't chosen one
	 */
	public Category getDefaultCategory();

	/**
	 * @return the most recent differential expression results, or null
	 */
	public DifferentialExpression getDiffExp();
	public void setDiffExp(DifferentialExpression expr);

	/**
	 * Serialize the description of this experiment (not its data) as JSON for the session file.
	 *
	 * @return the JSON string
	 */
	public String toJSON();
	public String toHTML();

	/**
	 * @return the current cell embedding: cell label to (x, y) coordinates, or null
	 */
	public Map<String,double[]> getTSNE();
	/**
	 * @param tnse the cell embedding: cell label to (x, y) coordinates
	 */
	public void setTSNE(Map<String,double[]> tnse);
	/**
	 * @return the name of the algorithm that produced the current embedding
	 */
	public String getPlotType();
	public void setPlotType(String type);

	/**
	 * For efficiency purposes, implementations of Experiment can provide their own
	 * TableModel for the expression matrix.
	 *
	 * @return the table model used to show the expression matrix
	 */
	public TableModel getTableModel();

	/**
	 * Write all of the experiment's data files (matrix, categories, differential
	 * expression) so they can be saved in a Cytoscape session.
	 *
	 * @param accession the experiment accession
	 * @param files list that the created files are added to
	 * @throws Exception if a file can't be written
	 */
	public void createSessionFiles(String accession, List<File> files) throws Exception;
}
