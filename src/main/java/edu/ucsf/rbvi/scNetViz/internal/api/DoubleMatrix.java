package edu.ucsf.rbvi.scNetViz.internal.api;

/**
 * A {@link Matrix} whose values can be read as doubles.
 */
public interface DoubleMatrix extends Matrix {
	/**
	 * Return the whole matrix as a dense array.
	 *
	 * @param missing the value to use for missing (sparse) entries
	 * @return the matrix values, indexed [row][column]
	 */
	public double[][] getDoubleMatrix(double missing);
	/**
	 * Return the whole matrix as a dense array.
	 *
	 * @param missing the value to use for missing (sparse) entries
	 * @param transpose if true, return the array indexed [column][row]
	 * @return the matrix values
	 */
	public double[][] getDoubleMatrix(double missing, boolean transpose);

	/**
	 * Return the whole matrix as a dense array.
	 *
	 * @param missing the value to use for missing (sparse) entries
	 * @param transpose if true, return the array indexed [column][row]
	 * @param excludeControls if true, leave out control (spike-in) rows
	 * @return the matrix values
	 */
	// Maybe this should be more general?
	public double[][] getDoubleMatrix(double missing, boolean transpose, boolean excludeControls);
	/**
	 * @param rowLabel the row label
	 * @param colLabel the column label
	 * @return the value at that row and column
	 */
	public double getDoubleValue(String rowLabel, String colLabel);
	/**
	 * @param rowIndex the row index
	 * @param colIndex the column index
	 * @return the value at that row and column
	 */
	public double getDoubleValue(int rowIndex, int colIndex);
	public default Class<?> getMatrixClass() { return Double.class; }
}
