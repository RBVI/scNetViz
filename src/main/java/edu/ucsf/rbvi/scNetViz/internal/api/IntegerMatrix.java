package edu.ucsf.rbvi.scNetViz.internal.api;

/**
 * A {@link Matrix} whose values can be read as integers (e.g. raw counts or cluster assignments).
 */
public interface IntegerMatrix extends Matrix {
	/**
	 * Return the whole matrix as a dense array.
	 *
	 * @param missing the value to use for missing (sparse) entries
	 * @return the matrix values, indexed [row][column]
	 */
	public int[][] getIntegerMatrix(int missing);
	/**
	 * Return the whole matrix as a dense array.
	 *
	 * @param missing the value to use for missing (sparse) entries
	 * @param transpose if true, return the array indexed [column][row]
	 * @return the matrix values
	 */
	public int[][] getIntegerMatrix(int missing, boolean transpose);
	/**
	 * Return the whole matrix as a dense array.
	 *
	 * @param missing the value to use for missing (sparse) entries
	 * @param transpose if true, return the array indexed [column][row]
	 * @param excludeControls if true, leave out control (spike-in) rows
	 * @return the matrix values
	 */
	public int[][] getIntegerMatrix(int missing, boolean transpose, boolean excludeControls);
	/**
	 * @param rowLabel the row label
	 * @param colLabel the column label
	 * @return the value at that row and column
	 */
	public int getIntegerValue(String rowLabel, String colLabel);
	/**
	 * @param rowIndex the row index
	 * @param colIndex the column index
	 * @return the value at that row and column
	 */
	public int getIntegerValue(int rowIndex, int colIndex);
	public default Class<?> getMatrixClass() { return Integer.class; }
}
