package edu.ucsf.rbvi.scNetViz.internal.api;

/**
 * A {@link Matrix} of string values, used for categorical data such as experimental design factors.
 */
public interface StringMatrix extends Matrix {
	/**
	 * @return the matrix values, indexed [row][column]
	 */
	public String[][] getStringMatrix();
	/**
	 * @param tranpose if true, return the array indexed [column][row]
	 * @return the matrix values
	 */
	public String[][] getStringMatrix(boolean tranpose);
	/**
	 * @param tranpose if true, return the array indexed [column][row]
	 * @param excludeControls if true, leave out control rows
	 * @return the matrix values
	 */
	public String[][] getStringMatrix(boolean tranpose, boolean excludeControls);
	/**
	 * @param rowLabel the row label
	 * @param colLabel the column label
	 * @return the value at that row and column
	 */
	public String getValue(String rowLabel, String colLabel);
	/**
	 * @param rowIndex the row index
	 * @param colIndex the column index
	 * @return the value at that row and column
	 */
	public String getValue(int rowIndex, int colIndex);
	public default Class<?> getMatrixClass() { return String.class; }
}
