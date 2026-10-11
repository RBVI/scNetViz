package edu.ucsf.rbvi.scNetViz.internal.api;

import java.util.List;

/**
 * A labeled two-dimensional matrix.  Rows and columns each carry one or more
 * labels (for an expression matrix the rows are genes and the columns are cells).
 * The labels are kept as lists of String arrays so that several header values
 * (e.g. gene ID and gene symbol) can be stored per row or column; the "key"
 * row/column selects which of those values is used as the label.
 */
public interface Matrix {
	/**
	 * @return a short description of the kind of matrix (e.g. "MatrixMarket")
	 */
	public String getMatrixType();
	/**
	 * @return the class of the values stored in the matrix
	 */
	public Class<?> getMatrixClass();
	public String toString();

	public int getNCols();
	public int getNRows();
	/**
	 * @return the number of non-zero (stored) values
	 */
	public int getNonZeroCount();
	/**
	 * @return true if rows and columns are swapped relative to the underlying data
	 */
	public boolean isTransposed();
	public void setTranspose(boolean t);
	/**
	 * @return the number of columns that hold row labels
	 */
	public int getHdrCols();
	public void setHdrCols(int hdrCols);
	/**
	 * @return the number of rows that hold column labels
	 */
	public int getHdrRows();
	public void setHdrRows(int hdrRows);
	/**
	 * @return the index of the row label value used as the key
	 */
	public int getRowKey();
	public void setRowKey(int keyRow);
	/**
	 * @return the index of the column label value used as the key
	 */
	public int getColKey();
	public void setColKey(int keyCol);

	/**
	 * @return all of the row labels, one array of header values per row
	 */
	public List<String[]> getRowLabels();
	/**
	 * @param col which header value to return
	 * @return one label for each row
	 */
	public List<String> getRowLabels(int col);
	public void setRowLabels(List<String[]> rLabels);
	public void setRowLabels(List<String> rLabels, int lbl);
	public void setRowLabels(String[] rLabels, int lbl);
	public void setRowLabel(String rLabel, int row, int col);
	public void setRowLabel(String[] rLabels, int row);

	/**
	 * @return all of the column labels, one array of header values per column
	 */
	public List<String[]> getColLabels();
	/**
	 * @param row which header value to return
	 * @return one label for each column
	 */
	public List<String> getColLabels(int row);
	public void setColLabels(List<String[]> cLabels);
	public void setColLabels(String[] cLabels, int lbl);
	public void setColLabels(List<String> cLabels, int lbl);
	public void setColLabel(String cLabel, int row, int col);
	public void setColLabel(String[] cLabel, int col);

	/**
	 * @param row the row index
	 * @return the key label for the row
	 */
	public String getRowLabel(int row);
	public String getRowLabel(int row, int col);

	/**
	 * @param col the column index
	 * @return the key label for the column
	 */
	public String getColumnLabel(int col);
	public String getColumnLabel(int row, int col);

	/**
	 * @param row the row index
	 * @param col the column index
	 * @return the value at that position, boxed
	 */
	public abstract Object getValue(int row, int col);
}
