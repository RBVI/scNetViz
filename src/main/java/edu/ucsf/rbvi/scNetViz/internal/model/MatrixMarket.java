package edu.ucsf.rbvi.scNetViz.internal.model;

import java.io.BufferedOutputStream;
import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.File;
import java.io.FileNotFoundException;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.io.OutputStreamWriter;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.List;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;

import org.apache.log4j.Logger;

import org.cytoscape.application.CyUserLog;
import org.cytoscape.model.CyRow;
import org.cytoscape.model.CyTable;
import org.cytoscape.work.TaskMonitor;

import edu.ucsf.rbvi.scNetViz.internal.api.DoubleMatrix;
import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.api.IntegerMatrix;
import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.utils.CSVWriter;
import edu.ucsf.rbvi.scNetViz.internal.utils.FileUtils;
import edu.ucsf.rbvi.scNetViz.internal.utils.HTTPUtils;
import edu.ucsf.rbvi.scNetViz.internal.utils.MatrixUtils;

/**
 * An expression matrix read from (and written to) the
 * <a href="https://math.nist.gov/MatrixMarket/formats.html">Matrix Market</a>
 * format, in either array (dense) or coordinate (sparse) form, with integer or
 * real values.  Row (gene) and column (cell) labels come from separate
 * .mtx_rows/.mtx_cols tables.
 * <p>
 * The matrix can also upload a zipped copy of itself to the scNetViz web
 * service (see {@link #upload}) for the remote UMAP, t-SNE, graph layout, and
 * clustering calculations.
 */
public class MatrixMarket extends SimpleMatrix implements DoubleMatrix, IntegerMatrix {
	public static String HEADER = "%%MatrixMarket";
	public static String COMMENT = "%";
	public static String delimiter = null;

	/**
	 * The Matrix Market object type from the file header.
	 */
	public static enum MTXOBJECT {
		MATRIX("matrix"),
		// DGRAPH("directed graph"),
		VECTOR("vector");

		String strOType;
		MTXOBJECT(String type) {
			this.strOType = type;
		}

		public String toString() { return strOType; }

		public static MTXOBJECT getEnum(String str) {
			for (MTXOBJECT obj: MTXOBJECT.values()) {
				if (str.toLowerCase().equals(obj.toString()))
					return obj;
			}
			return null;
		}
	}

	/**
	 * The Matrix Market storage format: dense array or sparse coordinate.
	 */
	public enum MTXFORMAT {
		COORDINATE("coordinate"),
		ARRAY("array");

		String strFormat;
		MTXFORMAT(String format) {
			this.strFormat = format;
		}

		public String toString() { return strFormat; }

		public static MTXFORMAT getEnum(String str) {
			for (MTXFORMAT obj: MTXFORMAT.values()) {
				if (str.toLowerCase().equals(obj.toString()))
					return obj;
			}
			return null;
		}
	}

	/**
	 * The Matrix Market value type.
	 */
	public enum MTXTYPE {
		REAL("real"),
		COMPLEX("complex"),
		INTEGER("integer"),
		PATTERN("pattern");

		String strType;
		MTXTYPE(String type) {
			this.strType = type;
		}

		public String toString() { return strType; }

		public static MTXTYPE getEnum(String str) {
			for (MTXTYPE obj: MTXTYPE.values()) {
				if (str.toLowerCase().equals(obj.toString()))
					return obj;
			}
			return null;
		}
	}

	/**
	 * The Matrix Market symmetry.
	 */
	public enum MTXSYMMETRY {
		GENERAL("general"),
		SYMTXETRIC("symmetric"),
		SKEW("skew-symmetric"),
		HERMITIAN("hermitian");

		String strSymmetry;
		MTXSYMMETRY(String sym) {
			this.strSymmetry = sym;
		}

		public String toString() { return strSymmetry; }

		public static MTXSYMMETRY getEnum(String str) {
			for (MTXSYMMETRY obj: MTXSYMMETRY.values()) {
				if (str.toLowerCase().equals(obj.toString()))
					return obj;
			}
			return null;
		}
	}

	// Information about the matrix
	MTXOBJECT objectType;
	MTXFORMAT format;
	MTXTYPE type;
	MTXSYMMETRY sym;

	private List<String> comments;

	// We only support real and integer at this point
	private int[][] intMatrix;
	private double[][] doubleMatrix;
	private double[] doubleArray;

	private int[] colIndex;

	private List<String[]> rowTable;
	private List<String[]> colTable;
	private BitSet controls;

	private boolean uploaded = false;

	public MatrixMarket(final ScNVManager manager) {
		this(manager, null, null);
	}

	/**
	 * @param manager the scNetViz manager
	 * @param rowLabels the row (gene) labels, may be null
	 * @param colLabels the column (cell) labels, may be null
	 */
	public MatrixMarket(final ScNVManager manager,
	                    List<String[]> rowLabels, List<String[]> colLabels) {
		super(manager, rowLabels, colLabels);
		hdrCols = 1;
		hdrRows = 1;
		intMatrix = null;
		doubleMatrix = null;
		doubleArray = null;
	}

	public MTXFORMAT getFormat() {
		return format;
	}

	public MTXOBJECT getObjectType() {
		return objectType;
	}

	public MTXTYPE getType() {
		return type;
	}

	public MTXSYMMETRY getSymmetry() {
		return sym;
	}

	/**
	 * Find the control rows (ERCC spike-ins).  The result is cached.
	 *
	 * @return a BitSet with a bit set for each control row
	 */
	public BitSet findControls() {
		if (controls == null)
			controls = MatrixUtils.findControls(rowLabels, MatrixUtils.CONTROL_PREFIX, 0);
		return controls;
	}

	/**
	 * @param row the row index
	 * @return true if the row is a control (ERCC spike-in)
	 */
	public boolean isControl(int row) {
		if (controls == null)
			controls = MatrixUtils.findControls(rowLabels, MatrixUtils.CONTROL_PREFIX, 0);

		return controls.get(row);
	}

	@Override
	public String getMatrixType() { return "MatrixMarket"; }

	@Override
	public Class<?> getMatrixClass() {
		if (type == MTXTYPE.INTEGER)
			return Integer.class;
		return Double.class;
	}

	/**
	 * Make sure the scNetViz web service has a copy of this matrix, uploading it
	 * if necessary.  If another thread is already uploading the matrix, this waits
	 * for it to finish.  A failed upload is tried again on the next call.
	 *
	 * @param exp the experiment this matrix belongs to
	 * @param checkServer if true, skip the upload when the service already has a
	 * matrix of the same size for this accession.  Only use this for sources whose
	 * accessions always refer to the same data.
	 * @param monitor monitor for error messages, may be null
	 * @return true if the service has the matrix
	 */
	public synchronized boolean upload(Experiment exp, boolean checkServer, TaskMonitor monitor) {
		if (uploaded) return true;

		if (checkServer && HTTPUtils.serverHasMatrix(exp, nRows, nCols)) {
			uploaded = true;
			return true;
		}

		File zipFile = null;
		try {
			zipFile = File.createTempFile("scNetViz-", ".tmp.zip");
			zipFile.deleteOnExit();
			writeZip(zipFile, exp.getSource().getName()+"/"+exp.getMetadata().get(Metadata.ACCESSION));
			uploaded = HTTPUtils.postFile(HTTPUtils.getWebServicesURL("save", exp, null), zipFile, monitor) != null;
		} catch (Exception e) {
			Logger.getLogger(CyUserLog.NAME).error("Unable to upload matrix to the scNetViz web service: "+e.toString());
			if (monitor != null)
				monitor.showMessage(TaskMonitor.Level.ERROR, "Unable to upload matrix: "+e.toString());
		} finally {
			if (zipFile != null) zipFile.delete();
		}
		return uploaded;
	}

	/**
	 * Set the table of row (gene) labels and derive the row labels from it.
	 *
	 * @param rowTable the table read from the .mtx_rows file
	 */
	public void setRowTable(List<String[]> rowTable) {
		this.rowTable = rowTable;
		if (rowTable != null) {
			if (rowTable.get(0).length <= rowKey)
				rowLabels = getLabels(rowTable, rowTable.get(0).length-1, hdrCols, hdrRows-1, 0);
			else
				rowLabels = getLabels(rowTable, rowKey, hdrCols, hdrRows-1, 0);
		}
	}

	public void setRowTable(List<String[]> rowTable, int index) {
		rowKey = index;
		setRowTable(rowTable);
	}

	public void setColumnTable(List<String[]> colTable, int index) {
		columnKey = index;
		setColumnTable(colTable);
	}

	/**
	 * Set the table of column (cell) labels and derive the column labels from it.
	 *
	 * @param colTable the table read from the .mtx_cols file
	 */
	public void setColumnTable(List<String[]> colTable) {
		this.colTable = colTable;
		if (colTable != null) {
			if (colTable.get(0).length <= columnKey) {
				colLabels = getLabels(colTable, colTable.get(0).length-1, hdrRows, hdrCols, 0);
			} else {
				colLabels = getLabels(colTable, columnKey, hdrRows, hdrRows, 0);
			}
		}
	}

	/**
	 * Read just the header and dimensions of a Matrix Market file.  "peak" allows
	 * us to pre-allocate all of the necessary memory before reading the data.
	 *
	 * @param taskMonitor monitor to report progress to
	 * @param stream the input
	 * @param mmInputName name of the input, for messages
	 * @throws IOException if the input can't be read
	 */
	public void peak(TaskMonitor taskMonitor, InputStream stream, String mmInputName) throws FileNotFoundException, IOException {
		BufferedReader reader = new BufferedReader(new InputStreamReader(stream, "UTF-8"));
		String[] dims = getDims(reader);

		if (format == MTXFORMAT.ARRAY) {
			if (type == MTXTYPE.REAL) {
				doubleMatrix = new double[nRows][nCols];
			} else if (type == MTXTYPE.INTEGER) {
				intMatrix = new int[nRows][nCols];
			}
		} else if (format == MTXFORMAT.COORDINATE) {
			nonZeros = Integer.parseInt(dims[2]);
			colIndex = new int[nCols+1];
			Arrays.fill(colIndex, -1);
			colIndex[nCols] = nonZeros; // Point to the end
			if (type == MTXTYPE.INTEGER) {
				intMatrix = new int[nonZeros][3];
			} else if (type == MTXTYPE.REAL) {
				intMatrix = new int[nonZeros][2];
				doubleArray = new double[nonZeros];
			}
		}
		Runtime.getRuntime().gc(); // Get this done before we try the actual reads
	}

	/**
	 * Read a Matrix Market file.
	 *
	 * @param taskMonitor monitor to report progress to
	 * @param mmInputName the file to read
	 * @throws IOException if the file can't be read
	 */
	public void readMTX(TaskMonitor taskMonitor, File mmInputName) throws FileNotFoundException, IOException {
		FileInputStream inputStream = new FileInputStream(mmInputName);
		readMTX(taskMonitor, inputStream, mmInputName.getName());
	}

	/**
	 * Read a Matrix Market file from a stream.
	 *
	 * @param taskMonitor monitor to report progress to
	 * @param stream the input
	 * @param mmInputName name of the input, for messages
	 * @throws IOException if the input can't be read
	 */
	public void readMTX(TaskMonitor taskMonitor, InputStream stream, String mmInputName) throws FileNotFoundException, IOException {
		this.name = mmInputName;
		boolean invert = false;

		if (FileUtils.isGzip(mmInputName)) {
			stream = FileUtils.getGzipStream(stream);
		}

		BufferedReader reader = new BufferedReader(new InputStreamReader(stream, "UTF-8"));
		// MyBufferedReader reader = new MyBufferedReader(stream);
		// Read the first line
		String[] dims = getDims(reader);
		if (format == MTXFORMAT.ARRAY) {
			if (type == MTXTYPE.REAL) {
				if (doubleMatrix == null)
					doubleMatrix = new double[nRows][nCols];
			} else if (type == MTXTYPE.INTEGER) {
				if (intMatrix == null)
					intMatrix = new int[nRows][nCols];
			}

			for (int col = 0; col < nCols; col++) {
				for (int row = 0; row < nRows; row++) {
					readArrayLine(row, col, reader);
				}
			}
		} else if (format == MTXFORMAT.COORDINATE) {
			nonZeros = Integer.parseInt(dims[2]);
			if (colIndex == null) {
				colIndex = new int[nCols+1];
				Arrays.fill(colIndex, -1);
			}
			colIndex[nCols] = nonZeros; // Point to the end
			if (type == MTXTYPE.INTEGER) {
				if (intMatrix == null)
					intMatrix = new int[nonZeros][3];
			} else if (type == MTXTYPE.REAL) {
				if (intMatrix == null)
					intMatrix = new int[nonZeros][2];
				if (doubleArray == null)
					doubleArray = new double[nonZeros];
			}

			for (int index = 0; index < nonZeros; index++) {
				try {
					if (invert) {
						readCoordinateLine(nonZeros-index-1, reader);
					} else {
						readCoordinateLine(index, reader);
					}
				} catch (Exception e) {
					System.out.println("Exception "+e+" on line "+index);
					throw e;
				}
				if (index == 1 && intMatrix[0][0] > intMatrix[1][0]) {
					// Ugh.  It's inverted.
					invert = true;
					System.out.println("INVERT!");
					intMatrix[nonZeros-1][0] = intMatrix[0][0];
					intMatrix[nonZeros-1][1] = intMatrix[0][1];
					intMatrix[nonZeros-2][0] = intMatrix[1][0];
					intMatrix[nonZeros-2][1] = intMatrix[1][1];
					if (type == MTXTYPE.INTEGER) {
						intMatrix[nonZeros-1][2] = intMatrix[0][2];
						intMatrix[nonZeros-2][2] = intMatrix[1][2];
					} else {
						doubleArray[nonZeros-1] = doubleArray[0];
						doubleArray[nonZeros-2] = doubleArray[1];
					}
				}
			}
		}
		if (taskMonitor != null)
			taskMonitor.showMessage(TaskMonitor.Level.INFO, "MTX read complete");
	}

	public void mergeTable(CyTable table, String mergeColumn) {
	}

	/**
	 * Copy the matrix into a new Cytoscape table.
	 *
	 * @param name the table name
	 * @param addTable if true, register the table with the table manager
	 * @return the new table
	 */
	public CyTable makeTable(String name, boolean addTable) {
		// Create the table
		CyTable table;
		if (transposed) {
			table = tableFactory.createTable(name, "Cells", String.class, true, false);
			createColumns(table, rowLabels);
			createRows(table, colLabels, rowLabels);
		} else {
			table = tableFactory.createTable(name, "Genes", String.class, true, false);
			createColumns(table, colLabels);
			createRows(table, rowLabels, colLabels);
		}

		if (addTable) {
			tableManager.addTable(table);
		}
		return table;
	}

	public int[][] getIntegerMatrix(int missing) {
		return getIntegerMatrix(missing, false, false);
	}

	public int[][] getIntegerMatrix(int missing, boolean transpose) {
		return getIntegerMatrix(missing, transpose, false);
	}

	public int[][] getIntegerMatrix(int missing, boolean transpose, boolean excludeControls) {
		BitSet excludeRows = null;
		if (excludeControls) {
			excludeRows = findControls();
		}

		// Are we tranposing or not?
		if (transpose && transposed)
			transpose = false;
		else
			transpose = transpose | transposed;

		if (format == MTXFORMAT.ARRAY) {
			if (type == MTXTYPE.INTEGER)
				if (!transpose && !excludeControls)
					return intMatrix;
				else {
					int[][] newArray = getIntegerMatrix(transpose, excludeRows);

					int newRow = 0;
					for (int row = 0; row < nRows; row++) {
						if (excludeRows != null && excludeRows.get(row))
							continue;
						for (int col = 0; col < nCols; col++) {
							if (transposed)
								newArray[col][newRow++] = intMatrix[col][row];
							else
								newArray[newRow++][col] = intMatrix[row][col];
						}
					}
					return newArray;
				}

			if (type == MTXTYPE.REAL) {
				int[][] newArray = getIntegerMatrix(transpose, excludeRows);

				int newRow = 0;
				for (int row = 0; row < nRows; row++) {
					if (excludeRows != null && excludeRows.get(row))
						continue;
					for (int col = 0; col < nCols; col++) {
						if (transposed)
							newArray[col][newRow++] = (int)Math.round(doubleMatrix[col][row]);
						else
							newArray[newRow++][col] = (int)Math.round(doubleMatrix[row][col]);
					}
				}
				return newArray;
			}
		} else if (format == MTXFORMAT.COORDINATE) {
			int[][] newArray = getIntegerMatrix(transpose, excludeRows);

			int maxFill = getNRows();
			if (excludeRows != null) maxFill = maxFill-excludeRows.cardinality();
			for (int row = 0; row < maxFill; row++) {
				Arrays.fill(newArray[row], missing);
			}
			int newRow = 0;
			for (int index = 0; index < nonZeros; index++) {
				int row = intMatrix[index][0];
				if (excludeRows != null && excludeRows.get(row))
					continue;
				int col = intMatrix[index][1];
				row = newRow++;
				if (transposed) { int rtmp = row; row = col; col = rtmp; }
				if (type == MTXTYPE.INTEGER)
					newArray[row][col] = intMatrix[index][2];
				else if (type == MTXTYPE.REAL)
					newArray[row][col] = (int)Math.round(doubleArray[index]);
			}
			return newArray;
		}
		return null;
	}

	public Object getValue(int row, int col) {
		if (type == MTXTYPE.INTEGER) {
			Integer i = getIntegerValue(row, col);
			return (Object)i;
		} else if (type == MTXTYPE.REAL) {
			Double d = getDoubleValue(row, col);
			return (Object)d;
		}
		return null;
	}

	public int getIntegerValue(int row, int col) {
		if (transposed) { int rtmp = row; row = col; col = rtmp; }
		if (format == MTXFORMAT.ARRAY) {
			if (type == MTXTYPE.REAL)
				return (int)Math.round(doubleMatrix[row][col]);
			else if (type == MTXTYPE.INTEGER)
				return intMatrix[row][col];
		} else {
			// MTXFORMAT.COORDINATE
			int index = findIndex(row, col);
			if (index >= 0) {
				if (type == MTXTYPE.REAL)
					return (int)Math.round(doubleArray[index]);
				else if (type == MTXTYPE.INTEGER)
					return intMatrix[index][2];
			}
		}
		return Integer.MIN_VALUE;
	}

	public double getDoubleValue(int row, int col) {
		if (transposed) { int rtmp = row; row = col; col = rtmp; }
		if (format == MTXFORMAT.ARRAY) {
			if (type == MTXTYPE.REAL)
				return doubleMatrix[row][col];
			else if (type == MTXTYPE.INTEGER)
				return (double)intMatrix[row][col];
		} else {
			// MTXFORMAT.COORDINATE
			int index = findIndex(row, col);
			if (index >= 0) {
				if (type == MTXTYPE.REAL) {
					return doubleArray[index];
				} else if (type == MTXTYPE.INTEGER) {
					return (double)intMatrix[index][2];
				}
			}
		}
		return Double.NaN;
	}

	public double[][] getDoubleMatrix(double missing) {
		return getDoubleMatrix(missing, false);
	}

	public double[][] getDoubleMatrix(double missing, boolean transpose) {
		return getDoubleMatrix(missing, transpose, false);
	}

	public double[][] getDoubleMatrix(double missing, boolean transpose, boolean excludeControls) {
		BitSet excludeRows = null;
		if (excludeControls) {
			excludeRows = findControls();
		}
		// Are we tranposing or not?
		if (transpose && transposed)
			transpose = false;
		else
			transpose = transpose | transposed;
		//
		if (format == MTXFORMAT.ARRAY) {
			if (type == MTXTYPE.REAL) {
				if (!transpose && !excludeControls) {
					return doubleMatrix;
				} else {
					double[][] newArray = getDoubleMatrix(transpose, excludeRows);

					int newRow = 0;
					for (int row = 0; row < nRows; row++) {
						if (excludeRows != null && excludeRows.get(row))
							continue;
						for (int col = 0; col < nCols; col++) {
							if (transpose)
								newArray[col][newRow++] = (double)intMatrix[col][row];
							else
								newArray[newRow++][col] = (double)intMatrix[col][row];
						}
					}
					return newArray;
				}
			}

			if (type == MTXTYPE.INTEGER) {
				double[][] newArray = getDoubleMatrix(transpose, excludeRows);

				int newRow = 0;
				for (int row = 0; row < nRows; row++) {
					if (excludeRows != null && excludeRows.get(row))
						continue;
					for (int col = 0; col < nCols; col++) {
						if (transpose)
							newArray[col][newRow++] = (double)intMatrix[col][row];
						else
							newArray[newRow++][col] = (double)intMatrix[col][row];
					}
				}
				return newArray;
			}
		} else if (format == MTXFORMAT.COORDINATE) {
			double[][] newArray = getDoubleMatrix(transpose, excludeRows);

			int maxFill = getNRows();
			for (int row = 0; row < newArray.length; row++) {
				Arrays.fill(newArray[row], missing);
			}
			int skippedRows = 0;
			int lastRow = 0;
			for (int index = 0; index < nonZeros; index++) {
				int row = intMatrix[index][0];
				if (row < lastRow) {
					// We've wrapped
					skippedRows = 0;
				}
				lastRow = row;
				if (excludeRows != null && excludeRows.get(row)) {
					skippedRows++;
					continue;
				} else if (excludeRows != null) {
					row = row - skippedRows;
				}
				int col = intMatrix[index][1];
				if (transpose) { int rtmp = row; row = col; col = rtmp; }
				if (type == MTXTYPE.INTEGER) {
					newArray[row][col] = (double)intMatrix[index][2];
				} else if (type == MTXTYPE.REAL) {
					newArray[row][col] = doubleArray[index];
				}
			}
			return newArray;
		}
		return null;
	}

	public int getIntegerValue(String rowLabel, String colLabel) {
		int row = rowLabels.indexOf(rowLabel);
		int col = colLabels.indexOf(colLabel);
		if (transposed) {
			int tmp = row; row = col; col = tmp;
		}
		int v = getIntegerValue(row+1, col+1);
		return v;
	}

	public double getDoubleValue(String rowLabel, String colLabel) {
		int row = rowLabels.indexOf(rowLabel);
		int col = colLabels.indexOf(colLabel);
		if (transposed) {
			int tmp = row; row = col; col = tmp;
		}
		double v = getDoubleValue(row+1, col+1);
		return v;
	}

	/**
	 * Write the matrix to a file in Matrix Market format.
	 *
	 * @param file the file to write
	 * @throws IOException if the file can't be written
	 */
	public void saveFile(File file) throws IOException {
		FileOutputStream fos = new FileOutputStream(file);
		writeMTX(null, fos);
		fos.close();
	}

	/**
	 * Write the matrix in Matrix Market format.
	 *
	 * @param taskMonitor monitor to report progress to
	 * @param stream the output
	 * @throws IOException if the output can't be written
	 */
	public void writeMTX(TaskMonitor taskMonitor, OutputStream stream) throws IOException {
		OutputStreamWriter osw = new OutputStreamWriter(stream, "utf-8");
		BufferedWriter writer = new BufferedWriter(osw);

		// Output header
		writer.write(HEADER+" "+objectType.toString()+" "+format.toString()+" "+type.toString()+" "+sym.toString()+"\n");
		writer.write(""+nRows+" "+nCols);
		if (format.equals(MTXFORMAT.COORDINATE))
			writer.write(" "+nonZeros);
		writer.write("\n");

		// Output data
		if (format == MTXFORMAT.ARRAY) {
			for (int col = 0; col < nCols; col++) {
				for (int row = 0; row < nRows; row++) {
					if (type.equals(MTXTYPE.INTEGER)) {
						writer.write(String.valueOf(intMatrix[row][col])+"\n");
					} else {
						writer.write(String.valueOf(doubleMatrix[row][col])+"\n");
					}
				}
			}
		} else if (format == MTXFORMAT.COORDINATE) {
			for (int index = 0; index < nonZeros; index++) {
				int row = intMatrix[index][0]+1;
				int col = intMatrix[index][1]+1;
				if (type.equals(MTXTYPE.INTEGER)) {
					writer.write(row+" "+col+" "+intMatrix[index][2]+"\n");
				} else {
					writer.write(row+" "+col+" "+doubleArray[index]+"\n");
				}
			}
		}
		writer.flush();
		osw.flush();
	}

	private void parseHeader(String header) throws IOException {
		if (!header.startsWith(HEADER))
			throw new IOException("File doesn't start with appropriate header");

		String[] headerArgs = header.split("\\s+");

		objectType = MTXOBJECT.getEnum(headerArgs[1]);
		if (objectType == null)
			throw new IOException("Illegal or unsupported object type: "+headerArgs[1]);
		if (objectType == MTXOBJECT.VECTOR)
			throw new IOException("Vector objects are not supported at this time");

		format = MTXFORMAT.getEnum(headerArgs[2]);
		if (format == null)
			throw new IOException("Illegal or unsupported format: "+headerArgs[2]);

		type = MTXTYPE.getEnum(headerArgs[3]);
		if (type == null)
			throw new IOException("Illegal or unsupported type: "+headerArgs[3]);
		if (type == MTXTYPE.COMPLEX || type == MTXTYPE.PATTERN)
			throw new IOException("Complex and pattern types are not supported at this time");

		sym = MTXSYMMETRY.getEnum(headerArgs[4]);
		if (sym == null)
			throw new IOException("Illegal or unsupported symmetry: "+headerArgs[4]);
		if (sym == MTXSYMMETRY.HERMITIAN)
			throw new IOException("Hermitian symmetry is not supported at this time");
	}

	private void readArrayLine(int row, int col, BufferedReader reader) throws IOException {
		String line = reader.readLine();
		// Skip over blank lines
		while (line.trim().length() == 0)
			line = reader.readLine();
		if (type == MTXTYPE.INTEGER) {
			intMatrix[row][col] = Integer.parseInt(line.trim());
		} else if (type == MTXTYPE.REAL) {
			doubleMatrix[row][col] = Double.parseDouble(line.trim());
		}
	}

	private void readCoordinateLine(int index, BufferedReader reader) throws IOException {
		String line = reader.readLine();
		// Skip over blank lines
		while (line.trim().length() == 0)
			line = reader.readLine();

		// We should have exactly three value: row, col, value
		String[] vals = line.split("\\s+");

		// Subtract 1 to make everything 0 relative
		intMatrix[index][0] = Integer.parseInt(vals[0])-1;
		intMatrix[index][1] = Integer.parseInt(vals[1])-1;
		if (colIndex[intMatrix[index][1]] < 0) {
			colIndex[intMatrix[index][1]] = index;
		}
		if (type == MTXTYPE.INTEGER) {
			intMatrix[index][2] = Integer.parseInt(vals[2]);
		} else if (type == MTXTYPE.REAL) {
			doubleArray[index] = Double.parseDouble(vals[2]);
		}
	}

	private void createColumns(CyTable table, List<String[]> labels) {
		for (String[] lbl: labels) {
			String columnLabel = "MTX::"+lbl[0];
			table.createColumn(columnLabel, Double.class, true);
		}
	}

	private void createRows(CyTable table, List<String[]> rowLabels, List<String[]> colLabels) {
		if (format == MTXFORMAT.COORDINATE) {
			for (int index = 0; index < nonZeros; index++) {
				int row = intMatrix[index][0];
				int col = intMatrix[index][1];
				if (transposed) { int rtmp = row; row = col; col = rtmp; }
				String rowLabel = rowLabels.get(row)[0];
				CyRow cyRow = table.getRow(rowLabel);
				String colLabel = "MTX::"+colLabels.get(col)[0];
				if (type == MTXTYPE.REAL) {
					double v = doubleArray[index];
					cyRow.set(colLabel, Double.valueOf(v));
				} else if (type == MTXTYPE.INTEGER) {
					int v = intMatrix[index][2];
					cyRow.set(colLabel, Double.valueOf(v));
				}
			}
		} else if (format == MTXFORMAT.ARRAY) {
			for (int row = 0; row < rowLabels.size(); row++) {
				String rowLabel = rowLabels.get(row)[0];
				CyRow cyRow = table.getRow(rowLabel);
				for (int col = 0; col < colLabels.size(); col++) {
					String colLabel = "MTX::"+colLabels.get(col)[0];
					int r = row;
					int c = col;
					if (transposed) { int rtmp = r; r = c; c = rtmp; }
					if (type == MTXTYPE.REAL) {
						cyRow.set(colLabel, Double.valueOf(doubleMatrix[r][c]));
					} else if (type == MTXTYPE.INTEGER) {
						cyRow.set(colLabel, Double.valueOf(intMatrix[r][c]));
					}
				}
			}
		}
	}

	/**
	 * Binary search for the entry at (row, col) in a coordinate-format matrix.
	 *
	 * @return the index into the coordinate arrays, or -1 if there is no entry
	 */
	private int findIndex(int row, int col) {
		int index1 = colIndex[col];
		if (index1 < 0) return Integer.MIN_VALUE;

		int index2 = colIndex[++col]-1;

		int indexMid = index1+(index2-index1)/2;
		int index = -1;
		while (index < 0) {
			index = compare(index1, index2, indexMid, row);
			if (index == -3) {
				return -1;
			} else if (index == -2) {
				index2 = indexMid;
				indexMid = index1+(index2-index1)/2;
				if (index2 == indexMid)
					return -1;
			} else if (index == -1) {
				index1 = indexMid;
				indexMid = index1+(index2-index1)/2;
				if (index1 == indexMid)
					return -1;
			}
		}
		return index;
	}

	private int compare(int index1, int index2, int indexMid, int row) {
		if (intMatrix[index1][0] > row || intMatrix[index2][0] < row)
			return -3;
		if (intMatrix[index1][0] < row && intMatrix[indexMid][0] > row)
			return -2;
		if (intMatrix[indexMid][0] < row && intMatrix[index2][0] > row)
			return -1;
		if (intMatrix[index1][0] == row) return index1;
		if (intMatrix[indexMid][0] == row) return indexMid;
		return index2;
	}

	private double[][] getDoubleMatrix(boolean transpose, BitSet excludeRows) {
		int excludeSize = 0;
		if (excludeRows != null)
			excludeSize = excludeRows.cardinality();
		if (transpose)
			return new double[nCols][nRows-excludeSize];
		else
			return new double[nRows-excludeSize][nCols];
	}

	private String[] getDims(BufferedReader reader) throws IOException {
		String header = reader.readLine();
		parseHeader(header);

		// Now, read until we find the dimensions
		comments = new ArrayList<>();
		String line = reader.readLine();
		while (line.startsWith(COMMENT) || line.trim().length() == 0) {
			if (line.startsWith(COMMENT))
				comments.add(line);
			line = reader.readLine();
		}

		System.out.println("Header line = "+line);

		// at this point, line should have our dimensions.
		// if we have a coordinate, we want three values, otherwise we want two
		String[] dims = line.split("\\s+");
		nRows = Integer.parseInt(dims[0]);
		nCols = Integer.parseInt(dims[1]);
		return dims;
	}

	private int[][] getIntegerMatrix(boolean transpose, BitSet excludeRows) {
		int excludeSize = 0;
		if (excludeRows != null)
			excludeSize = excludeRows.cardinality();
		if (transpose)
			return new int[nCols][nRows-excludeSize];
		else
			return new int[nRows-excludeSize][nCols];
	}

	/**
	 * A minimal buffered line reader.
	 */
	class MyBufferedReader {
		InputStream in;
		int count = -1;
		int offset = 0;
		byte[] buffer = new byte[8192];

		public MyBufferedReader(InputStream in) {
			this.in = in;
		}

		public String readLine() throws IOException {
			if (count < 0) {
				count = in.read(buffer);
				if (count < 0) return null;
				offset = 0;
			}

			byte[] buff2 = new byte[8192];
			int charOffset = 0;
			while (true) {
				while (offset < count) {
					if (buffer[offset] == '\n' || buffer[offset] == '\r') {
						String line = new String(Arrays.copyOfRange(buff2, 0, charOffset));
						offset++;
						return line;
					}
					buff2[charOffset++] = buffer[offset++];
				}
				// We ran out of characters, so get some more
				buffer = new byte[8192];
				count = in.read(buffer);
				if (count < 0) return null;
				offset = 0;
			}
		}

		public void printBuffer() {
			System.out.println("Buffer: '"+(new String(buffer))+"'");
		}
	}

	/**
	 * Write the matrix and its row and column labels to a zip file, using the
	 * file names the web service expects.
	 */
	private void writeZip(File zipFile, String path) throws IOException {
		try (ZipOutputStream outStream = new ZipOutputStream(new BufferedOutputStream(new FileOutputStream(zipFile)))) {
			outStream.putNextEntry(new ZipEntry(path+"/matrix.mtx"));
			writeMTX(null, outStream);
			outStream.closeEntry();

			outStream.putNextEntry(new ZipEntry(path+"/genes.tsv"));
			CSVWriter.writeCSV(outStream, rowTable);
			outStream.closeEntry();

			outStream.putNextEntry(new ZipEntry(path+"/barcodes.tsv"));
			CSVWriter.writeCSV(outStream, colTable);
			outStream.closeEntry();
		}
	}
}
