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
import java.util.stream.IntStream;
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
import edu.ucsf.rbvi.scNetViz.internal.utils.NumberUtils;

/**
 * An expression matrix read from (and written to) the
 * <a href="https://math.nist.gov/MatrixMarket/formats.html">Matrix Market</a>
 * format, in either array (dense) or coordinate (sparse) form, with integer or
 * real values.  Row (gene) and column (cell) labels come from separate
 * .mtx_rows/.mtx_cols tables.  {@link #create} makes one from data that was read
 * from another format.
 * <p>
 * The values are always stored in compressed columns, which takes 12 bytes for
 * each one: column c has the values from columnStarts[c] up to columnStarts[c+1],
 * in order of their rows.  Values that aren't in the file are missing (NaN).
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
	private int[] columnStarts;
	private int[] rowIndices;
	private double[] values;

	private List<String[]> rowTable;
	private List<String[]> colTable;
	private BitSet controls;

	/**
	 * Matrices with more values than this take minutes to upload, so we wait until
	 * a remote calculation needs them.
	 */
	private static final long MAX_BACKGROUND_UPLOAD = 10_000_000;

	/** How many values to read between progress updates */
	private static final int PROGRESS_INTERVAL = 1_000_000;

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
	}

	/**
	 * Create a matrix from data that didn't come from a Matrix Market file.
	 *
	 * @param manager the scNetViz manager
	 * @param name the name of the matrix
	 * @param nRows the number of rows (genes)
	 * @param columnStarts where each column (cell) starts in the other arrays, and the total number of values
	 * @param rowIndices the row of each value.  This is sorted if necessary.
	 * @param values the values
	 * @param rowTable the row labels, with the one to use at index 1 if there is more than one
	 * @param colTable the column labels, with the one to use at index 1 if there is more than one
	 * @return the matrix
	 */
	public static MatrixMarket create(ScNVManager manager, String name, int nRows, int[] columnStarts,
	                                  int[] rowIndices, double[] values,
	                                  List<String[]> rowTable, List<String[]> colTable) {
		MatrixMarket matrix = new MatrixMarket(manager);
		matrix.name = name;
		matrix.nRows = nRows;
		matrix.nCols = columnStarts.length-1;
		matrix.nonZeros = columnStarts[matrix.nCols];
		matrix.objectType = MTXOBJECT.MATRIX;
		matrix.format = MTXFORMAT.COORDINATE;
		matrix.sym = MTXSYMMETRY.GENERAL;
		matrix.type = MTXTYPE.INTEGER;
		for (int i = 0; i < matrix.nonZeros; i++) {
			if (values[i] != (int)values[i]) {
				matrix.type = MTXTYPE.REAL;
				break;
			}
		}
		matrix.columnStarts = columnStarts;
		matrix.rowIndices = rowIndices;
		matrix.values = values;
		matrix.sortRows();
		matrix.setRowTable(rowTable, 1);
		matrix.setColumnTable(colTable, 1);
		return matrix;
	}

	/** @return where each column starts in the other two arrays.  Don't change this. */
	public int[] getColumnStarts() { return columnStarts; }

	/** @return the row of each value, in order in each column.  Don't change this. */
	public int[] getRowIndices() { return rowIndices; }

	/** @return the values, without any missing ones.  Don't change this. */
	public double[] getValues() { return values; }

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
	 * Start uploading the matrix in the background, so that it is ready when a
	 * remote calculation needs it.  Does nothing for large matrices.
	 *
	 * @param exp the experiment this matrix belongs to
	 * @param checkServer see {@link #upload}
	 */
	public void uploadInBackground(Experiment exp, boolean checkServer) {
		if (nonZeros <= MAX_BACKGROUND_UPLOAD)
			new Thread(() -> upload(exp, checkServer, null)).start();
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

		if (FileUtils.isGzip(mmInputName)) {
			stream = FileUtils.getGzipStream(stream);
		}

		BufferedReader reader = new BufferedReader(new InputStreamReader(stream, "UTF-8"), 1 << 16);
		// Read the first line
		String[] dims = getDims(reader);
		if (format == MTXFORMAT.ARRAY) {
			readArray(taskMonitor, reader);
		} else {
			nonZeros = Integer.parseInt(dims[2]);
			readCoordinates(taskMonitor, reader);
		}
		if (taskMonitor != null)
			taskMonitor.showMessage(TaskMonitor.Level.INFO, "MTX read complete");
	}

	/** Read a dense matrix, which has all of the values in the first column, and then the next column */
	private void readArray(TaskMonitor monitor, BufferedReader reader) throws IOException {
		columnStarts = new int[nCols+1];
		rowIndices = new int[Math.max(16, nRows)];
		values = new double[rowIndices.length];
		nonZeros = 0;
		for (int col = 0; col < nCols; col++) {
			for (int row = 0; row < nRows; row++) {
				String line = readLine(reader);
				double value = NumberUtils.parseDouble(line, 0, line.length());
				if (value == 0.0) continue;
				if (nonZeros == values.length) {
					int size = NumberUtils.grow(nonZeros);
					rowIndices = Arrays.copyOf(rowIndices, size);
					values = Arrays.copyOf(values, size);
				}
				rowIndices[nonZeros] = row;
				values[nonZeros++] = value;
			}
			columnStarts[col+1] = nonZeros;
			if (monitor != null) monitor.setProgress((col+1.0)/nCols);
		}
		rowIndices = Arrays.copyOf(rowIndices, nonZeros);
		values = Arrays.copyOf(values, nonZeros);
		// That's how we keep it, and how we write it
		format = MTXFORMAT.COORDINATE;
	}

	private void readCoordinates(TaskMonitor monitor, BufferedReader reader) throws IOException {
		rowIndices = new int[nonZeros];
		values = new double[nonZeros];
		int[] columns = new int[nonZeros];
		columnStarts = new int[nCols+1];
		boolean inOrder = true;
		for (int index = 0; index < nonZeros; index++) {
			if (monitor != null && index % PROGRESS_INTERVAL == 0 && nonZeros > PROGRESS_INTERVAL) {
				monitor.setProgress((double)index/nonZeros);
				monitor.setStatusMessage(String.format("Reading matrix: %d of %d million values",
				                                       index/1_000_000, nonZeros/1_000_000));
			}
			String line = readLine(reader);
			try {
				// We should have exactly three values: row, col, value
				int start = NumberUtils.skipSpaces(line, 0);
				int end = NumberUtils.skipToSpace(line, start);
				// Subtract 1 to make everything 0 relative
				int row = Integer.parseInt(line.substring(start, end)) - 1;
				start = NumberUtils.skipSpaces(line, end);
				end = NumberUtils.skipToSpace(line, start);
				int col = Integer.parseInt(line.substring(start, end)) - 1;
				start = NumberUtils.skipSpaces(line, end);
				end = NumberUtils.skipToSpace(line, start);
				if (row < 0 || row >= nRows || col < 0 || col >= nCols)
					throw new IOException("the position is outside of the matrix");
				rowIndices[index] = row;
				columns[index] = col;
				values[index] = NumberUtils.parseDouble(line, start, end);
				columnStarts[col+1]++;
				if (index > 0 && col < columns[index-1]) inOrder = false;
			} catch (NumberFormatException | IOException e) {
				throw new IOException("Can't read value "+(index+1)+" ('"+line+"'): "+e.getMessage());
			}
		}
		for (int col = 0; col < nCols; col++) columnStarts[col+1] += columnStarts[col];

		if (!inOrder) {
			int[] next = Arrays.copyOf(columnStarts, nCols);
			int[] newRows = new int[nonZeros];
			double[] newValues = new double[nonZeros];
			for (int index = 0; index < nonZeros; index++) {
				int position = next[columns[index]]++;
				newRows[position] = rowIndices[index];
				newValues[position] = values[index];
			}
			rowIndices = newRows;
			values = newValues;
		}
		columns = null;
		sortRows();
	}

	/** Put the values in each column in order of their rows, if they aren't already */
	private void sortRows() {
		IntStream.range(0, nCols).parallel().forEach(col -> {
			int start = columnStarts[col];
			int end = columnStarts[col+1];
			boolean increasing = true;
			for (int i = start+1; i < end && increasing; i++)
				increasing = rowIndices[i] >= rowIndices[i-1];
			if (increasing) return;
			// Sort by the row, and then the original position
			long[] order = new long[end-start];
			double[] original = Arrays.copyOfRange(values, start, end);
			for (int i = 0; i < order.length; i++)
				order[i] = ((long)rowIndices[start+i] << 32) | i;
			Arrays.sort(order);
			for (int i = 0; i < order.length; i++) {
				rowIndices[start+i] = (int)(order[i] >>> 32);
				values[start+i] = original[(int)order[i]];
			}
		});
	}

	/** Get the next line that isn't blank */
	private String readLine(BufferedReader reader) throws IOException {
		String line = reader.readLine();
		while (line != null && line.trim().isEmpty())
			line = reader.readLine();
		if (line == null)
			throw new IOException("The file ended before the end of the matrix");
		return line;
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
		int[] newRows = getNewRows(excludeControls);
		boolean flip = transpose != transposed;
		int[][] newArray = flip ? new int[nCols][newRows[nRows]] : new int[newRows[nRows]][nCols];
		for (int[] row: newArray) Arrays.fill(row, missing);
		for (int col = 0; col < nCols; col++) {
			for (int index = columnStarts[col]; index < columnStarts[col+1]; index++) {
				int row = newRows[rowIndices[index]];
				if (row < 0) continue;
				int value = (int)Math.round(values[index]);
				if (flip) newArray[col][row] = value;
				else newArray[row][col] = value;
			}
		}
		return newArray;
	}

	/**
	 * Get where each row goes when some of them are left out.
	 *
	 * @param excludeControls if true, leave out the controls
	 * @return the new index of each row, or -1 to leave it out, followed by the number of new rows
	 */
	private int[] getNewRows(boolean excludeControls) {
		BitSet excludeRows = excludeControls ? findControls() : new BitSet();
		int[] newRows = new int[nRows+1];
		int count = 0;
		for (int row = 0; row < nRows; row++)
			newRows[row] = excludeRows.get(row) ? -1 : count++;
		newRows[nRows] = count;
		return newRows;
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
		double value = getDoubleValue(row, col);
		return Double.isNaN(value) ? Integer.MIN_VALUE : (int)Math.round(value);
	}

	public double getDoubleValue(int row, int col) {
		if (transposed) { int rtmp = row; row = col; col = rtmp; }
		int index = Arrays.binarySearch(rowIndices, columnStarts[col], columnStarts[col+1], row);
		return index < 0 ? Double.NaN : values[index];
	}

	public double[][] getDoubleMatrix(double missing) {
		return getDoubleMatrix(missing, false);
	}

	public double[][] getDoubleMatrix(double missing, boolean transpose) {
		return getDoubleMatrix(missing, transpose, false);
	}

	public double[][] getDoubleMatrix(double missing, boolean transpose, boolean excludeControls) {
		int[] newRows = getNewRows(excludeControls);
		boolean flip = transpose != transposed;
		double[][] newArray = flip ? new double[nCols][newRows[nRows]] : new double[newRows[nRows]][nCols];
		for (double[] row: newArray) Arrays.fill(row, missing);
		for (int col = 0; col < nCols; col++) {
			for (int index = columnStarts[col]; index < columnStarts[col+1]; index++) {
				int row = newRows[rowIndices[index]];
				if (row < 0) continue;
				if (flip) newArray[col][row] = values[index];
				else newArray[row][col] = values[index];
			}
		}
		return newArray;
	}

	public int getIntegerValue(String rowLabel, String colLabel) {
		double value = getDoubleValue(rowLabel, colLabel);
		return Double.isNaN(value) ? Integer.MIN_VALUE : (int)Math.round(value);
	}

	public double getDoubleValue(String rowLabel, String colLabel) {
		int row = findLabel(getRowLabels(), getNRows(), rowLabel);
		int col = findLabel(getColLabels(), getNCols(), colLabel);
		return row < 0 || col < 0 ? Double.NaN : getDoubleValue(row, col);
	}

	/** @return the index of the row or column, or -1 if there isn't one with that label */
	private static int findLabel(List<String[]> labels, int count, String label) {
		// There may be an extra label for the header
		int offset = labels.size()-count;
		for (int i = 0; i < count; i++)
			if (labels.get(i+offset)[0].equals(label)) return i;
		return -1;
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
		writer.write(nRows+" "+nCols+" "+nonZeros+"\n");

		// Output data
		for (int col = 0; col < nCols; col++) {
			for (int index = columnStarts[col]; index < columnStarts[col+1]; index++) {
				writer.write((rowIndices[index]+1)+" "+(col+1)+" ");
				if (type.equals(MTXTYPE.INTEGER))
					writer.write((long)values[index]+"\n");
				else
					writer.write(values[index]+"\n");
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

	private void createColumns(CyTable table, List<String[]> labels) {
		for (String[] lbl: labels) {
			String columnLabel = "MTX::"+lbl[0];
			table.createColumn(columnLabel, Double.class, true);
		}
	}

	private void createRows(CyTable table, List<String[]> rowLabels, List<String[]> colLabels) {
		for (int c = 0; c < nCols; c++) {
			for (int index = columnStarts[c]; index < columnStarts[c+1]; index++) {
				int row = rowIndices[index];
				int col = c;
				if (transposed) { int rtmp = row; row = col; col = rtmp; }
				CyRow cyRow = table.getRow(rowLabels.get(row)[0]);
				cyRow.set("MTX::"+colLabels.get(col)[0], Double.valueOf(values[index]));
			}
		}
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
		String[] dims = line.trim().split("\\s+");
		if (dims.length < (format == MTXFORMAT.ARRAY ? 2 : 3))
			throw new IOException("Can't read the size of the matrix: '"+line+"'");
		nRows = Integer.parseInt(dims[0]);
		nCols = Integer.parseInt(dims[1]);
		return dims;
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
