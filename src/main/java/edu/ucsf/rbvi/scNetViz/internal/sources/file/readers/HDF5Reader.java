package edu.ucsf.rbvi.scNetViz.internal.sources.file.readers;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.lang.reflect.Array;
import java.nio.ByteBuffer;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.cytoscape.work.TaskMonitor;

import edu.ucsf.rbvi.scNetViz.internal.utils.NumberUtils;

import io.jhdf.HdfFile;
import io.jhdf.api.Attribute;
import io.jhdf.api.Dataset;
import io.jhdf.api.dataset.ChunkedDataset;
import io.jhdf.api.Group;
import io.jhdf.api.Node;
import io.jhdf.exceptions.HdfException;
import io.jhdf.filter.FilterManager;

/**
 * Reads the two kinds of HDF5 files that usually have single-cell data: feature-barcode matrices from 10x Genomics
 * (.h5), and AnnData files (.h5ad), which scanpy uses.
 * <p>
 * scNetViz compares the means of the values, so they shouldn't be logarithms.  If scanpy calculated the log of the
 * values in an AnnData file, this reverses it.  Files from CZ CELLxGENE always have the original counts, so this uses
 * those instead: their main matrix can be transformed in any way, without a note that says how.
 */
public class HDF5Reader {
	private static final byte[] SIGNATURE = {(byte)0x89, 'H', 'D', 'F', '\r', '\n', 0x1a, '\n'};
	/** Annotations with more groups than this are probably identifiers */
	private static final int MAX_GROUPS = 200;
	private static final String UNASSIGNED = "unassigned";
	private static final String ONTOLOGY_SUFFIX = "_ontology_term_id";
	/** The log of any number that is likely to be in the file is less than this */
	private static final double MAX_LOG = 30;
	/** The same, when there isn't a note that these are logs.  This is the log of 3 million. */
	private static final double MAX_UNMARKED_LOG = 15;
	/** Counts are scaled to this total for each cell, the same as in the Single Cell Expression Atlas */
	private static final double COUNTS_PER_MILLION = 1e6;
	/** How much of a dense matrix to read at the same time */
	private static final int BLOCK_VALUES = 1 << 24;
	/** Read longer lists a chunk at a time */
	private static final int MIN_CHUNKED = 1 << 20;
	private static final int MAX_LENGTH = Integer.MAX_VALUE-8;
	private static final String[] NAME_COLUMNS = {"feature_name", "gene_symbols", "gene_symbol", "gene_name",
	                                              "gene_names", "symbol", "gene_ids", "gene_id"};

	static {
		FilterManager.addFilter(new LzfFilter());
	}

	private final HdfFile file;
	private final TaskMonitor monitor;

	private HDF5Reader(HdfFile file, TaskMonitor monitor) {
		this.file = file;
		this.monitor = monitor;
	}

	/** @return true if this is an HDF5 file, whatever it is named */
	public static boolean isHDF5(File file) {
		byte[] start = new byte[SIGNATURE.length];
		try (InputStream stream = new FileInputStream(file)) {
			int length = 0;
			while (length < start.length) {
				int read = stream.read(start, length, start.length-length);
				if (read < 0) return false;
				length += read;
			}
			return Arrays.equals(start, SIGNATURE);
		} catch (IOException e) {
			return false;
		}
	}

	/**
	 * @throws IOException if it can't be read, or doesn't have single-cell data
	 */
	public static ExpressionData read(File path, TaskMonitor monitor) throws IOException {
		try (HdfFile file = new HdfFile(path)) {
			HDF5Reader reader = new HDF5Reader(file, monitor);
			if (file.getChildren().containsKey("obs") && file.getChildren().containsKey("var"))
				return reader.readAnnData();
			return reader.read10x();
		} catch (HdfException | IndexOutOfBoundsException | ClassCastException | NegativeArraySizeException e) {
			throw new IOException("Can't read this HDF5 file: "+e, e);
		}
	}

	private void log(TaskMonitor.Level level, String message) {
		if (monitor != null) monitor.showMessage(level, message);
	}

	// 10x Genomics

	private ExpressionData read10x() throws IOException {
		// Before version 3 of Cell Ranger, there is a group for each genome instead
		Group matrix = null;
		for (Node node: file.getChildren().values()) {
			if (!(node instanceof Group)) continue;
			Set<String> names = ((Group)node).getChildren().keySet();
			if (!names.containsAll(Arrays.asList("barcodes", "data", "indices", "indptr", "shape"))) continue;
			if (matrix == null) matrix = (Group)node;
			else log(TaskMonitor.Level.WARN, "Only using the genome "+matrix.getName()+", and not "+node.getName());
		}
		if (matrix == null)
			throw new IOException("This doesn't have a matrix from 10x Genomics or AnnData");

		ExpressionData data = new ExpressionData();
		data.nGenes = toInts(getData(matrix, "shape"))[0];
		data.starts = toInts(getData(matrix, "indptr"));
		data.genes = toInts(getData(matrix, "indices"));
		data.values = toDoubles(getData(matrix, "data"));
		data.cellTable = new ArrayList<>();
		for (String barcode: toStrings(getData(matrix, "barcodes"))) data.cellTable.add(new String[] {barcode});

		String[] ids, names, types = null;
		if (matrix.getChildren().containsKey("features")) {
			Group features = (Group)matrix.getChild("features");
			ids = toStrings(getData(features, "id"));
			names = toStrings(getData(features, "name"));
			if (features.getChildren().containsKey("feature_type"))
				types = toStrings(getData(features, "feature_type"));
		} else {
			ids = toStrings(getData(matrix, "genes"));
			names = toStrings(getData(matrix, "gene_names"));
		}
		data.geneTable = new ArrayList<>();
		for (int i = 0; i < ids.length; i++) data.geneTable.add(new String[] {ids[i], ids[i], names[i]});
		check(data);
		if (types != null) data.removeOtherFeatures(types);
		data.removeZeros();
		data.removeEmptyCells();
		return data;
	}

	private static void check(ExpressionData data) throws IOException {
		int total = data.starts[data.starts.length-1];
		if (data.cellTable.size() != data.starts.length-1 || data.geneTable.size() != data.nGenes ||
		    data.genes.length < total || data.values.length < total)
			throw new IOException("The size of the matrix is different from the number of names");
		for (int i = 1; i < data.starts.length; i++)
			if (data.starts[i] < data.starts[i-1]) throw new IOException("The matrix isn't valid");
		for (int i = 0; i < total; i++)
			if (data.genes[i] < 0 || data.genes[i] >= data.nGenes) throw new IOException("The matrix isn't valid");
	}

	// AnnData

	private ExpressionData readAnnData() throws IOException {
		Node x = file.getChildren().get("X");
		// Old versions have "raw.X" instead of a group
		Node raw = file.getChildren().get("raw");
		Map<String, Node> rawNodes = raw instanceof Group ? ((Group)raw).getChildren() : file.getChildren();
		String prefix = raw instanceof Group ? "" : "raw.";
		Node rawX = rawNodes.get(prefix+"X");
		Node rawVar = rawNodes.get(prefix+"var");
		Table cells = new Table(file.getChild("obs"));

		ExpressionData data = null;
		if (isCellxGene()) {
			boolean hasRaw = rawX != null && rawVar != null;
			if (hasRaw || x != null)
				data = readMatrix(hasRaw ? rawX : x, cells, new Table(hasRaw ? rawVar : file.getChild("var")));
			if (data != null && data.isCounts()) {
				data.normalize(COUNTS_PER_MILLION);
				log(TaskMonitor.Level.INFO, "Using the original counts, as counts per million for each cell");
				readAnnotations(cells, data);
				return data;
			}
			data = null;
		}

		boolean negative = false;
		if (x != null) {
			data = readMatrix(x, cells, new Table(file.getChild("var")));
			for (int i = 0; i < data.values.length && !negative; i++) negative = data.values[i] < 0.0;
		}
		// Scaling makes some of them negative
		if ((x == null || negative) && rawX != null && rawVar != null) {
			data = null;
			data = readMatrix(rawX, cells, new Table(rawVar));
			log(TaskMonitor.Level.INFO, "Using the values from 'raw', because "+
			    (x == null ? "there isn't a main matrix" : "the main matrix is scaled"));
		} else if (data == null) {
			throw new IOException("This AnnData file doesn't have a matrix");
		} else if (negative) {
			log(TaskMonitor.Level.WARN, "The matrix has negative values, so it was probably scaled.  "+
			    "Fold changes won't be correct.");
		}
		undoLog(data);
		readAnnotations(cells, data);
		return data;
	}

	/** @return true if this is in the format that CZ CELLxGENE requires, which has the original counts */
	private boolean isCellxGene() {
		Node uns = file.getChildren().get("uns");
		Node reference = uns instanceof Group ? ((Group)uns).getChildren().get("schema_reference") : null;
		return reference instanceof Dataset &&
		       String.valueOf(((Dataset)reference).getData()).contains("chanzuckerberg/single-cell-curation");
	}

	private void readAnnotations(Table cells, ExpressionData data) {
		for (String name: cells.columns.keySet()) {
			if (name.equals(cells.indexName)) continue;
			// These are the same groups as the column with their names
			if (name.endsWith(ONTOLOGY_SUFFIX) &&
			    cells.columns.containsKey(name.substring(0, name.length()-ONTOLOGY_SUFFIX.length()))) continue;
			String[] groups;
			try {
				groups = cells.getGroups(name);
			} catch (IOException | HdfException e) {
				// We can still use everything else
				log(TaskMonitor.Level.WARN, "Can't read the annotation '"+name+"': "+e.getMessage());
				continue;
			}
			if (groups == null || groups.length != data.cellTable.size()) continue;
			int count = new HashSet<>(Arrays.asList(groups)).size();
			if (count > 1 && count <= MAX_GROUPS) data.annotations.put(name, groups);
		}
	}

	/**
	 * scanpy makes a note when it calculates the log of the values, but not everything else does.  If there isn't
	 * one, the largest value shows it: without the log, some genes have more than that in any data that was
	 * normalized to a usual total.
	 */
	private void undoLog(ExpressionData data) {
		Node uns = file.getChildren().get("uns");
		Node log1p = uns instanceof Group ? ((Group)uns).getChildren().get("log1p") : null;
		double max = log1p == null ? MAX_UNMARKED_LOG : MAX_LOG;
		// They may have been replaced by the original counts
		boolean integers = true;
		for (double value: data.values) {
			if (value < 0.0 || value > max) return;
			integers &= value == Math.rint(value);
		}
		if (integers) return;
		double base = 0.0;
		if (log1p instanceof Group && ((Group)log1p).getChildren().get("base") instanceof Dataset) {
			Object value = ((Dataset)((Group)log1p).getChild("base")).getData();
			if (value instanceof Number) base = ((Number)value).doubleValue();
		}
		double scale = base > 0.0 ? Math.log(base) : 1.0;
		for (int i = 0; i < data.values.length; i++) data.values[i] = Math.expm1(data.values[i]*scale);
		log(TaskMonitor.Level.INFO, log1p == null ?
		    "The values look like logarithms, so they were converted back" :
		    "The values are logarithms, so they were converted back");
	}

	private ExpressionData readMatrix(Node node, Table cells, Table genes) throws IOException {
		ExpressionData data = new ExpressionData();
		data.cellTable = new ArrayList<>();
		for (String name: cells.getIndex()) data.cellTable.add(new String[] {name});
		data.geneTable = new ArrayList<>();
		String[] ids = genes.getIndex();
		String[] names = null;
		for (String column: NAME_COLUMNS) {
			if (names == null && genes.columns.containsKey(column) && !column.equals(genes.indexName))
				names = genes.getStrings(column);
		}
		for (int i = 0; i < ids.length; i++)
			data.geneTable.add(names == null ? new String[] {ids[i], ids[i]} : new String[] {ids[i], ids[i], names[i]});
		data.nGenes = ids.length;

		if (node instanceof Dataset) {
			readDense((Dataset)node, data);
		} else {
			Group group = (Group)node;
			int[] starts = toInts(getData(group, "indptr"));
			int[] indices = readInts(group, "indices");
			double[] values = readDoubles(group, "data");
			String format = getString(group, "encoding-type");
			if (format == null) format = getString(group, "h5sparse_format");
			if (format == null) throw new IOException("This AnnData file has an unknown type of matrix");
			if (format.startsWith("csc")) {
				// It has the values for each gene together
				if (starts.length-1 != ids.length)
					throw new IOException("The size of the matrix is different from the number of names");
				for (int cell: indices)
					if (cell < 0 || cell >= data.cellTable.size()) throw new IOException("The matrix isn't valid");
				data.genes = new int[values.length];
				data.values = new double[values.length];
				data.starts = ExpressionData.transpose(data.cellTable.size(), starts, indices, values, data.genes, data.values);
			} else {
				data.starts = starts;
				data.genes = indices;
				data.values = values;
			}
		}
		check(data);
		data.removeZeros();
		return data;
	}

	/** This has a row for each cell, and can be very large, so only read some of them at once */
	private void readDense(Dataset matrix, ExpressionData data) throws IOException {
		int[] size = matrix.getDimensions();
		if (size.length != 2 || size[0] != data.cellTable.size() || size[1] != data.nGenes)
			throw new IOException("The size of the matrix is different from the number of names");
		int block = Math.max(1, BLOCK_VALUES/Math.max(1, size[1]));
		if (matrix instanceof ChunkedDataset) {
			// Don't read any of the chunks twice
			int chunk = ((ChunkedDataset)matrix).getChunkDimensions()[0];
			block = Math.max(1, block/chunk)*chunk;
		}
		data.starts = new int[size[0]+1];
		data.genes = new int[1 << 16];
		data.values = new double[1 << 16];
		int count = 0;
		for (int first = 0; first < size[0]; first += block) {
			int rows = Math.min(block, size[0]-first);
			double[][] part = readRows(matrix, first, rows);
			for (int i = 0; i < rows; i++) {
				double[] row = part[i];
				for (int gene = 0; gene < row.length; gene++) {
					if (row[gene] == 0.0) continue;
					if (count == data.values.length) {
						int length = NumberUtils.grow(count);
						data.genes = Arrays.copyOf(data.genes, length);
						data.values = Arrays.copyOf(data.values, length);
					}
					data.genes[count] = gene;
					data.values[count++] = row[gene];
				}
				data.starts[first+i+1] = count;
			}
			if (monitor != null) monitor.setProgress((double)(first+rows)/size[0]);
		}
		data.genes = Arrays.copyOf(data.genes, count);
		data.values = Arrays.copyOf(data.values, count);
	}

	/** A pandas DataFrame, which is a group with a dataset for each column, or one compound dataset in old files */
	private class Table {
		/** Either datasets and groups, or arrays */
		final Map<String, ?> columns;
		final Node node;
		final String indexName;

		Table(Node node) {
			this.node = node;
			if (node instanceof Group) {
				columns = ((Group)node).getChildren();
				String name = getString(node, "_index");
				indexName = name != null ? name : columns.containsKey("_index") ? "_index" : "index";
			} else {
				@SuppressWarnings("unchecked")
				Map<String, ?> data = (Map<String, ?>)((Dataset)node).getData();
				columns = data;
				indexName = columns.containsKey("_index") ? "_index" : "index";
			}
		}

		String[] getIndex() throws IOException {
			String[] index = getStrings(indexName);
			if (index == null) throw new IOException("This AnnData file doesn't have names for the cells or genes");
			return index;
		}

		/** @return the column as text, or null if it isn't there */
		String[] getStrings(String name) throws IOException {
			String[] groups = getGroups(name);
			if (groups != null) return groups;
			Object column = columns.get(name);
			if (column instanceof Dataset) column = ((Dataset)column).getData();
			return column == null || !column.getClass().isArray() ? null : toStrings(column);
		}

		/** @return the column if it has categories, text, or true and false, and null if not */
		String[] getGroups(String name) throws IOException {
			Object column = columns.get(name);
			if (column instanceof Group) {
				Group group = (Group)column;
				if (group.getChildren().containsKey("codes") && group.getChildren().containsKey("categories"))
					return getCategories(getData(group, "codes"), getCategoryNames(group.getChild("categories")));
				if (!group.getChildren().containsKey("values")) return null;
				// This can have missing values
				column = getData(group, "values");
				if (!(column instanceof String[]) && !(column instanceof boolean[])) return null;
				String[] values = toStrings(column);
				if (group.getChildren().get("mask") instanceof Dataset) {
					String[] mask = toStrings(getData(group, "mask"));
					for (int i = 0; i < values.length; i++)
						if (mask[i].equalsIgnoreCase("true") || mask[i].equals("1")) values[i] = UNASSIGNED;
				}
				return values;
			}
			Object data = column instanceof Dataset ? ((Dataset)column).getData() : column;
			// Older versions keep the names of the categories somewhere else
			Node names = null;
			if (node instanceof Group && columns.get("__categories") instanceof Group)
				names = ((Group)columns.get("__categories")).getChildren().get(name);
			else if (!(node instanceof Group) && file.getChildren().get("uns") instanceof Group)
				names = ((Group)file.getChild("uns")).getChildren().get(name+"_categories");
			if (names instanceof Dataset && isIntegers(data))
				return getCategories(data, getCategoryNames(names));
			return data instanceof String[] || data instanceof boolean[] ? toStrings(data) : null;
		}

		private String[] getCategoryNames(Node names) throws IOException {
			// This is a group if it can have missing values
			return toStrings(names instanceof Group ? getData((Group)names, "values") : ((Dataset)names).getData());
		}

		private String[] getCategories(Object codes, String[] names) throws IOException {
			int[] values = toInts(codes);
			String[] result = new String[values.length];
			for (int i = 0; i < values.length; i++)
				result[i] = values[i] < 0 || values[i] >= names.length ? UNASSIGNED : names[values[i]];
			return result;
		}
	}

	// Types.  HDF5 has several sizes of integers and floating point numbers.

	private static Object getData(Group group, String name) throws IOException {
		Node node = group.getChildren().get(name);
		if (!(node instanceof Dataset)) throw new IOException("The file doesn't have '"+group.getPath()+name+"'");
		return ((Dataset)node).getData();
	}

	/**
	 * Read one of the chunks that a dataset is stored in.  Dataset.getData(offset, size) can't be used for these: in
	 * the last version of jHDF that works with Java 8, everything after the first chunk is 0.
	 *
	 * @param offset where the chunk starts
	 * @return its values, in one list.  Chunks at the end of the dataset have extra ones.
	 */
	private static Object readChunk(ChunkedDataset dataset, int... offset) {
		int size = 1;
		for (int length: dataset.getChunkDimensions()) size *= length;
		return dataset.getDataType().fillData(ByteBuffer.wrap(dataset.getDecompressedChunk(offset)), new int[] {size}, null);
	}

	/**
	 * @return the list as chunks, or null if it isn't, or it is short enough to read all of it.  Reading the chunks
	 * uses much less memory, and jHDF can't read more than 2 GB at once.
	 */
	private static ChunkedDataset getChunks(Group group, String name) throws IOException {
		Node node = group.getChildren().get(name);
		if (!(node instanceof Dataset) || ((Dataset)node).getDimensions().length != 1) return null;
		if (((Dataset)node).getSize() > MAX_LENGTH) throw new IOException("The matrix has too many values");
		return node instanceof ChunkedDataset && ((Dataset)node).getSize() > MIN_CHUNKED ? (ChunkedDataset)node : null;
	}

	private static int[] readInts(Group group, String name) throws IOException {
		ChunkedDataset list = getChunks(group, name);
		if (list == null) return toInts(getData(group, name));
		int[] result = new int[(int)list.getSize()];
		int chunk = list.getChunkDimensions()[0];
		for (long start = 0; start < result.length; start += chunk)
			System.arraycopy(toInts(readChunk(list, (int)start)), 0, result, (int)start, (int)Math.min(chunk, result.length-start));
		return result;
	}

	private static double[] readDoubles(Group group, String name) throws IOException {
		ChunkedDataset list = getChunks(group, name);
		if (list == null) return toDoubles(getData(group, name));
		double[] result = new double[(int)list.getSize()];
		int chunk = list.getChunkDimensions()[0];
		for (long start = 0; start < result.length; start += chunk)
			System.arraycopy(toDoubles(readChunk(list, (int)start)), 0, result, (int)start, (int)Math.min(chunk, result.length-start));
		return result;
	}

	/** @return some of the rows of a matrix.  If it is in chunks, the first row has to be at the start of one. */
	private static double[][] readRows(Dataset matrix, int first, int rows) throws IOException {
		int columns = matrix.getDimensions()[1];
		double[][] result = new double[rows][];
		if (!(matrix instanceof ChunkedDataset)) {
			Object part = matrix.getData(new long[] {first, 0}, new int[] {rows, columns});
			for (int i = 0; i < rows; i++) result[i] = toDoubles(Array.get(part, i));
			return result;
		}
		for (int i = 0; i < rows; i++) result[i] = new double[columns];
		int[] chunk = ((ChunkedDataset)matrix).getChunkDimensions();
		for (int row = 0; row < rows; row += chunk[0]) {
			for (int column = 0; column < columns; column += chunk[1]) {
				double[] values = toDoubles(readChunk((ChunkedDataset)matrix, first+row, column));
				for (int i = 0; i < Math.min(chunk[0], rows-row); i++)
					System.arraycopy(values, i*chunk[1], result[row+i], column, Math.min(chunk[1], columns-column));
			}
		}
		return result;
	}

	private static String getString(Node node, String name) {
		Attribute attribute = node.getAttributes().get(name);
		Object value = attribute == null ? null : attribute.getData();
		return value instanceof String ? (String)value : null;
	}

	private static boolean isIntegers(Object data) {
		return data instanceof int[] || data instanceof long[] || data instanceof short[] || data instanceof byte[];
	}

	private static int[] toInts(Object data) throws IOException {
		if (data instanceof int[]) return (int[])data;
		if (!isIntegers(data)) throw new IOException("The file has an unexpected type of data");
		int[] result = new int[Array.getLength(data)];
		for (int i = 0; i < result.length; i++) {
			long value = data instanceof long[] ? ((long[])data)[i] : Array.getLong(data, i);
			if (value > Integer.MAX_VALUE) throw new IOException("The matrix has too many values");
			result[i] = (int)value;
		}
		return result;
	}

	private static double[] toDoubles(Object data) throws IOException {
		if (data instanceof double[]) return (double[])data;
		double[] result = new double[data.getClass().isArray() ? Array.getLength(data) : 0];
		if (data instanceof float[]) {
			float[] values = (float[])data;
			for (int i = 0; i < result.length; i++) result[i] = values[i];
		} else if (data instanceof int[]) {
			int[] values = (int[])data;
			for (int i = 0; i < result.length; i++) result[i] = values[i];
		} else if (isIntegers(data)) {
			for (int i = 0; i < result.length; i++) result[i] = Array.getDouble(data, i);
		} else {
			throw new IOException("The file has an unexpected type of data");
		}
		return result;
	}

	private static String[] toStrings(Object data) {
		String[] result = new String[Array.getLength(data)];
		for (int i = 0; i < result.length; i++) {
			Object value = Array.get(data, i);
			result[i] = value == null ? "" : value.toString();
		}
		return result;
	}
}
