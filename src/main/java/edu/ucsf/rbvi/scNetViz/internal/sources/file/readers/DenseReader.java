package edu.ucsf.rbvi.scNetViz.internal.sources.file.readers;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPInputStream;

import org.cytoscape.work.TaskMonitor;

import edu.ucsf.rbvi.scNetViz.internal.utils.NumberUtils;

/**
 * Reads a text file that has all of the values, including zeros, separated by commas, tabs, or semicolons.
 * <p>
 * The first line has the names of the cells, and the first column has the names of the genes (or the reverse).
 * There can be more columns with text before the values start, such as gene symbols.  The first line may leave
 * out the names of those columns, which is how R writes tables.
 */
public class DenseReader {
	private static final int PROGRESS_INTERVAL = 500;

	private final char delimiter;
	private final BufferedReader reader;
	private int lineNumber = 0;

	private int count = 0;
	private int[] indices = new int[1 << 16];
	private double[] values = new double[1 << 16];

	private DenseReader(BufferedReader reader, char delimiter) {
		this.reader = reader;
		this.delimiter = delimiter;
	}

	/**
	 * @param file the file, which can be compressed with gzip
	 * @param cellsInRows true if there is a line for each cell instead of each gene
	 * @throws IOException if it can't be read, or isn't in this format
	 */
	public static ExpressionData read(File file, boolean cellsInRows, TaskMonitor monitor) throws IOException {
		long size = Math.max(1, file.length());
		long[] position = {0};
		try (InputStream counter = new FileInputStream(file) {
			@Override
			public int read(byte[] buffer, int offset, int length) throws IOException {
				int result = super.read(buffer, offset, length);
				if (result > 0) position[0] += result;
				return result;
			}
		}; BufferedInputStream stream = new BufferedInputStream(counter, 1 << 16)) {
			stream.mark(2);
			boolean gzip = stream.read() == 0x1f && stream.read() == 0x8b;
			stream.reset();
			BufferedReader reader = new BufferedReader(
				new InputStreamReader(gzip ? new GZIPInputStream(stream, 1 << 16) : stream, "UTF-8"), 1 << 16);

			int skipped = 0;
			String header = reader.readLine();
			while (header != null && (header.trim().isEmpty() || header.startsWith("#"))) {
				header = reader.readLine();
				skipped++;
			}
			if (header == null) throw new IOException("The file is empty");
			if (header.indexOf('\0') >= 0) throw new IOException("This isn't a text file");
			if (header.startsWith("﻿")) header = header.substring(1);
			DenseReader dense = new DenseReader(reader, findDelimiter(header));
			dense.lineNumber = skipped+1;
			return dense.read(header, cellsInRows, () -> {
				if (monitor != null) monitor.setProgress(Math.min(1.0, (double)position[0]/size));
			});
		}
	}

	private static char findDelimiter(String header) throws IOException {
		char best = 0;
		int bestCount = 0;
		for (char delimiter: new char[] {'\t', ',', ';'}) {
			int count = 0;
			boolean quoted = false;
			for (int i = 0; i < header.length(); i++) {
				if (header.charAt(i) == '"') quoted = !quoted;
				else if (header.charAt(i) == delimiter && !quoted) count++;
			}
			if (count > bestCount) {
				best = delimiter;
				bestCount = count;
			}
		}
		if (bestCount == 0)
			throw new IOException("The first line doesn't have names separated by commas or tabs");
		return best;
	}

	private ExpressionData read(String header, boolean cellsInRows, Runnable progress) throws IOException {
		List<String> columnNames = new ArrayList<>();
		int[] field = new int[2];
		for (int next = 0; next >= 0;) {
			next = findField(header, next, field);
			columnNames.add(getText(header, field));
		}

		String line = nextLine();
		if (line == null) throw new IOException("The file doesn't have any values");
		// Find where the values start
		int fields = 0;
		int labels = 0;
		for (int next = 0; next >= 0; fields++) {
			next = findField(line, next, field);
			if (labels == fields && (fields == 0 || !isNumber(getText(line, field)))) labels++;
		}
		int columns = fields-labels;
		if (columns == 0) throw new IOException("Line "+lineNumber+" doesn't have any numbers");
		if (columnNames.size() != fields && columnNames.size() != columns)
			throw new IOException("The first line has "+columnNames.size()+" names, but line "+lineNumber+" has "+
			                      fields+" values");
		// The names can be missing for the labels
		columnNames = new ArrayList<>(columnNames.subList(columnNames.size()-columns, columnNames.size()));

		for (String name: columnNames) {
			// Names can be numbers, but not these
			if (name.isEmpty() || (name.contains(".") && isNumber(name)))
				throw new IOException("The first line has '"+name+"' instead of a name");
		}

		List<String[]> rowLabels = new ArrayList<>();
		int[] starts = new int[1024];
		for (; line != null; line = nextLine()) {
			String[] rowLabel = new String[labels];
			int next = 0;
			int column = -labels;
			for (; next >= 0; column++) {
				next = findField(line, next, field);
				if (column < 0) rowLabel[column+labels] = getText(line, field);
				else if (column < columns) addValue(column, line, field);
			}
			if (column != columns)
				throw new IOException("Line "+lineNumber+" has "+(column+labels)+" values instead of "+fields);
			rowLabels.add(rowLabel);
			if (rowLabels.size() == starts.length) starts = Arrays.copyOf(starts, 2*starts.length);
			starts[rowLabels.size()] = count;
			if (rowLabels.size() % PROGRESS_INTERVAL == 0) progress.run();
		}
		starts = Arrays.copyOf(starts, rowLabels.size()+1);

		List<String[]> columnLabels = new ArrayList<>();
		for (String name: columnNames) columnLabels.add(new String[] {name});
		ExpressionData data = new ExpressionData();
		if (cellsInRows) {
			data.starts = starts;
			data.genes = Arrays.copyOf(indices, count);
			data.values = Arrays.copyOf(values, count);
		} else {
			data.genes = new int[count];
			data.values = new double[count];
			data.starts = ExpressionData.transpose(columns, starts, indices, values, data.genes, data.values);
		}
		data.geneTable = new ArrayList<>();
		for (String[] gene: cellsInRows ? columnLabels : rowLabels) {
			// The one to use is at index 1
			String[] row = new String[gene.length+1];
			row[0] = gene[0];
			System.arraycopy(gene, 0, row, 1, gene.length);
			data.geneTable.add(row);
		}
		data.cellTable = new ArrayList<>();
		for (String[] cell: cellsInRows ? rowLabels : columnLabels)
			data.cellTable.add(new String[] {cell[0]});
		data.nGenes = data.geneTable.size();
		return data;
	}

	private String nextLine() throws IOException {
		String line = reader.readLine();
		lineNumber++;
		while (line != null && line.trim().isEmpty()) {
			line = reader.readLine();
			lineNumber++;
		}
		return line;
	}

	/**
	 * @param start where the field starts
	 * @param field set to the start and end
	 * @return where the next field starts, or -1 if this is the last one
	 */
	private int findField(String line, int start, int[] field) {
		field[0] = start;
		int i = start;
		if (i < line.length() && line.charAt(i) == '"') {
			// Quotes in the text are doubled
			for (i++; i < line.length(); i++) {
				if (line.charAt(i) != '"') continue;
				if (i+1 < line.length() && line.charAt(i+1) == '"') i++;
				else break;
			}
		}
		int end = line.indexOf(delimiter, i);
		field[1] = end < 0 ? line.length() : end;
		return end < 0 ? -1 : end+1;
	}

	private static String getText(String line, int[] field) {
		String text = line.substring(field[0], field[1]).trim();
		if (text.length() >= 2 && text.startsWith("\"") && text.endsWith("\""))
			text = text.substring(1, text.length()-1).replace("\"\"", "\"");
		return text;
	}

	private static boolean isMissing(String text) {
		return text.isEmpty() || text.equalsIgnoreCase("NA") || text.equalsIgnoreCase("NaN") || text.equalsIgnoreCase("null");
	}

	private static boolean isNumber(String text) {
		if (isMissing(text)) return true;
		try {
			Double.parseDouble(text);
			return true;
		} catch (NumberFormatException e) {
			return false;
		}
	}

	private void addValue(int column, String line, int[] field) throws IOException {
		// Most of them are 0
		if (field[1] == field[0]+1 && line.charAt(field[0]) == '0') return;
		double value;
		try {
			value = NumberUtils.parseDouble(line, field[0], field[1]);
		} catch (NumberFormatException e) {
			String text = getText(line, field);
			if (isMissing(text)) return;
			try {
				value = Double.parseDouble(text);
			} catch (NumberFormatException e2) {
				throw new IOException("Line "+lineNumber+" has '"+text+"' instead of a number");
			}
		}
		if (value == 0.0 || Double.isNaN(value)) return;
		if (count == values.length) {
			int size = NumberUtils.grow(count);
			indices = Arrays.copyOf(indices, size);
			values = Arrays.copyOf(values, size);
		}
		indices[count] = column;
		values[count++] = value;
	}
}
