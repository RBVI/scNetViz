package edu.ucsf.rbvi.scNetViz.internal.utils;

import java.util.HashMap;
import java.util.List;
import java.util.Map;

import edu.ucsf.rbvi.scNetViz.internal.api.DoubleMatrix;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;

/**
 * Helpers for drawing plots with the cyPlot app ("cyplot" commands) and for
 * building the JSON strings those commands expect.  Each plot is given a
 * selection command so that selecting points in the plot selects the matching
 * genes or cells in scNetViz.
 */
public class CyPlotUtils {
	/**
	 * Draw a violin plot with no jitter.
	 *
	 * @see #createViolinPlot(ScNVManager, String, String, String, String, String, String, String, boolean, double)
	 */
	public static void createViolinPlot(ScNVManager manager, String names, String data,
	                                    String groups, String title,
	                                    String xlabel, String ylabel, String accession,
	                                    boolean showAll) {
		createViolinPlot(manager, names, data, groups, title, xlabel, ylabel, accession, showAll, 0.0);
	}

	/**
	 * Draw a violin plot ("cyplot violin").
	 *
	 * @param manager the scNetViz manager
	 * @param names JSON map of trace name to point names
	 * @param data JSON map of trace name to values
	 * @param groups comma-separated list of the traces, in display order
	 * @param title the plot title
	 * @param xlabel the x axis label
	 * @param ylabel the y axis label
	 * @param accession the experiment accession; used as the plot id and for selection
	 * @param showAll show all of the points, not just outliers
	 * @param jitter the amount of jitter for the points
	 */
	public static void createViolinPlot(ScNVManager manager, String names, String data,
	                                    String groups, String title,
	                                    String xlabel, String ylabel, String accession,
	                                    boolean showAll, double jitter) {
		Map<String, Object> argMap = new HashMap<>();
		argMap.put("data", data);
		argMap.put("editor", "false");
		argMap.put("xLabel",xlabel);
		argMap.put("yLabel",ylabel);
		argMap.put("title",title);
		argMap.put("names",names);
		argMap.put("groups",groups);
		argMap.put("id",accession);
		if (showAll)
			argMap.put("showAll","true");
		else
			argMap.put("showAll","false");
		argMap.put("jitter",jitter);
		argMap.put("selectionString","scnetviz select accession=\""+accession+"\" genes=%s");
		manager.executeCommand("cyplot", "violin", argMap);
	}

	/**
	 * Draw a scatter plot ("cyplot scatter"), typically of a cell embedding.
	 *
	 * @param manager the scNetViz manager
	 * @param names JSON map of trace name to point names
	 * @param xValues JSON map of trace name to x values
	 * @param yValues JSON map of trace name to y values
	 * @param zValues JSON map of trace name to values used to color the points, or null
	 * @param title the plot title
	 * @param xlabel the x axis label
	 * @param ylabel the y axis label
	 * @param accession the experiment accession; used as the plot id and for selection
	 */
	public static void createScatterPlot(ScNVManager manager, String names, String xValues, String yValues,
	                                     String zValues,
	                                     String title,
	                                     String xlabel, String ylabel, String accession) {
		Map<String, Object> argMap = new HashMap<>();
		argMap.put("xValues", xValues);
		argMap.put("yValues", yValues);
		argMap.put("editor", "false");
		argMap.put("xLabel",xlabel);
		argMap.put("yLabel",ylabel);
		if (zValues != null) {
			argMap.put("zValues",zValues);
			argMap.put("colorscale","Viridis");
			argMap.put("editor","false");
			argMap.put("scaleLabel", "log(TPM)");
		} else {
			argMap.put("editor","false");
			argMap.put("scaleLabel", "TPM");
		}
		argMap.put("title",title);
		argMap.put("names",names);
		argMap.put("id",accession);
		argMap.put("selectionString","scnetviz select accession=\""+accession+"\" cells=%s");
		manager.executeCommand("cyplot", "scatter", argMap);
	}

	/**
	 * Draw a heat map ("cyplot heat").
	 *
	 * @param manager the scNetViz manager
	 * @param rowLabels JSON list of row labels
	 * @param columnLabels JSON list of column labels
	 * @param data JSON map of column label to values
	 * @param title the plot title
	 * @param xlabel the x axis label
	 * @param ylabel the y axis label
	 * @param accession the experiment accession; used as the plot id and for selection
	 * @param posOnly use a sequential (rather than diverging) palette
	 */
	public static void createHeatMap(ScNVManager manager, String rowLabels, String columnLabels,
	                                 String data, String title,
	                                 String xlabel, String ylabel, String accession, boolean posOnly) {
		Map<String, Object> argMap = new HashMap<>();
		argMap.put("rowLabels", rowLabels);
		argMap.put("columnLabels", columnLabels);
		argMap.put("data", data);
		argMap.put("editor", "false");
		argMap.put("xLabel",xlabel);
		argMap.put("yLabel",ylabel);
		argMap.put("title",title);
		argMap.put("id",accession);
		if (posOnly)
			argMap.put("palette", "Viridis Sequential Viridis perceptually balanced palette");
		argMap.put("selectionString","scnetviz select accession=\""+accession+"\" genes=%s");
		manager.executeCommand("cyplot", "heat", argMap);
	}

	/**
	 * Convert a map of trace name to per-cell values into the JSON "names" and
	 * "data" strings used by a violin plot.  NaN values are left out.
	 *
	 * @param dataMap trace name to one value per cell
	 * @param names the cell names
	 * @param columns the traces to include, in order
	 * @return a two-element array: the names JSON and the data JSON
	 */
	public static String[] mapToDataAndNames(Map<String, double[]> dataMap, List<String> names,
	                                         List<String> columns) {
		StringBuilder dataBuilder = new StringBuilder();
		StringBuilder namesBuilder = new StringBuilder();
		dataBuilder.append("{");
		namesBuilder.append("{");
		for (String key: columns) {
			dataBuilder.append("\""+key+"\":");
			dataBuilder.append("[");
			namesBuilder.append("\""+key+"\":");
			namesBuilder.append("[");
			double[] values = dataMap.get(key);
			for (int i = 0; i < values.length-1; i++) {
				if (!Double.isNaN(values[i])) {
					dataBuilder.append(String.valueOf(values[i])+",");
					namesBuilder.append(names.get(i)+",");
				}
			}
			if (!Double.isNaN(values[values.length-1])) {
				dataBuilder.append(String.valueOf(values[values.length-1])+"],");
				namesBuilder.append(names.get(values.length-1)+"],");
			} else {
				dataBuilder.append("],");
				namesBuilder.append("],");
			}
		}
		String[] returnString = new String[2];
		returnString[0] = namesBuilder.substring(0, namesBuilder.length()-1)+"}";
		returnString[1] = dataBuilder.substring(0, dataBuilder.length()-1)+"}";
		return returnString;
	}

	/**
	 * @param dataMap trace name to values
	 * @return the map as a JSON object of arrays
	 */
	public static String mapToData(Map<String, double[]> dataMap) {
		StringBuilder builder = new StringBuilder();
		builder.append("{");
		for (String key: dataMap.keySet()) {
			builder.append("\""+key+"\":");
			builder.append("[");
			double[] values = dataMap.get(key);
			for (int i = 0; i < values.length-1; i++) {
				if (Double.isNaN(values[i]))
					builder.append("\"NaN\",");
				else
					builder.append(String.valueOf(values[i])+",");
			}
			if (Double.isNaN(values[values.length-1]))
				builder.append("\"NaN\"],");
			else
				builder.append(String.valueOf(values[values.length-1])+"],");
		}
		return builder.substring(0, builder.length()-1)+"}";
	}

	/**
	 * @param names the strings to join
	 * @return the strings joined with commas
	 */
	public static String listToCSV(List<String> names) {
		StringBuilder builder = new StringBuilder();
		for (String s: names) {
			builder.append(s+",");
		}
		return builder.substring(0, builder.length()-1);
	}

	/**
	 * @param names a list of label arrays
	 * @param hdr which value in each array to use
	 * @return a JSON array of the selected labels
	 */
	public static String listToJSON(List<String[]> names, int hdr) {
		StringBuilder builder = new StringBuilder();
		builder.append("[");
		for (String[] s: names) {
			builder.append("\""+s[hdr]+"\",");
		}
		return builder.substring(0, builder.length()-1)+"]";
	}

	/**
	 * @param coords cell to coordinates
	 * @param index which coordinate to use (0 for x, 1 for y)
	 * @return a JSON array of that coordinate for each cell
	 */
	public static String coordinatesToJSON(Map<String,double[]> coords, int index) {
		StringBuilder builder = new StringBuilder();
		builder.append("[");

		// This assumes that the coords map is an ordered map (i.e. a LinkedHashMap)
		for (String cell: coords.keySet()) {
			double[] coord = coords.get(cell);
			builder.append(coord[index]+",");
		}
		builder.setCharAt(builder.length()-1, ']');
		return builder.toString();
	}

	/**
	 * @param matrix the matrix
	 * @param row the row to convert
	 * @param log if true, use the natural log of each value
	 * @return a JSON array of the values in the row; NaN values become 0
	 */
	public static String valuesToJSON(DoubleMatrix matrix, int row, boolean log) {
		StringBuilder builder = new StringBuilder();
		builder.append("[");
		for (int column = 0; column < matrix.getNCols()-1; column++) {
			builder.append(getNonNaNValue(matrix.getDoubleValue(row, column),0.0, log)+",");
		}
		builder.append(getNonNaNValue(matrix.getDoubleValue(row, matrix.getNCols()-1),0.0, log)+"]");
		return builder.toString();
	}

	/**
	 * @param map trace name to the cells in that trace
	 * @param list unused
	 * @param hdr unused
	 * @return a JSON object mapping each trace to its list of cell names
	 */
	public static String listToMap(Map<Object, List<String>> map, List<String[]> list, int hdr) {
		StringBuilder builder = new StringBuilder();
		builder.append("{");
		for (Object trace: map.keySet()) {
			builder.append("\""+trace.toString()+"\":[");
			for (String cell: map.get(trace)) {
				builder.append("\""+cell+"\",");
			}
			builder.setCharAt(builder.length()-1, ']');
			builder.append(",");
		}
		builder.setCharAt(builder.length()-1, '}');
		return builder.toString();
	}

	/**
	 * @param map trace name to the cells in that trace
	 * @param coords cell to coordinates
	 * @param index which coordinate to use (0 for x, 1 for y)
	 * @return a JSON object mapping each trace to the coordinate of each of its cells
	 */
	public static String coordsToMap(Map<Object, List<String>> map, Map<String,double[]> coords, int index) {
		StringBuilder builder = new StringBuilder();
		builder.append("{");
		for (Object trace: map.keySet()) {
			builder.append("\""+trace.toString()+"\":[");
			for (String cell: map.get(trace)) {
				if (coords.containsKey(cell)) {
					builder.append(coords.get(cell)[index]+",");
				}
			}
			builder.setCharAt(builder.length()-1, ']');
			builder.append(",");
		}
		builder.setCharAt(builder.length()-1, '}');
		return builder.toString();
	}

	/**
	 * @param v the value
	 * @param missing what to return if {@code v} is NaN
	 * @param log if true, return the natural log of {@code v}
	 * @return the (possibly logged) value, or {@code missing}
	 */
	public static double getNonNaNValue(double v, double missing, boolean log) {
		if (!Double.isNaN(v))
			if (log)
				return Math.log(v);
			else
				return v;
		return missing;
	}
}
