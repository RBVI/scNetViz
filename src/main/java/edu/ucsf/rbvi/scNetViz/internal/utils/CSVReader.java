package edu.ucsf.rbvi.scNetViz.internal.utils;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;

import org.apache.http.HttpEntity;
import org.apache.http.client.methods.CloseableHttpResponse;
import org.apache.http.client.methods.HttpGet;
import org.apache.http.impl.client.CloseableHttpClient;
import org.apache.http.impl.client.HttpClients;

import org.cytoscape.work.TaskMonitor;

/**
 * Reads simple delimited text tables.  The delimiter (tab or comma) is detected
 * from the first line that contains one, and is then used for the rest of the input.
 */
public class CSVReader {
	public static String delimiter = null;

	/**
	 * Read a delimited file.
	 *
	 * @param taskMonitor monitor for error messages, may be null
	 * @param name the file name
	 * @return one String array per line
	 */
	public static List<String[]> readCSV(TaskMonitor taskMonitor, String name)
	                                     throws IOException, FileNotFoundException {
		return readCSV(taskMonitor, new File(name));
	}

	/**
	 * Read a delimited file.
	 *
	 * @param taskMonitor monitor for error messages, may be null
	 * @param name the file
	 * @return one String array per line
	 */
	public static List<String[]> readCSV(TaskMonitor taskMonitor, File name)
	                                     throws IOException, FileNotFoundException {
		LogUtils.log(taskMonitor, TaskMonitor.Level.INFO, "Reading CSV file '"+name.toString()+"'");

		// Open the file
		BufferedReader input = new BufferedReader(new FileReader(name));
		return readCSV(taskMonitor, input, 0);
	}

	/**
	 * Read delimited text from a stream.
	 *
	 * @param taskMonitor monitor for error messages, may be null
	 * @param stream the input
	 * @param name name of the input, for messages
	 * @return one String array per line
	 */
	public static List<String[]> readCSV(TaskMonitor taskMonitor, InputStream stream, String name)
	                                     throws IOException {
		return readCSV(taskMonitor, stream, name, 0);
	}

	/**
	 * Read delimited text from a stream, skipping some leading lines.
	 *
	 * @param taskMonitor monitor for error messages, may be null
	 * @param stream the input
	 * @param name name of the input, for messages
	 * @param skipLines the number of lines to skip at the start
	 * @return one String array per line
	 */
	public static List<String[]> readCSV(TaskMonitor taskMonitor, InputStream stream, String name, int skipLines)
	                                     throws IOException {
		LogUtils.log(taskMonitor, TaskMonitor.Level.INFO, "Reading CSV file '"+name.toString()+"'");
		if (FileUtils.isGzip(name)) {
			try {
			stream = FileUtils.getGzipStream(stream);
			} catch (Exception e) { e.printStackTrace(); }
		}
		BufferedReader input = new BufferedReader(new InputStreamReader(stream));
		return readCSV(taskMonitor, input, skipLines);
	}

	/**
	 * Read delimited text, skipping some leading lines.
	 *
	 * @param taskMonitor monitor for error messages, may be null
	 * @param input the input
	 * @param skipLines the number of lines to skip at the start
	 * @return one String array per line
	 */
	public static List<String[]> readCSV(TaskMonitor taskMonitor, BufferedReader input, int skipLines)
	                                     throws IOException, FileNotFoundException {
		// Initialize the delimiter
		delimiter = null;
		// Read each row
		List<String[]> rowList = new ArrayList<>();
		do {
			String[] row = readRow(input);
			if (row == null)
				break;
			if (skipLines == 0)
				rowList.add(row);
			else
				skipLines--;
		} while (true);

		LogUtils.log(taskMonitor, TaskMonitor.Level.INFO, "Found "+rowList.size()+" rows with "+rowList.get(0).length+" labels each");
		return rowList;
	}

	/**
	 * Fetch and read a delimited table over HTTP.
	 *
	 * @param taskMonitor monitor for error messages, may be null
	 * @param URI a format string for the URL; {@code %s} is replaced by the accession
	 * @param accession the experiment accession
	 * @return one String array per line, or null if the fetch failed
	 */
	public static List<String[]> readCSVFromHTTP(TaskMonitor taskMonitor,
	                                             String URI, String accession) {
		List<String[]> input = null;
		String fetchString = String.format(URI, accession);
		try {
			CloseableHttpClient httpclient = HttpClients.createDefault();
			HttpGet httpGet = new HttpGet(fetchString);
			CloseableHttpResponse response1 = httpclient.execute(httpGet);
			if (response1.getStatusLine().getStatusCode() != 200) {
				LogUtils.log(taskMonitor, TaskMonitor.Level.ERROR,
				    "Error return from '"+fetchString+"': "+response1.getStatusLine());
				return null;
			}
			HttpEntity entity1 = response1.getEntity();

			try {
				InputStream inputStream = entity1.getContent();
				input = readCSV(taskMonitor, inputStream, accession);
				inputStream.close();
			} catch (Exception e) {
				LogUtils.log(taskMonitor, TaskMonitor.Level.ERROR, "Error reading from '"+fetchString+"': "+e.getMessage());
			} finally {
				response1.close();
			}
		} catch (Exception e) {
			LogUtils.log(taskMonitor, TaskMonitor.Level.ERROR,
			    "Error attempting to fetch '"+fetchString+"': "+e.getMessage());
		}
		return input;
	}

	private static String[] readRow(BufferedReader input) throws IOException {
		String row = input.readLine();
		if (row == null) return null;
		String[] tokens = smartSplit(row);
		return tokens;
	}

	/**
	 * Split a line on the current delimiter.  If no delimiter has been chosen yet,
	 * try tab and then comma, and keep the first one that splits the line.
	 * Fields can be in quotes, which are removed, and those can contain the delimiter.
	 *
	 * @param input the line to split
	 * @return the fields
	 */
	public static String[] smartSplit(String input) {
		String[] splitString;
		if (delimiter != null)
			splitString = split(input, delimiter);
		else {
			delimiter = "\t";
			splitString = split(input, delimiter);
			if (splitString.length == 1) {
				delimiter = ",";
				splitString = split(input, delimiter);
				if (splitString.length == 1) {
					delimiter = null;
					return splitString;
				}
			}
		}
		return splitString;
	}

	private static String[] split(String input, String delimiter) {
		List<String> fields = new ArrayList<>();
		int start = 0;
		while (true) {
			int quote = findClosingQuote(input, start, delimiter);
			int end = quote < 0 ? input.indexOf(delimiter, start) : quote+1;
			if (end < 0) end = input.length();
			if (quote < 0)
				fields.add(input.substring(start, end));
			else
				fields.add(input.substring(start+1, quote).replace("\"\"", "\""));
			if (end == input.length()) return fields.toArray(new String[0]);
			start = end+delimiter.length();
		}
	}

	/** @return where the field's closing quote is, or -1 if the whole field isn't in quotes */
	private static int findClosingQuote(String input, int start, String delimiter) {
		if (!input.startsWith("\"", start)) return -1;
		int quote = input.indexOf('"', start+1);
		// Quotes in the text are doubled
		while (quote >= 0 && input.startsWith("\"", quote+1))
			quote = input.indexOf('"', quote+2);
		if (quote < 0 || (quote+1 < input.length() && !input.startsWith(delimiter, quote+1))) return -1;
		return quote;
	}

}
