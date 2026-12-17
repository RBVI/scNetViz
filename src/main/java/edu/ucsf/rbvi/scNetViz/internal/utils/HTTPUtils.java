package edu.ucsf.rbvi.scNetViz.internal.utils;

import java.io.BufferedReader;
import java.io.File;
import java.io.InputStreamReader;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.ZipInputStream;

import org.apache.http.HttpEntity;
import org.apache.http.client.methods.CloseableHttpResponse;
import org.apache.http.client.methods.HttpGet;
import org.apache.http.client.methods.HttpPost;
import org.apache.http.entity.ContentType;
import org.apache.http.entity.StringEntity;
import org.apache.http.entity.mime.MultipartEntityBuilder;
import org.apache.http.impl.client.CloseableHttpClient;
import org.apache.http.impl.client.HttpClients;
import org.apache.http.util.EntityUtils;

import org.apache.log4j.Logger;

import org.json.simple.JSONObject;
import org.json.simple.parser.JSONParser;

import org.cytoscape.application.CyUserLog;
import org.cytoscape.work.TaskMonitor;

import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.model.MatrixMarket;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.sources.gxa.GXASource;

/**
 * HTTP helpers for talking to the EBI Expression Atlas and to the scNetViz web
 * service (see the {@code webservice} directory in this repository), which
 * runs the remote UMAP, t-SNE, graph layout, and clustering calculations.
 */
public class HTTPUtils {
	/**
	 * Base URL of the scNetViz web service.
	 */
	public static final String WS_URL_V2 = "https://webservices.rbvi.ucsf.edu/scnetviz/api/v2/";

	/**
	 * GET a URL and parse the response as JSON.
	 *
	 * @return the parsed response, or null on error
	 */
	public static JSONObject getJSON(String uri, CloseableHttpClient httpclient,
	                                 TaskMonitor monitor) throws Exception {
		HttpGet httpGet = new HttpGet(uri);
		httpGet.setHeader("Accept", "application/json");
		CloseableHttpResponse response = httpclient.execute(httpGet);
		int statusCode = response.getStatusLine().getStatusCode();
		if (statusCode != 200 && statusCode != 202) {
			monitor.showMessage(TaskMonitor.Level.ERROR, "Got "+
			                    response.getStatusLine().getStatusCode()+" code from server");
			return null;
		}

		HttpEntity entity1 = response.getEntity();

		JSONObject jsonResponse = (JSONObject) new JSONParser().parse(new InputStreamReader(entity1.getContent()));
		return jsonResponse;
	}

	/**
	 * POST to a URL and parse the response as JSON.
	 *
	 * @return the parsed response, or null on error
	 */
	public static JSONObject postJSON(String uri, CloseableHttpClient httpclient,
	                                  String jsonQuery, TaskMonitor monitor) throws Exception {
		HttpPost httpPost = new HttpPost(uri);
		StringEntity entity = new StringEntity(jsonQuery);
		httpPost.setEntity(entity);
		httpPost.setHeader("Accept", "application/json");
		httpPost.setHeader("Content-type", "application/json");

		CloseableHttpResponse response = httpclient.execute(httpPost);
		int statusCode = response.getStatusLine().getStatusCode();
		if (statusCode != 200 && statusCode != 202) {
			monitor.showMessage(TaskMonitor.Level.ERROR, "Got "+
			                    response.getStatusLine().getStatusCode()+" code from server");
			return null;
		}

		HttpEntity entity1 = response.getEntity();

		JSONObject jsonResponse = (JSONObject) new JSONParser().parse(new InputStreamReader(entity1.getContent()));
		return jsonResponse;
	}

	/**
	 * Upload a file as a multipart POST.
	 *
	 * @param uri the URL
	 * @param f the file to upload
	 * @param monitor monitor for error messages, may be null
	 * @return the lines of the response, or null if the server returned an error
	 * @throws Exception on a connection error
	 */
	public static List<String> postFile(String uri, File f, TaskMonitor monitor) throws Exception {
		System.out.println("postFile: "+uri);
		CloseableHttpClient httpclient = HttpClients.createDefault();
		HttpPost httpPost = new HttpPost(uri);
		MultipartEntityBuilder builder = MultipartEntityBuilder.create();
		builder.addBinaryBody("file", f, ContentType.DEFAULT_BINARY, f.getName());
		HttpEntity entity = builder.build();
		httpPost.setEntity(entity);
		CloseableHttpResponse response = httpclient.execute(httpPost);
		int statusCode = response.getStatusLine().getStatusCode();
		if (statusCode != 200 && statusCode != 202) {
			if (monitor != null) {
				monitor.showMessage(TaskMonitor.Level.ERROR, "Got "+
                            response.getStatusLine().getStatusCode()+" code from server");
			} else {
				Logger logger = Logger.getLogger(CyUserLog.NAME);
				logger.error("Unable to post file to "+uri+": code "+response.getStatusLine().getStatusCode());
			}
			return null;
		}
		BufferedReader reader = new BufferedReader(new InputStreamReader(response.getEntity().getContent()));
		List<String> strings = new ArrayList<>();
		String line;
		while((line = reader.readLine()) != null) {
			strings.add(line);
		}
		return strings;
	}

	/**
	 * GET a URL and return the response as lines of text.
	 *
	 * @param uri the URL
	 * @param monitor monitor for error messages
	 * @return the lines of the response, or null if the server returned an error
	 * @throws Exception on a connection error
	 */
	public static List<String> fetchResult(String uri, TaskMonitor monitor) throws Exception {
		CloseableHttpClient httpclient = HttpClients.createDefault();
		HttpGet httpGet = new HttpGet(uri);
		CloseableHttpResponse response1 = httpclient.execute(httpGet);
		int statusCode = response1.getStatusLine().getStatusCode();
		if (statusCode != 200 && statusCode != 202) {
			monitor.showMessage(TaskMonitor.Level.ERROR, "Got "+
			                    response1.getStatusLine().getStatusCode()+" code from server: "+
			                    EntityUtils.toString(response1.getEntity()));
			return null;
		}
		BufferedReader reader = new BufferedReader(new InputStreamReader(response1.getEntity().getContent()));
		List<String> strings = new ArrayList<>();
		String line;
		while((line = reader.readLine()) != null) {
			strings.add(line);
		}
		return strings;
	}

	/**
	 * GET a URL and parse the response as JSON.
	 *
	 * @param uri the URL
	 * @param monitor monitor for error messages
	 * @return the parsed response
	 * @throws Exception on a connection or parse error
	 */
	public static JSONObject fetchJSON(String uri, TaskMonitor monitor) throws Exception {
		CloseableHttpClient httpclient = HttpClients.createDefault();
		JSONObject obj = fetchJSON(uri, httpclient, monitor);
		httpclient.close();
		return obj;
	}

	public static JSONObject fetchJSON(String uri, CloseableHttpClient httpclient,
	                                   TaskMonitor monitor) throws Exception {
		System.out.println("Fetching JSON from: "+uri);

		HttpGet httpGet = new HttpGet(uri);
		CloseableHttpResponse response1 = httpclient.execute(httpGet);
		int statusCode = response1.getStatusLine().getStatusCode();
		if (statusCode != 200 && statusCode != 202) {
			if (monitor != null)
				monitor.showMessage(TaskMonitor.Level.ERROR, "Got "+
			                    response1.getStatusLine().getStatusCode()+" code from server");
			return null;
		}
		HttpEntity entity1 = response1.getEntity();
		BufferedReader reader = new BufferedReader(new InputStreamReader(entity1.getContent()));
		JSONObject json = (JSONObject) new JSONParser().parse(reader);
		return json;
	}

	/**
	 * GET a URL that returns a zip file.
	 *
	 * @return a stream for reading the zip entries
	 */
	public static ZipInputStream getZipStream(String uri,
	                                          CloseableHttpClient httpclient, TaskMonitor monitor) throws Exception {
		System.out.println("Fetching Zip from: "+uri);
		HttpGet httpGet = new HttpGet(uri);
		CloseableHttpResponse response1 = httpclient.execute(httpGet);
		if (response1.getStatusLine().getStatusCode() != 200) {
			monitor.showMessage(TaskMonitor.Level.ERROR, "Got "+
			                    response1.getStatusLine().getStatusCode()+" code from server");
			return null;
		}
		ZipInputStream stream = null;
		try {
			HttpEntity entity1 = response1.getEntity();
			stream = new ZipInputStream(entity1.getContent());
		} catch (Exception e) {
			throw e;
		}
		return stream;
	}

	/**
	 * Build a web service URL of the form {@code WS_URL_V2/command/source/accession?args}.
	 *
	 * @param command the web service command (e.g. "umap")
	 * @param exp the experiment
	 * @param args query arguments, may be null
	 * @return the URL
	 */
	public static String getWebServicesURL(String command, Experiment exp, String args) {
		String url = WS_URL_V2+command+"/"+exp.getSource().getName()+"/"+
		             exp.getMetadata().get(Metadata.ACCESSION).toString();
		if (args != null) {
			url += "?"+args;
		}
		return url;
	}

	/**
	 * Ask the web service whether it already has the matrix for an experiment.
	 *
	 * @param exp the experiment
	 * @param genes the number of genes we expect
	 * @param cells the number of cells we expect
	 * @return true if the service has a matrix of that size; false if not, or on any error
	 */
	public static boolean serverHasMatrix(Experiment exp, int genes, int cells) {
		try {
			JSONObject info = fetchJSON(getWebServicesURL("info", exp, null), null);
			return info != null &&
			       Long.valueOf(genes).equals(info.get("genes")) &&
			       Long.valueOf(cells).equals(info.get("cells"));
		} catch (Exception e) {
			return false;
		}
	}

	/**
	 * Make sure the web service has the matrix for an experiment before asking it
	 * to do a calculation.
	 *
	 * @param exp the experiment
	 * @param monitor monitor for status and error messages
	 * @return true if the service has the matrix
	 */
	public static boolean uploadMatrix(Experiment exp, TaskMonitor monitor) {
		if (!(exp.getMatrix() instanceof MatrixMarket)) return true;
		monitor.setStatusMessage("Sending matrix to server");
		// Atlas accessions always refer to the same data; file names might not
		boolean checkServer = exp.getSource() instanceof GXASource;
		return ((MatrixMarket)exp.getMatrix()).upload(exp, checkServer, monitor);
	}

	/**
	 * Open a page in a new tab of the Cytoscape web browser (cyBrowser).
	 *
	 * @param manager the scNetViz manager
	 * @param uri the page to show
	 * @param monitor unused
	 */
	public static void showWebPage(ScNVManager manager, String uri, TaskMonitor monitor) {
		Map<String, Object> args = new HashMap<>();
		args.put("newTab", "true");
		args.put("id", "GXA");
		args.put("url", uri);

		manager.executeCommand("cybrowser", "dialog", args);

	}
}
