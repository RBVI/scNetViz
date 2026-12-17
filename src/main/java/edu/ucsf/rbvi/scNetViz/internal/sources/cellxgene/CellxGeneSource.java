package edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.Reader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Properties;
import java.util.function.BooleanSupplier;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.apache.http.client.methods.CloseableHttpResponse;
import org.apache.http.client.methods.HttpGet;
import org.apache.http.impl.client.CloseableHttpClient;

import org.json.simple.JSONArray;
import org.json.simple.JSONObject;
import org.json.simple.parser.JSONParser;
import org.json.simple.parser.ParseException;

import org.cytoscape.work.TaskFactory;
import org.cytoscape.work.TaskMonitor;

import edu.ucsf.rbvi.scNetViz.internal.api.Category;
import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.api.Source;
import edu.ucsf.rbvi.scNetViz.internal.model.DifferentialExpression;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.tasks.CellxGeneTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.tasks.ListDatasetsTask;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.tasks.LoadDatasetTask;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.tasks.ShowDatasetsTask;
import edu.ucsf.rbvi.scNetViz.internal.sources.file.FileExperiment;
import edu.ucsf.rbvi.scNetViz.internal.sources.file.FileMetadata;
import edu.ucsf.rbvi.scNetViz.internal.utils.LogUtils;

import static org.cytoscape.work.ServiceProperties.COMMAND;
import static org.cytoscape.work.ServiceProperties.COMMAND_DESCRIPTION;
import static org.cytoscape.work.ServiceProperties.COMMAND_EXAMPLE_JSON;
import static org.cytoscape.work.ServiceProperties.COMMAND_NAMESPACE;
import static org.cytoscape.work.ServiceProperties.COMMAND_SUPPORTS_JSON;
import static org.cytoscape.work.ServiceProperties.IN_TOOL_BAR;
import static org.cytoscape.work.ServiceProperties.LARGE_ICON_URL;
import static org.cytoscape.work.ServiceProperties.MENU_GRAVITY;
import static org.cytoscape.work.ServiceProperties.PREFERRED_MENU;
import static org.cytoscape.work.ServiceProperties.TITLE;
import static org.cytoscape.work.ServiceProperties.TOOL_BAR_GRAVITY;
import static org.cytoscape.work.ServiceProperties.TOOLTIP;

/**
 * {@link Source} for the datasets in <a href="https://cellxgene.cziscience.com/">CZ CELLxGENE Discover</a>.
 * Each one is an AnnData file, so this downloads it and then uses {@link FileExperiment}.  The accession is the
 * ID of the dataset, which is also in the address of its page.  Registers the "From CZ CELLxGENE..." menu and the
 * "scnetviz list cellxgene entries" and "scnetviz load cellxgene experiment" commands.
 */
public class CellxGeneSource implements Source {
	static final String DATASETS_URL = "https://api.cellxgene.cziscience.com/curation/v1/datasets";
	private static final Pattern ID = Pattern.compile("\\p{XDigit}{8}(-\\p{XDigit}{4}){3}-\\p{XDigit}{12}");
	/** The least memory that we can store each value of the matrix in */
	private static final int BYTES_PER_VALUE = Double.BYTES+Integer.BYTES;

	private final ScNVManager manager;
	private Map<String, CellxGeneMetadata> datasets = new LinkedHashMap<>();

	public CellxGeneSource(ScNVManager manager) {
		this.manager = manager;

		Properties props = new Properties();
		props.put(SOURCENAME, "cellxgene");
		manager.registerService(this, Source.class, props);

		props = new Properties();
		props.setProperty(TITLE, "From CZ CELLxGENE...");
		props.setProperty(PREFERRED_MENU, "Apps.scNetViz.Load Experiment[10.1]");
		props.setProperty(MENU_GRAVITY, "20.0");
		props.setProperty(IN_TOOL_BAR, "TRUE");
		props.setProperty(TOOL_BAR_GRAVITY, "101f"); // After the Single Cell Expression Atlas
		props.setProperty(LARGE_ICON_URL, getClass().getResource("/images/cellxgene_logo.png").toString());
		props.setProperty(TOOLTIP, "Browse the datasets in CZ CELLxGENE Discover");
		manager.registerService(new CellxGeneTaskFactory(() -> new ShowDatasetsTask(manager, this)), TaskFactory.class, props);

		props = new Properties();
		props.setProperty(COMMAND_NAMESPACE, "scnetviz");
		props.setProperty(COMMAND, "list cellxgene entries");
		props.setProperty(COMMAND_DESCRIPTION, "List the datasets in CZ CELLxGENE");
		props.setProperty(COMMAND_SUPPORTS_JSON, "true");
		props.setProperty(COMMAND_EXAMPLE_JSON, "[]");
		manager.registerService(new CellxGeneTaskFactory(() -> new ListDatasetsTask(this)), TaskFactory.class, props);

		props = new Properties();
		props.setProperty(COMMAND_NAMESPACE, "scnetviz");
		props.setProperty(COMMAND, "load cellxgene experiment");
		props.setProperty(COMMAND_DESCRIPTION, "Load a dataset from CZ CELLxGENE");
		props.setProperty(COMMAND_SUPPORTS_JSON, "true");
		props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
		manager.registerService(new CellxGeneTaskFactory(() -> new LoadDatasetTask(manager, this)), TaskFactory.class, props);
	}

	// This is in the files in sessions, and the addresses that the web service uses
	@Override
	public String getName() { return "CELLxGENE"; }

	@Override
	public String toString() { return "CZ CELLxGENE"; }

	/**
	 * Get the list of datasets, if we don't have it yet.
	 *
	 * @throws IOException if it can't be downloaded
	 */
	public synchronized void loadDatasets(TaskMonitor monitor) throws IOException {
		if (!datasets.isEmpty()) return;
		if (monitor != null) monitor.setStatusMessage("Getting the list of datasets from CELLxGENE");
		try (CloseableHttpClient client = CellxGeneDownload.createClient();
		     CloseableHttpResponse response = client.execute(new HttpGet(DATASETS_URL))) {
			int status = response.getStatusLine().getStatusCode();
			if (status != 200) throw new IOException("CELLxGENE returned an error ("+status+")");
			datasets = readDatasets(new BufferedReader(
				new InputStreamReader(response.getEntity().getContent(), StandardCharsets.UTF_8)));
		} catch (IOException e) {
			throw new IOException("Unable to get the list of datasets from CELLxGENE: "+e.getMessage(), e);
		}
	}

	static Map<String, CellxGeneMetadata> readDatasets(Reader reader) throws IOException {
		Map<String, CellxGeneMetadata> result = new LinkedHashMap<>();
		try {
			for (Object dataset: (JSONArray)new JSONParser().parse(reader)) {
				CellxGeneMetadata metadata = CellxGeneMetadata.fromAPI((JSONObject)dataset);
				if (metadata != null) result.put(metadata.getText(Metadata.ACCESSION), metadata);
			}
		} catch (ParseException | ClassCastException e) {
			throw new IOException("the list isn't in the expected format", e);
		}
		return result;
	}

	/** @return the datasets, or an empty list if {@link #loadDatasets} hasn't finished */
	public synchronized List<CellxGeneMetadata> getDatasets() { return new ArrayList<>(datasets.values()); }

	@Override
	public synchronized List<String> getAccessions() { return new ArrayList<>(datasets.keySet()); }

	@Override
	public List<Metadata> getMetadata() { return new ArrayList<>(getDatasets()); }

	/**
	 * @param accession the ID of a dataset, or the address of its page
	 * @return the dataset, or null if there isn't one
	 */
	public synchronized CellxGeneMetadata getMetadata(String accession) {
		Matcher matcher = ID.matcher(accession);
		return matcher.find() ? datasets.get(matcher.group().toLowerCase()) : null;
	}

	@Override
	public Experiment getExperiment(String accession) {
		try {
			loadDatasets(null);
			CellxGeneMetadata metadata = getMetadata(accession);
			return metadata == null ? null : getExperiment(metadata, null, () -> false);
		} catch (IOException e) {
			LogUtils.error(e.getMessage());
			return null;
		}
	}

	/**
	 * Download a dataset and read it.
	 *
	 * @param cancelled whether to stop downloading
	 * @return the experiment, or null if it was cancelled
	 * @throws IOException if it can't be downloaded, or there isn't enough memory for it
	 */
	public Experiment getExperiment(CellxGeneMetadata metadata, TaskMonitor monitor, BooleanSupplier cancelled)
			throws IOException {
		checkSize(metadata, Runtime.getRuntime().maxMemory());
		try (CellxGeneDownload download = new CellxGeneDownload(metadata, CellxGeneDownload.getDirectory(manager))) {
			File file = download.get(monitor, cancelled);
			if (file == null || cancelled.getAsBoolean()) return null;
			if (monitor != null) {
				monitor.setStatusMessage("Reading the dataset");
				monitor.setProgress(-1.0);
			}
			CellxGeneMetadata copy = (CellxGeneMetadata)metadata.clone();
			copy.put(FileMetadata.FILE, file);
			FileExperiment experiment = new FileExperiment(manager, this, copy);
			experiment.readMTX(monitor, false, false);
			return experiment;
		} catch (OutOfMemoryError e) {
			throw new IOException("There isn't enough memory for this dataset", e);
		}
	}

	/** @throws IOException if the dataset is definitely too large */
	static void checkSize(CellxGeneMetadata metadata, long memory) throws IOException {
		long values = metadata.getNumber(CellxGeneMetadata.VALUES);
		String size = String.format("This dataset is too large: it has %,d cells", metadata.getNumber(CellxGeneMetadata.CELLS));
		if (values > Integer.MAX_VALUE)
			throw new IOException(size+String.format(" and about %.1f billion values, and the limit is 2.1 billion", values/1e9));
		if (values*BYTES_PER_VALUE > memory)
			throw new IOException(size+", which need at least "+CellxGeneDownload.formatSize(values*BYTES_PER_VALUE)+
			                      " of memory, and Cytoscape can only use "+CellxGeneDownload.formatSize(memory));
	}

	@Override
	public Experiment loadExperimentFromSession(JSONObject jsonExperiment, Map<String, File> fileMap) {
		CellxGeneMetadata metadata = CellxGeneMetadata.fromSession((JSONObject)jsonExperiment.get("metadata"));
		FileExperiment experiment = new FileExperiment(manager, this, metadata);
		try {
			experiment.readSessionFiles(metadata.getText(Metadata.ACCESSION), fileMap);
		} catch (Exception e) {
			LogUtils.error("Unable to load experiment from session: "+e);
			return null;
		}
		return experiment;
	}

	/** The categories are all from files, so this isn't used */
	@Override
	public Category loadCategoryFromSession(JSONObject jsonCategory, Experiment experiment, Map<String, File> fileMap) {
		return manager.getSource("File").loadCategoryFromSession(jsonCategory, experiment, fileMap);
	}

	@Override
	public DifferentialExpression loadDiffExpFromSession(JSONObject jsonDiffExp, Experiment experiment,
	                                                     Map<String, File> fileMap) {
		try {
			return ((FileExperiment)experiment).loadDiffExpFromSession(jsonDiffExp, fileMap);
		} catch (IOException e) {
			LogUtils.error("Unable to load differential expression from session: "+e);
			return null;
		}
	}
}
