package edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.tasks;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;

import org.cytoscape.work.AbstractTask;
import org.cytoscape.work.ObservableTask;
import org.cytoscape.work.ProvidesTitle;
import org.cytoscape.work.TaskMonitor;
import org.cytoscape.work.Tunable;
import org.cytoscape.work.json.JSONResult;

import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.CellxGeneMetadata;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.CellxGeneSource;

/**
 * Task behind "scnetviz list cellxgene entries": returns the available datasets.
 */
public class ListDatasetsTask extends AbstractTask implements ObservableTask {
	private final CellxGeneSource source;
	private final List<CellxGeneMetadata> datasets = new ArrayList<>();

	@Tunable(description="Species to include in list", context="nogui",
	         longDescription="Species name.  This should be the actual taxonomic name (e.g. homo sapiens, not human)",
	         exampleStringValue="homo sapiens")
	public String species = null;

	@Tunable(description="Text to search for", context="nogui",
	         longDescription="Only include datasets that have all of these words in their title, collection, "+
	                         "publication, species, tissues, diseases, or technologies",
	         exampleStringValue="lung fibrosis")
	public String search = null;

	@Tunable(description="Maximum number of cells", context="nogui",
	         longDescription="Only include datasets with this many cells, or fewer.  0 includes all of them.",
	         exampleStringValue="50000")
	public int maxCells = 0;

	public ListDatasetsTask(CellxGeneSource source) {
		this.source = source;
	}

	@Override
	public void run(TaskMonitor monitor) throws IOException {
		monitor.setTitle(getTitle());
		source.loadDatasets(monitor);
		for (CellxGeneMetadata dataset: source.getDatasets()) {
			if (species != null && !species.trim().equalsIgnoreCase(dataset.getText(Metadata.SPECIES))) continue;
			if (search != null && !dataset.matches(search)) continue;
			if (maxCells > 0 && dataset.getNumber(CellxGeneMetadata.CELLS) > maxCells) continue;
			datasets.add(dataset);
		}
	}

	@Override
	public List<Class<?>> getResultClasses() {
		return Arrays.asList(String.class, JSONResult.class, List.class);
	}

	@Override
	@SuppressWarnings("unchecked")
	public <R> R getResults(Class<? extends R> type) {
		if (type.equals(List.class)) return (R)datasets;
		if (type.equals(JSONResult.class)) {
			JSONResult result = () -> datasets.stream().map(CellxGeneMetadata::toJSON).collect(Collectors.joining(",", "[", "]"));
			return (R)result;
		}
		if (!type.equals(String.class)) return null;
		StringBuilder builder = new StringBuilder("Available datasets: \n");
		for (CellxGeneMetadata dataset: datasets)
			builder.append(dataset.getText(Metadata.ACCESSION)).append(": ").append(dataset.getText(Metadata.DESCRIPTION))
			       .append(" from ").append(dataset.getText(Metadata.SPECIES))
			       .append(" with ").append(dataset.getNumber(CellxGeneMetadata.CELLS)).append(" cells\n");
		return (R)builder.toString();
	}

	@ProvidesTitle
	public String getTitle() { return "List CELLxGENE Datasets"; }
}
