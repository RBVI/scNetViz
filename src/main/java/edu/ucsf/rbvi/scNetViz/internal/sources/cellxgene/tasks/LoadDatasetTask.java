package edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.tasks;

import java.io.IOException;

import org.cytoscape.work.AbstractTask;
import org.cytoscape.work.ProvidesTitle;
import org.cytoscape.work.TaskMonitor;
import org.cytoscape.work.Tunable;

import edu.ucsf.rbvi.scNetViz.internal.api.Category;
import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.CellxGeneMetadata;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.CellxGeneSource;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ProcessAllTask;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ShowExperimentTableTask;

/**
 * Task behind "scnetviz load cellxgene experiment", which the window with the list of datasets also uses.
 */
public class LoadDatasetTask extends AbstractTask {
	private final ScNVManager manager;
	private final CellxGeneSource source;
	private final boolean createNetworks;

	@Tunable(description="Dataset ID", required=true, context="nogui",
	         longDescription="The ID of the dataset, or the address of its page in CELLxGENE Explorer, which has the ID",
	         exampleStringValue="89aa0f09-e50d-48eb-a60e-c3d124e57efa")
	public String accession = null;

	@Tunable(description="Show experiment table after loading", context="nogui")
	public boolean showTable = true;

	public LoadDatasetTask(ScNVManager manager, CellxGeneSource source) {
		this(manager, source, null, false);
	}

	/**
	 * @param createNetworks whether to create the networks for the cell types, instead of showing the data
	 */
	public LoadDatasetTask(ScNVManager manager, CellxGeneSource source, String accession, boolean createNetworks) {
		this.manager = manager;
		this.source = source;
		this.accession = accession;
		this.createNetworks = createNetworks;
	}

	@Override
	public void run(TaskMonitor monitor) throws IOException {
		monitor.setTitle(getTitle());
		if (accession == null || accession.trim().isEmpty())
			throw new IllegalArgumentException("The ID of the dataset is required");
		source.loadDatasets(monitor);
		CellxGeneMetadata metadata = source.getMetadata(accession);
		if (metadata == null)
			throw new IllegalArgumentException("CELLxGENE doesn't have a dataset with the ID '"+accession+"'");
		monitor.setTitle("Loading "+metadata.getText(CellxGeneMetadata.TITLE)+" from CELLxGENE");

		Experiment experiment = source.getExperiment(metadata, monitor, () -> cancelled);
		if (experiment == null) return;

		Category category = experiment.getDefaultCategory();
		if (createNetworks && category != null && category.getDefaultRow() >= 0) {
			insertTasksAfterCurrentTask(new ProcessAllTask(manager, experiment));
			return;
		}
		if (createNetworks)
			monitor.showMessage(TaskMonitor.Level.WARN, "This dataset doesn't have more than one cell type.  "+
			                    "Choose a category to compare instead.");
		if (showTable)
			insertTasksAfterCurrentTask(new ShowExperimentTableTask(manager, experiment));
	}

	@ProvidesTitle
	public String getTitle() { return "Load CELLxGENE Dataset"; }
}
