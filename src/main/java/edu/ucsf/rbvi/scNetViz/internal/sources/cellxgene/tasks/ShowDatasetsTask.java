package edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.tasks;

import java.io.IOException;

import javax.swing.SwingUtilities;

import org.cytoscape.work.AbstractTask;
import org.cytoscape.work.ProvidesTitle;
import org.cytoscape.work.TaskMonitor;

import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.CellxGeneSource;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.view.DatasetsFrame;

/**
 * Shows the window that lists the datasets.
 */
public class ShowDatasetsTask extends AbstractTask {
	private final ScNVManager manager;
	private final CellxGeneSource source;

	public ShowDatasetsTask(ScNVManager manager, CellxGeneSource source) {
		this.manager = manager;
		this.source = source;
	}

	@Override
	public void run(TaskMonitor monitor) throws IOException {
		monitor.setTitle(getTitle());
		source.loadDatasets(monitor);
		if (!cancelled) SwingUtilities.invokeLater(() -> DatasetsFrame.showFrame(manager, source));
	}

	@ProvidesTitle
	public String getTitle() { return "Show CELLxGENE Datasets"; }
}
