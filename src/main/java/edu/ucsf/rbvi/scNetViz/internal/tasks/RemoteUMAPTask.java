package edu.ucsf.rbvi.scNetViz.internal.tasks;

import java.util.ArrayList;
import java.util.List;

import org.cytoscape.work.ContainsTunables;
import org.cytoscape.work.ObservableTask;
import org.cytoscape.work.ProvidesTitle;
import org.cytoscape.work.TaskMonitor;
import org.cytoscape.work.Tunable;
import org.cytoscape.work.util.ListSingleSelection;

import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.utils.HTTPUtils;

/**
 * Computes a UMAP embedding of the cells on the scNetViz web service
 * ("scnetviz calculate UMAP").
 */
// TODO: Consider random subsampling?
// TODO: Expose filter criteria
public class RemoteUMAPTask extends AbstractEmbeddingTask implements ObservableTask {
	public static String SHORTNAME = "umap";
	public static String NAME = "UMAP (Uniform Manifold Approximation and Projection)";
	public final static String GROUP_ATTRIBUTE = "__UMAP.SUID";

	@Tunable (description="Experiment to show")
	public ListSingleSelection<String> accession = null;

	@Tunable (description="Number of neighbors",
	          longDescription="This parameter controls how UMAP balances local versus "+
	                          "global structure in the data."+
	                          "Low values will force UMAP to concentrate on very local structure, "+
	                          "while larger values will lose fine detail for the sake of getting "+
	                          "the broader context of the data.",
	          tooltip="<html>This parameter controls how UMAP balances local versus "+
	                   "global structure in the data."+
	                   "<p>Low values will force UMAP to concentrate on very local structure, "+
	                   "while larger values will lose fine detail for the sake of getting "+
	                   "the broader context of the data.</html>")
	public int n_neighbors = 10;

	@Tunable (description="Minimum distance",
	          tooltip="Controls how tightly UMAP is allowed to pack points together.  Lower numbers"+
	                          " result in tighter groupings and more distance between groups",
	          longDescription="Controls how tightly UMAP is allowed to pack points together. Lower numbers"+
	                          " result in tighter groupings and more distance between groups")
	public double min_dist = 0.5;

	@ContainsTunables
	public AdvancedRemoteParameters advancedParameters = null;

	public RemoteUMAPTask(final ScNVManager manager, final String acc) {
		super(manager);
		accession = new ListSingleSelection<>(new ArrayList<String>(manager.getExperimentAccessions()));
		accession.setSelectedValue(acc);
		advancedParameters = new AdvancedRemoteParameters();
	}

	public RemoteUMAPTask(final ScNVManager manager) {
		super(manager);
		accession = new ListSingleSelection<>(new ArrayList<String>(manager.getExperimentAccessions()));
		advancedParameters = new AdvancedRemoteParameters();
	}

	public String getShortName() { return SHORTNAME; }

	@ProvidesTitle
	public String getName() { return NAME; }

	public void run(TaskMonitor monitor) {
		monitor.setTitle(NAME);
		monitor.setStatusMessage("Running " + NAME + " on server");
		long start = System.currentTimeMillis();

		// Get the experiment
		Experiment exp = manager.getExperiment(accession.getSelectedValue());

		if (!HTTPUtils.uploadMatrix(exp, monitor)) {
			monitor.showMessage(TaskMonitor.Level.ERROR, "ERROR: UMAP failed: unable to send matrix to server");
			return;
		}
		monitor.setStatusMessage("Running " + NAME + " on server");

		String url = HTTPUtils.getWebServicesURL("umap", exp,
		                                         "n_neighbors="+n_neighbors+"&min_dist="+min_dist+
		                                         "&"+advancedParameters.getArgs());

		// Do the query
		try {
			List<String> lines = HTTPUtils.fetchResult(url, monitor);
			if (lines == null) {
				monitor.showMessage(TaskMonitor.Level.ERROR, "ERROR: UMAP failed: unable to read return");
				return;
			}
			embedding = createEmbedding(lines);
			scale(embedding); // Scale everything between 0 and 1 so that it appears unitless
			updateCellPlot(exp, "UMAP");
		} catch (Exception e) {
			monitor.showMessage(TaskMonitor.Level.ERROR, "ERROR: UMAP failed"+e.toString());
			return;
		}
		monitor.showMessage(TaskMonitor.Level.INFO, "UMAP complete in "+(System.currentTimeMillis()-start)/1000+" seconds");
	}
}
