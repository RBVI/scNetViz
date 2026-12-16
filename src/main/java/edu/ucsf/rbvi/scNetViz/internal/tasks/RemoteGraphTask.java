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
 * Computes a graph layout embedding of the cells on the scNetViz web service
 * ("scnetviz calculate draw_graph").
 */
// TODO: Consider random subsampling?
// TODO: Expose filter criteria
public class RemoteGraphTask extends AbstractEmbeddingTask implements ObservableTask {
	public static String SHORTNAME = "draw_graph";
	public static String NAME = "Force-directed graph drawing";
	public final static String GROUP_ATTRIBUTE = "__Graph.SUID";
	public String[] layouts = {"fa (ForceAtlas2)","kk (Kamada Kawai)", "fr (Fruchterman Reingold)",
	                           "lgl (Large Graph)","dlr (Distributed Recursive Layout)",
	                           "rt (Reingold Tilford tree layout)"};

	@Tunable (description="Experiment to show")
	public ListSingleSelection<String> accession = null;

	@Tunable (description="Graph layout algorithm",
	          longDescription="‘fa’ (ForceAtlas2) or any valid igraph layout. Of particular interest are "+
	                          "‘fr’ (Fruchterman Reingold), ‘kk’ (Kamadi Kawai’, slower than ‘fr’), ‘lgl’ "+
	                          "(Large Graph, very fast), ‘drl’ (Distributed Recursive Layout, pretty fast) and "+
	                          "‘rt’ (Reingold Tilford tree layout).",
	          tooltip="<html><body>Available options are: "+
	                  "<ul><li>‘fa’ (ForceAtlas2)</li>"+
	                  "<li>‘fr’ (Fruchterman Reingold)</li>"+
	                  "<li>‘kk’ (Kamadi Kawai, slower than ‘fr’)</li>"+
	                  "<li>‘lgl’ (Large Graph, very fast)</li>"+
	                  "<li>‘drl’ (Distributed Recursive Layout, pretty fast)</li>"+
	                  "<li>‘rt’ (Reingold Tilford tree layout)</li></ul></body></html>")
	public ListSingleSelection<String> layout = new ListSingleSelection<>(layouts);

	@ContainsTunables
	public AdvancedRemoteParameters advancedParameters = null;

	public RemoteGraphTask(final ScNVManager manager, final String acc) {
		super(manager);
		accession = new ListSingleSelection<>(new ArrayList<String>(manager.getExperimentAccessions()));
		accession.setSelectedValue(acc);
		advancedParameters = new AdvancedRemoteParameters();
	}

	public RemoteGraphTask(final ScNVManager manager) {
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
			monitor.showMessage(TaskMonitor.Level.ERROR, "ERROR: Graph failed: unable to send matrix to server");
			return;
		}
		monitor.setStatusMessage("Running " + NAME + " on server");

		// Split off the explanatory text
		String type = layout.getSelectedValue().split(" ")[0];

		String url = HTTPUtils.getWebServicesURL("drawgraph", exp, "layout="+type+
		                                         "&"+advancedParameters.getArgs());

		// Do the query
		try {
			List<String> lines = HTTPUtils.fetchResult(url, monitor);
			if (lines == null) {
				monitor.showMessage(TaskMonitor.Level.ERROR, "ERROR: Graph failed: unable to read return");
				return;
			}
			embedding = createEmbedding(lines);
			scale(embedding); // Scale everything between 0 and 1 so that it appears unitless
			updateCellPlot(exp, "Graph");
		} catch (Exception e) {
			monitor.showMessage(TaskMonitor.Level.ERROR, "ERROR: Graph failed"+e.toString());
			return;
		}
		monitor.showMessage(TaskMonitor.Level.INFO, "Graph complete in "+(System.currentTimeMillis()-start)/1000+" seconds");
	}
}
