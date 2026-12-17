package edu.ucsf.rbvi.scNetViz.internal.tasks;

import org.cytoscape.work.ContainsTunables;
import org.cytoscape.work.ProvidesTitle;
import org.cytoscape.work.TaskMonitor;

import edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding.CellPreparation;
import edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding.PreparationContext;
import edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding.UMAP;
import edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding.UMAPContext;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;

/**
 * Task behind "scnetviz calculate local UMAP": computes a UMAP embedding of the cells
 * locally (see {@link RemoteUMAPTask} for the version that uses the web service).
 */
public class UMAPTask extends AbstractLocalEmbeddingTask {
	public static String SHORTNAME = "umap";
	public static String NAME = "Uniform Manifold Approximation and Projection (UMAP)";

	@ContainsTunables
	public UMAPContext context = new UMAPContext();

	public UMAPTask(final ScNVManager manager) {
		super(manager);
	}

	public UMAPTask(final ScNVManager manager, final String acc) {
		super(manager, acc);
	}

	public String getShortName() { return SHORTNAME; }

	@ProvidesTitle
	public String getName() { return NAME; }

	@Override
	protected PreparationContext getContext() { return context; }

	@Override
	protected String getPlotType() { return "UMAP"; }

	@Override
	protected double[] calculate(CellPreparation data, TaskMonitor monitor) {
		if (context.n_neighbors < 2 || context.n_epochs < 0 || !(context.min_dist >= 0.0 && context.min_dist <= 1.0))
			throw new IllegalArgumentException("there must be at least 2 neighbors, the minimum distance "+
			                                   "must be from 0 to 1, and the number of epochs can't be negative");
		return new UMAP(data.data, data.dimensions, data.initial, context.n_neighbors, context.min_dist,
		                context.metric.getSelectedValue(), context.n_epochs, context.seed,
		                () -> cancelled, monitor::setProgress).run();
	}
}
