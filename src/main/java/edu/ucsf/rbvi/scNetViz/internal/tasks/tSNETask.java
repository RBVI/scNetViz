package edu.ucsf.rbvi.scNetViz.internal.tasks;

import org.cytoscape.work.ContainsTunables;
import org.cytoscape.work.ProvidesTitle;
import org.cytoscape.work.TaskMonitor;

import edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding.CellPreparation;
import edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding.PreparationContext;
import edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding.TSNE;
import edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding.TSNEContext;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;

/**
 * Task behind "scnetviz calculate tSNE": computes a t-SNE embedding of the cells
 * locally (see {@link RemoteTSNETask} for the version that uses the web service).
 */
public class tSNETask extends AbstractLocalEmbeddingTask {
	public static String SHORTNAME = "tsne";
	public static String NAME = "t-Distributed Stochastic Neighbor";

	@ContainsTunables
	public TSNEContext context = new TSNEContext();

	public tSNETask(final ScNVManager manager) {
		super(manager);
	}

	public tSNETask(final ScNVManager manager, final String acc) {
		super(manager, acc);
	}

	public String getShortName() { return SHORTNAME; }

	@ProvidesTitle
	public String getName() { return NAME; }

	@Override
	protected PreparationContext getContext() { return context; }

	@Override
	protected String getPlotType() { return "tSNE"; }

	@Override
	protected double[] calculate(CellPreparation data, TaskMonitor monitor) {
		if (!(context.perplexity >= 1.0) || context.iterations < 1)
			throw new IllegalArgumentException("the perplexity and the number of iterations must be at least 1");
		return new TSNE(data.data, data.dimensions, data.initial, context.perplexity, context.iterations,
		                context.useBarnesHut ? context.theta.getValue() : 0.0, () -> cancelled, monitor::setProgress,
		                message -> monitor.showMessage(TaskMonitor.Level.INFO, message)).run();
	}
}
