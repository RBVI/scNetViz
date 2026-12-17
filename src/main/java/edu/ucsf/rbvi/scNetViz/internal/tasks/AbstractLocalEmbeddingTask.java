package edu.ucsf.rbvi.scNetViz.internal.tasks;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;

import org.cytoscape.work.TaskMonitor;
import org.cytoscape.work.Tunable;
import org.cytoscape.work.util.ListSingleSelection;

import edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding.CellPreparation;
import edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding.PreparationContext;
import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.api.Matrix;
import edu.ucsf.rbvi.scNetViz.internal.model.MatrixMarket;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;

/**
 * Base class for the embeddings that are calculated in Cytoscape instead of by the web service.  Cells that
 * don't have enough genes aren't in the result.
 */
abstract public class AbstractLocalEmbeddingTask extends AbstractEmbeddingTask {
	@Tunable (description="Experiment to show")
	public ListSingleSelection<String> accession = null;

	public AbstractLocalEmbeddingTask(final ScNVManager manager) {
		super(manager);
		accession = new ListSingleSelection<>(new ArrayList<String>(manager.getExperimentAccessions()));
	}

	public AbstractLocalEmbeddingTask(final ScNVManager manager, final String acc) {
		this(manager);
		accession.setSelectedValue(acc);
	}

	abstract protected PreparationContext getContext();

	/**
	 * @param data the cells
	 * @param monitor monitor to report progress to
	 * @return the x and y coordinates of each cell, one cell after another, or null if it was cancelled
	 */
	abstract protected double[] calculate(CellPreparation data, TaskMonitor monitor);

	/** @return the name to show for the plot */
	abstract protected String getPlotType();

	@Override
	public void run(TaskMonitor monitor) {
		monitor.setTitle("Running "+getPlotType()+" locally");
		long start = System.currentTimeMillis();
		// The menus use the same task again
		cancelled = false;
		embedding = null;

		Experiment experiment = manager.getExperiment(accession.getSelectedValue());
		Matrix matrix = experiment == null ? null : experiment.getMatrix();
		if (!(matrix instanceof MatrixMarket)) {
			monitor.showMessage(TaskMonitor.Level.ERROR, "There isn't an expression matrix for this experiment");
			return;
		}
		MatrixMarket mtx = (MatrixMarket)matrix;

		double[] layout;
		CellPreparation data;
		try {
			monitor.setStatusMessage("Preparing the data");
			data = CellPreparation.prepare(mtx.getNRows(), mtx.getColumnStarts(), mtx.getRowIndices(), mtx.getValues(),
			                               mtx.findControls(), getContext(),
			                               message -> monitor.showMessage(TaskMonitor.Level.INFO, message));
			if (cancelled) return;
			monitor.setStatusMessage("Calculating the "+getPlotType()+" layout for "+data.cells.length+" cells");
			layout = calculate(data, monitor);
		} catch (IllegalArgumentException e) {
			monitor.showMessage(TaskMonitor.Level.ERROR, getPlotType()+" failed: "+e.getMessage());
			return;
		}
		if (layout == null) {
			monitor.setStatusMessage("Cancelled by user");
			return;
		}

		List<String> labels = mtx.getColLabels(0);
		// There may be an extra label for the header
		int offset = labels.size()-mtx.getNCols();
		embedding = new LinkedHashMap<>();
		for (int i = 0; i < data.cells.length; i++)
			embedding.put(labels.get(data.cells[i]+offset), new double[] {layout[2*i], layout[2*i+1]});

		updateCellPlot(experiment, getPlotType());
		monitor.showMessage(TaskMonitor.Level.INFO, String.format("%s complete in %.1f seconds", getPlotType(),
		                                                         (System.currentTimeMillis()-start)/1000.0));
	}
}
