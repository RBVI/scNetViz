package edu.ucsf.rbvi.scNetViz.internal.tasks;

import org.cytoscape.work.AbstractTask;
import org.cytoscape.work.ContainsTunables;
import org.cytoscape.work.ProvidesTitle;
import org.cytoscape.work.TaskMonitor;
import org.cytoscape.work.Tunable;
import org.cytoscape.work.util.ListSingleSelection;

import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.model.DifferentialExpression;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;

/**
 * Exports an experiment's differential expression results to a file ("scnetviz export diffexp").
 */
public class ExportDiffExpTask extends AbstractTask {
	final ScNVManager manager;
	Experiment experiment = null;

	@Tunable (description="Experiment to export the differential expression from")
	public ListSingleSelection<Experiment> accession = null;

	@ContainsTunables
	public ExportCSVTask exportCSVTask;

	public ExportDiffExpTask(final ScNVManager manager) {
		super();
		this.manager = manager;
		accession = new ListSingleSelection<>(manager.getExperiments());
		exportCSVTask = new ExportCSVTask(manager);
	}

	public void run(TaskMonitor monitor) {
		experiment = accession.getSelectedValue();
		DifferentialExpression diffExp = experiment.getDiffExp();
		if (diffExp == null) {
			monitor.showMessage(TaskMonitor.Level.ERROR, "No differential expression calculated for "+experiment.toString());
			return;
		}
		exportCSVTask.setMatrix(diffExp);
		insertTasksAfterCurrentTask(exportCSVTask);
	}

	@ProvidesTitle
	public String title() { return "ExportExperiments"; }

}
