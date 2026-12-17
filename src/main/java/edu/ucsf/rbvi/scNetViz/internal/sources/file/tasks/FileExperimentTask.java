package edu.ucsf.rbvi.scNetViz.internal.sources.file.tasks;

import java.io.File;

import org.cytoscape.work.AbstractTask;
import org.cytoscape.work.ProvidesTitle;
import org.cytoscape.work.TaskMonitor;
import org.cytoscape.work.Tunable;
import org.cytoscape.work.util.ListSingleSelection;

import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.model.Species;
import edu.ucsf.rbvi.scNetViz.internal.sources.file.FileMetadata;
import edu.ucsf.rbvi.scNetViz.internal.sources.file.FileSource;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ShowExperimentTableTask;

/**
 * Task behind "scnetviz load experiment file": prompts for a file and reads it as a new experiment.
 */
public class FileExperimentTask extends AbstractTask {
	final ScNVManager scManager;
	final FileSource fileSource;

	@Tunable (description="Species", required=true,
	          tooltip="Species information is required for network generation")
	public ListSingleSelection<Species> species = null;

	@Tunable (description="File or directory with the expression matrix",params="input=true",
	          tooltip="<html>This can be:<ul>"+
	                  "<li>A directory, zip, or tar file with a Matrix Market (.mtx) file and its labels,<br/>"+
	                  "including the ones from 10x Genomics' Cell Ranger</li>"+
	                  "<li>A 10x Genomics HDF5 file (.h5)</li>"+
	                  "<li>An AnnData file (.h5ad)</li>"+
	                  "<li>A CSV or TSV file with all of the values, which can be compressed (.gz)</li></ul></html>",
	          longDescription="A directory, zip, or tar file with a Matrix Market (.mtx) file and its labels (including "+
	                          "the ones from 10x Genomics' Cell Ranger), a 10x Genomics HDF5 file (.h5), an AnnData "+
	                          "file (.h5ad), or a CSV or TSV file with all of the values, which can be compressed (.gz)")
	public File file;

	@Tunable (description="Skip first line of header files")
	public boolean skipFirst = false;

	@Tunable (description="CSV and TSV files have a row for each cell",
	          tooltip="Otherwise, they have a row for each gene",
	          longDescription="Whether a CSV or TSV file has a row for each cell.  Otherwise, it has a row for each gene.  "+
	                          "This isn't used for other types of files.",
	          exampleStringValue="false")
	public boolean cellsInRows = false;

	@Tunable (description="Show experiment table after loading",context="nogui")
	public boolean showTable = true;

	public FileExperimentTask(final ScNVManager scManager, final FileSource fileSource) {
		super();
		this.scManager = scManager;
		this.fileSource = fileSource;
		species = new ListSingleSelection<Species>(Species.getSpecies());
		// Set Human as the default
		for (Species s: Species.getSpecies()) {
			if (s.toString().equals("Homo sapiens")) {
				species.setSelectedValue(s);
				break;
			}
		}

	}

	@Override
	public void run(TaskMonitor taskMonitor) {
		taskMonitor.setTitle(getTitle());
		taskMonitor.setStatusMessage("Reading "+file.getName());
		FileMetadata metadata = new FileMetadata(file);
		metadata.put(Metadata.SPECIES, species.getSelectedValue().getName());
		Experiment experiment = fileSource.getExperiment(metadata, taskMonitor, skipFirst, cellsInRows);

		if (showTable) {
			// Show the experiment
			insertTasksAfterCurrentTask(new ShowExperimentTableTask(scManager, experiment));
		}
	}

	@ProvidesTitle
	public String getTitle() {return "Read experiment file";}
}
