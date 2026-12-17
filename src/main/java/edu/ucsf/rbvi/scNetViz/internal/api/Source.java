package edu.ucsf.rbvi.scNetViz.internal.api;

import java.io.File;
import java.util.List;
import java.util.Map;
import org.json.simple.JSONObject;
import edu.ucsf.rbvi.scNetViz.internal.model.DifferentialExpression;

/**
 * A provider of experiments, such as the EBI Single Cell Expression Atlas or
 * files on disk.  Sources are registered with {@link edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager#addSource} and
 * are also responsible for re-creating their experiments, categories, and
 * differential expression results when a session is loaded.
 */
public interface Source {
	public static String SOURCENAME = "name";
	/**
	 * @return the short name of the source; also stored in the session to find the source again
	 */
	public String getName();
	/**
	 * @return the accessions of the experiments this source knows about
	 */
	public List<String> getAccessions();
	/**
	 * @return the metadata for each experiment this source knows about
	 */
	public List<Metadata> getMetadata();
	/**
	 * @param accession the experiment accession
	 * @return the experiment, loading it if necessary
	 */
	public Experiment getExperiment(String accession);
	/**
	 * Re-create an experiment from a session.
	 *
	 * @param jsonExperiment the JSON written by {@link Experiment#toJSON}
	 * @param fileMap the session files, by name
	 * @return the experiment
	 */
	public Experiment loadExperimentFromSession(JSONObject jsonExperiment, Map<String,File> fileMap);
	/**
	 * Re-create a category from a session.
	 *
	 * @param jsonCategory the JSON written by {@link Category#toJSON}
	 * @param experiment the experiment the category belongs to
	 * @param fileMap the session files, by name
	 * @return the category
	 */
	public Category loadCategoryFromSession(JSONObject jsonCategory, Experiment experiment, Map<String,File> fileMap);
	/**
	 * Re-create differential expression results from a session.
	 *
	 * @param jsonDiffExp the JSON written by {@link DifferentialExpression#toJSON}
	 * @param experiment the experiment the results belong to
	 * @param fileMap the session files, by name
	 * @return the differential expression results
	 */
	public DifferentialExpression loadDiffExpFromSession(JSONObject jsonDiffExp, Experiment experiment, Map<String,File> fileMap);
}
