package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import org.cytoscape.work.Tunable;
import org.cytoscape.work.util.ListSingleSelection;

/**
 * Tunable settings for the local UMAP calculation ({@code UMAPTask}).
 */
public class UMAPContext extends PreparationContext {
	@Tunable(description="Number of neighbors",
	         longDescription="How many cells to use as the neighborhood of each cell, including the cell itself.  "+
	                         "Lower values show more of the local structure of the data, and higher values show more of "+
	                         "the overall structure.",
	         exampleStringValue="15",
	         tooltip="<html>Lower values show more of the local structure of the data,<br/>"+
	                 "and higher values show more of the overall structure.</html>",
	         groups={"UMAP Parameters"}, gravity=67)
	public int n_neighbors = 15;

	@Tunable(description="Minimum distance",
	         longDescription="How close together cells can be in the result, from 0 to 1.  Lower values make tighter clusters.",
	         exampleStringValue="0.5",
	         tooltip="Lower values make tighter clusters",
	         groups={"UMAP Parameters"}, gravity=68)
	public double min_dist = 0.5;

	@Tunable(description="Metric",
	         longDescription="How to calculate the distances between the cells",
	         exampleStringValue="euclidean",
	         groups={"UMAP Parameters"}, gravity=69)
	public ListSingleSelection<Metric> metric = new ListSingleSelection<>(Metric.values());

	@Tunable(description="Number of epochs (0 to choose automatically)",
	         longDescription="How long to spend improving the result.  If this is 0, use 500 for up to 10,000 cells, "+
	                         "and 200 for more than that.",
	         exampleStringValue="0",
	         groups={"UMAP Parameters"}, gravity=71)
	public int n_epochs = 0;

	@Tunable(description="Random seed",
	         longDescription="The same seed always gives the same result for the same data",
	         exampleStringValue="1",
	         groups={"UMAP Parameters"}, gravity=72)
	public int seed = 1;
}
