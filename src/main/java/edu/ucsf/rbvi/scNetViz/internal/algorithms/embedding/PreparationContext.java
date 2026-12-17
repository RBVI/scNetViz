package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import org.cytoscape.work.Tunable;

/**
 * Tunable settings for preparing the data, which all of the local embeddings use.
 */
public class PreparationContext {
	@Tunable(description="Minimum genes in each cell",
	         longDescription="Leave out cells that have fewer detected genes than this",
	         exampleStringValue="100",
	         groups={"Data Preparation"}, gravity=10, format="#0")
	public int minGenes = 100;

	@Tunable(description="Minimum cells with each gene",
	         longDescription="Leave out genes that are detected in fewer cells than this",
	         exampleStringValue="1",
	         groups={"Data Preparation"}, gravity=11, format="#0")
	public int minCells = 1;

	@Tunable(description="Log normalize the data",
	         longDescription="Scale the values in each cell so that their total is 10,000, and then take the log of 1 "+
	                         "plus each value.  Turn this off if the data is already log normalized.",
	         exampleStringValue="true",
	         groups={"Data Preparation"}, gravity=12)
	public boolean logNormalize = true;

	@Tunable(description="Center and scale the data",
	         longDescription="Scale each of the variable genes to have a standard deviation of 1",
	         exampleStringValue="false",
	         groups={"Data Preparation"}, gravity=13)
	public boolean centerAndScale = false;

	@Tunable(description="Initial Dimensions",
	         longDescription="The number of dimensions to reduce the data set to first.  If the dimensionality of the "+
	                         "data exceeds this number, Principal Component Analysis (PCA) will be used to do an "+
	                         "initial dimensionality reduction.  Setting this value to -1 ensures that PCA is not used.",
	         exampleStringValue="30",
	         groups={"Data Preparation"}, gravity=14, format="#0")
	public int dimensions = 10;
}
