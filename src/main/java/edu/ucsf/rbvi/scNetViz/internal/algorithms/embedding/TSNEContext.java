package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import org.cytoscape.work.Tunable;
import org.cytoscape.work.util.BoundedDouble;

/**
 * Tunable settings for the local t-SNE calculation ({@code tSNETask}).
 */
public class TSNEContext extends PreparationContext {
	@Tunable(description="Perplexity",
	         longDescription="Perplexity is the balance between the local and global aspects of the data.",
	         exampleStringValue="20",
	         groups={"t-SNE Parameters"}, gravity=67)
	public double perplexity = 20;

	@Tunable(description="Number of Iterations",
	         longDescription="The number of iterations of the algorithm to perform",
	         exampleStringValue="1000",
	         groups={"t-SNE Parameters"}, gravity=68)
	public int iterations = 1000;

	@Tunable(description="Use Barnes-Hut approximation",
	         longDescription="The Barnes-Hut approximation is a way to reduce the computational complexity "+
	                         "of an algorithm by replacing a group of distant nodes with a single node at the "+
	                         "center of mass of all of those nodes.  Without this, t-SNE is very slow for more "+
	                         "than a few thousand cells.",
	         exampleStringValue="true",
	         groups={"t-SNE Parameters"}, gravity=69)
	public boolean useBarnesHut = true;

	@Tunable(description="Theta value for Barnes-Hut",
	         longDescription="The threshold value to activate Barnes-Hut.  This value reflects the accuracy "+
	                         "of the simulation: lower values are more accurate, but slower.  If theta=0 then the "+
	                         "approximation is never used",
	         exampleStringValue="0.5",
	         groups={"t-SNE Parameters"}, gravity=70, dependsOn="useBarnesHut=true")
	public BoundedDouble theta = new BoundedDouble(0.0, 0.5, 1.0, false, false);
}
