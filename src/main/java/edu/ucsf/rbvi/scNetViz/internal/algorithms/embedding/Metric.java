package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

/**
 * How to calculate the distance between two cells.
 */
public enum Metric {
	EUCLIDEAN("euclidean"), MANHATTAN("manhattan"), CHEBYSHEV("chebyshev"),
	COSINE("cosine"), CORRELATION("correlation");

	private final String name;

	Metric(String name) { this.name = name; }

	@Override
	public String toString() { return name; }
}
