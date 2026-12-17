/**
 * Local (in Cytoscape) calculation of cell embeddings: {@link CellPreparation} chooses the cells and
 * genes and reduces the dimensions, and then {@link TSNE} or {@link UMAP} lays out the cells.  Except for the
 * Tunables in the contexts, this doesn't depend on Cytoscape.
 */
package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;
