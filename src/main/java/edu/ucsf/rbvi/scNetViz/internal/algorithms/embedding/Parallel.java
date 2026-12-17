package edu.ucsf.rbvi.scNetViz.internal.algorithms.embedding;

import java.util.function.IntConsumer;
import java.util.stream.IntStream;

/**
 * Runs loops on all of the processors.
 */
class Parallel {
	interface Range { void accept(int chunk, int start, int end); }

	static void forEach(int count, IntConsumer action) {
		IntStream.range(0, count).parallel().forEach(action);
	}

	/**
	 * Split a loop into chunks.  They are always the same for the same numbers, so that adding up the results
	 * for each chunk in order doesn't depend on the number of processors.
	 */
	static void forChunks(int count, int chunks, Range action) {
		IntStream.range(0, chunks).parallel().forEach(chunk ->
			action.accept(chunk, (int)((long)count*chunk/chunks), (int)((long)count*(chunk+1)/chunks)));
	}
}
