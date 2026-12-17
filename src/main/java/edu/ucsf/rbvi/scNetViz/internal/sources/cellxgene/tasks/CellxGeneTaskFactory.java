package edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.tasks;

import java.util.function.Supplier;

import org.cytoscape.work.AbstractTaskFactory;
import org.cytoscape.work.Task;
import org.cytoscape.work.TaskIterator;

/**
 * Creates one of the tasks in this package.
 */
public class CellxGeneTaskFactory extends AbstractTaskFactory {
	private final Supplier<Task> supplier;

	public CellxGeneTaskFactory(Supplier<Task> supplier) {
		this.supplier = supplier;
	}

	@Override
	public TaskIterator createTaskIterator() { return new TaskIterator(supplier.get()); }
}
