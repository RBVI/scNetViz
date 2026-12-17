package edu.ucsf.rbvi.scNetViz.internal.sources.file;

import static org.junit.Assert.assertEquals;

import java.io.File;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import org.junit.Test;

import edu.ucsf.rbvi.scNetViz.internal.TestUtils;
import edu.ucsf.rbvi.scNetViz.internal.model.MatrixMarket;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;

public class FileCategoryTest {
	/** Every cell should be in its group, including the last one, and the others should be unused */
	@Test
	public void testGroups() {
		ScNVManager manager = TestUtils.createManager();
		FileExperiment experiment = new FileExperiment(manager, null, new FileMetadata(new File("test")));
		List<String[]> cells = new ArrayList<>();
		for (int i = 0; i < 5; i++) cells.add(new String[] {"cell"+i});
		List<String[]> genes = new ArrayList<>();
		genes.add(new String[] {"gene", "gene"});
		experiment.mtx = MatrixMarket.create(manager, "test", 1, new int[] {0, 1, 2, 3, 4, 5}, new int[5],
		                                     new double[] {1, 2, 3, 4, 5}, genes, cells);

		// In a different order, and without cell1
		List<String[]> lines = new ArrayList<>();
		lines.add(new String[] {"", "cell2", "cell0", "cell3", "cell4"});
		lines.add(new String[] {"group", "a", "b", "a", "b"});
		Map<Object, List<Integer>> groups = FileCategory.createCategory(manager, experiment, "test", "text", lines,
		                                                                false, 1, 0, false, null, null).getCatMap(0);
		assertEquals("[2, 3]", groups.get("a").toString());
		assertEquals("[0, 4]", groups.get("b").toString());
		assertEquals("[1]", groups.get("unused").toString());

		// The same, with a line for each cell
		lines.clear();
		for (String[] line: new String[][] {{"", "group"}, {"cell2", "a"}, {"cell0", "b"}, {"cell3", "a"}, {"cell4", "b"}})
			lines.add(line);
		assertEquals(groups, FileCategory.createCategory(manager, experiment, "test", "text", lines,
		                                                 true, 1, 0, false, null, null).getCatMap(0));
	}
}
