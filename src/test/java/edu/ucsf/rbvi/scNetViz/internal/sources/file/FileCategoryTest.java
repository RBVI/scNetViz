package edu.ucsf.rbvi.scNetViz.internal.sources.file;

import static org.junit.Assert.assertEquals;

import java.io.File;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import org.junit.Test;

import edu.ucsf.rbvi.scNetViz.internal.TestUtils;
import edu.ucsf.rbvi.scNetViz.internal.model.MatrixMarket;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.utils.CSVWriter;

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

	/** R's write.csv and our own export put text in quotes, and names of cell types often have commas */
	@Test
	public void testQuotedFile() throws Exception {
		ScNVManager manager = TestUtils.createManager();
		FileExperiment experiment = new FileExperiment(manager, null, new FileMetadata(new File("test")));
		List<String[]> cells = new ArrayList<>();
		for (int i = 0; i < 4; i++) cells.add(new String[] {"cell"+i});
		List<String[]> genes = new ArrayList<>();
		genes.add(new String[] {"gene", "gene"});
		experiment.mtx = MatrixMarket.create(manager, "test", 1, new int[] {0, 1, 2, 3, 4}, new int[4],
		                                     new double[] {1, 2, 3, 4}, genes, cells);

		File file = File.createTempFile("category", ".csv");
		try {
			Files.writeString(file.toPath(), "\"\",\"cell_type\",\"cluster\"\n"+
			                  "\"cell0\",\"T cell, CD4+\",\"0\"\n"+
			                  "\"cell1\",\"T cell, CD8+\",\"1\"\n"+
			                  "\"cell2\",\"the \"\"other\"\" cells\",\"2\"\n"+
			                  "\"cell3\",\"T cell, CD4+\",\"0\"\n");
			FileCategory category = FileCategory.fetchCategory(manager, experiment, file, "text", "test",
			                                                   true, 1, 0, false, null);
			checkQuotedFile(category);

			for (String delimiter: new String[] {",", "\t"}) {
				CSVWriter.writeCSV(file, category, delimiter);
				checkQuotedFile(FileCategory.fetchCategory(manager, experiment, file, "text", "test",
				                                           false, 1, 0, false, null));
			}
		} finally {
			file.delete();
		}
	}

	private static void checkQuotedFile(FileCategory category) {
		assertEquals("[cell_type, cluster]", category.getRowLabels(0).toString());
		Map<Object, List<Integer>> groups = category.getCatMap(0);
		assertEquals("[0, 3]", groups.get("T cell, CD4+").toString());
		assertEquals("[1]", groups.get("T cell, CD8+").toString());
		assertEquals("[2]", groups.get("the \"other\" cells").toString());
		assertEquals("[0, 3]", category.getCatMap(1).get("0").toString());
	}
}
