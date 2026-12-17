package edu.ucsf.rbvi.scNetViz.internal.sources.file;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.util.ArrayList;
import java.util.List;

import org.junit.Test;

import edu.ucsf.rbvi.scNetViz.internal.TestUtils;
import edu.ucsf.rbvi.scNetViz.internal.model.DifferentialExpression;
import edu.ucsf.rbvi.scNetViz.internal.model.MatrixMarket;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;

public class DifferentialExpressionTest {
	/** The results should be for the right genes when there is a control before them, and leave out unused cells */
	@Test
	public void testControlsAndUnusedCells() {
		ScNVManager manager = TestUtils.createManager();
		FileExperiment experiment = new FileExperiment(manager, null, new FileMetadata(new File("test")));
		List<String[]> genes = new ArrayList<>();
		for (String gene: new String[] {"A", "ERCC-00002", "B", "C"}) genes.add(new String[] {gene});
		List<String[]> cells = new ArrayList<>();
		List<String[]> lines = new ArrayList<>();
		lines.add(new String[] {"", "group"});
		int[] starts = new int[62];
		int[] rows = new int[61*4];
		double[] values = new double[61*4];
		for (int cell = 0; cell < 61; cell++) {
			cells.add(new String[] {"cell"+cell});
			boolean first = cell < 30;
			if (cell < 60) lines.add(new String[] {"cell"+cell, first ? "x" : "y"});
			starts[cell+1] = starts[cell]+4;
			for (int row = 0; row < 4; row++) rows[starts[cell]+row] = row;
			values[starts[cell]] = cell == 60 ? 1000 : 1+cell%5;
			values[starts[cell]+1] = 1;
			values[starts[cell]+2] = first ? 8 : 2;
			values[starts[cell]+3] = first ? 1 : 4;
		}
		experiment.mtx = MatrixMarket.create(manager, "test", 4, starts, rows, values, genes, cells);
		FileCategory category = FileCategory.createCategory(manager, experiment, "test", "text", lines,
		                                                    true, 1, 0, false, null, null);
		DifferentialExpression diffExp = new DifferentialExpression(manager, category, 0, 0.1, -1.0);

		assertEquals("[A, B, C]", diffExp.getRowLabels(0).toString());
		assertEquals(2, diffExp.getLogGERMap().size());
		double[] logFC = diffExp.getLogGER("x");
		double[] pValue = diffExp.getLogGERMap("x").get("pValue");
		assertEquals(0.0, logFC[0], 1e-12);
		assertEquals(2.0, logFC[1], 1e-12);
		assertEquals(-2.0, logFC[2], 1e-12);
		assertEquals(1.0, pValue[0], 1e-12);
		assertTrue(pValue[1] < 1e-10);
		assertTrue(pValue[2] < 1e-10);
		assertEquals(3.0, category.getMeans(0).get("x")[0], 1e-12);
	}
}
