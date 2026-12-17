package edu.ucsf.rbvi.scNetViz.internal.model;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.fail;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;

import org.junit.Test;

import edu.ucsf.rbvi.scNetViz.internal.TestUtils;
import edu.ucsf.rbvi.scNetViz.internal.utils.MatrixUtils;

public class MatrixMarketTest {
	private static final String HEADER = "%%MatrixMarket matrix coordinate real general\n";

	private static List<String[]> getTable(String name, int count) {
		List<String[]> table = new ArrayList<>();
		for (int i = 0; i < count; i++) table.add(new String[] {name+i, name+i});
		return table;
	}

	private static MatrixMarket read(String text, int rows, int columns) throws IOException {
		MatrixMarket matrix = new MatrixMarket(TestUtils.createManager(), null, null);
		matrix.setRowTable(getTable("gene", rows), 1);
		matrix.setColumnTable(getTable("cell", columns), 1);
		matrix.readMTX(null, new ByteArrayInputStream(text.getBytes("UTF-8")), "test.mtx");
		return matrix;
	}

	private static void check(double[][] expected, MatrixMarket matrix) {
		assertEquals(expected.length, matrix.getNRows());
		assertEquals(expected[0].length, matrix.getNCols());
		double[][] dense = matrix.getDoubleMatrix(0.0);
		double[][] transposed = matrix.getDoubleMatrix(0.0, true);
		for (int row = 0; row < expected.length; row++) {
			assertArrayEquals(expected[row], dense[row], 0.0);
			for (int column = 0; column < expected[0].length; column++)
				assertEquals(expected[row][column], transposed[column][row], 0.0);
		}
	}

	private static final double[][] EXPECTED = {{1.5, 0, 0, 2}, {0, 0, 0, -3e-5}, {4, 0, 0, 5}};

	/** The values can be in any order, and columns can be empty */
	@Test
	public void testCoordinate() throws Exception {
		check(EXPECTED, read(HEADER+"% comment\n3 4 5\n1 1 1.5\n3 1 4\n1 4 2\n2 4 -3e-5\n3 4 5\n", 3, 4));
		MatrixMarket matrix = read(HEADER+"3 4 5\n3 4 5\n2 4 -3e-5\n3 1 4\n1 4 2\n1 1 1.5\n", 3, 4);
		check(EXPECTED, matrix);
		assertEquals(5.0, matrix.getDoubleValue("gene2", "cell3"), 0.0);

		ByteArrayOutputStream stream = new ByteArrayOutputStream();
		matrix.writeMTX(null, stream);
		check(EXPECTED, read(stream.toString("UTF-8"), 3, 4));
	}

	@Test
	public void testArray() throws Exception {
		check(EXPECTED, read("%%MatrixMarket matrix array real general\n3 4\n1.5\n0\n4\n0\n0\n0\n0\n0\n0\n2\n-3e-5\n5\n", 3, 4));
	}

	@Test
	public void testInvalid() {
		for (String text: new String[] {"3 4 5\n1 1 1.5\n", "3 4 1\n4 1 1.5\n", "3 4 1\n1 5 1.5\n", "3 4 1\n1 1 x\n"}) {
			try {
				read(HEADER+text, 3, 4);
				fail(text);
			} catch (IOException e) {
				// Expected
			}
		}
	}

	/** The spike-ins are controls, but the genes with similar names aren't */
	@Test
	public void testControls() {
		List<String[]> labels = new ArrayList<>();
		for (String label: new String[] {"ERCC-00002", "ERCC1", "ERCC6L2", "ERCC6-PGBD3", "ERCC_00130", "ERCC00131", "TP53"})
			labels.add(new String[] {label});
		assertEquals("{0, 4, 5}", MatrixUtils.findControls(labels, MatrixUtils.CONTROL_PREFIX, 0).toString());
	}
}
