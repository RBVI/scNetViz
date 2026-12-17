package edu.ucsf.rbvi.scNetViz.internal.sources.file.readers;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.util.zip.GZIPOutputStream;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import edu.ucsf.rbvi.scNetViz.internal.TestUtils;
import edu.ucsf.rbvi.scNetViz.internal.model.MatrixMarket;

/** The HDF5 files are from make_files.py */
public class ReadersTest {
	private static final int CELLS = 12;
	private static final int GENES = 8;

	@Rule
	public TemporaryFolder folder = new TemporaryFolder();

	private static double value(int cell, int gene) {
		return (cell+gene)%3 == 0 ? 0 : (cell*7 + gene*5)%11 + 1;
	}

	private static void check(String name, ExpressionData data, boolean hasNames) {
		MatrixMarket matrix = data.createMatrix(TestUtils.createManager(), name);
		assertEquals(name, GENES, matrix.getNRows());
		assertEquals(name, CELLS, matrix.getNCols());
		double[][] values = matrix.getDoubleMatrix(0);
		for (int gene = 0; gene < GENES; gene++) {
			assertEquals(name, "ENSG"+gene, matrix.getRowLabel(gene));
			assertEquals(name, hasNames ? "gene"+gene : "ENSG"+gene,
			             data.getGeneTable().get(gene)[hasNames ? 2 : 1]);
			for (int cell = 0; cell < CELLS; cell++)
				assertEquals(name+" "+gene+" "+cell, value(cell, gene), values[gene][cell], 1e-4);
		}
		for (int cell = 0; cell < CELLS; cell++)
			assertEquals(name, "cell"+cell, data.getCellTable().get(cell)[0]);
	}

	private static ExpressionData readHDF5(String name) throws Exception {
		File file = new File(ReadersTest.class.getResource("/hdf5/"+name).toURI());
		assertTrue(HDF5Reader.isHDF5(file));
		return HDF5Reader.read(file, null);
	}

	@Test
	public void test10x() throws Exception {
		for (String name: new String[] {"10x_v2.h5", "10x_v3.h5"}) {
			ExpressionData data = readHDF5(name);
			check(name, data, true);
			assertTrue(data.getAnnotations().isEmpty());
		}
	}

	@Test
	public void testAnnData() throws Exception {
		for (String name: new String[] {"csr_lzf.h5ad", "csc.h5ad", "dense.h5ad", "dense_chunks.h5ad", "scaled.h5ad"}) {
			ExpressionData data = readHDF5(name);
			check(name, data, true);
			// The others have numbers, or only one group
			assertEquals(name, "[cluster, doublet]", data.getAnnotations().keySet().toString());
			String[] clusters = data.getAnnotations().get("cluster");
			String[] doublets = data.getAnnotations().get("doublet");
			for (int cell = 0; cell < CELLS; cell++) {
				assertEquals(cell == 2 ? "unassigned" : "c"+cell%3, clusters[cell]);
				assertEquals(cell%4 == 0, Boolean.parseBoolean(doublets[cell]));
			}
		}
	}

	@Test
	public void testCellxGene() throws Exception {
		ExpressionData data = readHDF5("cellxgene.h5ad");
		assertEquals("[cell_type, cluster, doublet]", data.getAnnotations().keySet().toString());
		double[][] values = data.createMatrix(TestUtils.createManager(), "cellxgene").getDoubleMatrix(0);
		assertEquals("gene3", data.getGeneTable().get(3)[2]);
		for (int cell = 0; cell < CELLS; cell++) {
			double sum = 0;
			for (int gene = 0; gene < GENES; gene++) sum += value(cell, gene);
			// The counts, per million
			for (int gene = 0; gene < GENES; gene++)
				assertEquals(value(cell, gene)/sum*1e6, values[gene][cell], 1e-6);
		}
	}

	/** Long enough that this doesn't read the lists all at once */
	@Test
	public void testChunks() throws Exception {
		ExpressionData data = readHDF5("long.h5ad");
		assertEquals(1500, data.starts.length-1);
		assertEquals(1500*800, data.values.length);
		for (int i = 0; i < data.values.length; i++) {
			assertEquals(i%800, data.genes[i]);
			assertEquals(i%7+1, data.values[i], 0);
		}
	}

	@Test
	public void testOldAnnData() throws Exception {
		ExpressionData data = readHDF5("old.h5ad");
		check("old", data, false);
		assertEquals("[cluster]", data.getAnnotations().keySet().toString());
		assertEquals("c1", data.getAnnotations().get("cluster")[4]);
	}

	@Test
	public void testLzf() {
		// 3 letters, and then repeat 3 characters ago for 9+2 more, and 264+... more
		assertArrayEquals("abcabcabcabcab".getBytes(), LzfFilter.decode(new byte[] {2, 'a', 'b', 'c', (byte)0xe0, 2, 2}));
		byte[] same = LzfFilter.decode(new byte[] {0, 'x', (byte)0xe0, (byte)255, 0});
		assertEquals(265, same.length);
		for (byte value: same) assertEquals('x', value);
		// Not compressed
		byte[] other = {31, 1, 2};
		assertArrayEquals(other, LzfFilter.decode(other));
	}

	private File write(String name, String text) throws IOException {
		File file = folder.newFile(name);
		try (OutputStream stream = new FileOutputStream(file)) {
			if (name.endsWith(".gz")) {
				try (OutputStream gzip = new GZIPOutputStream(stream)) { gzip.write(text.getBytes("UTF-8")); }
			} else {
				stream.write(text.getBytes("UTF-8"));
			}
		}
		return file;
	}

	/** @param start the first field of the header, with its delimiter */
	private static String getTable(String delimiter, String start, boolean symbols, boolean cellsInRows) {
		StringBuilder text = new StringBuilder(start);
		int columns = cellsInRows ? GENES : CELLS;
		for (int i = 0; i < columns; i++)
			text.append(i == 0 ? "" : delimiter).append(cellsInRows ? "ENSG" : "cell").append(i);
		text.append("\n");
		for (int row = 0; row < (cellsInRows ? CELLS : GENES); row++) {
			text.append(cellsInRows ? "cell" : "ENSG").append(row);
			if (symbols) text.append(delimiter).append("gene").append(row);
			for (int i = 0; i < columns; i++) {
				double value = cellsInRows ? value(row, i) : value(i, row);
				// There are several ways to write each number
				text.append(delimiter).append(value == 0 ? (i%2 == 0 ? "0" : "0.0") : i%2 == 0 ? ""+(int)value : value+"e0");
			}
			text.append("\n");
		}
		return text.toString();
	}

	@Test
	public void testDense() throws Exception {
		check("csv", DenseReader.read(write("a.csv", getTable(",", ",", false, false)), false, null), false);
		check("tsv", DenseReader.read(write("a.tsv", getTable("\t", "gene\t", false, false)), false, null), false);
		check("semicolon", DenseReader.read(write("s.csv", getTable(";", ";", false, false)), false, null), false);
		check("gzip", DenseReader.read(write("a.csv.gz", getTable(",", ",", false, false)), false, null), false);
		check("R", DenseReader.read(write("r.txt", getTable("\t", "", false, false)), false, null), false);
		check("symbols", DenseReader.read(write("g.tsv", getTable("\t", "id\tname\t", true, false)), false, null), true);
		check("cells in rows", DenseReader.read(write("c.csv", getTable(",", ",", false, true)), true, null), false);
		check("Windows", DenseReader.read(write("w.csv", getTable(",", ",", false, false).replace("\n", "\r\n")), false, null), false);
		check("comment", DenseReader.read(write("m.csv", "# comment\n\n"+getTable(",", ",", false, false)+"\n"), false, null), false);
	}

	@Test
	public void testQuotes() throws Exception {
		ExpressionData data = DenseReader.read(
			write("q.csv", "\"\",\"a,b\",\"c \"\"d\"\"\"\n\"x,y\",1,NA\n\"z\",\"2.5\",-3\n"), false, null);
		assertEquals("a,b", data.getCellTable().get(0)[0]);
		assertEquals("c \"d\"", data.getCellTable().get(1)[0]);
		assertEquals("x,y", data.getGeneTable().get(0)[1]);
		assertArrayEquals(new int[] {0, 2, 3}, data.starts);
		assertArrayEquals(new int[] {0, 1, 1}, data.genes);
		assertArrayEquals(new double[] {1, 2.5, -3}, data.values, 0.0);
	}

	@Test
	public void testInvalidText() throws Exception {
		String[][] files = {{"", "empty"}, {"a b\nc d\n", "commas or tabs"}, {",a,b\n", "any values"},
		                    {",a,b\nx,1,2\ny,1\n", "Line 3 has 2 values instead of 3"}, {",a,b\nx,1,2\ny,1,z\n", "'z'"},
		                    {",a,b,c,d\nx,1,2\n", "names"}, {"1.5,2.5,0\n3,4.5,6\n", "instead of a name"}};
		for (String[] file: files) {
			try {
				DenseReader.read(write(file[1]+".csv", file[0]), false, null);
				fail(file[1]);
			} catch (IOException e) {
				assertTrue(e.getMessage(), e.getMessage().contains(file[1]));
			}
		}
		assertFalse(HDF5Reader.isHDF5(write("short.h5", "x")));
	}
}
