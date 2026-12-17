package edu.ucsf.rbvi.scNetViz.internal.sources.file;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;

import java.io.File;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.json.simple.JSONArray;
import org.json.simple.JSONObject;
import org.json.simple.parser.JSONParser;
import org.junit.Test;

import edu.ucsf.rbvi.scNetViz.internal.TestUtils;
import edu.ucsf.rbvi.scNetViz.internal.api.Category;
import edu.ucsf.rbvi.scNetViz.internal.api.DoubleMatrix;
import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.model.DifferentialExpression;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.sources.file.readers.HDF5Reader;

public class FileExperimentTest {
	@Test
	public void testMetadata() throws Exception {
		FileMetadata metadata = new FileMetadata(new File("C:\\data\\the \"best\" cells.h5ad"));
		metadata.put(Metadata.SPECIES, "Homo sapiens");
		FileMetadata loaded = FileMetadata.fromJSON((JSONObject)new JSONParser().parse(metadata.toJSON()));
		assertEquals(metadata, loaded);

		// There might not be a species
		metadata.remove(Metadata.SPECIES);
		assertEquals(metadata, FileMetadata.fromJSON((JSONObject)new JSONParser().parse(metadata.toJSON())));
	}

	/** Each experiment has to get its own files back, even if the categories have the same name */
	@Test
	public void testSession() throws Exception {
		ScNVManager manager = TestUtils.createManager();
		FileSource source = new FileSource(manager);
		manager.addSource(source);

		List<File> files = new ArrayList<>();
		List<FileExperiment> experiments = new ArrayList<>();
		try {
			for (String name: new String[] {"cellxgene.h5ad", "csc.h5ad", "dense.h5ad"}) {
				File file = new File(getClass().getResource("/hdf5/"+name).toURI());
				FileMetadata metadata = new FileMetadata(file);
				metadata.put(Metadata.SPECIES, "Mus musculus");
				FileExperiment experiment = new FileExperiment(manager, source, metadata);
				experiment.setData(HDF5Reader.read(file, null), name, null);
				experiment.setDiffExp(new DifferentialExpression(manager, experiment.getDefaultCategory(), 1, 0.0, 0.0));
				experiment.createSessionFiles(name, files);
				experiments.add(experiment);
			}
			Map<String, File> map = new HashMap<>();
			for (File file: files) map.put(file.getName(), file);
			assertEquals(15, map.size());

			for (FileExperiment experiment: experiments) {
				JSONObject json = (JSONObject)new JSONParser().parse(experiment.toJSON());
				FileExperiment loaded = (FileExperiment)source.loadExperimentFromSession(json, map);
				assertNotNull(loaded);
				assertEquals("Mus musculus", loaded.getSpecies());
				assertEquals(experiment.getMetadata(), loaded.getMetadata());
				JSONObject jsonCategory = (JSONObject)((JSONArray)json.get("categories")).get(0);
				Category category = source.loadCategoryFromSession(jsonCategory, loaded, map);
				Category original = experiment.getDefaultCategory();
				assertEquals(original.getMatrix().getNRows(), category.getMatrix().getNRows());
				assertEquals(original.getDefaultRow(), category.getDefaultRow());
				for (int row = 0; row < original.getMatrix().getNRows(); row++) {
					assertEquals(original.getMatrix().getRowLabel(row), category.getMatrix().getRowLabel(row));
					for (int cell = 0; cell < original.getMatrix().getNCols(); cell++)
						assertEquals(((FileCategory)original).getValue(row, cell), ((FileCategory)category).getValue(row, cell));
				}
				DifferentialExpression diffExp = source.loadDiffExpFromSession(
					(JSONObject)json.get(ScNVManager.DIFFEXP), loaded, map);
				assertNotNull(diffExp);
				assertEquals(1, diffExp.getCategoryRow());
				assertEquals(experiment.getDiffExp().getLogGERMap().keySet(), diffExp.getLogGERMap().keySet());
				double[][] expected = ((DoubleMatrix)experiment.getMatrix()).getDoubleMatrix(0);
				double[][] values = ((DoubleMatrix)loaded.getMatrix()).getDoubleMatrix(0);
				for (int i = 0; i < expected.length; i++)
					for (int j = 0; j < expected[i].length; j++)
						assertEquals(expected[i][j], values[i][j], Math.abs(expected[i][j])*1e-5);
			}
			// The one with cell types
			assertEquals(0, experiments.get(0).getDefaultCategory().getDefaultRow());
			assertEquals(-1, experiments.get(1).getDefaultCategory().getDefaultRow());
		} finally {
			for (File file: files) file.delete();
		}
	}
}
