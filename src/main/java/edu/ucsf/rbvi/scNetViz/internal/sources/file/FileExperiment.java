package edu.ucsf.rbvi.scNetViz.internal.sources.file;

import java.io.File;
import java.io.FileNotFoundException;
import java.io.FileInputStream;
import java.io.InputStream;
import java.io.IOException;
import java.net.URLEncoder;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import java.util.zip.ZipEntry;
import java.util.zip.ZipInputStream;

import org.apache.log4j.Logger;

import org.apache.commons.compress.archivers.tar.TarArchiveEntry;
import org.apache.commons.compress.archivers.tar.TarArchiveInputStream;

import org.json.simple.JSONObject;

import org.cytoscape.application.CyUserLog;
import org.cytoscape.work.TaskMonitor;

import edu.ucsf.rbvi.scNetViz.internal.api.Category;
import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.api.Matrix;
import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.api.Source;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.model.DifferentialExpression;
import edu.ucsf.rbvi.scNetViz.internal.model.MatrixMarket;
import edu.ucsf.rbvi.scNetViz.internal.sources.file.readers.DenseReader;
import edu.ucsf.rbvi.scNetViz.internal.sources.file.readers.ExpressionData;
import edu.ucsf.rbvi.scNetViz.internal.sources.file.readers.HDF5Reader;
import edu.ucsf.rbvi.scNetViz.internal.utils.CSVReader;
import edu.ucsf.rbvi.scNetViz.internal.utils.CSVWriter;
import edu.ucsf.rbvi.scNetViz.internal.utils.FileUtils;
import edu.ucsf.rbvi.scNetViz.internal.utils.LogUtils;

/**
 * An {@link Experiment} read from local files, which another source may have downloaded.
 */
public class FileExperiment implements Experiment {
	final Logger logger;

	String accession = null;
	List<String[]> rowTable = null;
	List<String[]> colTable = null;
	MatrixMarket mtx = null;
	private boolean is10x = false;
	private String[] featureTypes = null;
	final List<Category> categories;
	Map<String,double[]> tSNE;
	String plotType = null;

	final ScNVManager scNVManager;
	final FileExperiment fileExperiment;
	final Source source;
	final FileMetadata fileMetadata;
	DifferentialExpression diffExp = null;
	FileExperimentTableModel tableModel = null;

	int rowIndexKey = 1;
	int columnIndexKey = 1;

	public FileExperiment (ScNVManager manager, Source source, FileMetadata metadata) {
		this.scNVManager = manager;
		logger = Logger.getLogger(CyUserLog.NAME);
		this.fileExperiment = this;
		this.source = source;
		this.fileMetadata = metadata;
		this.accession = metadata.get(Metadata.ACCESSION).toString();
		categories = new ArrayList<Category>();
	}

	public Matrix getMatrix() { return mtx; }
	public String getAccession() { return accession; }

	public List<String[]> getColumnLabels() { return colTable; }
	public List<String[]> getRowLabels() { return rowTable; }

	// public GXACluster getClusters() { return fileCluster; }
	// public GXADesign getDesign() { return fileDesign; }

	public List<Category> getCategories() { return categories; }

	public Category getCategory(String categoryName) {
		for (Category cat: categories) {
			if (cat.toString().equals(categoryName))
				return cat;
		}
		return null;
	}

	public void addCategory(Category c) { categories.add(c); }

	public Category getDefaultCategory() {
		if (categories.size() > 0)
			return categories.get(0);
		return null;
	}

	@Override
	public void setTSNE(Map<String,double[]> tsne) {
		tSNE = tsne;
	}

	@Override
	public Map<String,double[]> getTSNE() {
		return tSNE;
	}

	@Override
	public void setPlotType(String type) { this.plotType = type; }

	@Override
	public String getPlotType() { return plotType; }

	public Metadata getMetadata() { return fileMetadata; }

	public Source getSource() { return source; }

	public String getSpecies() { return (String)fileMetadata.get(Metadata.SPECIES); }

	public FileExperimentTableModel getTableModel() {
		if (tableModel == null)
			tableModel = new FileExperimentTableModel(scNVManager, this);
		return tableModel;
	}

	public DifferentialExpression getDiffExp() { return diffExp; }
	public void setDiffExp(DifferentialExpression de) { diffExp = de; }

	/**
	 * Read the matrix and its row and column labels from the file named in the metadata.  This can be:
	 * <ul>
	 * <li>a directory, zip file, or (gzipped) tar file that has a Matrix Market file and its label files,
	 * including the ones from 10x Genomics</li>
	 * <li>a Matrix Market file that is in the same directory as its label files</li>
	 * <li>an HDF5 file from 10x Genomics, or an AnnData file</li>
	 * <li>a (gzipped) text file with all of the values, separated by commas or tabs</li>
	 * </ul>
	 *
	 * @param monitor monitor to report progress to
	 * @param skipFirst skip the first line of the row and column label files
	 * @param cellsInRows if it is a text file with all of the values, whether there is a line for each cell
	 * @throws RuntimeException if it can't be read
	 */
	public void readMTX (final TaskMonitor monitor, boolean skipFirst, boolean cellsInRows) {
		// Initialize
		mtx = null;
		colTable = null;
		rowTable = null;
		featureTypes = null;
		is10x = false;

		File file = (File)fileMetadata.get(FileMetadata.FILE);
		String name = file.getName();

		try {
			if (file.isDirectory()) {
				File[] files = file.listFiles();
				if (files != null)
					for (File f: files) readFile(monitor, f, skipFirst);
			} else if (!file.isFile()) {
				throw new FileNotFoundException("the file doesn't exist");
			} else if (HDF5Reader.isHDF5(file)) {
				setData(HDF5Reader.read(file, monitor), name, monitor);
			} else if (FileUtils.isZip(name)) {
				try (ZipInputStream zipStream = FileUtils.getZipInputStream(file)) {
					ZipEntry entry;
					while ((entry = zipStream.getNextEntry()) != null) {
						if (!entry.isDirectory())
							readFile(monitor, entry.getName(), zipStream, skipFirst);
						zipStream.closeEntry();
					}
				}
			} else if (FileUtils.isTar(name)) {
				try (TarArchiveInputStream tarStream = FileUtils.getTarInputStream(file)) {
					TarArchiveEntry entry;
					while ((entry = tarStream.getNextTarEntry()) != null) {
						if (!entry.isDirectory())
							readFile(monitor, entry.getName(), tarStream, skipFirst);
					}
				}
			} else if (isMtxFile(name)) {
				readFile(monitor, file, skipFirst);
				// The labels have the same name, except for the end
				String prefix = name.substring(0, name.lastIndexOf(".mtx"));
				if (prefix.endsWith("matrix")) prefix = prefix.substring(0, prefix.length()-6);
				File[] files = file.getAbsoluteFile().getParentFile().listFiles();
				if (files != null)
					for (File f: files)
						if (f.getName().startsWith(prefix) && !isMtxFile(f.getName())) readFile(monitor, f, skipFirst);
			} else {
				setData(DenseReader.read(file, cellsInRows, monitor), name, monitor);
			}

			if (mtx == null)
				throw new IOException("there isn't a Matrix Market (.mtx) file");
			if (rowTable == null || colTable == null)
				throw new IOException("there isn't a file with the names of the "+(rowTable == null ? "genes" : "cells"));
			if (rowTable.size() != mtx.getNRows() || colTable.size() != mtx.getNCols())
				throw new IOException("the matrix has "+mtx.getNRows()+" genes and "+mtx.getNCols()+
				                      " cells, but there are names for "+rowTable.size()+" and "+colTable.size()+
				                      ".  If those files have a header, use the option to skip the first line.");
			if (is10x)
				setData(ExpressionData.from10x(mtx, rowTable, colTable, featureTypes), name, monitor);
			if (mtx.getNRows() == 0 || mtx.getNCols() == 0)
				throw new IOException("there aren't any genes or cells with data");
		} catch (IOException e) {
			mtx = null;
			throw new RuntimeException("Unable to read '"+name+"': "+e.getMessage(), e);
		}

		scNVManager.addExperiment(accession, this);

		// Start uploading the matrix for the remote calculations
		mtx.uploadInBackground(this, false);

		LogUtils.log(monitor, TaskMonitor.Level.INFO, "Read "+mtx.getNRows()+" genes and "+mtx.getNCols()+" cells");
	}

	/** Use data that was read from another format */
	void setData(ExpressionData data, String name, TaskMonitor monitor) {
		mtx = data.createMatrix(scNVManager, name);
		rowTable = data.getGeneTable();
		colTable = data.getCellTable();
		if (data.getAnnotations().isEmpty()) return;

		// Make a category with a row for each annotation
		List<String[]> lines = new ArrayList<>();
		String[] header = new String[colTable.size()+1];
		header[0] = "Annotation";
		for (int i = 0; i < colTable.size(); i++) header[i+1] = colTable.get(i)[0];
		lines.add(header);
		for (Map.Entry<String, String[]> annotation: data.getAnnotations().entrySet()) {
			String[] line = new String[header.length];
			line[0] = annotation.getKey();
			System.arraycopy(annotation.getValue(), 0, line, 1, header.length-1);
			lines.add(line);
		}
		FileCategory category = FileCategory.createCategory(scNVManager, this, "Cell annotations", "text", lines,
		                                                    false, 1, 0, false, null, monitor);
		if (category == null) return;
		category.setDefaultRow(getCellTypeRow(new ArrayList<>(data.getAnnotations().keySet())));
		addCategory(category);
	}

	/** CZ CELLxGENE always uses these names.  The authors' cell types are usually more detailed. */
	private static int getCellTypeRow(List<String> names) {
		int row = names.indexOf("cell_type");
		for (int i = 0; i < names.size() && row < 0; i++)
			if (names.get(i).startsWith("author_cell_type")) row = i;
		return row;
	}

	private void readFile(TaskMonitor monitor, File f, boolean skipFirst) throws IOException {
		if (f.isDirectory()) return;
		try (InputStream stream = new FileInputStream(f)) {
			readFile(monitor, f.getName(), stream, skipFirst);
		}
	}

	private void readFile(TaskMonitor monitor, String name, InputStream stream,
	                      boolean skipFirst) throws IOException {
		// Skip hidden files, such as the ones that macOS adds to zip files
		if (FileUtils.baseName(name).startsWith(".")) return;

		if (isMtxFile(name)) {
			if (mtx != null)
				throw new IOException("there is more than one Matrix Market (.mtx) file");
			mtx = new MatrixMarket(scNVManager, null, null);
			if (rowTable != null)
				mtx.setRowTable(rowTable, rowIndexKey);
			if (colTable != null)
				mtx.setColumnTable(colTable, columnIndexKey);

			mtx.readMTX(monitor, stream, name);
		} else if (isColumnFile(name)) {
			colTable = CSVReader.readCSV(monitor, stream, name);

			if (skipFirst) {
				if (colTable.size() > 1)
					colTable.remove(0);
			}

			columnIndexKey = getColumnIndex(colTable, name);
			if (mtx != null) {
				mtx.setColumnTable(colTable, columnIndexKey);
			}
		} else if (isRowFile(name)) {
			rowTable = CSVReader.readCSV(monitor, stream, name);
			if (skipFirst) {
				if (rowTable.size() > 1)
					rowTable.remove(0);
			}

			if (is10xFeatures(name)) convertFeatures();
			rowIndexKey = getRowIndex(rowTable, name);
			if (mtx != null) {
				mtx.setRowTable(rowTable, rowIndexKey);
			}
		}
	}

	/**
	 * 10x Genomics' files have the ID, the name, and (since version 3 of Cell Ranger) the type of each feature.
	 * Put the ID in the first two columns, like the files from the Single Cell Expression Atlas, so that we
	 * also use it when this is saved in a session.
	 */
	private void convertFeatures() {
		is10x = true;
		boolean hasTypes = true;
		List<String[]> table = new ArrayList<>();
		for (String[] row: rowTable) {
			hasTypes &= row.length > 2;
			table.add(new String[] {row[0], row[0], row.length > 1 ? row[1] : row[0]});
		}
		if (hasTypes)
			featureTypes = rowTable.stream().map(row -> row[2]).toArray(String[]::new);
		rowTable = table;
	}

	public String toString() {
		return getAccession();
	}

	public String toHTML() {
		return fileMetadata.toHTML();
	}

	public String toJSON() {
		StringBuilder builder = new StringBuilder();
		builder.append("{");
		builder.append("\"source\": \""+getSource().toString()+"\",\n");
		builder.append("\"source name\": \""+getSource().getName()+"\",\n");
		builder.append("\"metadata\": "+fileMetadata.toJSON()+",\n");
		builder.append("\"rows\": "+getMatrix().getNRows()+",\n");
		builder.append("\"columns\": "+getMatrix().getNCols()+",\n");
		List<Category> categories = getCategories();
		builder.append("\"categories\": [");
		int nCat = categories.size();
		for (Category cat: categories) {
			builder.append(cat.toJSON());
			if (nCat-- > 1) builder.append(",\n");
		}
		builder.append("]");
		if (diffExp != null) {
			builder.append(",\""+ScNVManager.DIFFEXP+"\":");
			builder.append(diffExp.toJSON()+"\n");
		}
		builder.append("}");
		return builder.toString();
	}

	/**
	 * Restore the matrix from files saved in a session.
	 *
	 * @param accession the experiment accession
	 * @param fileMap the session files, by name
	 * @throws Exception if the files can't be read
	 */
	public void readSessionFiles(String accession, Map<String, File> fileMap) throws Exception {
		// There can be files from other experiments, too
		String expPrefix = URLEncoder.encode(source.getName()+"."+accession);
		File mtxFile = fileMap.get(expPrefix+".mtx");
		File rowFile = fileMap.get(expPrefix+".mtx_rows");
		File colFile = fileMap.get(expPrefix+".mtx_cols");

		if (mtxFile == null  || rowFile == null || colFile == null) {
			throw new Exception("Matrix, row, or column file missing from session!");
		}

		readFile(null, rowFile, false);
		readFile(null, colFile, false);
		readFile(null, mtxFile, false);
		return;
	}

	public void createSessionFiles(String accession, List<File> files) throws Exception {
		String tmpDir = System.getProperty("java.io.tmpdir");
		String expPrefix = source.getName()+"."+accession;
		try {
			// Save the Experiment file as an MTX
			File mtxFile = new File(tmpDir, URLEncoder.encode(expPrefix)+".mtx");
			mtx.saveFile(mtxFile);
			files.add(mtxFile);
			File mtxRowFile = new File(tmpDir, URLEncoder.encode(expPrefix)+".mtx_rows");
			CSVWriter.writeCSV(mtxRowFile, rowTable);
			files.add(mtxRowFile);

			File mtxColFile = new File(tmpDir, URLEncoder.encode(expPrefix)+".mtx_cols");
			CSVWriter.writeCSV(mtxColFile, colTable);
			files.add(mtxColFile);
		} catch (Exception e) {
			logger.error("Unable to save MTX data for "+accession+" in session: "+e.toString());
				e.printStackTrace();
			return;
		}

		// Save each Category as a CSV
		for (Category cat: categories) {
			try {
				String catPrefix = URLEncoder.encode(expPrefix+"."+cat.getSource().getName()+"."+cat.toString());
				File catFile = new File(tmpDir, catPrefix+".csv");
				cat.saveFile(catFile);
				files.add(catFile);
			} catch (Exception e) {
				logger.error("Unable to save categtory data for "+accession+" "+cat+" in session: "+e.toString());
				e.printStackTrace();
			}
		}

		// Save the current DiffExp as a CSV
		if (diffExp != null) {
			try {
				String dePrefix = URLEncoder.encode(expPrefix+".diffExp");
				File deFile = new File(tmpDir, dePrefix+".csv");
				diffExp.saveFile(deFile);
				files.add(deFile);
			} catch (Exception e) {
				logger.error("Unable to save differential expression results for "+diffExp.toString()+" in session: "+e.toString());
				e.printStackTrace();
			}
		}
	}

	/**
	 * Restore a category from files saved in a session.
	 *
	 * @param jsonCategory the JSON written by the category
	 * @param fileMap the session files, by name
	 * @return the category
	 * @throws Exception if the files can't be read
	 */
	public FileCategory loadCategoryFromSession(JSONObject jsonCategory, Map<String,File>fileMap) throws Exception {
		File catFile = fileMap.get(URLEncoder.encode(source.getName()+"."+accession+"."+
		                                             jsonCategory.get("source name")+"."+jsonCategory.get("name"))+".csv");
		if (catFile == null) {
			throw new Exception ("Can't find category file for "+(String)jsonCategory.get("name"));
		}

		FileCategory cat = FileCategory.fetchCategory(scNVManager, this, catFile, (String)jsonCategory.get("type"),
                                                  (String)jsonCategory.get("name"), false, 1, 0, false, null);
		if (cat == null) return null;
		if (jsonCategory.get("default row") instanceof Number)
			cat.setDefaultRow(((Number)jsonCategory.get("default row")).intValue());
		addCategory(cat);
		return cat;
	}

	/**
	 * Restore differential expression results from files saved in a session.
	 *
	 * @param jsonDiffExp the JSON written by the results
	 * @param fileMap the session files, by name
	 * @return the results
	 * @throws IOException if the files can't be read
	 */
	public DifferentialExpression loadDiffExpFromSession(JSONObject jsonDiffExp, Map<String, File> fileMap) throws IOException {
		// Get the file
		String deFileName = URLEncoder.encode(source.getName()+"."+accession+".diffExp")+".csv";
		if (fileMap.containsKey(deFileName)) {
			File deFile = fileMap.get(deFileName);
			try {
				diffExp = new DifferentialExpression(scNVManager, this, jsonDiffExp, deFile);
			} catch (Exception e) {
				logger.error("Unable to read differential expression data for "+accession+" in session: "+e.toString());
				e.printStackTrace();
				return null;
			}
			return diffExp;
		}
		return null;
	}

	public boolean isColumnFile(String fileName) {
		String name = FileUtils.baseName(fileName);
		if (name.endsWith(".mtx_rows")) return false;
		if (name.endsWith(".mtx_cols") || name.contains("colLabels") || name.startsWith("barcodes") ||
		    name.endsWith("barcodes.tsv")) {
			return true;
		}
		return false;
	}

	public boolean isRowFile(String fileName) {
		String name = FileUtils.baseName(fileName);
		if (name.endsWith(".mtx_cols")) return false;
		if (name.endsWith(".mtx_rows") || name.contains("rowLabels") || is10xFeatures(fileName)) {
			return true;
		}
		return false;
	}

	/** These are called genes.tsv before version 3 of Cell Ranger, and often have the sample's name first */
	private boolean is10xFeatures(String fileName) {
		String name = FileUtils.baseName(fileName);
		if (name.endsWith(".mtx_rows") || name.endsWith(".mtx_cols")) return false;
		return name.startsWith("features") || name.endsWith("features.tsv") || name.endsWith("genes.tsv");
	}

	public boolean isMtxFile(String fileName) {
		if (fileName.endsWith(".mtx") || fileName.endsWith(".mtx.gz"))
			return true;
		return false;
	}

	private int getColumnIndex(List<String[]> table, String name) {
		if (table.size() > 0 && table.get(0).length == 1 && name.contains("barcodes"))
			return 0;
		return 1;
	}

	private int getRowIndex(List<String[]> table, String name) {
		if (table.size() > 0 && name.contains("features"))
			return 0;
		return 1;
	}
}
