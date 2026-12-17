package edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.view;

import java.util.List;

import javax.swing.table.AbstractTableModel;

import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.CellxGeneMetadata;

/**
 * Table model for the list of CELLxGENE datasets.
 */
class DatasetsTableModel extends AbstractTableModel {
	private static final String[] NAMES = {"Dataset", "Collection", "Publication", "Cells", "Size (MB)", "Organism",
	                                       "Tissues", "Diseases", "Technologies"};
	private static final String[] KEYS = {CellxGeneMetadata.TITLE, CellxGeneMetadata.COLLECTION,
	                                      CellxGeneMetadata.PUBLICATION, CellxGeneMetadata.CELLS, CellxGeneMetadata.SIZE,
	                                      Metadata.SPECIES, CellxGeneMetadata.TISSUES, CellxGeneMetadata.DISEASES,
	                                      CellxGeneMetadata.TECHNOLOGIES};
	static final int[] WIDTHS = {220, 220, 130, 60, 60, 90, 120, 100, 100};

	private final List<CellxGeneMetadata> datasets;

	DatasetsTableModel(List<CellxGeneMetadata> datasets) {
		this.datasets = datasets;
	}

	CellxGeneMetadata getDataset(int row) { return datasets.get(row); }

	@Override
	public int getRowCount() { return datasets.size(); }

	@Override
	public int getColumnCount() { return NAMES.length; }

	@Override
	public String getColumnName(int column) { return NAMES[column]; }

	private static boolean isNumber(int column) {
		return KEYS[column].equals(CellxGeneMetadata.CELLS) || KEYS[column].equals(CellxGeneMetadata.SIZE);
	}

	@Override
	public Class<?> getColumnClass(int column) { return isNumber(column) ? Long.class : String.class; }

	@Override
	public Object getValueAt(int row, int column) {
		CellxGeneMetadata dataset = datasets.get(row);
		if (!isNumber(column)) return dataset.getText(KEYS[column]);
		long value = dataset.getNumber(KEYS[column]);
		return KEYS[column].equals(CellxGeneMetadata.SIZE) ? (value+999999)/1000000 : value;
	}
}
