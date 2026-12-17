package edu.ucsf.rbvi.scNetViz.internal.sources.gxa.view;

import java.util.ArrayList;
import java.util.List;

import javax.swing.table.AbstractTableModel;

import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.sources.gxa.GXAMetadata;

/**
 * Table model for the list of Expression Atlas experiments.
 */
public class GXAEntryTableModel extends AbstractTableModel {
	List<Metadata> entries = null;

	static String[] columnNames = {"Accession", "Loaded", "Experiment", "Cells", "Organisms", "Experimental Variables"};

	public GXAEntryTableModel (List<Metadata> entries) {
		super();
		this.entries = entries;
	}

	@Override
	public int getColumnCount() { return columnNames.length; }

	@Override
	public String getColumnName(int column) {
		return columnNames[column];
	}

	@Override
	public int getRowCount() {
		return entries.size();
	}

	@Override
	public Class getColumnClass(int column) {
		switch (column) {
			case 0:
				return String.class;
			case 1:
				return String.class;
			case 2:
				return String.class;
			case 3:
				return Integer.class;
			// case 4:
			// 	return Integer.class;
			case 4:
				return String.class;
			case 5:
				return String.class;
		}
		return String.class;
	}

	@Override
	public Object getValueAt(int row, int column) {
		GXAMetadata entry = (GXAMetadata)entries.get(row);
		switch (column) {
			case 0:
				return entry.get(GXAMetadata.ACCESSION);
			case 1:
				return entry.get(GXAMetadata.DATE);
			case 2:
				return entry.get(GXAMetadata.DESCRIPTION);
			case 3:
				return new Integer(((Long)entry.get(GXAMetadata.ASSAYS)).intValue());
			// case 4:
			// 	return new Integer(((Long)entry.get(GXAMetadata.CONTRASTS)).intValue());
			case 4:
				return entry.get(GXAMetadata.SPECIES);
			case 5:
				return nlList(entry.get(GXAMetadata.FACTORS));
		}
		return null;
	}

	/**
	 * @param searchText text to look for
	 * @return the rows whose accession matches, or whose description or species contains, the text
	 */
	public List<Integer> search(String searchText) {
		String lcString = searchText.toLowerCase();
		List<Integer> results = new ArrayList<>();
		for (int i = 0; i < entries.size(); i++) {
			Metadata entry = entries.get(i);
			if (equals(entry, GXAMetadata.ACCESSION, searchText) ||
			    contains(entry, GXAMetadata.DESCRIPTION, searchText) ||
					contains(entry, GXAMetadata.SPECIES, searchText)) {
				results.add(i);
			}
		}
		return results;
	}

	/**
	 * @param searchText a regular expression
	 * @return the rows with a field that matches the expression
	 */
	public List<Integer> searchRegex(String searchText) {
		// Search all accessions, organisms, and descriptions
		List<Integer> results = new ArrayList<>();
		for (int i = 0; i < entries.size(); i++) {
			Metadata entry = entries.get(i);
			if (matches(entry, GXAMetadata.ACCESSION, searchText) ||
			    matches(entry, GXAMetadata.DESCRIPTION, searchText) ||
					matches(entry, GXAMetadata.SPECIES, searchText))
				results.add(i);
		}
		return results;
	}

	private boolean matches(Metadata entry, String key, String text) {
		return ((String)entry.get(key)).matches(text);
	}

	private boolean contains(Metadata entry, String key, String text) {
		String str = ((String)entry.get(key)).toLowerCase();
		return str.contains(text.toLowerCase());
	}

	private boolean equals(Metadata entry, String key, String text) {
		String str = ((String)entry.get(key)).toLowerCase();
		return str.equals(text.toLowerCase());
	}

	private String nlList(Object list) {
		String ret = null;
		if (!(list instanceof List)) {
			return null;
		}
		List<String> strList = (List<String>)list;
		for (String l: strList) {
			if (ret == null)
				ret = "<html>"+l;
			else
				ret += "<br/>"+l;
		}
		return ret+"</html>";
	}
}
