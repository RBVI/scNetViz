package edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.json.simple.JSONArray;
import org.json.simple.JSONObject;

import edu.ucsf.rbvi.scNetViz.internal.sources.file.FileMetadata;

/**
 * Metadata for a CELLxGENE dataset.  All of the values are text, numbers, or lists of text.
 */
public class CellxGeneMetadata extends FileMetadata {
	public static final String TITLE = "title";
	public static final String COLLECTION = "collection";
	public static final String PUBLICATION = "publication";
	public static final String VERSION = "version";
	public static final String CELLS = "cells";
	/** The approximate number of values that aren't 0 */
	public static final String VALUES = "values";
	public static final String TISSUES = "tissues";
	public static final String DISEASES = "diseases";
	public static final String TECHNOLOGIES = "technologies";
	public static final String PAGE = "page";
	public static final String URL = "url";
	/** In bytes */
	public static final String SIZE = "size";

	private CellxGeneMetadata() { super(); }

	/**
	 * @param json a dataset from the CELLxGENE API
	 * @return its metadata, or null if it doesn't have an AnnData file
	 */
	static CellxGeneMetadata fromAPI(JSONObject json) {
		JSONObject file = null;
		if (json.get("assets") instanceof JSONArray)
			for (Object asset: (JSONArray)json.get("assets"))
				if ("H5AD".equals(((JSONObject)asset).get("filetype"))) file = (JSONObject)asset;
		if (file == null || !(file.get("url") instanceof String) || !(json.get("dataset_id") instanceof String) ||
		    !(json.get("dataset_version_id") instanceof String)) return null;

		CellxGeneMetadata metadata = new CellxGeneMetadata();
		String title = getText(json, "title");
		String publication = getText(json, "collection_doi_label");
		metadata.put(ACCESSION, json.get("dataset_id"));
		metadata.put(VERSION, json.get("dataset_version_id"));
		metadata.put(TYPE, "CELLxGENE");
		metadata.put(TITLE, title);
		metadata.put(COLLECTION, getText(json, "collection_name"));
		metadata.put(PUBLICATION, publication);
		metadata.put(DESCRIPTION, publication.isEmpty() ? title : title+" ("+publication+")");
		String date = getText(json, "revised_at");
		if (date.isEmpty()) date = getText(json, "published_at");
		metadata.put(DATE, date.length() > 10 ? date.substring(0, 10) : date);
		metadata.put(SPECIES, String.join(", ", getLabels(json, "organism")));
		metadata.put(TISSUES, getLabels(json, "tissue"));
		metadata.put(DISEASES, getLabels(json, "disease"));
		metadata.put(TECHNOLOGIES, getLabels(json, "assay"));
		long cells = getNumber(json, "cell_count").longValue();
		metadata.put(CELLS, cells);
		metadata.put(VALUES, (long)(cells*getNumber(json, "mean_genes_per_cell").doubleValue()));
		metadata.put(PAGE, getText(json, "explorer_url"));
		metadata.put(URL, file.get("url"));
		metadata.put(SIZE, getNumber(file, "filesize").longValue());
		return metadata;
	}

	/** @param json the metadata that was saved in a session */
	static CellxGeneMetadata fromSession(JSONObject json) {
		CellxGeneMetadata metadata = new CellxGeneMetadata();
		for (Object entry: json.entrySet()) {
			Object value = ((Map.Entry<?, ?>)entry).getValue();
			if (value instanceof JSONArray) {
				List<String> list = new ArrayList<>();
				for (Object item: (JSONArray)value) list.add(String.valueOf(item));
				value = list;
			}
			metadata.put((String)((Map.Entry<?, ?>)entry).getKey(), value);
		}
		return metadata;
	}

	private static String getText(JSONObject json, String key) {
		Object value = json.get(key);
		return value instanceof String ? ((String)value).trim() : "";
	}

	private static Number getNumber(JSONObject json, String key) {
		Object value = json.get(key);
		return value instanceof Number ? (Number)value : Long.valueOf(0);
	}

	private static List<String> getLabels(JSONObject json, String key) {
		List<String> labels = new ArrayList<>();
		if (json.get(key) instanceof JSONArray)
			for (Object item: (JSONArray)json.get(key))
				labels.add(item instanceof JSONObject ? getText((JSONObject)item, "label") : String.valueOf(item));
		return labels;
	}

	public String getText(String key) {
		Object value = get(key);
		if (value == null) return "";
		if (!(value instanceof List)) return value.toString();
		List<String> items = new ArrayList<>();
		for (Object item: (List<?>)value) items.add(item.toString());
		return String.join(", ", items);
	}

	public long getNumber(String key) {
		Object value = get(key);
		return value instanceof Number ? ((Number)value).longValue() : 0;
	}

	/** @return whether every word of the search is somewhere in the description of this dataset */
	public boolean matches(String search) {
		String text = String.join("\n", getText(ACCESSION), getText(TITLE), getText(COLLECTION), getText(PUBLICATION),
		                          getText(SPECIES), getText(TISSUES), getText(DISEASES),
		                          getText(TECHNOLOGIES)).toLowerCase();
		for (String word: search.trim().toLowerCase().split("\\s+"))
			if (!text.contains(word)) return false;
		return true;
	}

	@Override
	public String toHTML() {
		return "<html><p style='width: 500px'><b>"+escape(getText(DESCRIPTION))+"</b><br/>"+
		       escape(getText(COLLECTION))+"</p></html>";
	}

	private static String escape(String text) {
		return text.replace("&", "&amp;").replace("<", "&lt;");
	}

	@Override
	public String toJSON() {
		// Where we downloaded the file to isn't useful later
		Map<String, Object> values = new LinkedHashMap<>(this);
		values.remove(FILE);
		return JSONObject.toJSONString(values);
	}
}
