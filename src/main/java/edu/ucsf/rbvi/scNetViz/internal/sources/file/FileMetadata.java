package edu.ucsf.rbvi.scNetViz.internal.sources.file;

import java.io.File;

import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.Map;

import org.json.simple.JSONObject;

import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;

/**
 * Metadata for an experiment read from a file.
 */
public class FileMetadata extends HashMap<String, Object> implements Metadata {
	public static String ASSAYS = "assays";
	public static String FACTORS = "factors";
	public static String FILE = "file";

	public FileMetadata(File file) {
		super();
		put(ACCESSION, file.getName());
		put(TYPE,"File");
		put(DESCRIPTION, "Experiment loaded from file");
		put(FILE, file);
	}

	public FileMetadata() {
		super();
	}

	public String toString() {
		return get(ACCESSION)+": "+get(DESCRIPTION);
	}

	public String toHTML() {
		return "<html><p style='width: 500px'><b>"+get(ACCESSION)+"</b>: "+get(DESCRIPTION)+"</p></html>";
	}

	public String toJSON() {
		Map<String, Object> values = new LinkedHashMap<>(this);
		values.computeIfPresent(FILE, (key, file) -> file.toString());
		return JSONObject.toJSONString(values);
	}

	/**
	 * @param json the metadata that was saved in a session
	 */
	public static FileMetadata fromJSON(JSONObject json) {
		FileMetadata metadata = new FileMetadata(new File((String)json.get(FILE)));
		for (Object entry: json.entrySet()) {
			String key = (String)((Map.Entry<?, ?>)entry).getKey();
			if (!key.equals(FILE)) metadata.put(key, ((Map.Entry<?, ?>)entry).getValue());
		}
		return metadata;
	}
}
