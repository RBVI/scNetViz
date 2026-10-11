package edu.ucsf.rbvi.scNetViz.internal.api;

import java.util.Map;

/**
 * Descriptive information about an experiment (accession, description, species,
 * etc.).  It is just a Map with a few well-known keys; sources add their own.
 */
public interface Metadata extends Map<String, Object> {
	public static String ACCESSION = "accession";
	public static String DATE = "date";
	public static String DESCRIPTION = "description";
	public static String SPECIES = "species";
	public static String TYPE = "type";
}
