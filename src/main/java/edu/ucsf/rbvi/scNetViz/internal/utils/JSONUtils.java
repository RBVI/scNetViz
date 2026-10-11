package edu.ucsf.rbvi.scNetViz.internal.utils;

import java.util.ArrayList;
import java.util.List;

import org.json.simple.JSONArray;

/**
 * JSON helpers.
 */
public class JSONUtils {
	/**
	 * @param array a JSON array
	 * @param type the type of the array elements
	 * @return the elements as a list
	 */
	public static <T> List<T> jsonArrayToList(JSONArray array, Class<T> type) {
		List<T> returnList = new ArrayList<>();

		for (Object obj: array) {
			returnList.add((T)obj);
		}
		return returnList;
	}
}
