package edu.ucsf.rbvi.scNetViz.internal.utils;

import java.util.Arrays;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.Comparator;
import java.util.List;

/**
 * Helpers for working with matrix rows and for index sorting.
 */
public class MatrixUtils {

	/**
	 * Prefix of the row labels of ERCC spike-in controls, which are excluded from the analysis.
	 */
	public static String CONTROL_PREFIX = "ERCC";

	/**
	 * Find the controls.  A prefix followed by a single digit is a gene and not a control: ERCC1
	 * to ERCC8 (and ERCC6L2, for example) are DNA repair genes, while the spike-ins are like ERCC-00002.
	 *
	 * @param rowLabels the row labels
	 * @param prefix the label prefix that marks a control row
	 * @param hdr which value in each label array to test
	 * @return a BitSet with a bit set for each control row
	 */
	public static BitSet findControls(final List<String[]> rowLabels, final String prefix, int hdr) {
		BitSet bitSet = new BitSet(rowLabels.size());
		for (int index = 0; index < rowLabels.size(); index++) {
			String label = rowLabels.get(index)[hdr];
			if (label.startsWith(prefix) && !label.substring(prefix.length()).matches("\\d(\\D.*)?"))
				bitSet.set(index);
		}
		return bitSet;
	}

	/**
	 * @param rowLabels the row labels
	 * @param excludeRows rows to leave out
	 * @param hdr which value in each label array to return
	 * @return the labels of the rows that aren't excluded
	 */
	public static List<String> filterLabels(final List<String[]> rowLabels, BitSet excludeRows, int hdr) {
		List<String> newList = new ArrayList<String>(rowLabels.size() - excludeRows.cardinality());
		for (int row = 0; row < rowLabels.size(); row++) {
			if (excludeRows.get(row))
				continue;
			newList.add(rowLabels.get(row)[hdr]);
		}
		return newList;
	}

	/**
	 * Sort indices by the values they point to, leaving the data unchanged.
	 *
	 * @param tData the values
	 * @param nVals the number of values to sort
	 * @param abs if true, sort by absolute value
	 * @return the indices in sorted order
	 */
	public static Integer[] indexSort(double[] tData, int nVals, boolean abs) {
		Integer[] index = new Integer[nVals];
		for (int i = 0; i < nVals; i++) index[i] = i;
		IndexComparator iCompare = new IndexComparator(tData, abs);
		Arrays.sort(index, iCompare);
		return index;
	}

	public static Integer[] indexSort(double[] tData, int nVals) {
		return indexSort(tData, nVals, false);
	}

	public static Integer[] indexSort(int[] tData, int nVals) {
		Integer[] index = new Integer[nVals];
		for (int i = 0; i < nVals; i++) index[i] = i;
		IndexComparator iCompare = new IndexComparator(tData);
		Arrays.sort(index, iCompare);
		return index;
	}

	public static Integer[] indexSort(String[] tData, int nVals) {
		Integer[] index = new Integer[nVals];
		for (int i = 0; i < nVals; i++) index[i] = i;
		IndexComparator iCompare = new IndexComparator(tData);
		Arrays.sort(index, iCompare);
		return index;
	}

	private static class IndexComparator implements Comparator<Integer> {
		double[] data = null;
		int[] intData = null;
		String[] stringData = null;
		boolean abs = false;

		public IndexComparator(String[] data) { this.stringData = data; }

		public IndexComparator(double[] data) { this.data = data; }

		public IndexComparator(double[] data, boolean abs) {
			this.data = data;
			this.abs = abs;
		}

		public IndexComparator(int[] data) { this.intData = data; }

		public int compare(Integer o1, Integer o2) {
			if (data != null) {
				// NaN handling
				if (Double.isNaN(data[o1]) && Double.isNaN(data[o2]))
					return 0;
				if (Double.isNaN(data[o1]))
					return -1;
				if (Double.isNaN(data[o2]))
					return 1;

				if (abs) {
					if (Math.abs(data[o1]) < Math.abs(data[o2])) return -1;
					if (Math.abs(data[o1]) > Math.abs(data[o2])) return 1;
				} else {
					if (data[o1] < data[o2]) return -1;
					if (data[o1] > data[o2]) return 1;
				}
				return 0;
			} else if (intData != null) {
				if (intData[o1] < intData[o2]) return -1;
				if (intData[o1] > intData[o2]) return 1;
				return 0;
			} else if (stringData != null) {
				return stringData[o1].compareTo(stringData[o2]);
			}
			return 0;
		}
	}
}
