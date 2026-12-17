package edu.ucsf.rbvi.scNetViz.internal.view;

import java.util.Arrays;
import java.util.Comparator;

import javax.swing.event.TableModelEvent;
import javax.swing.table.AbstractTableModel;
import javax.swing.table.TableModel;

/**
 * Table model whose columns can be reordered by sorting the values in one row
 * (e.g. sorting the cells by their value in a category row).  Sorting the same
 * row again reverses the order.
 */
public abstract class SortableTableModel extends AbstractTableModel {
	protected Integer[] columnIndex = null;
	protected int hdrCols;
	private int lastRow = -1;
	private int lastDirection = 0;

	public SortableTableModel(int hdrCols) {
		super();
		this.hdrCols = hdrCols;
	}

	abstract public int getSelectedRow();
	abstract public void setSelectedRow(int selectedRow);

	/**
	 * Reorder the (non-header) columns by their value in a row.
	 *
	 * @param row the row to sort by
	 */
	public void sortColumns(int row) {
		Integer tmpIndex[] = new Integer[getColumnCount()-hdrCols];
		columnIndex = null;
		for (int i = 0; i < (getColumnCount()-hdrCols); i++)
			tmpIndex[i] = i;
		IndexSorter sorter = new IndexSorter(this, row, hdrCols);
		Arrays.sort(tmpIndex, sorter);
		columnIndex = tmpIndex;

		fireTableChanged(new TableModelEvent(this, TableModelEvent.HEADER_ROW));
	}

	/**
	 * Comparator that orders column indices by the values in one row.
	 */
	public class IndexSorter implements Comparator<Integer> {
		final TableModel tableModel;
		int row;
		int hdrCols;
		Class<?> rowType;

		public IndexSorter(final TableModel tableModel, int row, int hdrCols) {
			this.tableModel = tableModel;
			this.row = row;
			if (row != lastRow) {
				lastRow = row;
				lastDirection = -1; // High to low
			} else {
				lastDirection = lastDirection * (-1);
			}

			this.hdrCols = hdrCols;
			rowType = tableModel.getColumnClass(hdrCols);
		}

		public int compare(Integer o1, Integer o2) {
			// Note: these are getting the data from the JTable, *not* the Matrix
			Object v1 = tableModel.getValueAt(row, o1+hdrCols);
			Object v2 = tableModel.getValueAt(row, o2+hdrCols);
			if (lastDirection < 0) {
				Object tmp = v2;
				v2 = v1; v1 = tmp;
			}
			if (v1 == null && v2 == null) return 0;
			if (v1 == null) return -1;
			if (v2 == null) return 1;
			if (rowType.equals(String.class)) {
				return ((String)v1).compareTo((String)v2);
			} else if (rowType.equals(Integer.class)) {
				return ((Integer)v1).compareTo((Integer)v2);
			} else if (rowType.equals(Double.class)) {
				return ((Double)v1).compareTo((Double)v2);
			}
			return v1.toString().compareTo(v2.toString());
		}

	}
}
