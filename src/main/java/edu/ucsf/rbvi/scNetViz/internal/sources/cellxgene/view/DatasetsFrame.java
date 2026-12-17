package edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.view;

import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Component;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Point;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;

import javax.swing.BorderFactory;
import javax.swing.JButton;
import javax.swing.JComponent;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JScrollPane;
import javax.swing.JTable;
import javax.swing.JTextField;
import javax.swing.ListSelectionModel;
import javax.swing.RowFilter;
import javax.swing.event.DocumentEvent;
import javax.swing.event.DocumentListener;
import javax.swing.table.TableCellRenderer;
import javax.swing.table.TableRowSorter;

import org.cytoscape.util.swing.IconManager;
import org.cytoscape.util.swing.OpenBrowser;
import org.cytoscape.work.TaskIterator;

import edu.ucsf.rbvi.scNetViz.internal.api.Experiment;
import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.model.Species;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.CellxGeneMetadata;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.CellxGeneSource;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.tasks.LoadDatasetTask;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ProcessAllTask;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ShowExperimentTableTask;

/**
 * Window that lists the CELLxGENE datasets, with search, and lets the user load one, either to view its data or to
 * go straight to creating networks for its cell types.
 */
public class DatasetsFrame extends JFrame {
	private static final Color ALTERNATE_COLOR = new Color(234, 255, 234);
	/** Ask before downloading more than this */
	private static final long LARGE_SIZE = 1000000000L;
	private static DatasetsFrame frame = null;

	private final ScNVManager manager;
	private final CellxGeneSource source;
	private final DatasetsTableModel model;
	private final TableRowSorter<DatasetsTableModel> sorter;
	private final JTable table;
	private final JTextField search = new JTextField(20);
	private final JLabel count = new JLabel();
	private final JButton viewButton = new JButton("View Data");
	private final JButton createButton = new JButton("Create Networks");
	private final JButton pageButton = new JButton("Open in CELLxGENE");

	/** Show the window, creating it the first time.  Call this from the event thread. */
	public static void showFrame(ScNVManager manager, CellxGeneSource source) {
		if (frame == null) frame = new DatasetsFrame(manager, source);
		frame.setVisible(true);
		frame.toFront();
	}

	DatasetsFrame(ScNVManager manager, CellxGeneSource source) {
		super("CZ CELLxGENE Browser");
		this.manager = manager;
		this.source = source;
		setDefaultCloseOperation(JFrame.HIDE_ON_CLOSE);

		model = new DatasetsTableModel(source.getDatasets());
		table = new JTable(model) {
			@Override
			public Component prepareRenderer(TableCellRenderer renderer, int row, int column) {
				Component component = super.prepareRenderer(renderer, row, column);
				if (!isRowSelected(row)) {
					component.setBackground(row%2 == 0 ? ALTERNATE_COLOR : Color.WHITE);
					component.setForeground(Color.BLACK);
				}
				return component;
			}

			@Override
			public String getToolTipText(MouseEvent event) {
				Point point = event.getPoint();
				int row = rowAtPoint(point), column = columnAtPoint(point);
				if (row < 0 || column < 0) return null;
				String text = String.valueOf(getValueAt(row, column));
				if (text.isEmpty()) return null;
				return "<html><div style=\"width:300px\">"+text.replace("&", "&amp;").replace("<", "&lt;")+"</div></html>";
			}
		};
		sorter = new TableRowSorter<>(model);
		table.setRowSorter(sorter);
		table.setSelectionMode(ListSelectionModel.SINGLE_SELECTION);
		for (int i = 0; i < DatasetsTableModel.WIDTHS.length; i++)
			table.getColumnModel().getColumn(i).setPreferredWidth(DatasetsTableModel.WIDTHS[i]);
		table.getSelectionModel().addListSelectionListener(event -> updateButtons());
		table.addMouseListener(new MouseAdapter() {
			@Override
			public void mouseClicked(MouseEvent event) {
				if (event.getClickCount() == 2 && table.rowAtPoint(event.getPoint()) >= 0) load(false);
			}
		});

		search.getDocument().addDocumentListener(new DocumentListener() {
			@Override
			public void insertUpdate(DocumentEvent event) { filter(); }
			@Override
			public void removeUpdate(DocumentEvent event) { filter(); }
			@Override
			public void changedUpdate(DocumentEvent event) { filter(); }
		});
		String tip = "Shows the datasets that have all of these words, such as 'homo sapiens lung'";
		search.setToolTipText(tip);
		JLabel searchLabel = new JLabel("Search:");
		IconManager icons = manager.getService(IconManager.class);
		if (icons != null) {
			searchLabel.setText(IconManager.ICON_SEARCH);
			searchLabel.setFont(icons.getIconFont(17.0f));
			searchLabel.setToolTipText(tip);
		}
		viewButton.addActionListener(event -> load(false));
		createButton.addActionListener(event -> load(true));
		createButton.setToolTipText("Compare the cell types, and create a network for each one");
		pageButton.addActionListener(event -> {
			CellxGeneMetadata dataset = getSelected();
			if (dataset != null)
				manager.getService(OpenBrowser.class).openURL(dataset.getText(CellxGeneMetadata.PAGE));
		});

		JPanel searchPanel = createPanel(FlowLayout.LEFT, searchLabel, search, count);
		JPanel buttonPanel = createPanel(FlowLayout.RIGHT, pageButton, viewButton, createButton);
		JPanel top = new JPanel(new BorderLayout());
		top.setBorder(BorderFactory.createEmptyBorder(2, 5, 2, 5));
		top.add(searchPanel, BorderLayout.WEST);
		top.add(buttonPanel, BorderLayout.EAST);
		add(top, BorderLayout.NORTH);
		JScrollPane scrollPane = new JScrollPane(table);
		scrollPane.setPreferredSize(new Dimension(1100, 500));
		add(scrollPane, BorderLayout.CENTER);
		filter();
		updateButtons();
		pack();
	}

	private static JPanel createPanel(int alignment, JComponent... components) {
		JPanel panel = new JPanel(new FlowLayout(alignment));
		for (JComponent component: components) panel.add(component);
		return panel;
	}

	private CellxGeneMetadata getSelected() {
		int row = table.getSelectedRow();
		return row < 0 ? null : model.getDataset(table.convertRowIndexToModel(row));
	}

	private void filter() {
		String text = search.getText().trim();
		sorter.setRowFilter(text.isEmpty() ? null : new RowFilter<DatasetsTableModel, Integer>() {
			@Override
			public boolean include(Entry<? extends DatasetsTableModel, ? extends Integer> entry) {
				return entry.getModel().getDataset(entry.getIdentifier()).matches(text);
			}
		});
		count.setText(String.format("%,d of %,d datasets", table.getRowCount(), model.getRowCount()));
	}

	private void updateButtons() {
		CellxGeneMetadata dataset = getSelected();
		viewButton.setEnabled(dataset != null);
		pageButton.setEnabled(dataset != null);
		// The list of species comes from stringApp, and might not be there yet
		createButton.setEnabled(dataset != null && Species.getSpecies() != null &&
		                        Species.getSpecies(dataset.getText(Metadata.SPECIES)) != null);
	}

	private void load(boolean createNetworks) {
		CellxGeneMetadata dataset = getSelected();
		if (dataset == null) return;
		String accession = dataset.getText(Metadata.ACCESSION);

		Experiment experiment = manager.getExperiment(accession);
		if (experiment != null) {
			boolean hasTypes = experiment.getDefaultCategory() != null && experiment.getDefaultCategory().getDefaultRow() >= 0;
			manager.executeTasks(new TaskIterator(createNetworks && hasTypes ? new ProcessAllTask(manager, experiment) :
			                                      new ShowExperimentTableTask(manager, experiment)));
			return;
		}

		long size = dataset.getNumber(CellxGeneMetadata.SIZE);
		if (size > LARGE_SIZE && JOptionPane.showConfirmDialog(this,
		    String.format("This dataset has %,d cells, and is a %.1f GB download.  Load it?",
		                  dataset.getNumber(CellxGeneMetadata.CELLS), size/1e9),
		    "Large dataset", JOptionPane.OK_CANCEL_OPTION, JOptionPane.WARNING_MESSAGE) != JOptionPane.OK_OPTION) return;
		manager.executeTasks(new TaskIterator(new LoadDatasetTask(manager, source, accession, createNetworks)));
	}
}
