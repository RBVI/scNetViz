package edu.ucsf.rbvi.scNetViz.internal;

import static org.cytoscape.work.ServiceProperties.COMMAND;
import static org.cytoscape.work.ServiceProperties.COMMAND_DESCRIPTION;
import static org.cytoscape.work.ServiceProperties.COMMAND_EXAMPLE_JSON;
import static org.cytoscape.work.ServiceProperties.COMMAND_LONG_DESCRIPTION;
import static org.cytoscape.work.ServiceProperties.COMMAND_NAMESPACE;
import static org.cytoscape.work.ServiceProperties.COMMAND_SUPPORTS_JSON;
import static org.cytoscape.work.ServiceProperties.IN_MENU_BAR;
import static org.cytoscape.work.ServiceProperties.IN_TOOL_BAR;
import static org.cytoscape.work.ServiceProperties.INSERT_SEPARATOR_BEFORE;
import static org.cytoscape.work.ServiceProperties.MENU_GRAVITY;
import static org.cytoscape.work.ServiceProperties.PREFERRED_MENU;
import static org.cytoscape.work.ServiceProperties.TITLE;

import java.util.Properties;

import org.cytoscape.io.util.StreamUtil;
import org.cytoscape.work.TaskFactory;

import org.cytoscape.service.util.CyServiceRegistrar;
import org.cytoscape.service.util.AbstractCyActivator;
import org.osgi.framework.BundleContext;

import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.model.Species;
import edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene.CellxGeneSource;
import edu.ucsf.rbvi.scNetViz.internal.sources.gxa.GXASource;
import edu.ucsf.rbvi.scNetViz.internal.sources.file.FileSource;
import edu.ucsf.rbvi.scNetViz.internal.tasks.CalculateDECommandTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.CreateNetworkTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.DeleteExperimentTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ExportCategoryTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ExportDiffExpTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ExportExperimentTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.GetExperimentTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ListExperimentsTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ProcessAllTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.RemoteLeidenTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.RemoteLouvainTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.RemoteUMAPTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.RemoteTSNETaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.RemoteGraphTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.SelectTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.SettingsTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ShowCellPlotTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ShowDiffPlotTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ShowExperimentTableTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.ShowResultsPanelTaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.tSNETaskFactory;
import edu.ucsf.rbvi.scNetViz.internal.tasks.UMAPTaskFactory;

/**
 * OSGi bundle activator for scNetViz.  Creates the {@link ScNVManager},
 * registers the data sources, and registers every menu item and
 * "scnetviz" command as a Cytoscape TaskFactory service.
 */
public class CyActivator extends AbstractCyActivator {

	public CyActivator() {
		super();
	}

	/**
	 * Called by OSGi when the bundle starts.
	 *
	 * @param bc the bundle context
	 */
	public void start(BundleContext bc) {
		final StreamUtil streamUtil = getService(bc, StreamUtil.class);
		final CyServiceRegistrar serviceRegistrar = getService(bc, CyServiceRegistrar.class);

		final ScNVManager scNVManager = new ScNVManager(serviceRegistrar);

		// Commands
		//
		// Source-specific commands (registered by source)
		// *scnetviz load experiment file file=yyyy
		// *scnetviz load category file file=yyyy accession=yyyy experiment=exp
		// *scnetviz load experiment gxa accession=yyyy
		// *scnetviz list gxa entries
		// *scnetviz load cellxgene experiment accession=yyyy
		// *scnetviz list cellxgene entries
		//
		// Manager commands
		// *scnetviz list experiments
		// scnetviz remove experiment accession=yyyy
		// *scnetviz get experiment accession=yyyy
		// *scnetviz show experiment table accession=yyyy
		// *scnetviz export experiment accession=yyyy file=*
		//
		// Category commands
		// *scnetviz export category accession=yyyy category=zzzz file=*
		// ??scnetviz show category accession=yyyy category=zzzz
		// scnetviz calculate diffexp accession=yyyy category=zzzz categoryrow=nnn logfc=ddd min.pct=ppp
		//
		// Differential expression commands
		// *scnetviz export diffexp accesssion=yyyy file=*
		// scnetviz create networks accession=yyyy category=zzzz categoryrow=nnn logfc=ddd min.pct=ppp pvalue=ddd log2fc=nnn topgenes=nnn maxgenes=nnn
		// scnetviz show violin accession=yyyy
		// scnetviz show heatmap accession=yyyy

		// Register our sources
		scNVManager.addSource(new GXASource(scNVManager));
		// The Human Cell Atlas source (sources/hca) is currently disabled; uncomment
		// this line (and import HCASource) to re-enable it.
		// scNVManager.addSource(new HCASource(scNVManager));
		scNVManager.addSource(new CellxGeneSource(scNVManager));
		scNVManager.addSource(new FileSource(scNVManager));

		// Register our menu items
		{
			TaskFactory louvainTF = new RemoteLouvainTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "Louvain clustering");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz.Add Category[100.1]");
			props.setProperty(MENU_GRAVITY, "110.0");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(IN_MENU_BAR, "TRUE");
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "add louvain category");
			props.setProperty(COMMAND_DESCRIPTION, "Calculate the Louvain clustering");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(louvainTF, TaskFactory.class, props);
		}

		{
			TaskFactory leidenTF = new RemoteLeidenTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "Leiden clustering");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz.Add Category[100.1]");
			props.setProperty(MENU_GRAVITY, "120.0");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(IN_MENU_BAR, "TRUE");
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "add leiden category");
			props.setProperty(COMMAND_DESCRIPTION, "Calculate the Leiden clustering");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(leidenTF, TaskFactory.class, props);
		}

		{
			tSNETaskFactory calcTSNE = new tSNETaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "t-SNE (local)");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz.New cell plot[200.1]");
			props.setProperty(MENU_GRAVITY, "200.0");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(IN_MENU_BAR, "TRUE");
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "calculate tSNE");
			props.setProperty(COMMAND_DESCRIPTION, "Calculate the tSNE embedding (local)");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(calcTSNE, TaskFactory.class, props);
		}

		{
			UMAPTaskFactory calcUMAP = new UMAPTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "UMAP (local)");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz.New cell plot[200.1]");
			props.setProperty(MENU_GRAVITY, "205.0");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(IN_MENU_BAR, "TRUE");
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "calculate local UMAP");
			props.setProperty(COMMAND_DESCRIPTION, "Calculate the UMAP embedding (local)");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(calcUMAP, TaskFactory.class, props);
		}

		{
			RemoteUMAPTaskFactory calcUMAP = new RemoteUMAPTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "UMAP");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz.New cell plot[200.1]");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(MENU_GRAVITY, "210.0");
			props.setProperty(IN_MENU_BAR, "TRUE");
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "calculate UMAP");
			props.setProperty(COMMAND_DESCRIPTION, "Calculate the UMAP embedding (remote)");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(calcUMAP, TaskFactory.class, props);
		}

		{
			RemoteGraphTaskFactory calcGraph = new RemoteGraphTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "Graph layout");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz.New cell plot[200.1]");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(IN_MENU_BAR, "TRUE");
			props.setProperty(MENU_GRAVITY, "220.0");
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "calculate draw_graph");
			props.setProperty(COMMAND_DESCRIPTION, "Calculate the graph layout embedding");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(calcGraph, TaskFactory.class, props);
		}

		{
			RemoteTSNETaskFactory calcTSNE = new RemoteTSNETaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "t-SNE (on server)");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz.New cell plot[200.1]");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(IN_MENU_BAR, "TRUE");
			props.setProperty(MENU_GRAVITY, "230.0");
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "calculate tsne");
			props.setProperty(COMMAND_DESCRIPTION, "Calculate the t-SNE embedding (remote)");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(calcTSNE, TaskFactory.class, props);
		}

		{
			ShowExperimentTableTaskFactory show = new ShowExperimentTableTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "Show Experiment Tables");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz");
			props.setProperty(MENU_GRAVITY, "299.0");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(INSERT_SEPARATOR_BEFORE, "TRUE");
			props.setProperty(IN_MENU_BAR, "TRUE");
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "show experiment table");
			props.setProperty(COMMAND_DESCRIPTION, "Display the experiment table for a single experiment");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(show, TaskFactory.class, props);
		}

		{
			ShowCellPlotTaskFactory show = new ShowCellPlotTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "show cell plot");
			props.setProperty(COMMAND_DESCRIPTION, "Display the current cell plot (UMAP, t-SNE) for a single experiment");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "false");
			scNVManager.registerService(show, TaskFactory.class, props);
		}

		{
			ShowDiffPlotTaskFactory show = new ShowDiffPlotTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "show diff plot");
			props.setProperty(COMMAND_DESCRIPTION, "Display the differential expression plot for a single experiment");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "false");
			scNVManager.registerService(show, TaskFactory.class, props);
		}

		{
			ShowResultsPanelTaskFactory results = new ShowResultsPanelTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "Show Results Panel");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz");
			props.setProperty(MENU_GRAVITY, "300.0");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(IN_MENU_BAR, "TRUE");
			scNVManager.registerService(results, TaskFactory.class, props);
		}

		{
			DeleteExperimentTaskFactory deleteExp = new DeleteExperimentTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "Remove Experiment");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(IN_MENU_BAR, "TRUE");
			props.setProperty(INSERT_SEPARATOR_BEFORE, "TRUE");
			props.setProperty(MENU_GRAVITY, "310.0");
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "delete experiment");
			props.setProperty(COMMAND_DESCRIPTION, "Remove an experiment");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(deleteExp, TaskFactory.class, props);
		}

		{
			SettingsTaskFactory settings = new SettingsTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(TITLE, "Settings");
			props.setProperty(PREFERRED_MENU, "Apps.scNetViz");
			props.setProperty(INSERT_SEPARATOR_BEFORE, "TRUE");
			props.setProperty(MENU_GRAVITY, "400.0");
			props.setProperty(IN_TOOL_BAR, "FALSE");
			props.setProperty(IN_MENU_BAR, "TRUE");
			scNVManager.registerService(settings, TaskFactory.class, props);
		}

		// Commands
		{
			ProcessAllTaskFactory processAll = new ProcessAllTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "create all");
			props.setProperty(COMMAND_DESCRIPTION, "Calculate differential expression and create networks");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "Use default cluster to calculate differential expression and create networks.");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(processAll, TaskFactory.class, props);
		}

		{
			CalculateDECommandTaskFactory calcDE = new CalculateDECommandTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "calculate diffexp");
			props.setProperty(COMMAND_DESCRIPTION, "Calculate the table of differential gene expression");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(calcDE, TaskFactory.class, props);
		}

		{
			SelectTaskFactory select = new SelectTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "select");
			props.setProperty(COMMAND_DESCRIPTION, "Select genes or assays in current tables");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(select, TaskFactory.class, props);
		}

		{
			ListExperimentsTaskFactory list = new ListExperimentsTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "list experiments");
			props.setProperty(COMMAND_DESCRIPTION, "List the currently loaded experiments");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(list, TaskFactory.class, props);
		}

		{
			GetExperimentTaskFactory getExp = new GetExperimentTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "show experiment");
			props.setProperty(COMMAND_DESCRIPTION, "Show a currently loaded experiment");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(getExp, TaskFactory.class, props);
		}

		{
			CreateNetworkTaskFactory createNet = new CreateNetworkTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "create network");
			props.setProperty(COMMAND_DESCRIPTION, "Create the networks for differentially expressed genes");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(createNet, TaskFactory.class, props);
		}

		{
			ExportCategoryTaskFactory expCat = new ExportCategoryTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "export category");
			props.setProperty(COMMAND_DESCRIPTION, "Export a currently loaded category table");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(expCat, TaskFactory.class, props);
		}

		{
			ExportDiffExpTaskFactory expDE = new ExportDiffExpTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "export diffexp");
			props.setProperty(COMMAND_DESCRIPTION, "Export a differential expression table");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(expDE, TaskFactory.class, props);
		}

		{
			ExportExperimentTaskFactory expExp = new ExportExperimentTaskFactory(scNVManager);
			Properties props = new Properties();
			props.setProperty(COMMAND_NAMESPACE, "scnetviz");
			props.setProperty(COMMAND, "export experiment");
			props.setProperty(COMMAND_DESCRIPTION, "Export a currently loaded experiment table");
			props.setProperty(COMMAND_LONG_DESCRIPTION, "");
			props.setProperty(COMMAND_SUPPORTS_JSON, "true");
			props.setProperty(COMMAND_EXAMPLE_JSON, "{}");
			scNVManager.registerService(expExp, TaskFactory.class, props);
		}

		// Start the thread the loads all of the species
		Species.loadSpecies(scNVManager);
	}
}
