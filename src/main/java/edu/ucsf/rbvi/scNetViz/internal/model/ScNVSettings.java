package edu.ucsf.rbvi.scNetViz.internal.model;

import org.cytoscape.property.AbstractConfigDirPropsReader;
import org.cytoscape.property.CyProperty;

/**
 * User settings for scNetViz, stored as Cytoscape properties ("scNetViz.props")
 * in both the session and the configuration directory.
 */
public class ScNVSettings extends AbstractConfigDirPropsReader {
	/**
	 * The settings and their default values.
	 */
	public enum SETTING {
		MAX_GENES("maxGenes", "200"),
		DE_FC_CUTOFF("deFcCutoff", "0.5"),
		DE_MIN_PCT_CUTOFF("deMinPctCutoff", "10"),
		NET_PV_CUTOFF("netPvCutoff","0.05"),
		NET_FC_CUTOFF("netFcCutoff","1.00"),
		POSITIVE_ONLY("positiveOnly","false"),
		DONT_ANALYZE("dontAnalyze","true"),
		HEATMAP_COUNT("heatMapCount","20");

		String name;
		String value;
		SETTING(String name, String value) {
			this.name = name;
			this.value = value;
		}

		public String getName() { return name; }
		public String getValue() { return value; }
	}

	public ScNVSettings() {
		super("scNetViz", "scNetViz.props", CyProperty.SavePolicy.SESSION_FILE_AND_CONFIG_DIR);

		// Initialize if our properties are not set
		for (SETTING setting: SETTING.values()) {
			if (!getProperties().containsKey(setting.getName()))
				getProperties().setProperty(setting.getName(), setting.getValue());
		}
	}

	/**
	 * @param setting the setting to read
	 * @return its current value
	 */
	public String getSetting(SETTING setting) {
		return getProperties().getProperty(setting.getName());
	}

	/**
	 * @param setting the setting to change
	 * @param value the new value
	 */
	public void setSetting(SETTING setting, String value) {
		getProperties().setProperty(setting.getName(), value);
	}
}
