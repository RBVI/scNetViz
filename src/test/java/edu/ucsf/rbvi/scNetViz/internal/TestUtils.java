package edu.ucsf.rbvi.scNetViz.internal;

import java.lang.reflect.Proxy;

import org.cytoscape.service.util.CyServiceRegistrar;

import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;

public class TestUtils {
	/** @return a manager that doesn't have any of Cytoscape's services */
	public static ScNVManager createManager() {
		return new ScNVManager((CyServiceRegistrar)Proxy.newProxyInstance(TestUtils.class.getClassLoader(),
			new Class<?>[] {CyServiceRegistrar.class}, (proxy, method, args) -> null));
	}
}
