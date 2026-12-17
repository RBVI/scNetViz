package edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.util.Arrays;
import java.util.Comparator;
import java.util.function.BooleanSupplier;

import org.apache.http.client.config.RequestConfig;
import org.apache.http.client.methods.CloseableHttpResponse;
import org.apache.http.client.methods.HttpGet;
import org.apache.http.impl.client.CloseableHttpClient;
import org.apache.http.impl.client.HttpClients;

import org.cytoscape.application.CyApplicationConfiguration;
import org.cytoscape.work.TaskMonitor;

import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;
import edu.ucsf.rbvi.scNetViz.internal.utils.LogUtils;

/**
 * Downloads the AnnData file for a dataset.  These are kept in the app's configuration directory, unless they
 * are larger than {@link #MAX_SIZE}, and the ones that haven't been used for the longest are removed to stay under
 * that.  They never change: a dataset that is updated gets a new version.
 */
class CellxGeneDownload implements AutoCloseable {
	static final long MAX_SIZE = 2L*1024*1024*1024;
	private static final String SUFFIX = ".h5ad";

	private final CellxGeneMetadata metadata;
	/** Where it is kept, or null if it isn't */
	private final File cached;
	private File file;

	/**
	 * @param directory where to keep the files, or null to not keep them
	 */
	CellxGeneDownload(CellxGeneMetadata metadata, File directory) {
		this.metadata = metadata;
		String name = metadata.getText(CellxGeneMetadata.VERSION).replaceAll("[^A-Za-z0-9-]", "_")+SUFFIX;
		cached = directory == null || metadata.getNumber(CellxGeneMetadata.SIZE) > MAX_SIZE ? null : new File(directory, name);
	}

	/** @return the directory to keep the files in, or null if there is a problem with it */
	static File getDirectory(ScNVManager manager) {
		try {
			CyApplicationConfiguration config = manager.getService(CyApplicationConfiguration.class);
			if (config == null) return null;
			File directory = new File(config.getAppConfigurationDirectoryLocation(CellxGeneDownload.class), "cellxgene-cache");
			Files.createDirectories(directory.toPath());
			return directory;
		} catch (Exception e) {
			LogUtils.warn("Unable to keep CELLxGENE downloads: "+e);
			return null;
		}
	}

	static CloseableHttpClient createClient() {
		return HttpClients.custom().setDefaultRequestConfig(
			RequestConfig.custom().setConnectTimeout(30000).setSocketTimeout(60000).build()).build();
	}

	/**
	 * @param cancelled whether to stop
	 * @return the file, or null if it was cancelled
	 * @throws IOException if it can't be downloaded
	 */
	File get(TaskMonitor monitor, BooleanSupplier cancelled) throws IOException {
		long expected = metadata.getNumber(CellxGeneMetadata.SIZE);
		if (cached != null && cached.isFile() && (expected <= 0 || cached.length() == expected)) {
			cached.setLastModified(System.currentTimeMillis());
			file = cached;
			return file;
		}

		File tmp = cached != null ? File.createTempFile("download", ".tmp", cached.getParentFile()) :
		                            File.createTempFile("scNetViz-", SUFFIX);
		tmp.deleteOnExit();
		file = tmp;
		try (CloseableHttpClient client = createClient()) {
			HttpGet request = new HttpGet(metadata.getText(CellxGeneMetadata.URL));
			try (CloseableHttpResponse response = client.execute(request)) {
				int status = response.getStatusLine().getStatusCode();
				if (status != 200) throw new IOException("CELLxGENE returned an error ("+status+")");
				long size = expected > 0 ? expected : response.getEntity().getContentLength();
				// Closing the stream would read the rest of it
				InputStream in = response.getEntity().getContent();
				long total = 0;
				int shown = -1;
				try (OutputStream out = Files.newOutputStream(tmp.toPath())) {
					byte[] buffer = new byte[1 << 16];
					int count;
					while ((count = in.read(buffer)) >= 0) {
						if (cancelled.getAsBoolean()) {
							request.abort();
							return null;
						}
						out.write(buffer, 0, count);
						total += count;
						int percent = size <= 0 ? 0 : (int)(100*total/size);
						if (monitor != null && percent != shown) {
							monitor.setStatusMessage("Downloaded "+formatSize(total)+(size > 0 ? " of "+formatSize(size) : ""));
							if (size > 0) monitor.setProgress(Math.min(1.0, (double)total/size));
							shown = percent;
						}
					}
				}
				if (size > 0 && total != size)
					throw new IOException("Only downloaded "+total+" of "+size+" bytes");
			}
		}
		if (cached != null) {
			Files.move(tmp.toPath(), cached.toPath(), StandardCopyOption.REPLACE_EXISTING);
			file = cached;
			removeOldFiles();
		}
		return file;
	}

	/** Remove the file if we aren't keeping it */
	@Override
	public void close() {
		// On Windows, this can fail until Java exits
		if (file != null && !file.equals(cached)) file.delete();
	}

	private void removeOldFiles() {
		File[] files = cached.getParentFile().listFiles((dir, name) -> name.endsWith(SUFFIX));
		if (files == null) return;
		Arrays.sort(files, Comparator.comparingLong(File::lastModified).reversed());
		long total = cached.length();
		for (File old: files) {
			if (old.equals(cached)) continue;
			if (total+old.length() > MAX_SIZE) old.delete();
			else total += old.length();
		}
	}

	static String formatSize(long bytes) {
		return bytes >= 1e9 ? String.format("%.1f GB", bytes/1e9) : String.format("%.0f MB", Math.ceil(bytes/1e6));
	}
}
