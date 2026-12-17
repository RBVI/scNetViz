package edu.ucsf.rbvi.scNetViz.internal.sources.gxa;

import java.io.File;
import java.io.FileOutputStream;
import java.io.FilterInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.util.Arrays;
import java.util.Comparator;

import org.apache.log4j.Logger;

import org.cytoscape.application.CyApplicationConfiguration;
import org.cytoscape.application.CyUserLog;

import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;
import edu.ucsf.rbvi.scNetViz.internal.model.ScNVManager;

/**
 * Keeps the matrix zip files downloaded from the Single Cell Expression Atlas in
 * the app's configuration directory, because EBI limits the download speed and
 * the large ones take minutes.  Files are downloaded again after {@link #MAX_AGE},
 * or when the Atlas reports a new update date or number of cells.  The oldest
 * files are removed to stay under {@link #MAX_SIZE}.
 * <p>
 * Problems with the cache are logged and never stop an experiment from loading.
 */
class GXACache {
	static final long MAX_AGE = 30L*24*60*60*1000;
	static final long MAX_SIZE = 2L*1024*1024*1024;

	private static final String SUFFIX = ".zip";
	private static final Logger logger = Logger.getLogger(CyUserLog.NAME);

	/** The cached file for this experiment (which may not exist), or null if we can't cache. */
	private final File file;

	GXACache(ScNVManager manager, GXAMetadata metadata) {
		File f = null;
		try {
			CyApplicationConfiguration config = manager.getService(CyApplicationConfiguration.class);
			if (config != null) {
				File dir = new File(config.getAppConfigurationDirectoryLocation(GXACache.class), "gxa-cache");
				Files.createDirectories(dir.toPath());
				String name = metadata.get(Metadata.ACCESSION)+"_"+metadata.get(Metadata.DATE)+"_"+
				              metadata.get(GXAMetadata.ASSAYS);
				f = new File(dir, name.replaceAll("[^A-Za-z0-9._-]", "_")+SUFFIX);
			}
		} catch (Exception e) {
			logger.warn("Unable to use the Expression Atlas cache: "+e.toString());
		}
		file = f;
	}

	/**
	 * @return the cached zip file, or null if there isn't a current one
	 */
	File get() {
		if (file == null || !file.isFile()) return null;
		if (System.currentTimeMillis()-file.lastModified() > MAX_AGE) return null;
		return file;
	}

	void remove() {
		if (file != null) file.delete();
	}

	/**
	 * Wrap a download so that everything read from it is also saved.  Call
	 * {@link Download#save} once the whole file has been read successfully, and
	 * always close it; a download that wasn't saved is discarded.
	 */
	Download record(InputStream in) {
		return new Download(in);
	}

	class Download extends FilterInputStream {
		private File tmp = null;
		private OutputStream out = null;

		Download(InputStream in) {
			super(in);
			if (file == null) return;
			try {
				tmp = File.createTempFile("download", ".tmp", file.getParentFile());
				tmp.deleteOnExit();
				out = new FileOutputStream(tmp);
			} catch (IOException e) {
				discard(e);
			}
		}

		@Override
		public int read() throws IOException {
			byte[] b = new byte[1];
			return read(b, 0, 1) < 0 ? -1 : b[0] & 0xff;
		}

		@Override
		public int read(byte[] b, int off, int len) throws IOException {
			int n = super.read(b, off, len);
			if (n > 0 && out != null) {
				try {
					out.write(b, off, n);
				} catch (IOException e) {
					discard(e);
				}
			}
			return n;
		}

		@Override
		public boolean markSupported() { return false; }

		/**
		 * Read whatever is left of the download and keep the file.
		 */
		void save() {
			try {
				byte[] b = new byte[8192];
				while (read(b, 0, b.length) >= 0);
				if (out == null) return;
				out.close();
				out = null;
				if (tmp.length() > MAX_SIZE) {
					tmp.delete();
					return;
				}
				Files.move(tmp.toPath(), file.toPath(), StandardCopyOption.REPLACE_EXISTING);
				removeOldFiles();
			} catch (IOException e) {
				discard(e);
			}
		}

		@Override
		public void close() throws IOException {
			if (out != null) discard(null);
			super.close();
		}

		private void discard(IOException e) {
			if (e != null)
				logger.warn("Unable to cache Expression Atlas download: "+e.toString());
			try {
				if (out != null) out.close();
			} catch (IOException ignore) {}
			out = null;
			if (tmp != null) tmp.delete();
		}
	}

	private void removeOldFiles() {
		File[] files = file.getParentFile().listFiles((dir, name) -> name.endsWith(SUFFIX));
		if (files == null) return;
		Arrays.sort(files, Comparator.comparingLong(File::lastModified).reversed());
		long total = file.length();
		for (File f: files) {
			if (f.equals(file)) continue;
			total += f.length();
			if (total > MAX_SIZE || System.currentTimeMillis()-f.lastModified() > MAX_AGE) {
				total -= f.length();
				f.delete();
			}
		}
	}
}
