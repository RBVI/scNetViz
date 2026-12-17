package edu.ucsf.rbvi.scNetViz.internal.utils;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;

import java.util.List;
import java.util.zip.ZipInputStream;

import org.apache.commons.compress.archivers.tar.TarArchiveInputStream;
import org.apache.commons.compress.compressors.gzip.GzipCompressorInputStream;

/**
 * Helpers for reading experiment files from directories, zip files, and (gzipped) tar files.
 */
public class FileUtils {
	/**
	 * Remove the first line of a table if it looks like a header, i.e. it has more
	 * than one column and its first value is not an integer.
	 *
	 * @param table the table, modified in place
	 */
	public static void skipHeader(List<String[]> table) {
		if ((table.size() > 0) && (table.get(0).length > 1) &&
		    !ModelUtils.isInteger(table.get(0)[0])) {
			// It is -- skip it
			System.out.println("Skipping header");
			table.remove(0);
		}
		return;
	}

	/**
	 * @param fileName the file name
	 * @return true if the name ends in .tar, .tgz, or .tar.gz
	 */
	public static boolean isTar(String fileName) {
		if (fileName.endsWith(".tar") || fileName.endsWith(".tgz") || fileName.endsWith(".tar.gz"))
			return true;
		return false;
	}

	public static boolean isZip(String fileName) {
		if (fileName.endsWith(".zip"))
			return true;
		return false;
	}

	public static boolean isGzip(String fileName) {
		if (fileName.endsWith(".gz"))
			return true;
		return false;
	}

	/**
	 * @param stream a gzip-compressed stream
	 * @return a stream of the uncompressed data
	 * @throws IOException if the stream can't be read
	 */
	public static InputStream getGzipStream(InputStream stream) throws IOException {
		// Some programs compress files in several parts
		return new GzipCompressorInputStream(stream, true);
	}

	public static ZipInputStream getZipInputStream(File mtxFile) throws IOException {
		FileInputStream inputStream = new FileInputStream(mtxFile);
		ZipInputStream zipStream = new ZipInputStream(inputStream);
		return zipStream;
	}

	/**
	 * @param mtxFile a tar file, optionally gzipped
	 * @return a stream for reading the tar entries
	 * @throws IOException if the file can't be opened
	 */
	public static TarArchiveInputStream getTarInputStream(File mtxFile) throws IOException {
		InputStream inputStream = new FileInputStream(mtxFile);
		if (mtxFile.getName().endsWith(".gz") || mtxFile.getName().endsWith(".tgz")) {
			System.out.println("Getting a gzip input stream");
			inputStream = getGzipStream(inputStream);
		}
		TarArchiveInputStream tarStream = new TarArchiveInputStream(inputStream);
		return tarStream;
	}

	/**
	 * @param name a file name or path
	 * @return the name without its directory or a .zip, .tgz, .tar.gz, or .gz extension
	 */
	public static String baseName(String name) {
		// Zip and tar files always use '/'
		name = name.substring(Math.max(name.lastIndexOf(File.separator), name.lastIndexOf('/'))+1);
		if (name.endsWith(".tar.gz"))
			return name.substring(0,name.length()-7);
		if (name.endsWith(".gz"))
			return name.substring(0,name.length()-3);
		if (name.endsWith(".zip") || name.endsWith(".tgz"))
			return name.substring(0,name.length()-4);
		return name;
	}

}
