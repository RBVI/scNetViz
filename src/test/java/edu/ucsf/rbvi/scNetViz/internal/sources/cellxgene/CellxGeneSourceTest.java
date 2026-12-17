package edu.ucsf.rbvi.scNetViz.internal.sources.cellxgene;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

import java.io.File;
import java.io.IOException;
import java.io.StringReader;
import java.net.InetAddress;
import java.net.InetSocketAddress;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.Map;
import java.util.concurrent.atomic.AtomicInteger;

import com.sun.net.httpserver.HttpServer;

import org.json.simple.JSONObject;
import org.json.simple.parser.JSONParser;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

import edu.ucsf.rbvi.scNetViz.internal.api.Metadata;

public class CellxGeneSourceTest {
	private static final String ID = "89aa0f09-e50d-48eb-a60e-c3d124e57efa";

	@Rule
	public TemporaryFolder folder = new TemporaryFolder();

	private static CellxGeneMetadata create(String url, String version, long cells, long size) throws IOException {
		String json = "[{\"dataset_id\": \""+ID+"\", \"dataset_version_id\": \""+version+"\", \"title\": \"The \\\"best\\\" <lung>\","+
			"\"collection_name\": \"Atlas\", \"collection_doi_label\": \"Smith et al. (2024) Nature\", \"revised_at\": null,"+
			"\"published_at\": \"2026-12-16T16:49:21+00:00\", \"cell_count\": "+cells+", \"mean_genes_per_cell\": 1500.5,"+
			"\"organism\": [{\"label\": \"Homo sapiens\"}], \"tissue\": [{\"label\": \"lung\"}, {\"label\": \"blood\"}],"+
			"\"disease\": [{\"label\": \"normal\"}], \"assay\": [{\"label\": \"10x 3' v3\"}],"+
			"\"assets\": [{\"filetype\": \"RDS\", \"url\": \"no\"}, {\"filetype\": \"H5AD\", \"url\": \""+url+"\", \"filesize\": "+size+"}]},"+
			"{\"dataset_id\": \"x\", \"dataset_version_id\": \"y\", \"assets\": []}]";
		Map<String, CellxGeneMetadata> datasets = CellxGeneSource.readDatasets(new StringReader(json));
		// The other one doesn't have a file
		assertEquals(1, datasets.size());
		return datasets.get(ID);
	}

	@Test
	public void testMetadata() throws Exception {
		CellxGeneMetadata metadata = create("http://x/y.h5ad", "v1", 4000, 1000);
		assertEquals("The \"best\" <lung> (Smith et al. (2024) Nature)", metadata.get(Metadata.DESCRIPTION));
		assertEquals("2026-12-16", metadata.get(Metadata.DATE));
		assertEquals("lung, blood", metadata.getText(CellxGeneMetadata.TISSUES));
		assertEquals(6002000, metadata.getNumber(CellxGeneMetadata.VALUES));
		assertTrue(metadata.matches(" Blood sapiens "));
		assertFalse(metadata.matches("blood mouse"));

		CellxGeneMetadata saved = CellxGeneMetadata.fromSession((JSONObject)new JSONParser().parse(metadata.toJSON()));
		assertEquals(metadata, saved);
	}

	@Test
	public void testUnexpectedList() {
		for (String json: new String[] {"{\"detail\": \"error\"}", "<html>", "[1]"}) {
			try {
				CellxGeneSource.readDatasets(new StringReader(json));
				fail(json);
			} catch (IOException e) {
				assertEquals("the list isn't in the expected format", e.getMessage());
			}
		}
	}

	@Test
	public void testSize() throws Exception {
		long gigabyte = 1L << 30;
		CellxGeneSource.checkSize(create("", "v1", 50000, 0), 2*gigabyte);
		for (long cells: new long[] {200000, 2000000}) {
			try {
				// The second is too large for any computer
				CellxGeneSource.checkSize(create("", "v1", cells, 0), cells == 200000 ? 2*gigabyte : 1000*gigabyte);
				fail();
			} catch (IOException e) {
				assertTrue(e.getMessage(), e.getMessage().startsWith("This dataset is too large"));
			}
		}
	}

	@Test
	public void testDownload() throws Exception {
		byte[] data = new byte[300000];
		Arrays.fill(data, (byte)7);
		AtomicInteger requests = new AtomicInteger();
		HttpServer server = HttpServer.create(new InetSocketAddress(InetAddress.getLoopbackAddress(), 0), 0);
		server.createContext("/ok", exchange -> {
			requests.incrementAndGet();
			exchange.sendResponseHeaders(200, data.length);
			try {
				exchange.getResponseBody().write(data);
				exchange.close();
			} catch (IOException e) {
				// This is cancelled in one of the tests
			}
		});
		server.start();
		try {
			String url = "http://"+InetAddress.getLoopbackAddress().getHostAddress()+":"+server.getAddress().getPort()+"/";
			File directory = folder.newFolder();

			// Nothing is left after these
			try (CellxGeneDownload download = new CellxGeneDownload(create(url+"ok", "v1", 1, data.length), directory)) {
				assertNull(download.get(null, () -> true));
			}
			for (CellxGeneMetadata metadata: Arrays.asList(create(url+"missing", "v1", 1, data.length),
			                                               create(url+"ok", "v1", 1, data.length+1))) {
				try (CellxGeneDownload download = new CellxGeneDownload(metadata, directory)) {
					download.get(null, () -> false);
					fail();
				} catch (IOException e) {}
			}
			assertEquals(0, directory.list().length);

			// This is only downloaded once
			requests.set(0);
			for (int i = 0; i < 2; i++) {
				File file;
				try (CellxGeneDownload download = new CellxGeneDownload(create(url+"ok", "v1", 1, data.length), directory)) {
					file = download.get(null, () -> false);
					assertArrayEquals(data, Files.readAllBytes(file.toPath()));
				}
				assertTrue(file.exists());
			}
			assertEquals(1, requests.get());
			try (CellxGeneDownload download = new CellxGeneDownload(create(url+"ok", "v2", 1, data.length), directory)) {
				download.get(null, () -> false);
			}
			assertEquals(2, directory.list().length);

			// This isn't kept
			File file;
			try (CellxGeneDownload download = new CellxGeneDownload(create(url+"ok", "v3", 1, data.length), null)) {
				file = download.get(null, () -> false);
				assertEquals(data.length, file.length());
			}
			assertFalse(file.exists());
		} finally {
			server.stop(0);
		}
	}
}
