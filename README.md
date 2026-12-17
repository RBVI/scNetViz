# scNetViz

scNetViz is a [Cytoscape](https://cytoscape.org) app for exploring single-cell
RNA-seq experiments as networks. It loads an expression matrix (genes × cells)
from the EBI [Single Cell Expression Atlas](https://www.ebi.ac.uk/gxa/sc/),
[CZ CELLxGENE](https://cellxgene.cziscience.com/), or
[local files](#file-formats) (10x Genomics, AnnData, Matrix Market, or
CSV/TSV), finds the genes that are differentially
expressed in each group of cells (cluster or design factor), and builds a
STRING protein network for each group, colored by fold change. It also
computes and plots cell embeddings (t-SNE, UMAP, graph layout) and new
clusterings (Louvain, Leiden).

User documentation: <http://www.rbvi.ucsf.edu/cytoscape/scNetViz/index.shtml>

## File formats

*Import from file* and `scnetviz load experiment file` recognize these:

| Format | Files | Notes |
| --- | --- | --- |
| 10x Genomics | The `.h5` file, or the directory (or a zip or tar file of it) with `matrix.mtx`, `barcodes.tsv`, and `features.tsv` or `genes.tsv` | From any version of Cell Ranger. Antibodies and other features that aren't genes are left out, and so are barcodes without any genes. |
| AnnData | `.h5ad` | If the main matrix was scaled, this uses `raw`. Logarithms are converted back, because scNetViz calculates fold changes from the means. Files from CZ CELLxGENE always have the original counts, so this uses those instead, as counts per million. Cell annotations with 2 to 200 groups become a category. |
| Matrix Market | A directory, zip, or tar file with `.mtx`, `.mtx_rows`, and `.mtx_cols` files, or the `.mtx` file if the others are next to it | What the Single Cell Expression Atlas uses. |
| CSV or TSV | A text file with all of the values, with a line for each gene | Separated by commas, tabs, or semicolons. The first line has the names of the cells. There can be more than one column of gene names. Use the *cells in rows* option if there is a line for each cell. |

Text files can be compressed with gzip. Other than in AnnData files, the values
shouldn't be logarithms.

## Building

scNetViz is an OSGi bundle built with Maven and Java 25 against the Cytoscape
3.11 API. Since version 1.8.0, it needs Cytoscape 3.11 or later:

```
mvn clean install
```

This produces `target/scNetViz-<version>.jar`, which can be installed from
*Apps › App Manager › Install from File* or copied to
`~/CytoscapeConfiguration/3/apps/installed`. It also runs the tests, which are
in `src/test` and don't need Cytoscape or the web service.

At run time scNetViz uses three other Cytoscape apps through their commands:
[stringApp](https://apps.cytoscape.org/apps/stringapp) (networks, species list,
enrichment), and [cyPlot](https://apps.cytoscape.org/apps/cyplot) 1.1.0 or later (all plots). The bundle
manifest also declares a dependency on
[enhancedGraphics](https://apps.cytoscape.org/apps/enhancedgraphics).

## Architecture

All of the code is in `src/main/java/edu/ucsf/rbvi/scNetViz/internal`. Each
package has a `package-info.java` and the classes carry Javadoc; this section
explains how the pieces fit together.

```
CyActivator ── creates ──> ScNVManager ── holds ──> Sources ──> Experiments ──> Matrix (genes × cells)
     │                          │                                    │
     │ registers                │ saves/restores with the session    ├──> Categories (clusters, design)
     ▼                          ▼                                    ├──> DifferentialExpression
TaskFactories (menus +    Experiments.json + data files              └──> cell embedding (t-SNE/UMAP)
"scnetviz" commands)
```

### Startup: `CyActivator`

`CyActivator.start()` creates the single `ScNVManager`, registers the data
sources (`GXASource`, `CellxGeneSource`, `FileSource`), and registers every menu item and
`scnetviz` command as a Cytoscape `TaskFactory` service. Each source registers
its own load/list commands. It finally starts loading the STRING species list
in the background (`Species.loadSpecies`).

### Data model (`api`, `model`)

| Type | Role |
| --- | --- |
| `Source` | A provider of experiments (`GXASource`, `CellxGeneSource`, `FileSource`). Also rebuilds its experiments when a session is loaded. |
| `Experiment` | One single-cell experiment: the expression `Matrix`, its `Category` list, `Metadata`, the latest `DifferentialExpression`, and the current cell embedding. |
| `Matrix` | A labeled 2-D matrix; `DoubleMatrix`, `IntegerMatrix` and `StringMatrix` add typed access. `SimpleMatrix` is the shared base class. |
| `MatrixMarket` | The expression matrix, read from Matrix Market (`.mtx`) files with separate row (gene) and column (cell) label files, or created from another format. It only stores the values that aren't 0, sorted by cell. ERCC spike-in rows are treated as controls and left out of the analysis. It can upload a zipped copy of itself to the web service (`upload`). |
| `Category` / `AbstractCategory` | Groups the cells. Each category row is one grouping (e.g. one value of k), each column a cell. `AbstractCategory` computes and caches the per-group statistics (means, detection rates, log fold changes), and gets the Mann-Whitney p-values from `RankSumTest`, which ranks each gene once for all of the groups. |
| `DifferentialExpression` | The result of a differential expression run for one category row: per gene and per group, mean, detection rate, mean of detected values, log2FC, p-value, and Benjamini-Hochberg FDR. |
| `ScNVManager` | The central object: registered sources, loaded experiments and their windows, settings (`ScNVSettings`), and wrappers for Cytoscape services, task execution, and command execution. |

### Sources (`sources`)

* `sources/gxa`: the Single Cell Expression Atlas. `GXASource` fetches the list
  of experiments as JSON and shows them in `GXAEntryFrame`. `GXAExperiment`
  downloads the normalized matrix (keeping a copy for 30 days, see `GXACache`) plus the Atlas clusters (`GXACluster`) and
  experimental design (`GXADesign`).
* `sources/cellxgene`: CZ CELLxGENE Discover. `CellxGeneSource` fetches the
  list of datasets as JSON and shows them in `DatasetsFrame`. The accession is
  the dataset's ID, which is also in the address of its page. Each one is an
  AnnData file, so `CellxGeneDownload` downloads it (keeping up to 2 GB of the
  most recent files) and `FileExperiment` reads it. The cell types are the
  default row of its category. Datasets can be too large: each value that isn't
  0 needs at least 12 bytes of memory, and there can't be more than 2.1 billion.
* `sources/file`: local files. `FileExperiment` finds out which format it is, and
  reads Matrix Market files from a directory, zip, or (gzipped) tar file. The
  classes in `sources/file/readers` read the others: `HDF5Reader` (10x Genomics
  and AnnData) and `DenseReader` (CSV and TSV). `FileCategory` reads a
  category from a delimited file and is also used for the clusterings returned
  by the web service.
* `sources/hca`: the Human Cell Atlas. **This source is disabled**: it is not
  registered in `CyActivator` (it was written against the HCA "dcp1"
  services), so none of this code currently runs. The line to re-enable it is left in
  `CyActivator`.

To add a new source, implement `Source`, `Experiment`, and (if the source
provides groupings) `Category`, then add the source in `CyActivator`.

### Analysis workflow (`tasks`)

All user actions are Cytoscape `Task`s, created by `TaskFactory` classes that
`CyActivator` registers. Most are also available as `scnetviz` commands for
automation and scripting.

1. **Load an experiment**: `scnetviz load gxa experiment` /
   `scnetviz load cellxgene experiment` / `scnetviz load experiment file`. The experiment is shown in its own window
   (`ExperimentFrame`) with expression and categories tabs.
2. **Add categories (optional)**: `RemoteLouvainTask` / `RemoteLeidenTask`
   (`scnetviz add louvain|leiden category`) or `scnetviz add file category`.
3. **Cell plots (optional)**: `RemoteUMAPTask`, `RemoteTSNETask`,
   `RemoteGraphTask` (on the web service), or `tSNETask` and `UMAPTask` (in
   Cytoscape, see [below](#local-embeddings-algorithmsembedding)). The embedding is stored on the
   experiment and drawn with cyPlot (`ShowCellPlotTask`).
4. **Differential expression**: `CalculateDETask` / `scnetviz calculate diffexp`
   creates a `DifferentialExpression` for the selected category row.
   Each group is compared with all of the other groups; unused cells and ERCC
   spike-ins are left out.
5. **Networks**: `CreateNetworkTask` / `scnetviz create network` picks the
   genes that pass the FDR and fold-change cutoffs for each group, retrieves one
   STRING network for all of them, and creates a subnetwork per group. The
   differential expression values are written to node columns in the
   `scNetViz` namespace, the network table records the experiment and category
   it came from (`ModelUtils`), and a style colors the nodes by log2FC.
   `scnetviz create all` (`ProcessAllTask`) runs steps 4 and 5 with the current
   settings.
6. **Explore**: the results panel (`ScNVCytoPanel`) follows the current network
   and offers heat map and violin plots (`HeatMapTask`, `ViolinDiffExpTask`,
   `ViolinGeneTask`) and enrichment-based selection. Selecting points in a cyPlot
   plot runs `scnetviz select` (`SelectTask`) to select the same genes or cells
   in scNetViz.

Remote calculations go through `HTTPUtils.getWebServicesURL()`, which builds
URLs of the form `https://webservices.rbvi.ucsf.edu/scnetviz/api/v2/<command>/<source>/<accession>`.
Before each calculation `HTTPUtils.uploadMatrix` makes sure the service has the
matrix (`save`); the upload is started in the background when an experiment is
loaded, unless the matrix is large. Atlas matrices are uploaded by the app too, because EBI refuses downloads
from the service.
The service itself is in `webservice/scnetviz_v2` (a Falcon app using
scanpy), with routes for `umap`, `tsne`, `drawgraph`, `louvain`, `leiden`,
and for loading and caching matrices.

### Local embeddings (`algorithms/embedding`)

`scnetviz calculate tSNE` and `scnetviz calculate local UMAP` don't need the web
service. `CellPreparation` is the same for both: it leaves out cells with fewer
than 100 genes, normalizes each cell and takes the log, finds the variable genes
(unless there are 2,000 or fewer genes), and uses `PCA` to reduce them to 10
dimensions. The matrix stays sparse until then. `Neighbors` finds the exact
nearest neighbors of each cell, and then:

* `TSNE` is Barnes-Hut t-SNE in two dimensions, using the quadtree in
  `SpaceTree`. With theta 0 it is exact.
* `UMAP` is based on the local UMAP in clusterMaker2.

Both start from the first two principal components, and always give the same
result for the same data and settings.

### User interface (`view`)

* `ExperimentFrame`: one window per experiment, with `TPMTab` (expression
  matrix and cell plot menu), `CategoriesTab` (categories and the
  differential expression button), and `DiffExpTab` (results, network
  creation, plots).
* `ScNVCytoPanel`: the results panel in Cytoscape's east panel.
* Tables use `SimpleTable` / `ExperimentTable` with `SortableTableModel`
  (columns can be reordered by sorting on a row). The marker interfaces
  `MyDouble`, `PercentDouble`, and `PValueDouble` are used as column classes
  to pick the matching cell renderers.

### Utilities (`utils`)

Static helpers: `CSVReader`/`CSVWriter`, `FileUtils` (zip/tar/gzip),
`HTTPUtils`, `CyPlotUtils` (cyPlot commands and their JSON), `ModelUtils`
(network and table columns, selection, styles), `MatrixUtils`, `LogUtils`, and
`JSONUtils`.

### Sessions

`ScNVManager` listens for session events. Before a session is saved it writes
`Experiments.json` (each experiment, category, and differential expression
result describes itself with `toJSON()`) and each experiment's matrix,
categories, and results as data files (`Experiment.createSessionFiles`). When
a session is loaded it reads `Experiments.json` and hands each entry back to
the `Source` named in it (`loadExperimentFromSession`,
`loadCategoryFromSession`, `loadDiffExpFromSession`).

### Third-party code

[jHDF](https://jhdf.io) (MIT license) reads the HDF5 files. It is pure Java, so
the app doesn't need native libraries for each platform.

The CELLxGENE toolbar icon is drawn from the logo in the
[CELLxGENE portal's code](https://github.com/chanzuckerberg/single-cell-data-portal)
(MIT license).

## License

See [LICENSE](LICENSE).
