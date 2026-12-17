"""Makes the HDF5 files for ReadersTest.  Needs h5py, scipy, and anndata.  Usage: python make_files.py <directory>

Each matrix has 12 cells and 8 genes, with the values from value() here and in ReadersTest.
"""
import sys
import anndata
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sparse

CELLS, GENES = 12, 8
out = sys.argv[1] + "/"


def value(cell, gene):
    return 0 if (cell + gene) % 3 == 0 else (cell * 7 + gene * 5) % 11 + 1


counts = np.array([[value(c, g) for g in range(GENES)] for c in range(CELLS)], dtype=np.float32)
cells = ["cell%d" % c for c in range(CELLS)]
ids = ["ENSG%d" % g for g in range(GENES)]
names = ["gene%d" % g for g in range(GENES)]


def text(values):
    return np.array(values, dtype="S")


# Cell Ranger 3 and later: antibodies, and a droplet that only has those
matrix = np.zeros((CELLS + 1, GENES + 2), dtype=np.int32)
matrix[:CELLS, 0] = 5
matrix[:CELLS, 1:GENES + 1] = counts
matrix[:, GENES + 1] = 9
matrix = sparse.csr_matrix(matrix)
with h5py.File(out + "10x_v3.h5", "w") as f:
    group = f.create_group("matrix")
    for name, data in dict(barcodes=text(cells + ["empty"]), data=matrix.data, indices=matrix.indices.astype("i8"),
                           indptr=matrix.indptr.astype("i8")).items():
        group.create_dataset(name, data=data, compression="gzip", shuffle=True)
    group["shape"] = np.array([GENES + 2, CELLS + 1], dtype="i4")
    group["features/id"] = text(["CD3"] + ids + ["CD4"])
    group["features/name"] = text(["CD3"] + names + ["CD4"])
    group["features/feature_type"] = text(["Antibody Capture"] + ["Gene Expression"] * GENES + ["Antibody Capture"])

# Before that
matrix = sparse.csr_matrix(counts.astype(np.int32))
with h5py.File(out + "10x_v2.h5", "w") as f:
    for name, data in dict(barcodes=text(cells), data=matrix.data, indices=matrix.indices, indptr=matrix.indptr,
                           shape=[GENES, CELLS], genes=text(ids), gene_names=text(names)).items():
        f["GRCh38/" + name] = data

obs = pd.DataFrame({"cluster": pd.Categorical([None if c == 2 else "c%d" % (c % 3) for c in range(CELLS)]),
                    "doublet": [c % 4 == 0 for c in range(CELLS)], "total": np.arange(CELLS) / 7.0,
                    "same": ["x"] * CELLS}, index=cells)
var = pd.DataFrame({"gene_symbols": names}, index=ids)


def make(x):
    return anndata.AnnData(x, obs=obs.copy(), var=var.copy())


make(sparse.csr_matrix(counts)).write_h5ad(out + "csr_lzf.h5ad", compression="lzf")
make(sparse.csc_matrix(counts)).write_h5ad(out + "csc.h5ad", compression="gzip")
make(counts).write_h5ad(out + "dense.h5ad")
make(counts).write_h5ad(out + "dense_chunks.h5ad")
with h5py.File(out + "dense_chunks.h5ad", "a") as f:
    del f["X"]
    f.create_dataset("X", data=counts, chunks=(5, 3), compression="gzip")

# Long lists, in more than one chunk
size = 1500, 800
data = anndata.AnnData(sparse.csr_matrix((np.arange(size[0] * size[1]) % 7 + 1).reshape(size).astype("f4")))
data.write_h5ad(out + "long.h5ad", compression="gzip")

# Processed with scanpy: only some of the genes are in the main matrix, which is scaled, and the others are in "raw"
data = make(sparse.csr_matrix(np.log1p(counts.astype(float))))
data.uns["log1p"] = {}
data.raw = data
data = data[:, ::2].copy()
logs = np.log1p(counts[:, ::2])
data.X = (logs - logs.mean(0)) / logs.std(0)
data.write_h5ad(out + "scaled.h5ad")

# The layout before version 0.7
with h5py.File(out + "old.h5ad", "w") as f:
    logs = np.log1p(counts.astype(float))
    f["X"] = logs - logs.mean(0)
    table = np.zeros(CELLS, dtype=[("index", "S10"), ("cluster", "i1")])
    table["index"] = cells
    table["cluster"] = np.arange(CELLS) % 3
    f["obs"] = table
    table = np.zeros(GENES, dtype=[("index", "S10")])
    table["index"] = ids
    f["var"] = table
    f["raw.var"] = table
    matrix = sparse.csr_matrix(logs)
    group = f.create_group("raw.X")
    group.attrs["h5sparse_format"] = "csr"
    group["data"], group["indices"], group["indptr"] = matrix.data, matrix.indices, matrix.indptr
    f["uns/cluster_categories"] = text(["c0", "c1", "c2"])

# From CZ CELLxGENE: the main matrix is transformed without a note, and the original counts are in raw
data = make(sparse.csr_matrix(counts))
data.var = pd.DataFrame({"feature_name": names}, index=ids)
data.raw = data.copy()
data.X = sparse.csr_matrix(np.log2(counts + 1) * 1.5)
data.obs["cell_type"] = pd.Categorical(["type %d" % (c % 2) for c in range(CELLS)])
data.obs["cell_type_ontology_term_id"] = pd.Categorical(["CL:%d" % (c % 2) for c in range(CELLS)])
data.uns["schema_reference"] = "https://github.com/chanzuckerberg/single-cell-curation/blob/main/schema/7.1.0/schema.md"
data.write_h5ad(out + "cellxgene.h5ad")
