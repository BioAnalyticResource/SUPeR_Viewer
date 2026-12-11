"""Tests for local_data.py, the reader behind mini_app.py --data.

    uv run --with-requirements requirements-local.txt --with pytest python -m pytest tests/test_local_data.py

fixtures/at_flower_lee_6genes.h5ad is at_flower_lee.h5ad cut to six genes,
with every cell kept, obs['nCount_RNA'] holding each cell's total over all
21,799 genes, and X_umap as float32. The api_dev responses beside it were
recorded on Dec 10, 2026. The other files are built in each test.
"""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp

import local_data as L

FIXTURES = Path(__file__).parent / "fixtures"
FLOWER = FIXTURES / "at_flower_lee_6genes.h5ad"
LABELS = ["Epidermis", "Cortex", "Xylem"]


def api(name):
    return json.loads((FIXTURES / f"{name}.json").read_text())["data"]


# ------------------------------------------------------ the flower fixture
@pytest.fixture(scope="module")
def flower():
    d = L.LocalData(FLOWER, celltype="CellType")
    yield d
    d.close()


@pytest.mark.parametrize("gene", ["AT1G04270", "AT3G15510", "AT1G17020"])
def test_flower_matches_api(flower, gene):
    g = flower.gene(gene)
    rows = api(f"gene_expression__arabidopsis_flower_lee_pseudobulk__{gene}")["data"]
    assert {r["name"] for r in rows} == set(g.mean)
    for r in rows:
        assert g.mean[r["name"]] == pytest.approx(float(r["value"]), abs=1e-4)
        # The API's SD is float32-summed (see local_data.py): looser tolerance.
        assert g.sd[r["name"]] == pytest.approx(float(r["value_std"]), abs=5e-4)
    assert g.n["Mean_CTRL"] == 11888


def test_flower_reference_values(flower):
    g = flower.gene("at1g04270")
    assert round(g.mean["Anther"], 4) == 0.3248
    assert round(g.mean["Epidermal"], 4) == 0.6532


def test_flower_library_size_from_obs(flower):
    # Six genes of 21,799: nCount_RNA is the library size, and the reader
    # warns that it differs from the row totals.
    assert "obs['nCount_RNA']" in flower.matrix_reason
    assert any(n.startswith("WARNING: obs['nCount_RNA']") for n in flower.notes)


def test_flower_umap_sample_matches_api(flower):
    f = flower.umap_frame(flower.gene("AT1G04270"))
    coords = api("umap_coords__arabidopsis_flower_lee_umap")
    cells = api("umap_gene__arabidopsis_flower_lee_umap__AT1G04270")
    assert len(f) == len(coords) == 7186
    assert list(f.cell_type) == [coords[str(i)]["cell_type"] for i in range(len(f))]
    xy = np.array([[coords[str(i)]["umap_1"], coords[str(i)]["umap_2"]] for i in range(len(f))])
    assert np.abs(f[["UMAP_1", "UMAP_2"]].to_numpy() - xy).max() < 1e-4
    vals = np.array([float(cells.get(str(i), 0)) for i in range(len(f))])
    assert np.abs(f.gene_expression.to_numpy() - vals).max() < 1e-4


# ------------------------------------------------------- synthetic files
rng = np.random.default_rng(3)
COUNTS = rng.poisson(0.5, (500, 40)).astype(np.float64)
LIB = np.where(COUNTS.sum(1) > 0, COUNTS.sum(1), 1)
LN = np.log1p(COUNTS / LIB[:, None] * 1e4)
CT = rng.choice(LABELS, 500)


def obs(**extra):
    return pd.DataFrame({"cell_type": CT, "n_genes": rng.integers(1, 9, 500), **extra},
                        index=[f"c{i}" for i in range(500)])


def var():
    return pd.DataFrame({"gene_id": [f"AT1G{i:05d}" for i in range(40)]}, index=[f"SYM{i}" for i in range(40)])


def write(tmp_path, X, layers=None, o=None, name="t.h5ad"):
    p = tmp_path / name
    a = ad.AnnData(X, obs if o is None else o, var(), layers=layers or {})
    a.obsm["X_umap"] = rng.normal(size=(500, 2))
    a.write_h5ad(p)
    return p


obs = obs()


def expected(j=7):
    df = pd.DataFrame({"x": LN[:, j], "c": CT})
    return df.groupby("c")["x"].agg(["mean", lambda v: v.std(ddof=0)]).set_axis(["mean", "sd"], axis=1)


def assert_gene_7(d, tol=1e-12):
    """tol: counts are exact in the float32 matrix; a stored ln(1 + CP10K) is
    rounded to float32 (about 6e-8 relative)."""
    g = d.gene("AT1G00007")
    ref = expected()
    for k in LABELS:
        assert g.mean[k] == pytest.approx(ref.loc[k, "mean"], abs=tol)
        assert g.sd[k] == pytest.approx(ref.loc[k, "sd"], abs=tol)
    assert g.mean["Mean_CTRL"] == pytest.approx(LN[:, 7].mean(), abs=tol)
    assert g.sd["Mean_CTRL"] == pytest.approx(LN[:, 7].std(), abs=tol)
    assert g.n == {**{k: int((CT == k).sum()) for k in LABELS}, "Mean_CTRL": 500}
    return g


@pytest.mark.parametrize("store", [sp.csr_matrix, sp.csc_matrix, np.asarray])
@pytest.mark.parametrize("on_disk", [False, True])
def test_counts_in_any_storage(tmp_path, monkeypatch, store, on_disk):
    if on_disk:  # the chunked pass used for files over MEMORY_LIMIT
        monkeypatch.setattr(L, "MEMORY_LIMIT", 0)
        monkeypatch.setattr(L, "CHUNK", 1000)
    d = L.LocalData(write(tmp_path, store(COUNTS)), celltype="cell_type")
    assert (d.matrix.format == "memory") != on_disk
    assert d.matrix_key == "X" and d.matrix_kind == "counts"
    assert_gene_7(d)


def test_counts_layer_beats_stored_log(tmp_path):
    p = write(tmp_path, sp.csr_matrix(LN), layers={"counts": sp.csr_matrix(COUNTS)})
    d = L.LocalData(p, celltype="cell_type")
    assert d.matrix_key == "layer:counts"
    assert d.checks["X"] < 1e-12  # the recomputation reproduces the stored X
    assert_gene_7(d)


def test_stored_ln1p_cp10k_used_as_is(tmp_path):
    d = L.LocalData(write(tmp_path, sp.csr_matrix(LN)), celltype="cell_type")
    assert d.matrix_kind == "ln1p_cp10k" and d.lib is None
    assert_gene_7(d, tol=1e-6)


def test_empty_x_falls_back_to_logcounts(tmp_path):
    p = write(tmp_path, sp.csr_matrix((500, 40)), layers={"logcounts": sp.csr_matrix(LN)})
    d = L.LocalData(p, celltype="cell_type")
    assert d.verdicts["X"][0] == "empty" and d.matrix_key == "layer:logcounts"
    assert_gene_7(d, tol=1e-6)


def test_scaled_matrix_stops(tmp_path):
    p = write(tmp_path, (LN - LN.mean(0)) / (LN.std(0) + 1e-9))
    with pytest.raises(L.LocalDataError, match="supply the raw counts"):
        L.LocalData(p, celltype="cell_type")


def test_matrix_override(tmp_path):
    p = write(tmp_path, sp.csr_matrix(LN), layers={"counts": sp.csr_matrix(COUNTS),
                                                    "scaled": sp.csr_matrix(LN - 1)})
    assert L.LocalData(p, celltype="cell_type", matrix="X").matrix_key == "X"
    with pytest.raises(L.LocalDataError, match="can't be used"):
        L.LocalData(p, celltype="cell_type", matrix="layer:scaled")
    with pytest.raises(L.LocalDataError, match="no such matrix"):
        L.LocalData(p, celltype="cell_type", matrix="raw")


def test_no_celltype_lists_candidates(tmp_path):
    p = write(tmp_path, sp.csr_matrix(COUNTS))
    with pytest.raises(L.LocalDataError) as e:
        L.LocalData(p)
    assert "--celltype" in str(e.value) and "cell_type" in str(e.value)
    with pytest.raises(L.LocalDataError, match="'nope' is not in obs"):
        L.LocalData(p, celltype="nope")


def test_genes_by_symbol_or_agi(tmp_path):
    d = L.LocalData(write(tmp_path, sp.csr_matrix(COUNTS)), celltype="cell_type")
    assert d.gene_id_col == "gene_id"
    assert d.gene("sym7").display == d.gene("at1g00007").display == "SYM7/AT1G00007"
    with pytest.raises(L.UnknownGene):
        d.gene("AT9G99999")


@pytest.mark.parametrize("extra,warns", [({}, None), ({"nCount_RNA": LIB}, False),
                                         ({"total_counts": LIB * 1.5}, True)])
def test_library_size(tmp_path, extra, warns):
    d = L.LocalData(write(tmp_path, sp.csr_matrix(COUNTS), o=obs.assign(**extra)), celltype="cell_type")
    if warns is None:
        assert any(n.startswith("No library-size column") for n in d.notes)
    else:
        assert any(n.startswith("WARNING") for n in d.notes) == warns
        np.testing.assert_allclose(d.lib, np.where(next(iter(extra.values())) > 0, next(iter(extra.values())), 1))


def test_stratified_sample():
    labels = np.array(["a"] * 50 + ["b"] * 5 + ["c"] * 945)
    i = L.stratified_sample(labels, 100, np.random.default_rng(42))
    assert np.all(np.diff(i) > 0)
    assert dict(zip(*np.unique(labels[i], return_counts=True))) == {"a": 33, "b": 5, "c": 62}
    # A short type's spare quota reaches only the types after it: here "b"
    # is short and "a" came first, so the total is under 100.
    short = np.array(["a"] * 50 + ["b"] * 945 + ["c"] * 5)
    assert len(L.stratified_sample(short, 100, np.random.default_rng(42))) == 71
    assert len(L.stratified_sample(labels, 2000, np.random.default_rng(42))) == 1000


def test_umap_frame_uses_sample(tmp_path):
    d = L.LocalData(write(tmp_path, sp.csr_matrix(COUNTS)), celltype="cell_type", max_cells=90)
    f = d.umap_frame(d.gene("SYM7"))
    assert len(f) == 90 and set(f.cell_type) == set(LABELS)


def test_rds_export_folder(tmp_path):
    """The folder export_rds.R writes: genes x cells Matrix Market files."""
    d = tmp_path / "export"
    d.mkdir()
    cells = [f"c{i}" for i in range(500)]
    pd.Series([f"AT1G{i:05d}" for i in range(40)]).to_csv(d / "features.tsv", sep="\t", header=False, index=False)
    pd.Series(cells).to_csv(d / "barcodes.tsv", sep="\t", header=False, index=False)
    obs.iloc[::-1].to_csv(d / "obs.csv")  # any order; the reader follows barcodes.tsv
    scipy.io.mmwrite(d / "counts.mtx", sp.csr_matrix(COUNTS.T))
    scipy.io.mmwrite(d / "data.mtx", sp.csr_matrix(LN.T))
    pd.DataFrame(rng.normal(size=(500, 2)), index=cells, columns=["umap_1", "umap_2"]).to_csv(d / "reduction_umap.csv")
    r = L.LocalData(d, celltype="cell_type")
    assert r.matrix_key == "layer:counts" and r.umap.shape == (500, 2)
    assert_gene_7(r)


def test_missing_path():
    with pytest.raises(L.LocalDataError, match="does not exist"):
        L.LocalData("no/such/file.h5ad")


def test_rds_file_says_how_to_export(tmp_path):
    rds = tmp_path / "my_object.rds"
    rds.write_bytes(b"X\n")
    for read in (L.read_obs, lambda p: L.LocalData(p, celltype="x")):
        with pytest.raises(L.LocalDataError) as e:
            read(rds)
        msg = str(e.value)
        assert "my_object.rds is an R data file, which Python can't read" in msg
        assert f"export_rds.R {rds} {tmp_path / 'my_object_export'}" in msg


def test_export_rds_script_ships_and_parses():
    import shutil
    import subprocess

    script = Path(__file__).parent.parent / "export_rds.R"
    assert script.exists()
    if not shutil.which("Rscript"):
        pytest.skip("R isn't installed")
    r = subprocess.run(["Rscript", "-e", f'invisible(parse("{script}"))'], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
