"""Read a submitter's own single-cell data for SUPeR's local mode.

DATA is an .h5ad, or the folder export_rds.R writes from a Seurat RDS. For
one gene it gives what the BAR API's expression rows hold: the mean and
population SD of ln(1 + CP10K) per cell-type label over all cells, zeros
included, with n; and Mean_CTRL, the same over every cell whatever its type.
It also gives the per-cell values and the UMAP coordinates.

An .h5ad is read with h5py. A matrix under about 1 GB in memory is loaded
once as float32 CSC (each gene's statistics are still computed in float64); a larger one stays on disk and is read one gene's column at a
time, so a large file starts without loading it. (anndata's backed mode loads
a whole CSR matrix to take one column, so it isn't used for that.)

Values are float64 throughout. The BAR API's value_std differs because
generate_pseudobulk_dumps.py computes it in float32: it does
chunk = X[:, g:g+500].toarray().astype(np.float32), then sub.std(axis=0) on that
C-contiguous array, so numpy's two-pass std sums down the cells in float32 and
the error grows with the number of cells (~2e-4 for Mean_CTRL at 54k cells),
while means stay within ~5e-6. Reproducing that for the seed file gives the
API's value_std to its six significant figures (AT1G14350, AT3G15510).

The UMAP shows the same stratified sample of cells as the API
(generate_umap_dumps.py: max_cells=10000, seed 42); pseudobulk uses every cell.

The matrix is chosen by its values, never its name (fingerprint()):
  raw counts            -> ln(1 + CP10K) is computed, one column at a time
  ln(1 + CP10K)         -> used as stored
  scaled, SCT, other    -> LocalDataError with a plain message

Starting points: docs/h5ad_tutorial.py (fingerprints, ranking the cell-type
columns, the RDS export folder) and load_all() in the steven-as-received tag
(gene symbols to AGI ids through var columns; an empty X).
"""
import json
import re
import warnings
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

try:
    from anndata.io import read_elem
except ImportError:  # anndata < 0.11
    from anndata.experimental import read_elem

TARGET = 1e4  # CP10K: counts per 10,000
CONTROL = "Mean_CTRL"
CHUNK = 1 << 22  # stored entries per read when scanning a sparse matrix
SAMPLE_ROWS = 300  # cells read to fingerprint a matrix

LIB_COLS = ["nCount_RNA", "total_counts", "n_counts", "nUMI"]
MEMORY_LIMIT = 1e9  # bytes: below this the chosen matrix is loaded as CSC
MAX_CELLS = 10000  # UMAP sample size, as generate_umap_dumps.py
UMAP_SEED = 42
GENE_ID_COLS = ["TAIR_ID", "tair_id", "gene_id"]
QC_COLS = re.compile(r"^n_?(count|feature|gene|umi)|total_counts|percent|pct|score|^n[A-Z]", re.I)
NAME_HINTS = re.compile(r"cell.?type|annot|label|ident|clust|leiden|louvain|predicted|tissue", re.I)
PLANT_WORDS = ["epiderm", "cortex", "endoderm", "pericycle", "xylem", "phloem", "procambium",
               "cambium", "columella", "root cap", "trichoblast", "root hair", "quiescent",
               "meristem", "stele", "mesophyll", "guard", "companion", "sieve", "vascular",
               "bundle sheath", "trichome", "parenchyma", "tapetum", "pollen", "ovule",
               "sepal", "petal", "stamen", "carpel", "gynoecium"]


class LocalDataError(Exception):
    """A problem with the submitter's input, worded for them. No traceback."""


class UnknownGene(LocalDataError):
    pass


# ------------------------------------------------------------- matrices
class _Matrix:
    """One cells x genes matrix. On disk it is read lazily: a column of a CSR
    matrix, or rows of a CSC one, take one pass over its stored entries."""

    def __init__(self, obj, shape):
        self.shape = tuple(int(s) for s in shape)
        if isinstance(obj, h5py.Group):
            self.format = obj.attrs["encoding-type"].removesuffix("_matrix")  # csr | csc
            self.g = obj
            self.indptr = obj["indptr"][:]
            self.nnz = int(self.indptr[-1])
        elif isinstance(obj, h5py.Dataset):
            self.format, self.g, self.nnz = "dense", obj, None
        else:  # in memory: float32 CSC, since columns are read most; each
            # column is returned as float64, so the statistics are float64
            self.format, self.m = "memory", sp.csc_matrix(obj, dtype=np.float32)
            self.nnz = self.m.nnz

    def nbytes(self):
        """Bytes the matrix takes in memory as float32 CSC (or dense)."""
        if self.format == "dense":
            return self.shape[0] * self.shape[1] * 4
        return self.nnz * 8 + (self.shape[1] + 1) * 8

    def to_memory(self):
        """The same matrix, loaded once as float32 CSC. Counts are exact in
        float32; a stored ln(1 + CP10K) is rounded at about 6e-8 relative."""
        if self.format == "memory":
            return self
        if self.format == "dense":
            M = self.g.astype(np.float32)[:]
        else:
            cls = sp.csr_matrix if self.format == "csr" else sp.csc_matrix
            M = cls((self.g["data"].astype(np.float32)[:], self.g["indices"][:], self.indptr), shape=self.shape)
        return _Matrix(M, self.shape)

    @property
    def dtype(self):
        return self.m.dtype if self.format == "memory" else (
            self.g.dtype if self.format == "dense" else self.g["data"].dtype)

    def _minor(self, wanted):
        """Dense (n_major x len(wanted)) block for the given minor indices."""
        n_major = len(self.indptr) - 1
        n_minor = self.shape[1] if self.format == "csr" else self.shape[0]
        slot = np.full(n_minor, -1)
        slot[wanted] = np.arange(len(wanted))
        out = np.zeros((n_major, len(wanted)))
        for s in range(0, self.nnz, CHUNK):
            k = slot[self.g["indices"][s:s + CHUNK]]
            hit = np.flatnonzero(k >= 0)
            if hit.size:
                data = self.g["data"][s:s + CHUNK]
                major = np.searchsorted(self.indptr, s + hit, side="right") - 1
                out[major, k[hit]] = data[hit]
        return out

    def column(self, j):
        if self.format == "memory":
            return self.m[:, j].toarray().ravel().astype(np.float64)
        if self.format == "dense":
            return self.g[:, j].astype(np.float64)
        if self.format == "csr":
            return self._minor([j])[:, 0]
        s, e = self.indptr[j], self.indptr[j + 1]
        out = np.zeros(self.shape[0])
        out[self.g["indices"][s:e]] = self.g["data"][s:e]
        return out

    def rows(self, idx):
        """Dense rows for sorted cell indices."""
        if self.format == "memory":
            return self.m[idx].toarray().astype(np.float64)
        if self.format == "dense":
            return self.g[idx, :].astype(np.float64)
        if self.format == "csc":
            return self._minor(idx).T
        out = np.zeros((len(idx), self.shape[1]))
        for k, i in enumerate(idx):
            s, e = self.indptr[i], self.indptr[i + 1]
            out[k, self.g["indices"][s:e]] = self.g["data"][s:e]
        return out

    def row_sums(self):
        if self.format == "memory":
            return np.asarray(self.m.sum(1, dtype=np.float64)).ravel()
        n = self.shape[0]
        if self.format == "dense":
            step = max(1, CHUNK // max(1, self.shape[1]))
            return np.concatenate([self.g[a:a + step].sum(1) for a in range(0, n, step)]).astype(np.float64)
        out = np.zeros(n)
        if self.format == "csc":
            for s in range(0, self.nnz, CHUNK):
                out += np.bincount(self.g["indices"][s:s + CHUNK], self.g["data"][s:s + CHUNK], minlength=n)
            return out
        a = 0
        while a < n:  # blocks of whole rows, about CHUNK entries each
            b = max(a + 1, int(np.searchsorted(self.indptr, self.indptr[a] + CHUNK, side="right")) - 1)
            b = min(b, n)
            s, e = self.indptr[a], self.indptr[b]
            row = np.repeat(np.arange(b - a), np.diff(self.indptr[a:b + 1]))
            out[a:b] = np.bincount(row, self.g["data"][s:e], minlength=b - a)
            a = b
        return out


def fingerprint(A):
    """Classify a matrix from a dense sample of its rows. Returns (verdict, why).
    From h5ad_tutorial.py."""
    if not A.any():
        return "empty", "all zeros in the sampled cells"
    if A.min() < 0:
        return "scaled", "has negative values: scaled (ScaleData, sc.pp.scale) or batch-corrected"
    if np.allclose(A, np.round(A)):
        return "counts", "non-negative integers: raw counts"
    E = np.expm1(A)
    tot = E.sum(1)
    cv = tot.std() / tot.mean()
    if cv < 1e-3:
        T = float(np.median(tot))
        if abs(T - TARGET) / TARGET < 1e-3:
            return "ln1p_cp10k", "every cell sums to 10,000 after expm1: ln(1 + CP10K)"
        return "ln1p_other", f"ln(1 + x) with every cell summing to {T:,.0f}, not 10,000"
    if np.allclose(E, np.round(E), atol=1e-3):
        return "ln1p_counts", "expm1 gives integers with unequal totals: ln(1 + counts), e.g. an SCT 'data' layer"
    t2 = (np.exp2(A) - 1).sum(1)
    if t2.std() / t2.mean() < 1e-3:
        return "log2", f"log2(1 + x), cells sum to {np.median(t2):,.0f}"
    return "log_unknown", f"log-like, but per-cell totals after expm1 vary (CV {cv:.2f})"


def stratified_sample(labels, max_cells, rng):
    """Cells for the UMAP: generate_umap_dumps.py's rule, kept identical so
    local mode shows the API's cells. Types are taken in sorted order, each
    getting an equal share of what is left, capped at its size. A short
    type's spare reaches only the types after it, so the total can be under
    max_cells (7,186 for the flower, whose large "Unknown" comes late)."""
    n_cells = len(labels)
    if n_cells <= max_cells:
        return np.arange(n_cells)
    unique_cts, counts = np.unique(labels, return_counts=True)
    n_types, sampled, remaining = len(unique_cts), [], max_cells
    for i, (ct, count) in enumerate(zip(unique_cts, counts)):
        quota = min(remaining // (n_types - i), count)
        sampled.append(rng.choice(np.where(labels == ct)[0], size=quota, replace=False))
        remaining -= quota
    return np.sort(np.concatenate(sampled))


# --------------------------------------------------- the cell-type column
def rank_celltype_columns(obs):
    """Candidate label columns, best first. From h5ad_tutorial.py."""
    rows = []
    for c in obs.columns:
        s = obs[c]
        if pd.api.types.is_float_dtype(s) or QC_COLS.search(str(c)):
            continue
        k = s.nunique()
        if not 2 <= k <= 100:
            continue
        levels = [str(v) for v in s.dropna().unique()]
        lex = sum(w in " ".join(levels).lower() for w in PLANT_WORDS)
        named = not all(v.replace(".", "").isdigit() for v in levels)
        rows.append(dict(column=c, levels=k, score=2 * bool(NAME_HINTS.search(str(c))) + lex + named,
                         examples=", ".join(map(str, s.value_counts().index[:3]))))
    if not rows:
        return pd.DataFrame(columns=["column", "levels", "score", "examples"])
    return pd.DataFrame(rows).sort_values(["score", "levels"], ascending=[False, True]).reset_index(drop=True)


def _refuse_rds(p):
    """An .rds can't be read from Python: say how to export it."""
    if p.is_file() and p.suffix.lower() == ".rds":
        script = Path(__file__).with_name("export_rds.R")
        try:
            script = script.relative_to(Path.cwd())
        except ValueError:
            pass
        out = p.with_name(p.stem + "_export")
        raise LocalDataError(f"{p.name} is an R data file, which Python can't read. Export it once with R "
                             f"(needs Seurat 5), then use the folder:\n"
                             f"  Rscript {script} {p} {out}\n"
                             f"  uv run mini_app.py --data {out} --labels")


def read_obs(path):
    """Only the cell table (obs) of an .h5ad or an export_rds.R folder,
    without touching the matrix."""
    p = Path(path)
    if not p.exists():
        raise LocalDataError(f"{p} does not exist.")
    _refuse_rds(p)
    if p.is_dir():
        if not (p / "obs.csv").exists():
            raise LocalDataError(f"{p} is not an export_rds.R folder (missing obs.csv).")
        return pd.read_csv(p / "obs.csv", index_col=0)
    try:
        with h5py.File(p, "r") as f:
            return read_elem(f["obs"])
    except (OSError, KeyError) as e:
        raise LocalDataError(f"{p} is not a readable .h5ad file ({e}).")


def label_columns(obs, column=None):
    """[(column, [(label, cells), ...], unlabelled cells)] for one obs column,
    or for every column that looks like cell-type labels, best first."""
    if column is not None and column not in obs.columns:
        raise LocalDataError(f"Column '{column}' is not in obs. Columns: {', '.join(map(str, obs.columns))}")
    cols = [column] if column is not None else list(rank_celltype_columns(obs).column)
    out = []
    for c in cols:
        counts = obs[c].astype("string").value_counts(dropna=True)
        natural = lambda kv: [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", kv[0])]
        out.append((c, sorted(((str(k), int(v)) for k, v in counts.items()), key=natural),
                    int(obs[c].isna().sum())))
    return out


# ------------------------------------------------------------- per gene
@dataclass
class GeneData:
    gene: str        # the name in the file's gene list
    display: str     # "SYMBOL/AGI" when the file keys genes by symbol
    mean: dict       # label -> mean ln(1 + CP10K); also Mean_CTRL
    sd: dict         # label -> population SD; also Mean_CTRL
    n: dict          # label -> cells; also Mean_CTRL
    values: np.ndarray  # per cell, in the file's cell order


class LocalData:
    """One dataset on disk. Opening it reads obs, var and the embedding, and
    picks the matrix; the matrix itself is read per gene."""

    def __init__(self, path, celltype=None, embedding="X_umap", matrix=None, gene_ids=None,
                 max_cells=MAX_CELLS):
        self.path = Path(path)
        if not self.path.exists():
            raise LocalDataError(f"{self.path} does not exist.")
        _refuse_rds(self.path)
        self._file = None
        self.notes = []
        if self.path.is_dir():
            obs, obsm, cands = self._open_rds_export(self.path)
        else:
            obs, obsm, cands = self._open_h5ad(self.path)

        # cell-type labels
        ranked = rank_celltype_columns(obs)
        if celltype is None or celltype not in obs.columns:
            head = (f"Column '{celltype}' is not in obs." if celltype else
                    "Choose the cell-type column with --celltype.")
            table = ranked.to_string(index=False) if len(ranked) else "  (no column looks like cell-type labels)"
            raise LocalDataError(f"{head}\nCandidate columns, best first:\n{table}\n"
                                 f"All obs columns: {', '.join(map(str, obs.columns))}")
        self.celltype = celltype
        cats = pd.Categorical(obs[celltype].astype("string").to_numpy(na_value=None))
        self.labels = list(cats.categories)
        self.codes = cats.codes  # -1: no label; such cells count only in Mean_CTRL
        self.n_cells = len(obs)
        self.cell_ids = obs.index.astype(str).to_numpy()
        self.max_cells = max_cells
        self.umap_cells = stratified_sample(obs[celltype].astype(str).to_numpy(), max_cells,
                                            np.random.default_rng(UMAP_SEED))

        # embedding
        self.embedding = embedding
        if embedding in obsm:
            xy = obsm[embedding]
            self.umap = np.asarray(xy.to_numpy() if isinstance(xy, pd.DataFrame) else xy, dtype=np.float64)[:, :2]
        else:
            self.umap = None
            self.embedding_note = (f"no obsm['{embedding}'] (keys: {', '.join(obsm) or 'none'}); "
                                   "the UMAP is left out")

        self._choose_matrix(cands, obs, matrix)
        self._index_genes(gene_ids)

    # ------------------------------------------------------------ opening
    def _open_h5ad(self, p):
        try:
            f = h5py.File(p, "r")
        except OSError as e:
            raise LocalDataError(f"{p} is not a readable .h5ad file ({e}).")
        self._file = f
        obs = read_elem(f["obs"])
        var = read_elem(f["var"])
        obsm = {k: read_elem(f["obsm"][k]) for k in f["obsm"]} if "obsm" in f else {}
        shape = (len(obs), len(var))

        def mat(node, shp):
            if isinstance(node, h5py.Group):
                enc = node.attrs.get("encoding-type", "")
                if enc not in ("csr_matrix", "csc_matrix"):
                    return None
                return _Matrix(node, node.attrs["shape"])
            return _Matrix(node, node.shape)

        cands = {}
        if "X" in f and (m := mat(f["X"], shape)) is not None:
            cands["X"] = (m, var)
        for k in f.get("layers", {}):
            if (m := mat(f["layers"][k], shape)) is not None:
                cands[f"layer:{k}"] = (m, var)
        if "raw" in f and "X" in f["raw"]:
            rvar = read_elem(f["raw"]["var"])
            if (m := mat(f["raw"]["X"], (len(obs), len(rvar)))) is not None:
                cands["raw"] = (m, rvar)
        return obs, obsm, cands

    def _open_rds_export(self, d):
        """The folder export_rds.R writes. Seurat stores genes x cells, so
        each matrix is transposed. Matrix Market can't be read lazily."""
        need = ["features.tsv", "barcodes.tsv", "obs.csv"]
        if missing := [x for x in need if not (d / x).exists()]:
            raise LocalDataError(f"{d} is not an export_rds.R folder (missing {', '.join(missing)}).")
        names = dict(header=None, sep="\t", dtype=str, keep_default_na=False)  # a gene may be "NA"
        genes = pd.read_csv(d / "features.tsv", **names)[0]
        cells = pd.read_csv(d / "barcodes.tsv", **names)[0].to_numpy()
        obs = pd.read_csv(d / "obs.csv", index_col=0)
        obs.index = obs.index.astype(str)
        obs = obs.loc[cells]
        var = pd.DataFrame(index=genes.to_numpy())
        cands = {}
        for name, key in (("data.mtx", "X"), ("counts.mtx", "layer:counts")):
            if (d / name).exists():
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", DeprecationWarning)
                    M = scipy.io.mmread(d / name).T
                cands[key] = (_Matrix(M, M.shape), var)
        obsm = {"X_" + f.stem.removeprefix("reduction_"): pd.read_csv(f, index_col=0).loc[cells].to_numpy()
                for f in sorted(d.glob("reduction_*.csv"))}
        if (d / "export_info.json").exists():
            self.export_info = json.loads((d / "export_info.json").read_text())
        return obs, obsm, cands

    # -------------------------------------------------- choosing a matrix
    def _choose_matrix(self, cands, obs, override):
        """Counts are the source of truth when present; otherwise a matrix
        whose values prove it is ln(1 + CP10K). Every candidate's verdict is
        kept in self.verdicts for the report."""
        if not cands:
            raise LocalDataError("The file holds no expression matrix (X, layers or raw).")
        idx = np.sort(np.random.default_rng(0).choice(self.n_cells, min(SAMPLE_ROWS, self.n_cells), replace=False))
        samples = {k: m.rows(idx) for k, (m, _) in cands.items()}
        self.verdicts = {k: fingerprint(samples[k]) for k in cands}

        if override:
            if override not in cands:
                raise LocalDataError(f"--matrix {override}: no such matrix. This file has: {', '.join(cands)}.")
            order = [override]
        else:
            order = ([k for k in cands if self.verdicts[k][0] == "counts"] +
                     [k for k in cands if self.verdicts[k][0] == "ln1p_cp10k"])
        if not order:
            lines = "\n".join(f"  {k}: {v[1]}" for k, v in self.verdicts.items())
            raise LocalDataError("No matrix holds raw counts or ln(1 + CP10K), so SUPeR can't compute "
                                 f"comparable values. What each matrix holds:\n{lines}\n"
                                 "Please supply the raw counts.")
        key = order[0]
        verdict, why = self.verdicts[key]
        if verdict not in ("counts", "ln1p_cp10k"):
            raise LocalDataError(f"--matrix {key} can't be used: {why}. "
                                 "SUPeR needs raw counts or ln(1 + CP10K).")
        self.matrix_key, (self.matrix, self.var) = key, cands[key]
        self.matrix_kind = verdict
        if self.matrix.nbytes() < MEMORY_LIMIT:
            self.matrix = self.matrix.to_memory()
        self.lib = None
        if verdict == "ln1p_cp10k":
            self.matrix_reason = f"{key} used as stored: {why}"
            return

        lib = self.matrix.row_sums()
        lib_col = next((c for c in LIB_COLS if c in obs), None)
        if lib_col:
            ext = obs[lib_col].to_numpy(np.float64)
            how = f"library size from obs['{lib_col}']"
            off = np.abs(ext - lib) > 0.01 * np.maximum(lib, 1)
            if off.any():
                self.notes.append(
                    f"WARNING: obs['{lib_col}'] differs from the row totals of {key} by more than 1% "
                    f"in {off.sum():,} of {len(off):,} cells (median ratio {np.median(lib / np.where(ext > 0, ext, 1)):.3f}). "
                    f"It's used as the library size; if {key} is a gene subset that is right.")
            lib = ext
        else:
            how = "library size = each cell's row total, as no obs column " + "/".join(LIB_COLS) + " exists"
            self.notes.append(f"No library-size column in obs ({', '.join(LIB_COLS)}): "
                              f"using each cell's row total in {key}.")
        self.lib = np.where(lib > 0, lib, 1.0)
        self.matrix_reason = f"{key} holds {why}; ln(1 + CP10K) computed from it ({how})"

        # Does the recomputation reproduce a stored ln(1 + CP10K) matrix?
        self.checks = {}
        for k, (_, v) in cands.items():
            if k != key and self.verdicts[k][0] == "ln1p_cp10k" and v.index.equals(self.var.index):
                mine = np.log1p(samples[key] * (TARGET / self.lib[idx])[:, None])
                self.checks[k] = float(np.abs(mine - samples[k]).max())

    # ------------------------------------------------------------- genes
    def _index_genes(self, gene_ids):
        names = self.var.index.astype(str)
        self.genes = names.to_numpy()
        self._by_name = {g.upper(): i for i, g in enumerate(self.genes)}
        col = gene_ids or next((c for c in GENE_ID_COLS if c in self.var.columns), None)
        if gene_ids and gene_ids not in self.var.columns:
            raise LocalDataError(f"--gene-ids {gene_ids}: no such var column "
                                 f"(var has: {', '.join(map(str, self.var.columns)) or 'no columns'}).")
        self.gene_id_col = col
        self._by_id, self._id_of = {}, {}
        if col:
            for i, v in enumerate(self.var[col]):
                if isinstance(v, str) and v:
                    self._by_id.setdefault(v.upper(), i)
                    self._id_of[i] = v.upper()

    def find_gene(self, query):
        """Index of a gene by its name in the file or its AGI id, any case."""
        q = str(query).strip().upper()
        i = self._by_name.get(q, self._by_id.get(q))
        if i is None:
            raise UnknownGene(f"{query.strip()} is not among this file's {len(self.genes):,} genes.")
        return i

    def gene(self, query):
        """Pseudobulk values and per-cell values for one gene."""
        j = self.find_gene(query)
        x = self.matrix.column(j)
        if self.lib is not None:
            x = np.log1p(x * (TARGET / self.lib))
        labelled = self.codes >= 0
        c, xl = self.codes[labelled], x[labelled]
        n = np.bincount(c, minlength=len(self.labels))
        # float64, population SD (ddof=0). The API's value_std was summed in
        # float32 over 500-gene chunks (see the module docstring), so it differs
        # by up to ~2e-4 for Mean_CTRL on 54k cells.
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = np.bincount(c, xl, minlength=len(self.labels)) / n
            sd = np.sqrt(np.bincount(c, (xl - mean[c]) ** 2, minlength=len(self.labels)) / n)
        name = self.genes[j]
        agi = self._id_of.get(j, "")
        out = GeneData(
            gene=name,
            display=f"{name}/{agi}" if agi and agi != name.upper() else name,
            mean={l: float(m) for l, m in zip(self.labels, mean)},
            sd={l: float(s) for l, s in zip(self.labels, sd)},
            n={l: int(k) for l, k in zip(self.labels, n)},
            values=x,
        )
        out.mean[CONTROL], out.sd[CONTROL], out.n[CONTROL] = float(x.mean()), float(x.std()), len(x)
        return out

    def umap_frame(self, g):
        """The sampled cells for the UMAP and violin, in the columns
        build_umap_div reads."""
        if self.umap is None:
            return None
        i = self.umap_cells
        lab = np.array(self.labels, dtype=object)
        df = pd.DataFrame({"UMAP_1": self.umap[i, 0], "UMAP_2": self.umap[i, 1],
                           "cell_type": np.where(self.codes[i] >= 0, lab[self.codes[i]], None),
                           "gene_expression": g.values[i]})
        return df.dropna()

    def first_expressed_gene(self):
        """The first gene, in file order, with any non-zero value."""
        if self.matrix.format == "memory":
            j = np.flatnonzero(np.diff(self.matrix.m.indptr))
            return self.genes[j[0]] if len(j) else self.genes[0]
        for j in range(len(self.genes)):
            if self.matrix.column(j).any():
                return self.genes[j]
        return self.genes[0]

    def summary(self):
        where = "loaded as CSC" if self.matrix.format == "memory" else "read from disk one gene at a time"
        lines = [f"{self.path.name}: {self.n_cells:,} cells x {len(self.genes):,} genes",
                 f"  matrix:    {self.matrix_reason}; {where}"]
        for k, (v, why) in self.verdicts.items():
            if k != self.matrix_key:
                lines.append(f"             also {k}: {v} ({why})")
        for k, d in getattr(self, "checks", {}).items():
            lines.append(f"             check against {k}: max |difference| = {d:.1e}")
        lines.append(f"  cell type: obs['{self.celltype}'], {len(self.labels)} labels")
        if self.gene_id_col:
            lines.append(f"  gene ids:  var['{self.gene_id_col}']")
        lines.append(f"  embedding: obsm['{self.embedding}'], {len(self.umap_cells):,} cells sampled "
                     f"(max {self.max_cells:,} per the API's rule)" if self.umap is not None
                     else f"  embedding: {self.embedding_note}")
        lines += [f"  {n}" for n in self.notes]
        return "\n".join(lines)

    def close(self):
        if self._file is not None:
            self._file.close()
