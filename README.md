# SUPeR Viewer (sscRNA-seq UMAP/pseudospatial eFP Browser Viewer)

Preliminary SUPeR Viewer which accesses BAR API (runs local). To view your own h5ad and SVG without the BAR API, see [Previewing your own h5ad and SVG](#previewing-your-own-h5ad-and-svg).
For one gene in one single-cell dataset, `mini_app.py` shows a coloured eFP diagram, a UMAP of single cells and a violin panel. On the server and with `--local`, all data comes from the BAR API (`https://bar.utoronto.ca/api_dev`). With `--data`, it reads your own file instead.

## Previewing your own h5ad and SVG

Local mode serves the same page for your own data, on your own machine, with no BAR API, database or Docker. It needs Python 3.13 or newer. With [uv](https://docs.astral.sh/uv/), nothing else is needed: uv installs the packages listed at the top of `mini_app.py` the first time.

```bash
uv run mini_app.py --data my_data.h5ad --svg my_drawing.svg --celltype CellType
```

Without uv, use a virtual environment and `requirements-local.txt`, which pins the same packages:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements-local.txt
python mini_app.py --demo
```

On Windows, activate it with `.venv\Scripts\activate` instead of the `source` line. A conda environment works the same way: create one with Python 3.13, activate it, then run the same `pip install` and `python mini_app.py` lines.

This opens http://localhost:8080 with the gene box, eFP, UMAP and violin. Stop it with Ctrl+C. The data never leaves your computer, and the page works offline: it loads plotly.js from the copy installed with the plotly package.

- **Data.** `--data` is an `.h5ad`, or a folder exported from a Seurat `.rds` (see below). The matrix is chosen by its values: raw counts become ln(1 + CP10K) (library size from an obs column such as `nCount_RNA` or `total_counts` if there is one, else each cell's total), a matrix that is already ln(1 + CP10K) is used as it is, and a scaled or SCT matrix stops with a message. `--matrix X`, `--matrix layer:NAME` or `--matrix raw` overrides the choice.
- **Cell types.** `--celltype` names the obs column with the cell-type labels. Without it, the command lists the likely columns and stops. `--labels` lists the cell types in each likely column (or only in `--celltype`'s), with their cell counts and the SVG group id each needs to match by name; it reads only the cell table, so it needs no `--svg` and is quick on large files:

  ```bash
  uv run mini_app.py --data my_data.h5ad --labels
  ```
- **Matching the drawing.** Each cell-type `<g>` under the drawing's `samples` layer is coloured when its id is the label with every character other than a letter or digit turned into `_` (`Male meiocyte` → `Male_meiocyte`). Inkscape's renamed copies of the layer (`samples-6`, `samples-6-3`, …), made when a drawing with its own `samples` layer is imported or pasted, count as the samples layer. Matching is exact, including case. For other ids, pass svgcheck's mapping list (`--mapping FILE`, one `group, label` line per group; a group listed with several labels shows their mean) or an eFP XML (`--xml FILE`). Groups that match no label, and labels no group shows, are listed in the terminal and above the drawing.
- **Values.** Each shape shows the mean of ln(1 + CP10K) over all cells of its type, zeros included. Relative mode compares it with `Mean_CTRL`, the mean over every cell. The UMAP shows the same cell sample as the BAR API (at most `--max-cells`, default 10,000); the pseudobulk always uses every cell.

Other options: `--gene ID` (the gene shown first), `--markers ID,ID,…` (gene-box suggestions), `--title TEXT`, `--about FILE` (text for the "Citation and Experiment Information" popup), `--embedding KEY` (obsm key, default `X_umap`), `--gene-ids COLUMN` (var column with AGI ids when the gene names are symbols), `--port N` and `--no-browser`. `uv run mini_app.py --help` lists them all.

To send a preview back to a submitter, `--export DIR --genes ID,ID,...` writes instead of serving: one page per gene, an `index.html` linking them and one shared copy of `plotly.min.js`. The pages are the served page without the gene box. The folder opens from the file system with no server and no network, so it can be zipped and sent as it is:

```bash
uv run mini_app.py --demo --export flower_preview --genes AT1G04270,AT3G15510,AT1G17020
```

**Seurat RDS files.** Python can't read `.rds` files, so export the object once with `export_rds.R`, which comes with this repository. It needs R with the Seurat 5 package (it reads Seurat v3, v4 and v5 objects), and then you use the folder it writes:

```bash
Rscript export_rds.R my_object.rds my_object_export
uv run mini_app.py --data my_object_export --labels
```

Passing the `.rds` itself to `--data` stops with these two commands.

Save the options once and reuse them; flags on the command line override the file:

```bash
uv run mini_app.py --data my_data.h5ad --svg my_drawing.svg --celltype CellType --save-config my_data.yaml
uv run mini_app.py --config my_data.yaml
```

To try it, `--demo` shows the demo file that ships with the repository, `demo/at_flower_lee.h5ad` (19 MB): the Arabidopsis flower data of Lee et al. (2025), [Nature Plants](https://www.nature.com/articles/s41477-025-02072-z), with `svg_templates/lee_2025_at_flower.svg`:

```bash
uv run mini_app.py --demo
```

## Run it locally

You need Python 3.13+ and internet connection for BAR API access.

```bash
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements-dev.txt
.venv/bin/python mini_app.py --local
```

Then open http://127.0.0.1:8080. Stop the server with Ctrl+C.

To write one page to a file instead:

```bash
.venv/bin/python mini_app.py arabidopsis_nat AT3G55980 --output out.html
```

## Files

- `mini_app.py`: the whole app, run as a CGI script on the server, locally with `--local`, or on your own data with `--data`
- `local_data.py`: reads your h5ad or RDS export for `--data`
- `export_rds.R`: exports a Seurat `.rds` into a folder `--data` reads
- `svg_templates/`: the eFP diagrams, one per dataset
- `requirements.txt`: packages the server needs
- `requirements-dev.txt`: the same, plus Flask for `--local`
- `requirements-local.txt`: the same, plus everything local mode needs, for a venv or conda environment
- `tests/`: tests for local mode (`uv run --with-requirements requirements-local.txt --with pytest python -m pytest tests`)
- `tests/fixtures/`: saved API responses, and a six-gene subset of the flower h5ad
- `demo/at_flower_lee.h5ad`: the flower data for `--demo` (19 MB)

## Origin

This grew out of Steven Qiao's original viewer, [StevenQiaoUT/SUPeR_Viewer](https://github.com/StevenQiaoUT/SUPeR_Viewer). That version read h5ad files directly. Its [README](https://github.com/StevenQiaoUT/SUPeR_Viewer/blob/main/README.md) also covers how to prep the data and draw new SVG templates.
