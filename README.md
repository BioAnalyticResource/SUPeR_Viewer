# SUPeR Viewer (sscRNA-seq UMAP/pseudospatial eFP Browser Viewer)

Preliminary SUPeR Viewer which accesses BAR API (runs local). If you need to preview your SVG/H5AD without BAR API access (localhost or BAR), [here](#previewing-your-own-h5ad-and-svg). 
For one gene in one single-cell dataset, `mini_app.py` shows a coloured eFP diagram, a UMAP of single cells and a violin panel. All data comes from the BAR API (`https://bar.utoronto.ca/api_dev`), so no h5ad files are needed.

## Previewing your own h5ad and SVG


This version only reads from the BAR API. To check a new h5ad and SVG without the API, use the original h5ad version, saved under the `steven-as-received` tag. It writes one static HTML page. It doesn't have the current UI which I updated,  so use it to check that your data and SVG line up, not as a preview of the live site.

1. Get the original version and its packages:

   ```bash
   git checkout steven-as-received
   python3.13 -m venv .venv-h5ad
   .venv-h5ad/bin/python -m pip install numpy pandas plotly anndata scipy
   ```

2. In `mini_app.py`, add your dataset under a new key (e.g. `my_dataset`) to:
   - `DATASETS`: `"label"`, `"h5ad"` (path to your file), `"svg"` (path to your SVG), `"umap_col"` (the obs column with UMAP labels) and `"opacity": 1.0`
   - `DATASET_COLUMNS`: the obs column with cell types, e.g. `{"CellType": "CellType"}`
   - `DATASET_TISSUES_AUTHORS`: a label for the dropdown
   - `DATASET_DEFAULT_GENES`: a gene that's in your file

3. Make sure the `<g>` ids under `samples` in your SVG match the h5ad cell-type names exactly. Steven's README (https://github.com/StevenQiaoUT/SUPeR_Viewer) explains the details.

4. Write the page and open it in a browser:

   ```bash
   .venv-h5ad/bin/python mini_app.py my_dataset AT3G55980 --output out.html
   ```

Run `git checkout main` to go back to the BAR API version.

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

- `mini_app.py`: the whole app, run as a CGI script on the server or locally with `--local`
- `svg_templates/`: the eFP diagrams, one per dataset
- `requirements.txt`: packages the server needs
- `requirements-dev.txt`: the same, plus Flask for `--local`
- `tests/fixtures/`: saved API responses

## Origin

This grew out of Steven Qiao's original viewer, [StevenQiaoUT/SUPeR_Viewer](https://github.com/StevenQiaoUT/SUPeR_Viewer). That version read h5ad files directly. Its [README](https://github.com/StevenQiaoUT/SUPeR_Viewer/blob/main/README.md) also covers how to prep the data and draw new SVG templates.
