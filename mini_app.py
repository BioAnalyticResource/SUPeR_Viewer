#!/home/dev/sc-eFP_Browser_venv/bin/python3
# /// script
# requires-python = ">=3.13"
# dependencies = [
#     # requirements.txt (the server's venv)
#     "numpy==2.4.2",
#     "pandas==2.3.3",
#     "plotly==6.6.0",
#     "requests==2.34.2",
#     # --local and --data (requirements-local.txt pins the same packages)
#     "flask==3.1.3",
#     # --data only (local_data.py)
#     "anndata==0.14.0",
#     "h5py==3.16.0",
#     "scipy==1.18.1",
#     "pyyaml==6.0.4",
# ]
# ///
"""
eFP Viewer — CGI Script
========================
Fetches pseudobulk and UMAP data from the BAR API, then produces a single HTML page containing:
  1. A colored eFP SVG (tissue expression browser)
  2. An interactive Plotly UMAP with cell-type dropdown

URL Parameters (minimal — dataset and column are chosen via in-page dropdowns):
    gene : Gene ID (e.g. AT3G05727)
    ds   : Dataset key — "arabidopsis_nat" or "rice" (default: arabidopsis_nat)
    col  : obs column key (default: label_majorXcondition)

All other parameters (file path, SVG template, umapcol, opacity)
are resolved server-side from the dataset key and are never exposed in the URL.

"""
import math
import sys
import os
import io
import json
import warnings
from xml.etree import ElementTree as ET
import re

warnings.filterwarnings("ignore", category=FutureWarning)

# ──────────────────────────────────────────────────────────────────────────────
# BAR_API — staging endpoints (api_dev)
# ──────────────────────────────────────────────────────────────────────────────

BAR_API_BASE = "https://bar.utoronto.ca/api_dev"

# Resolve SVG templates relative to this script's directory
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# Map dataset key → (expression database name, umap database name | None)
# Database names = SQL dump filenames without .sql
# Set umap db to None if no UMAP dump is loaded for that dataset yet.
API_DATABASE_MAP = {
    "arabidopsis_nat": ("arabidopsis_NIE_pseudobulk", "arabidopsis_NIE_umap"),
    "rice": ("rice_OW_pseudobulk", "rice_OW_umap"),
    "at_root_rs": (
        "arabidopsis_root_shahan_pseudobulk",
        "arabidopsis_root_shahan_umap",
    ),
    "at_seed_martin": (
        "arabidopsis_seed_martin_pseudobulk",
        "arabidopsis_seed_martin_umap",
    ),
    "at_flower_lee": (
        "arabidopsis_flower_lee_pseudobulk",
        "arabidopsis_flower_lee_umap",
    ),
    "at_silique_lee": (
        "arabidopsis_silique_lee_pseudobulk",
        "arabidopsis_silique_lee_umap",
    ),
    "at_stem_lee": ("arabidopsis_stem_lee_pseudobulk", "arabidopsis_stem_lee_umap"),
    "at_shoot_zhang": (
        "arabidopsis_shoot_zhang_pseudobulk",
        "arabidopsis_shoot_zhang_umap",
    ),
    "at_seed_0d_lee": (
        "arabidopsis_seed_0d_lee_pseudobulk",
        "arabidopsis_seed_0d_lee_umap",
    ),
    "at_rosette_21d_lee": (
        "arabidopsis_rosette_21d_lee_pseudobulk",
        "arabidopsis_rosette_21d_lee_umap",
    ),
    "at_rosette_30d_lee": (
        "arabidopsis_rosette_30d_lee_pseudobulk",
        "arabidopsis_rosette_30d_lee_umap",
    ),
    "at_seedling_3d_lee": (
        "arabidopsis_seedling_3d_lee_pseudobulk",
        "arabidopsis_seedling_3d_lee_umap",
    ),
    "at_seedling_6d_lee": (
        "arabidopsis_seedling_6d_lee_pseudobulk",
        "arabidopsis_seedling_6d_lee_umap",
    ),
    "at_seedling_12d_lee": (
        "arabidopsis_seedling_12d_lee_pseudobulk",
        "arabidopsis_seedling_12d_lee_umap",
    ),
}

# ──────────────────────────────────────────────────────────────────────────────
# Dataset registry — all server-side config lives here, never in the URL
# ──────────────────────────────────────────────────────────────────────────────

DATASETS = {
    "arabidopsis_nat": {
        "label": "Arabidopsis Drought (Illouz-Eliaz et al., 2025)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/arabidopsis_nat.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "illouz-eliaz_2025_at.svg"),
        "umap_col": "label_majorXcondition",
        "opacity": 1.0,
    },
    "rice": {
        "label": "Rice Drought-Salinity (Robertson et al., 2026)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/RiceOW.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "robertson_2026_rice.svg"),
        "umap_col": "CellAnnotation",
        "opacity": 1.0,
    },
    "at_root_rs": {
        "label": "Arabidopsis Root (Shahan et al., 2022)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_root_shahan.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "shahan_2022_at_root.svg"),
        "umap_col": "Celltype",
        "opacity": 1.0,
    },
    "at_seed_martin": {
        "label": "Arabidopsis Seed (Martin et al., 2026)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_seed_martin.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "martin_2026_at_seed.svg"),
        "umap_col": "level_2_annotation_timed",
        "opacity": 1.0,
    },
    "at_flower_lee": {
        "label": "Arabidopsis Flower (Lee et al., 2025)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_flower_lee.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "lee_2025_at_flower.svg"),
        "umap_col": "CellType",
        "opacity": 1.0,
    },
    "at_silique_lee": {
        "label": "Arabidopsis Silique (Lee et al., 2025)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_silique_lee.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "lee_2025_at_silique.svg"),
        "umap_col": "CellType",
        "opacity": 1.0,
    },
    "at_stem_lee": {
        "label": "Arabidopsis Stem (Lee et al., 2025)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_stem_lee.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "lee_2025_at_stem.svg"),
        "umap_col": "CellType",
        "opacity": 1.0,
    },
    "at_shoot_zhang": {
        "label": "Arabidopsis Shoot (Zhang et al., 2021)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_shoot_zhang.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "zhang_2021_at_shoot.svg"),
        "umap_col": "celltype_after",
        "opacity": 1.0,
    },
    "at_seed_0d_lee": {
        "label": "Arabidopsis Seed — 0 DAP (Lee et al., 2025)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_seed_0d_lee.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "lee_2025_at_seed_0d.svg"),
        "umap_col": "CellType",
        "opacity": 1.0,
    },
    "at_rosette_21d_lee": {
        "label": "Arabidopsis Rosette — 21 DAP (Lee et al., 2025)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_rosette_21d_lee.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "lee_2025_at_rosette_21d.svg"),
        "umap_col": "CellType",
        "opacity": 1.0,
    },
    "at_rosette_30d_lee": {
        "label": "Arabidopsis Rosette — 30 DAP (Lee et al., 2025)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_rosette_30d_lee.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "lee_2025_at_rosette_30d.svg"),
        "umap_col": "CellType",
        "opacity": 1.0,
    },
    "at_seedling_3d_lee": {
        "label": "Arabidopsis Seedling — 3 DAP (Lee et al., 2025)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_seedling_3d_lee.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "lee_2025_at_seedling_3d.svg"),
        "umap_col": "CellType",
        "opacity": 1.0,
    },
    "at_seedling_6d_lee": {
        "label": "Arabidopsis Seedling — 6 DAP (Lee et al., 2025)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_seedling_6d_lee.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "lee_2025_at_seedling_6d.svg"),
        "umap_col": "CellType",
        "opacity": 1.0,
    },
    "at_seedling_12d_lee": {
        "label": "Arabidopsis Seedling — 12 DAP (Lee et al., 2025)",
        "h5ad": "/mnt/home/sqiao/h5ad_files/at_seedling_12d_lee.h5ad",
        "svg": os.path.join(_SCRIPT_DIR, "svg_templates", "lee_2025_at_seedling_12d.svg"),
        "umap_col": "CellType",
        "opacity": 1.0,
    },
}

# Tissue -> its datasets, in the order the Tissue dropdown lists them.
DATASET_TISSUES = {
    "Arabidopsis Leaf": {
        "arabidopsis_nat": "Arabidopsis Drought (Illouz-Eliaz et al., 2025)"
    },
    "Arabidopsis Seed": {
        "at_seed_martin": "Arabidopsis Seed (Martin et al., 2026)",
        "at_seed_0d_lee": "Arabidopsis Seed — 0 DAP (Lee et al., 2025)",
    },
    "Arabidopsis Seedling": {
        "at_seedling_3d_lee": "Arabidopsis Seedling — 3 DAP (Lee et al., 2025)",
        "at_seedling_6d_lee": "Arabidopsis Seedling — 6 DAP (Lee et al., 2025)",
        "at_seedling_12d_lee": "Arabidopsis Seedling — 12 DAP (Lee et al., 2025)",
    },
    "Arabidopsis Root": {"at_root_rs": "Arabidopsis Root (Shahan et al., 2022)"},
    "Arabidopsis Silique": {
        "at_silique_lee": "Arabidopsis Silique (Lee et al., 2025)",
    },
    "Arabidopsis Flower": {"at_flower_lee": "Arabidopsis Flower (Lee et al., 2025)"},
    "Arabidopsis Stem": {
        "at_stem_lee": "Arabidopsis Stem (Lee et al., 2025)",
    },
    "Arabidopsis Rosette": {
        "at_rosette_21d_lee": "Arabidopsis Rosette — 21 DAP (Lee et al., 2025)",
        "at_rosette_30d_lee": "Arabidopsis Rosette — 30 DAP (Lee et al., 2025)",
    },
    "Arabidopsis Shoot": {"at_shoot_zhang": "Arabidopsis Shoot (Zhang et al., 2021)"},
    "Rice Leaf": {"rice": "Rice Drought-Salinity (Robertson et al., 2026)"},
}

# Column registry — per-dataset map of obs column key → display label.
DATASET_COLUMNS = {
    "arabidopsis_nat": {
        "label_majorXcondition": "label_majorXcondition",
    },
    "rice": {
        "CAxCondition": "CAxCondition",
    },
    "at_root_rs": {
        "TypexGenotype": "TypexGenotype",
    },
    "at_seed_martin": {
        "level_2_annotation_timed": "TypexTimepoint",
    },
    "at_flower_lee": {
        "CellType": "cell type",
    },
    "at_silique_lee": {
        "CellType": "cell type",
    },
    "at_stem_lee": {
        "CellType": "cell type",
    },
    "at_shoot_zhang": {
        "celltype_after": "cell type",
    },
    "at_seed_0d_lee": {
        "CellType": "cell type",
    },
    "at_rosette_21d_lee": {
        "CellType": "cell type",
    },
    "at_rosette_30d_lee": {
        "CellType": "cell type",
    },
    "at_seedling_3d_lee": {
        "CellType": "cell type",
    },
    "at_seedling_6d_lee": {
        "CellType": "cell type",
    },
    "at_seedling_12d_lee": {
        "CellType": "cell type",
    },
}

COLUMNS = {k: k for cols in DATASET_COLUMNS.values() for k in cols}

# Default gene shown in the Gene ID box when each dataset is selected from
# the dropdown. Keyed by DATASETS key (i.e. the same key used by ds-select).
DATASET_DEFAULT_GENES = {
    "arabidopsis_nat": "AT3G55980",  # Illouz-Eliaz — SZF1
    "rice": "Os10g0168500",  # Rice (Wilkins/Roberston)
    "at_root_rs": "AT1G79580",  # Shahan
    "at_seed_martin": "AT2G42840",  # Martin
    "at_flower_lee": "AT3G15510",  # Lee — flower
    "at_silique_lee": "AT3G24140",  # Lee — silique
    "at_stem_lee": "AT5G26000",  # Lee — stem
    "at_shoot_zhang": "AT1G14350",  # Zhang — shoot
    "at_seed_0d_lee": "AT1G01010",
    "at_rosette_21d_lee": "AT1G01010",
    "at_rosette_30d_lee": "AT1G01010",
    "at_seedling_3d_lee": "AT1G01010",
    "at_seedling_6d_lee": "AT1G01010",
    "at_seedling_12d_lee": "AT1G01010",
}

# Curated marker genes per dataset — shown as autocomplete suggestions
# when the user types in the Gene ID field.
DATASET_MARKER_GENES = {
    "arabidopsis_nat": [
        {"gene": "AT1G17840", "label": "AT1G17840 — epidermal"},
        {"gene": "AT1G22430", "label": "AT1G22430 — mesophylls"},
        {"gene": "AT1G74730", "label": "AT1G74730 — W0 condition"},
        {"gene": "AT1G35780", "label": "AT1G35780 — phloem cell"},
        {"gene": "AT3G04810", "label": "AT3G04810 — guard cell"},
    ],
    "rice": [
        {"gene": "Os01g0291500", "label": "Os01g0291500 — fibre"},
        {"gene": "Os01g0610400", "label": "Os01g0610400 — mestome sheath"},
        {"gene": "Os01g0711400", "label": "Os01g0711400 — mesophyll"},
        {"gene": "Os01g0878900", "label": "Os01g0878900 — epidermis"},
        {"gene": "Os02g0627100", "label": "Os02g0627100 — xylem parenchyma"},
    ],
    "at_root_rs": [
        {"gene": "AT1G20823", "label": "AT1G20823 — phloem"},
        {"gene": "AT1G20010", "label": "AT1G20010 — cortex"},
        {"gene": "AT1G26810", "label": "AT1G26810 — metaxylem"},
        {"gene": "AT1G77690", "label": "AT1G77690 — procambium"},
    ],
    "at_seed_martin": [
        {"gene": "AT1G03860", "label": "AT1G03860 — endosperm"},
        {"gene": "AT1G15930", "label": "AT1G15930 — embryo"},
        {"gene": "AT1G12080", "label": "AT1G12080 — 7DAP MCE and PEN"},
        {"gene": "AT1G14350", "label": "AT1G14350 — seed coat"},
        {"gene": "AT1G15500", "label": "AT1G15500 — 5DAP embryo"},
    ],
    "at_flower_lee": [
        {"gene": "AT1G04270", "label": "AT1G04270 — epidermal"},
        {"gene": "AT1G17020", "label": "AT1G17020 — anther and pollen"},
        {"gene": "AT1G19950", "label": "AT1G19950 — male meiocyte"},
        {"gene": "AT1G15740", "label": "AT1G15740 — ovule"},
    ],
    "at_silique_lee": [
        {"gene": "AT1G51035", "label": "AT1G51035 — mature silique"},
        {"gene": "AT4G38420", "label": "AT4G38420 — young silique"},
        {"gene": "AT2G14690", "label": "AT2G14690 — seed"},
    ],
    "at_stem_lee": [
        {"gene": "AT5G41315", "label": "AT5G41315 — epidermis"},
        {"gene": "AT2G37260", "label": "AT2G37260 — guard"},
        {"gene": "AT1G07640", "label": "AT1G07640 — trichome"},
    ],
    "at_shoot_zhang": [
        {"gene": "AT1G11840", "label": "AT1G11840 — shoot apical meristem"},
        {"gene": "AT1G01090", "label": "AT1G01090 — mesophyll"},
        {"gene": "AT5G53210", "label": "AT5G53210 — meristemoid and pavement"},
        {"gene": "AT2G25810", "label": "AT2G25810 — guard cells"},
        {"gene": "AT1G12880", "label": "AT1G12880 — companion cells"},
    ],
}

DEFAULT_DATASET = "arabidopsis_nat"
DEFAULT_GENE = "AT3G55980"
DEFAULT_COLUMN = "label_majorXcondition"

# Gene ID patterns, checked before any API call. re.ASCII keeps \d and the
# case-insensitive letters to plain ASCII.
_AGI_RE = re.compile(r"^AT[1-5CM]G\d{5}$", re.IGNORECASE | re.ASCII)
_RICE_RE = re.compile(r"^Os\d{2}g\d{7}$", re.IGNORECASE | re.ASCII)


def _check_gene(ds_key, gene):
    """Return the gene ID to query for ds_key (AGIs upper-cased), or None
    if it doesn't fit the dataset's pattern."""
    gene = gene.strip()
    if ds_key == "rice":
        return gene if _RICE_RE.fullmatch(gene) else None
    return gene.upper() if _AGI_RE.fullmatch(gene) else None


def _gene_hint(ds_key):
    example = "Os10g0168500" if ds_key == "rice" else "AT1G01010"
    return f"Gene ID must look like {example}"


def message_page(ds_key, col_key, msg, gene_id=""):
    """The normal page, header and search form included, with a message where
    the eFP would be. msg is always one of this script's own strings, and
    gene_id is only ever a validated ID, never raw user input."""
    body = f"<p>{msg}</p>"
    if msg != _UNAVAILABLE_MESSAGE:
        default = DATASET_DEFAULT_GENES.get(ds_key, DEFAULT_GENE)
        body += (
            "<p>Try another gene, or view this dataset's default gene, "
            f'<a href="?ds={ds_key}&amp;gene={default}">{default}</a>.</p>'
        )
    return build_html("", None, gene_id, ds_key, col_key, message=body)

_SEED_SKIP_IDS = {
    "3DAP unlabeled",
    "5DAP unlabeled",
    "7DAP unlabeled",
    "3DAP L1",
    "3DAP L2L",
    "3DAP L2R",
    "5DAP L1",
    "5DAP L2L",
    "5DAP L2R",
    "7DAP L1",
    "7DAP L2L",
    "7DAP L2R",
    "3DAP-unlabeled",
    "5DAP-unlabeled",
    "7DAP-unlabeled",
    "3DAP",
    "5DAP",
    "7DAP",
    "top_bar",
    "layer1",
}
# SVG ids may now be space- or underscore-joined depending on when the
# template was exported/edited; match either spelling against the skip set.
_SEED_SKIP_IDS |= {s.replace(" ", "_") for s in _SEED_SKIP_IDS}

# The pseudobulk DB reports fine-grained seed-compartment codes for every
# timepoint (e.g. "3DAP MCE", "3DAP CZE", "3DAP ii1"). The 5DAP/7DAP SVG
# panels were drawn using those exact codes as group ids, so they match the
# DB directly. The 3DAP panel, however, was drawn with only five coarse
# shapes (Endosperm / Embryo / Seed coat / Funiculus / Ovule) — there is no
# "3DAP Endosperm" row in the DB, only its constituent fine compartments.
# This maps each fine 3DAP DB code to the coarse SVG group id that
# represents it, so color_svg can average the fine values into the shape
# that's actually drawn.
# ASSUMPTION — confirm against the real annotation scheme:
#   MCE/PEN/CZE  = micropylar / peripheral / chalazal endosperm -> Endosperm
#   ii1/ii1'/ii2/oi1/oi2/CZSC/CPT = inner/outer integument, chalazal
#     seed-coat & proliferating tissue -> Seed coat
_SEED_3DAP_COMPARTMENT_TO_GROUP = {
    "3DAP EMB": "3DAP_Embryo",
    "3DAP FUN": "3DAP_Funiculus",
    "3DAP OVL": "3DAP_Ovule",
    "3DAP MCE": "3DAP_Endosperm",
    "3DAP PEN": "3DAP_Endosperm",
    "3DAP CZE": "3DAP_Endosperm",
    "3DAP ii1": "3DAP_Seed_coat",
    "3DAP ii1'": "3DAP_Seed_coat",
    "3DAP ii2": "3DAP_Seed_coat",
    "3DAP oi1": "3DAP_Seed_coat",
    "3DAP oi2": "3DAP_Seed_coat",
    "3DAP CZSC": "3DAP_Seed_coat",
    "3DAP CPT": "3DAP_Seed_coat",
}


def _aggregate_seed_3dap_groups(expression_dict):
    """Average the fine 3DAP compartment codes from the pseudobulk DB into
    the coarse SVG group ids the 3DAP panel actually draws. The original
    fine-grained keys are left in place (harmless — they just don't match
    any SVG id), only the coarse group keys are added/overwritten."""
    buckets = {}
    for db_key, group_id in _SEED_3DAP_COMPARTMENT_TO_GROUP.items():
        if db_key in expression_dict:
            buckets.setdefault(group_id, []).append(expression_dict[db_key])
    for group_id, vals in buckets.items():
        expression_dict[group_id] = sum(vals) / len(vals)
    return expression_dict


# Reverse of _SEED_3DAP_COMPARTMENT_TO_GROUP: coarse SVG group id -> the fine
# compartment codes it aggregates. Needed for the SVG-hover-highlights-UMAP
# feature — the per-cell UMAP data keeps the fine codes (e.g. "3DAP MCE"),
# so hovering a coarse 3DAP shape like "3DAP Endosperm" has to highlight
# every one of its constituent codes' points, not the (nonexistent) coarse
# label itself.
_SEED_3DAP_GROUP_TO_COMPARTMENTS = {}
for _db_key, _group_id in _SEED_3DAP_COMPARTMENT_TO_GROUP.items():
    _SEED_3DAP_GROUP_TO_COMPARTMENTS.setdefault(_group_id, []).append(_db_key)
del _db_key, _group_id

_VASCULAR_CIRCLE_ID = {
    "D0": "D0_vascular_circle",
    "R15": "R15_vascular_circle",
    "W0": "W0_vascular_circle",
    "W15": "W15_vascular_circle",
}

# NIE's pseudobulk has one row per condition ("D0_Mesophyll", ...) while its
# UMAP labels are the cell type alone. The UMAP dropdown lists the conditions
# in this order, the eFP panels' left-to-right order.
_NAT_CONDITIONS = ("D0", "R15", "W0", "W15")

_ROOT_GENOTYPE_PREFIXES = ("shr2_", "scr4_", "col0_")
_ROOT_POSITION_PREFIXES = ("top_", "side_", "tip_")
_ROOT_SUFFIX_LABELS = {
    "endodermis": "Root endodermis",
    "columella": "Collumella root cap",
    "lateral_root_cap": "Lateral root cap",
    "phloem": "Phloem",
    "procambium": "Root procambium",
    "cortex": "Root cortex",
    "xpp_circle": "Xylem pole pericycle",
    "proto_circle": "Protoxylem",
    "ppp_circle": "Phloem pole pericycle",
    "meta_circle": "Metaxylem",
    "xylem": "Xylem (combined)",
}

# Root shapes coloured with the average of several cell types link to every
# one of their UMAP labels (pipe-separated), like natanella's combined Phloem.
_ROOT_COMBINED_LABELS = {
    "Xylem (combined)": ("Protoxylem", "Metaxylem"),
}

# Aliases for the "well-watered" / control condition across rice obs
# spellings. The SVG panel header text is always literally "Well Watered"
# (group id "Well.Watered"), but the underlying obs `Condition` value can be
# spelled differently depending on how the dataset was exported (e.g. "WW",
# "Control", "CK", "Mock"). Direct normalised-string matching against the
# SVG label fails whenever the obs value doesn't textually resemble "well
# watered", which is exactly what was happening here — every other panel
# (Mild Drought, Moderate Drought, Mild/Moderate Salinity) coincidentally
# matched the obs spelling, but the well-watered control did not, so its
# `cond_val` resolved to None and the whole panel was skipped (left
# uncoloured/outline-only).
_RICE_CONTROL_ALIASES = {
    "well watered",
    "wellwatered",
    "control",
    "ck",
    "ww",
    "mock",
    "untreated",
}


def _resolve_rice_control(norm_to_cond):
    """
    Resolve the obs Condition value that represents the well-watered
    control. Tries the literal 'well watered' spelling first (handles the
    common case directly), then falls back to scanning all obs condition
    values for one whose normalised form matches a known control alias.
    Returns None if nothing matches.
    """
    direct = norm_to_cond.get("well watered")
    if direct is not None:
        return direct
    for norm_val, actual in norm_to_cond.items():
        if norm_val in _RICE_CONTROL_ALIASES:
            return actual
    return None


def root_celltype_label(svg_id):
    """
    Strip the genotype and position prefixes off a Shahan-root SVG id to
    recover a human-readable cell-type label usable for highlighting
    (e.g. 'shr2_top_endodermis' -> 'Root endodermis').
    """
    rest = svg_id
    for pre in _ROOT_GENOTYPE_PREFIXES:
        if rest.startswith(pre):
            rest = rest[len(pre):]
            break
    for pre in _ROOT_POSITION_PREFIXES:
        if rest.startswith(pre):
            rest = rest[len(pre):]
            break
    return _ROOT_SUFFIX_LABELS.get(rest, rest.replace("_", " ").title())


def root_umap_label(svg_id):
    """
    The {genotype}_{cell type} pseudobulk row, which is also the UMAP label,
    that a Shahan-root SVG id belongs to (e.g. 'shr2_top_endodermis' ->
    'shr2_Root endodermis'). Combined shapes get one label per cell type,
    pipe-separated ('shr2_top_xylem' -> 'shr2_Protoxylem|shr2_Metaxylem').
    """
    genotype = next(
        (pre for pre in _ROOT_GENOTYPE_PREFIXES if svg_id.startswith(pre)), ""
    )
    label = root_celltype_label(svg_id)
    return "|".join(genotype + ct for ct in _ROOT_COMBINED_LABELS.get(label, (label,)))


def seed_celltype_label(svg_id):
    """Strip the DAP timepoint prefix off a Martin-seed SVG id."""
    for tp in ("3DAP_", "5DAP_", "7DAP_"):
        if svg_id.startswith(tp):
            return svg_id[len(tp):]
    return svg_id


def _add_underscore_id_aliases(*expr_dicts):
    """
    SVG <g>/shape ids in these templates are now underscore-joined (spaces
    were replaced with underscores directly in the SVG), but expression_dict
    (and std_dict) keys come straight from the h5ad obs cell-type labels,
    which may still contain literal spaces (e.g. "Guard Cell", "Phloem
    Parenchyma"). Any code that looks a cell type up by matching
    `el.get('id')` directly against these dicts would silently stop
    matching for every label containing a space.

    Add an alias entry (spaces -> underscores) for every such key in every
    dict passed in, mapping to the same value, without touching or
    overwriting any existing key. This keeps id-based lookups working
    regardless of whether a given SVG template's ids use spaces or
    underscores. Pass expression_dict and std_dict together so both stay
    in sync.
    """
    for d in expr_dicts:
        for k, v in list(d.items()):
            if " " in k:
                d.setdefault(k.replace(" ", "_"), v)
    return expr_dicts[0] if len(expr_dicts) == 1 else expr_dicts


# ──────────────────────────────────────────────────────────────────────────────
# Color utilities
# ──────────────────────────────────────────────────────────────────────────────


# Relative mode works on differences of mean ln(1 + CP10K): natural-log fold
# changes. Legends and tooltips show them as log2 fold changes (divided by
# ln 2); the colours are unaffected.
_LN2 = math.log(2)


def expression_to_color(value, max_val, scheme="yellow_to_red", ratio=None):
    if scheme == "yellow_to_red":
        minColor = {"red": 255, "green": 255, "blue": 0}
        maxColor = {"red": 255, "green": 0, "blue": 0}
    elif scheme == "yellow_to_blue":
        minColor = {"red": 255, "green": 255, "blue": 0}
        maxColor = {"red": 0, "green": 0, "blue": 255}
    else:  # blue_to_yellow (kept for back-compat)
        minColor = {"red": 0, "green": 0, "blue": 255}
        maxColor = {"red": 255, "green": 255, "blue": 0}

    if ratio is None:
        ratio = min(value / max_val, 1.0) if max_val > 0 else 0

    if not (0 <= ratio <= 1):
        return "#ffffff"

    red = minColor["red"] + round((maxColor["red"] - minColor["red"]) * ratio)
    green = minColor["green"] + round((maxColor["green"] - minColor["green"]) * ratio)
    blue = minColor["blue"] + round((maxColor["blue"] - minColor["blue"]) * ratio)
    return f"#{red:02x}{green:02x}{blue:02x}"


def expression_to_color_relative(value, control_val, log2_max):
    """
    Diverging color scale centered on the control condition.
      log2 ratio > 0  →  yellow → red   (upregulated vs control)
      log2 ratio = 0  →  yellow          (same as control)
      log2 ratio < 0  →  yellow → blue  (downregulated vs control)
    norm is clamped to [0, 1] using log2_max as the symmetric ceiling.

    Special cases:
      value is None or control_val is None → white (no data)
      control_val == 0 and value == 0      → yellow (neither expressed)
      control_val == 0 and value > 0       → full red (expressed only in sample)
      value == 0 and control_val > 0       → full blue (expressed only in control)
    """
    if value is None or control_val is None:
        return "#ffffff"
    if control_val == 0 and value == 0:
        # Neither condition has expression — show yellow (no change / none)
        return expression_to_color(0.0, 1.0, scheme="yellow_to_red", ratio=0.0)
    if control_val == 0 and value > 0:
        # Gene expressed in sample but absent in control → maximum upregulation
        return expression_to_color(1.0, 1.0, scheme="yellow_to_red", ratio=1.0)
    if value == 0:
        # Gene expressed in control but absent in sample → maximum downregulation
        return expression_to_color(1.0, 1.0, scheme="yellow_to_blue", ratio=1.0)
    try:
        log2_ratio = (
                value - control_val
        )  # already log-normalized: difference = fold change
    except (ValueError, ZeroDivisionError):
        return "#ffffff"

    clamped = max(-log2_max, min(log2_max, log2_ratio))
    norm = abs(clamped) / log2_max  # 0 = no change, 1 = max deviation

    if clamped >= 0:
        return expression_to_color(norm, 1.0, scheme="yellow_to_red", ratio=norm)
    else:
        return expression_to_color(norm, 1.0, scheme="yellow_to_blue", ratio=norm)


# ──────────────────────────────────────────────────────────────────────────────
# SVG legend + title
# ──────────────────────────────────────────────────────────────────────────────


def _format_tick_value(val, colour_ceiling, small_threshold=0.1):
    """
    Format one legend tick value.

    When colour_ceiling (the scale's max) sits at the hundredths place or
    smaller — e.g. 0.03 — two fixed decimals collapse most of the 10 tick
    steps down to indistinguishable values like "0.01", "0.00", "0.00" and
    the scale becomes unreadable. Switch to scientific notation in that
    case; otherwise keep the normal two-decimal display.
    """
    if colour_ceiling and abs(colour_ceiling) < small_threshold:
        if val == 0:
            return "0"
        return f"{val:.2e}"
    return f"{val:.2f}"


def add_legend(root, gene_name, colour_ceiling, n_boxes=10):
    SVG_NS = "http://www.w3.org/2000/svg"
    box_w = 24
    box_h = 20
    tick_gap = 6
    font_size = 10
    header_fs = 11
    left_pad = 10
    tick_label_w = 40
    right_pad = 20
    legend_width = left_pad + box_w + tick_gap + tick_label_w + right_pad

    for attr in ["width", "viewBox"]:
        val = root.get(attr, "")
        if not val:
            continue
        try:
            if attr == "width":
                num = float("".join(c for c in val if c.isdigit() or c == "."))
                unit = "".join(c for c in val if c.isalpha())
                root.set(attr, f"{num + legend_width}{unit}")
            else:
                parts = val.split()
                parts[2] = str(float(parts[2]) + legend_width)
                root.set(attr, " ".join(parts))
        except (ValueError, IndexError):
            pass

    existing = [c for c in list(root) if c.get("id") != "expression_legend"]
    for child in existing:
        root.remove(child)

    shift_g = ET.Element(f"{{{SVG_NS}}}g")
    shift_g.set("transform", f"translate({legend_width}, 0)")
    for child in existing:
        shift_g.append(child)
    root.append(shift_g)

    x0 = left_pad
    try:
        h_attr = root.get("height", "")
        canvas_h = float("".join(c for c in h_attr if c.isdigit() or c == "."))
    except ValueError:
        canvas_h = 600

    header_h = 3 * (header_fs + 4)
    legend_h = header_h + n_boxes * box_h + font_size + 6
    y0 = canvas_h - legend_h - 10

    g = ET.Element(f"{{{SVG_NS}}}g")
    g.set("id", "expression_legend")

    def txt(x, y, text, fs=font_size, anchor="start", weight="normal", style=""):
        el = ET.Element(f"{{{SVG_NS}}}text")
        el.set("x", str(x))
        el.set("y", str(y))
        el.set("font-family", "Arial, sans-serif")
        el.set("font-size", str(fs))
        el.set("font-weight", weight)
        el.set("text-anchor", anchor)
        el.set("dominant-baseline", "auto")
        el.set("fill", "#222222")
        if style:
            el.set("font-style", style)
        el.text = text
        return el

    hy = y0 + header_fs
    g.append(txt(x0, hy, gene_name, fs=header_fs, weight="bold", style="italic"))
    hy += header_fs + 4
    g.append(txt(x0, hy, "Single Cell Max"))
    hy += font_size + 4
    g.append(txt(x0, hy, "Log-normalized"))

    boxes_y0 = y0 + header_h

    for i in range(n_boxes):
        ratio_mid = 1.0 - (i + 0.5) / n_boxes
        color = expression_to_color(
            ratio_mid * colour_ceiling, colour_ceiling, "yellow_to_red"
        )
        by = boxes_y0 + i * box_h
        rect = ET.Element(f"{{{SVG_NS}}}rect")
        rect.set("x", str(x0))
        rect.set("y", str(by))
        rect.set("width", str(box_w))
        rect.set("height", str(box_h))
        rect.set("fill", color)
        rect.set("stroke", "#888888")
        rect.set("stroke-width", "0.5")
        g.append(rect)

        ratio_top = 1.0 - i / n_boxes
        tick_val = ratio_top * colour_ceiling
        g.append(
            txt(
                x0 + box_w + tick_gap,
                by + 4,
                _format_tick_value(tick_val, colour_ceiling),
                fs=font_size - 1,
            )
        )

    g.append(
        txt(
            x0 + box_w + tick_gap,
            boxes_y0 + n_boxes * box_h + 4,
            _format_tick_value(0.0, colour_ceiling),
            fs=font_size - 1,
        )
    )
    root.append(g)


def add_relative_legend(root, gene_name, log2_max, n_boxes=10):
    """Diverging legend for relative (log2 ratio) mode: red=up, yellow=no change, blue=down."""
    SVG_NS = "http://www.w3.org/2000/svg"
    box_w = 24
    box_h = 20
    tick_gap = 6
    font_size = 10
    header_fs = 11
    left_pad = 10
    tick_label_w = 50
    right_pad = 20
    legend_width = left_pad + box_w + tick_gap + tick_label_w + right_pad

    for attr in ["width", "viewBox"]:
        val = root.get(attr, "")
        if not val:
            continue
        try:
            if attr == "width":
                num = float("".join(c for c in val if c.isdigit() or c == "."))
                unit = "".join(c for c in val if c.isalpha())
                root.set(attr, f"{num + legend_width}{unit}")
            else:
                parts = val.split()
                parts[2] = str(float(parts[2]) + legend_width)
                root.set(attr, " ".join(parts))
        except (ValueError, IndexError):
            pass

    existing = [c for c in list(root) if c.get("id") != "expression_legend"]
    for child in existing:
        root.remove(child)

    shift_g = ET.Element(f"{{{SVG_NS}}}g")
    shift_g.set("transform", f"translate({legend_width}, 0)")
    for child in existing:
        shift_g.append(child)
    root.append(shift_g)

    x0 = left_pad
    try:
        canvas_h = float(
            "".join(c for c in root.get("height", "") if c.isdigit() or c == ".")
        )
    except ValueError:
        canvas_h = 600

    # Auto-scale n_boxes so the legend uses at most 60% of the canvas height.
    # Each box is box_h px; header is ~3*(header_fs+4) px; 2*n_boxes total boxes.
    if n_boxes is None:
        header_h_est = 3 * (header_fs + 4)
        max_legend_h = canvas_h * 0.6
        n_boxes = max(3, min(10, int((max_legend_h - header_h_est) // (box_h * 2))))

    total_boxes = n_boxes * 2  # positive half + negative half
    header_h = 3 * (header_fs + 4)
    legend_h = header_h + total_boxes * box_h + font_size + 6
    y0 = canvas_h - legend_h - 10

    g = ET.Element(f"{{{SVG_NS}}}g")
    g.set("id", "expression_legend")

    def txt(x, y, text, fs=font_size, anchor="start", weight="normal", style=""):
        el = ET.Element(f"{{{SVG_NS}}}text")
        el.set("x", str(x))
        el.set("y", str(y))
        el.set("font-family", "Arial, sans-serif")
        el.set("font-size", str(fs))
        el.set("font-weight", weight)
        el.set("text-anchor", anchor)
        el.set("dominant-baseline", "auto")
        el.set("fill", "#222222")
        if style:
            el.set("font-style", style)
        el.text = text
        return el

    hy = y0 + header_fs
    g.append(txt(x0, hy, gene_name, fs=header_fs, weight="bold", style="italic"))
    hy += header_fs + 4
    g.append(txt(x0, hy, "vs WW Control" if True else "vs W0 Control"))
    hy += font_size + 4
    g.append(txt(x0, hy, "Log\u2082 Ratio"))

    boxes_y0 = y0 + header_h

    # Draw top-to-bottom: i=0 is most positive (red), i=total_boxes-1 is most negative (blue)
    for i in range(total_boxes):
        if i < n_boxes:
            norm = 1.0 - i / n_boxes  # 1.0 → 0.0  (red → yellow)
            color = expression_to_color(norm, 1.0, scheme="yellow_to_red", ratio=norm)
        else:
            norm = (i - n_boxes) / n_boxes  # 0.0 → 1.0  (yellow → blue)
            color = expression_to_color(norm, 1.0, scheme="yellow_to_blue", ratio=norm)

        by = boxes_y0 + i * box_h
        rect = ET.Element(f"{{{SVG_NS}}}rect")
        rect.set("x", str(x0))
        rect.set("y", str(by))
        rect.set("width", str(box_w))
        rect.set("height", str(box_h))
        rect.set("fill", color)
        rect.set("stroke", "#888888")
        rect.set("stroke-width", "0.5")
        g.append(rect)

        if i == 0:
            g.append(
                txt(x0 + box_w + tick_gap, by + 4, f"+{log2_max:.2f}", fs=font_size - 1)
            )
        elif i == n_boxes:
            g.append(txt(x0 + box_w + tick_gap, by + 4, "0.00", fs=font_size - 1))
        elif i == total_boxes - 1:
            g.append(
                txt(
                    x0 + box_w + tick_gap,
                    by + box_h,
                    f"-{log2_max:.2f}",
                    fs=font_size - 1,
                )
            )

    root.append(g)


def add_relative_legend_labeled(root, gene_name, log2_max, control_label, n_boxes=None):
    """
    Wrapper around add_relative_legend that patches the legend subtitle
    to show the correct control label (e.g. 'vs W0 Control', 'vs WW Control',
    'vs Col-0 Control') before delegating to the shared drawing routine.
    We rebuild the legend inline here so the label is correct.
    """
    SVG_NS = "http://www.w3.org/2000/svg"
    box_w = 24
    box_h = 20
    tick_gap = 6
    font_size = 10
    header_fs = 11
    left_pad = 10
    tick_label_w = 50
    right_pad = 20
    legend_width = left_pad + box_w + tick_gap + tick_label_w + right_pad

    for attr in ["width", "viewBox"]:
        val = root.get(attr, "")
        if not val:
            continue
        try:
            if attr == "width":
                num = float("".join(c for c in val if c.isdigit() or c == "."))
                unit = "".join(c for c in val if c.isalpha())
                root.set(attr, f"{num + legend_width}{unit}")
            else:
                parts = val.split()
                parts[2] = str(float(parts[2]) + legend_width)
                root.set(attr, " ".join(parts))
        except (ValueError, IndexError):
            pass

    existing = [c for c in list(root) if c.get("id") != "expression_legend"]
    for child in existing:
        root.remove(child)

    shift_g = ET.Element(f"{{{SVG_NS}}}g")
    shift_g.set("transform", f"translate({legend_width}, 0)")
    for child in existing:
        shift_g.append(child)
    root.append(shift_g)

    x0 = left_pad
    try:
        canvas_h = float(
            "".join(c for c in root.get("height", "") if c.isdigit() or c == ".")
        )
    except ValueError:
        canvas_h = 600

    # Auto-scale n_boxes so the legend uses at most 60% of the canvas height.
    # Each box is box_h px; header is ~3*(header_fs+4) px; 2*n_boxes total boxes.
    if n_boxes is None:
        header_h_est = 3 * (header_fs + 4)
        max_legend_h = canvas_h * 0.6
        n_boxes = max(3, min(10, int((max_legend_h - header_h_est) // (box_h * 2))))

    total_boxes = n_boxes * 2
    header_h = 3 * (header_fs + 4)
    legend_h = header_h + total_boxes * box_h + font_size + 6
    y0 = canvas_h - legend_h - 10

    g = ET.Element(f"{{{SVG_NS}}}g")
    g.set("id", "expression_legend")

    def txt(x, y, text, fs=font_size, anchor="start", weight="normal", style=""):
        el = ET.Element(f"{{{SVG_NS}}}text")
        el.set("x", str(x))
        el.set("y", str(y))
        el.set("font-family", "Arial, sans-serif")
        el.set("font-size", str(fs))
        el.set("font-weight", weight)
        el.set("text-anchor", anchor)
        el.set("dominant-baseline", "auto")
        el.set("fill", "#222222")
        if style:
            el.set("font-style", style)
        el.text = text
        return el

    hy = y0 + header_fs
    g.append(txt(x0, hy, gene_name, fs=header_fs, weight="bold", style="italic"))
    hy += header_fs + 4
    g.append(txt(x0, hy, f"vs {control_label} Control"))
    hy += font_size + 4
    g.append(txt(x0, hy, "log\u2082 fold change"))

    boxes_y0 = y0 + header_h

    for i in range(total_boxes):
        if i < n_boxes:
            norm = 1.0 - i / n_boxes
            color = expression_to_color(norm, 1.0, scheme="yellow_to_red", ratio=norm)
        else:
            norm = (i - n_boxes) / n_boxes
            color = expression_to_color(norm, 1.0, scheme="yellow_to_blue", ratio=norm)

        by = boxes_y0 + i * box_h
        rect = ET.Element(f"{{{SVG_NS}}}rect")
        rect.set("x", str(x0))
        rect.set("y", str(by))
        rect.set("width", str(box_w))
        rect.set("height", str(box_h))
        rect.set("fill", color)
        rect.set("stroke", "#888888")
        rect.set("stroke-width", "0.5")
        g.append(rect)

        if i == 0:
            g.append(
                txt(x0 + box_w + tick_gap, by + 4, f"+{log2_max / _LN2:.2f}", fs=font_size - 1)
            )
        elif i == n_boxes:
            g.append(txt(x0 + box_w + tick_gap, by + 4, "0.00", fs=font_size - 1))
        elif i == total_boxes - 1:
            g.append(
                txt(
                    x0 + box_w + tick_gap,
                    by + box_h,
                    f"-{log2_max / _LN2:.2f}",
                    fs=font_size - 1,
                )
            )

    root.append(g)


def add_gene_title(root, gene_name, font_size=18, padding_bottom=10):
    SVG_NS = "http://www.w3.org/2000/svg"
    offset_y = font_size + padding_bottom

    existing = root.find(f"{{{SVG_NS}}}title")
    if existing is not None:
        root.remove(existing)

    t = ET.Element(f"{{{SVG_NS}}}title")
    t.text = gene_name
    root.insert(0, t)

    for attr in ["height", "viewBox"]:
        val = root.get(attr, "")
        if not val:
            continue
        try:
            if attr == "height":
                num = (
                        float("".join(c for c in val if c.isdigit() or c == ".")) + offset_y
                )
                unit = "".join(c for c in val if c.isalpha())
                root.set(attr, f"{num}{unit}")
            else:
                parts = val.split()
                parts[3] = str(float(parts[3]) + offset_y)
                root.set(attr, " ".join(parts))
        except (ValueError, IndexError):
            pass

    children = [c for c in list(root) if c is not t]
    for c in children:
        root.remove(c)

    wrap = ET.Element(f"{{{SVG_NS}}}g")
    wrap.set("transform", f"translate(0, {offset_y})")
    for c in children:
        wrap.append(c)
    root.append(wrap)

    try:
        cx = (
                float("".join(c for c in root.get("width", "") if c.isdigit() or c == "."))
                / 2
        )
    except ValueError:
        cx = 300

    tx = ET.Element(f"{{{SVG_NS}}}text")
    tx.set("x", str(cx))
    tx.set("y", str(font_size))
    tx.set("text-anchor", "middle")
    tx.set("font-family", "Arial, sans-serif")
    tx.set("font-size", str(font_size))
    tx.set("font-weight", "bold")
    tx.set("fill", "#222222")
    tx.text = gene_name
    root.insert(1, tx)


# ──────────────────────────────────────────────────────────────────────────────
# SVG coloring
# ──────────────────────────────────────────────────────────────────────────────


def add_mean_ctrl_circle(root, gene_name, median_ctrl, radius=40):
    """
    Appends a reference circle to the SVG for the Mean_CTRL-as-control relative
    view. The circle is always yellow — it IS the control (log2 ratio = 0).
    Expands the canvas downward to make room so the circle never overlaps content.
    Placed centred horizontally in the new bottom strip.
    """
    SVG_NS = "http://www.w3.org/2000/svg"
    font_size = 11
    n_label_lines = 2
    pad = 16
    strip_h = radius * 2 + pad * 2 + (font_size + 4) * n_label_lines

    try:
        w = float("".join(c for c in root.get("width", "") if c.isdigit() or c == "."))
    except ValueError:
        w = 600
    try:
        h = float("".join(c for c in root.get("height", "") if c.isdigit() or c == "."))
    except ValueError:
        h = 600

    # Expand canvas height to make room below existing content
    new_h = h + strip_h
    for attr in ["height", "viewBox"]:
        val = root.get(attr, "")
        if not val:
            continue
        try:
            if attr == "height":
                unit = "".join(c for c in val if c.isalpha())
                root.set(attr, f"{new_h}{unit}")
            else:
                parts = val.split()
                parts[3] = str(float(parts[3]) + strip_h)
                root.set(attr, " ".join(parts))
        except (ValueError, IndexError):
            pass

    # Centre the circle horizontally in the full (legend-expanded) canvas width
    cx = w / 2
    cy = h + pad + radius

    color = expression_to_color(0.0, 1.0, "yellow_to_red", ratio=0.0)

    g = ET.Element(f"{{{SVG_NS}}}g")
    g.set("id", "mean_ctrl_summary_circle")

    circle = ET.Element(f"{{{SVG_NS}}}circle")
    circle.set("cx", str(cx))
    circle.set("cy", str(cy))
    circle.set("r", str(radius))
    circle.set("fill", color)
    circle.set("stroke", "#555555")
    circle.set("stroke-width", "1.5")
    circle.set(
        "data-tooltip",
        f"Mean control (CTRL)\nMean_CTRL from pseudobulk dump: {median_ctrl:.4f}\n"
        f"(log fold-change = 0 reference)",
    )
    circle.set("class", "hoverable")
    g.append(circle)

    def lbl(text, dy_offset):
        t = ET.Element(f"{{{SVG_NS}}}text")
        t.set("x", str(cx))
        t.set("y", str(cy + radius + dy_offset))
        t.set("text-anchor", "middle")
        t.set("font-family", "Arial, sans-serif")
        t.set("font-size", str(font_size))
        t.set("fill", "#222222")
        t.text = text
        return t

    g.append(lbl("Mean CTRL (control)", font_size + 4))
    g.append(lbl(f"{median_ctrl:.4f}", (font_size + 4) * 2))

    root.append(g)


def color_svg(
        svg_file, expression_dict, ds_key, gene_name=None, opacity=1.0, control=None
):
    tree = ET.parse(svg_file)
    root = tree.getroot()
    SVG_NS = "http://www.w3.org/2000/svg"
    conditions = ["D0", "W0", "R15", "W15"]

    # Tracks every distinct "cell type" label encountered while colouring,
    # used to populate the highlight dropdown for this dataset/view.
    cell_types_seen = set()

    # Highlight option -> the UMAP labels its shapes link to (the union that
    # applyHighlight() highlights in the page). The violin panel draws one
    # violin per option from these.
    umap_labels_by_ct = {}

    # The pseudobulk name behind each underscore alias added by
    # _add_underscore_id_aliases ("5DAP_EMB" -> "5DAP EMB"). UMAP labels are
    # pseudobulk names, so coloured shapes carry them as data-umap-celltype.
    pseudobulk_name = {k.replace(" ", "_"): k for k in expression_dict if " " in k}

    if ds_key == "arabidopsis_nat":
        vis_keys = (
                [f"{c}_Guard" for c in conditions]
                + [f"{c}_Mesophyll" for c in conditions]
                + [f"{c}_Epidermal" for c in conditions]
                + [f"{c}_Trichome" for c in conditions]
                + [f"{c}_Vascular" for c in conditions]
                + [f"{c}_Phloem Parenchyma" for c in conditions]
                + [f"{c}_Phloem companion" for c in conditions]
        )
        vis_vals = [expression_dict[k] for k in vis_keys if k in expression_dict]
    elif ds_key == "at_seed_martin":
        svg_group_ids = {
            el.get("id")
            for el in root.iter()
            if el.get("id")
               and el.get("id") not in _SEED_SKIP_IDS
               and el.tag == f"{{{SVG_NS}}}g"
        }
        vis_vals = [expression_dict[k] for k in svg_group_ids if k in expression_dict]

        # ── Diagnostics: isolate exactly why a given timepoint fails to match ──
        for _tp in ("3DAP", "5DAP", "7DAP"):
            _tp_svg_ids = {sid for sid in svg_group_ids if sid.startswith(_tp)}
            _tp_matched = {sid for sid in _tp_svg_ids if sid in expression_dict}
            _tp_expr_keys = {k for k in expression_dict if k.startswith(_tp)}
            print(
                f"  Seed {_tp}: {len(_tp_matched)}/{len(_tp_svg_ids)} colorable SVG "
                f"groups matched expression_dict. "
                f"SVG ids (sample): {sorted(_tp_svg_ids)[:6]}  "
                f"expression_dict keys (sample): {sorted(_tp_expr_keys)[:6]}",
                file=sys.stderr,
            )

    elif ds_key in (
            "at_flower_lee",
            "at_silique_lee",
            "at_stem_lee",
            "at_shoot_zhang",
            "at_seed_0d_lee",
            "at_rosette_21d_lee",
            "at_rosette_30d_lee",
            "at_seedling_3d_lee",
            "at_seedling_6d_lee",
            "at_seedling_12d_lee",
    ):
        # Build vis_vals using exactly the same element-matching logic as the
        # Lee coloring loop: only elements whose id is in expression_dict,
        # restricted to shape tags (<path/circle/rect/ellipse/polygon>) or
        # <g> groups. This prevents structural SVG IDs (layer groups, defs,
        # etc.) from accidentally matching expression_dict keys and skewing
        # the median. polygon is included because the newer Lee rosette/
        # seedling templates draw cell shapes as <polygon>, not <path>.
        _lee_shape_tags = {
            f"{{{SVG_NS}}}path",
            f"{{{SVG_NS}}}circle",
            f"{{{SVG_NS}}}rect",
            f"{{{SVG_NS}}}ellipse",
            f"{{{SVG_NS}}}polygon",
            f"{{{SVG_NS}}}g",
        }
        _lee_vis_keys = {
            el.get("id")
            for el in root.iter()
            if el.get("id")
               and el.tag in _lee_shape_tags
               and el.get("id") in expression_dict
        }
        vis_vals = [expression_dict[k] for k in _lee_vis_keys]
        if not vis_vals:
            vis_vals = [v for k, v in expression_dict.items() if k != "Mean_CTRL"]
        print(
            f"  Lee vis_vals: {len(vis_vals)} SVG-matched cell types: {sorted(_lee_vis_keys)}",
            file=sys.stderr,
        )
        # For median_ctrl: exclude zero-expression cell types so the reference
        # is centred on the expressing population only, not dragged down by
        # cell types where the gene is absent.
        _lee_expressing_vals = [v for v in vis_vals if v > 0]
        if _lee_expressing_vals:
            vis_vals = _lee_expressing_vals
            print(
                f"  Lee median pool: {len(vis_vals)} expressing cell types (zeros excluded)",
                file=sys.stderr,
            )
    else:
        svg_ids = {el.get("id") for el in root.iter() if el.get("id")}
        vis_vals = [v for k, v in expression_dict.items() if k in svg_ids]
        if not vis_vals:
            vis_vals = [v for k, v in expression_dict.items() if k != "Mean_CTRL"]

    colour_ceiling = max(vis_vals) if vis_vals else 1.0

    # ── Compute log2_max from expression_dict directly ───────────────────────
    log2_max = 1.0  # fallback

    def _compute_log2_max(pairs):
        """pairs: list of (sample_val, control_val). Returns max abs fold-change.
        Data is already log-normalized, so fold-change = difference, not log2(ratio)."""
        diffs = []
        for v, ctrl in pairs:
            if v is None or ctrl is None:
                continue
            diffs.append(abs(v - ctrl))
        return max(diffs) if diffs else 1.0

    if control == "WW" and ds_key == "rice":
        # expression_dict keys are "{cond}_{ct}" built from obs columns.
        # The obs Condition value for "well watered" may be "Well-Watered",
        # "WW", "Control", "CK", "Mock", etc. — find it via alias-aware
        # matching rather than assuming it textually resembles the SVG
        # panel label "Well.Watered".
        def _norm_rice(s):
            return " ".join(s.lower().replace(".", " ").replace("-", " ").split())

        _rice_conds = set()
        for k in expression_dict:
            parts = k.split("_", 1)
            if len(parts) == 2:
                _rice_conds.add(parts[0])

        _rice_norm_to_cond = {_norm_rice(c): c for c in _rice_conds}
        _ww_cond_val = _resolve_rice_control(_rice_norm_to_cond)
        print(f"  Rice WW cond value resolved to: {_ww_cond_val!r}", file=sys.stderr)
        print(f"  Rice all cond values: {sorted(_rice_conds)}", file=sys.stderr)

        pairs = []
        for key, v in expression_dict.items():
            parts = key.split("_", 1)
            if len(parts) != 2:
                continue
            cond, ct = parts
            if cond != _ww_cond_val:
                ctrl = (
                    expression_dict.get(f"{_ww_cond_val}_{ct}")
                    if _ww_cond_val
                    else None
                )
                if ctrl is not None:
                    pairs.append((v, ctrl))
        log2_max = _compute_log2_max(pairs)
        print(
            f"  Rice relative log2_max={log2_max:.4f} from {len(pairs)} pairs",
            file=sys.stderr,
        )

    elif control == "Col-0" and ds_key == "at_root_rs":
        pairs = []
        for svg_id, v in expression_dict.items():
            for mut_prefix in ("shr2", "scr4"):
                if svg_id.startswith(mut_prefix + "_"):
                    suffix = svg_id[len(mut_prefix):]
                    ctrl = expression_dict.get(f"col0{suffix}")
                    pairs.append((v, ctrl))
        log2_max = _compute_log2_max(pairs)

    elif control == "W0" and ds_key == "arabidopsis_nat":
        _NAT_CELL_TYPES = [
            "Guard",
            "Mesophyll",
            "Epidermal",
            "Trichome",
            "Vascular",
            "Phloem Parenchyma",
            "Phloem companion",
        ]
        pairs = []
        for ct in _NAT_CELL_TYPES:
            ctrl = expression_dict.get(f"W0_{ct}")
            for c in conditions:
                v = expression_dict.get(f"{c}_{ct}")
                pairs.append((v, ctrl))
        log2_max = _compute_log2_max(pairs)

    # ── Mean_CTRL-as-control (seed / Lee datasets) ────────────────────────────
    # Prefer the precomputed 'Mean_CTRL' row shipped in the pseudobulk SQL dump
    # (already loaded into expression_dict by load_all_from_api, since that
    # endpoint returns every data_bot_id row for the gene — Mean_CTRL included).
    # Fall back to the median of SVG-visible cell-type means only when
    # Mean_CTRL isn't present (e.g. direct-h5ad CGI mode, or at_shoot_zhang,
    # which has no pseudobulk dump yet).
    median_ctrl = None
    if control == "median":
        median_ctrl = expression_dict.get("Mean_CTRL")
        if median_ctrl is not None:
            median_ctrl = float(median_ctrl)
            _vis = [v for v in vis_vals if v is not None and v >= 0]
            pairs = [(v, median_ctrl) for v in _vis]
            log2_max = _compute_log2_max(pairs)
            print(
                f"  Mean_CTRL control (from SQL dump): {median_ctrl:.4f}  log2_max={log2_max:.4f}",
                file=sys.stderr,
            )
        else:
            import statistics as _stats

            _vis = [v for v in vis_vals if v is not None and v >= 0]
            median_ctrl = float(_stats.median(_vis)) if _vis else 0.0
            pairs = [(v, median_ctrl) for v in _vis]
            log2_max = _compute_log2_max(pairs)
            print(
                f"  Mean_CTRL not found in expression_dict — falling back to "
                f"median of {len(_vis)} SVG-visible cell-type means: {median_ctrl:.4f}  "
                f"log2_max={log2_max:.4f}",
                file=sys.stderr,
            )

    def get_color(key):
        v = expression_dict.get(key)
        return (
            expression_to_color(v, colour_ceiling, "yellow_to_red")
            if v is not None
            else None
        )

    def raw_val(key):
        v = expression_dict.get(key)
        return f"{v:.4f}" if v is not None else "N/A"

    def add_tooltip(elem, text):
        for child in list(elem):
            if child.tag == f"{{{SVG_NS}}}title":
                elem.remove(child)
        elem.set("data-tooltip", text)
        elem.set("class", (elem.get("class", "") + " hoverable").strip())

    def tag_celltype(elem, ct_label, umap_label=None):
        """Tag an element with its highlight-dropdown cell-type label and the
        UMAP label(s) it links to (data-celltype when umap_label is None)."""
        if umap_label:
            elem.set("data-umap-celltype", umap_label)
        if ct_label:
            elem.set("data-celltype", ct_label)
            cell_types_seen.add(ct_label)
            umap_labels_by_ct.setdefault(ct_label, set()).update(
                (umap_label or ct_label).split("|")
            )

    def set_fill(elem, color, opacity_val):
        """Set fill, handling inline style="fill:none" and bare fill="none" attribute."""
        style = elem.get("style", "")
        if "fill" in style:
            style = re.sub(r"fill\s*:[^;]+", f"fill:{color}", style)
            elem.set("style", style)
        else:
            elem.set("fill", color)
        # Also override a bare fill="none" attribute that would win via cascade
        if elem.get("fill", "").lower() == "none":
            elem.set("fill", color)
        elem.set("fill-opacity", str(opacity_val))

    _NAT_SHAPE_TAGS = (
        f"{{{SVG_NS}}}path",
        f"{{{SVG_NS}}}circle",
        f"{{{SVG_NS}}}rect",
        f"{{{SVG_NS}}}ellipse",
    )

    def color_paths_in_element(el, color, tip, ct_label=None, umap_ct_label=None):
        """Color all drawable shape children of el (path/circle/rect/ellipse).

        Natanella's SVG renders several cell types (Vascular, Phloem
        Parenchyma, Phloem companion — and the guard/mesophyll/epidermal/
        trichome cells too) as literal <circle> elements rather than <path>
        groups. Only matching <path> here meant those circles never got
        set_fill/add_tooltip/tag_celltype applied, so they had no fill,
        no data-tooltip, and no data-celltype — i.e. no hover behavior at
        all, even though the color-selection logic upstream matched fine.

        umap_ct_label is an optional override for the hover-to-UMAP label,
        used when it needs to differ from data-celltype/ct_label — e.g. a
        single drawn shape (like the combined Phloem circle) that should
        highlight several UMAP clusters at once (pipe-separated). When not
        given, hover falls back to data-celltype, which already matches
        natanella's UMAP cluster names directly (they're plain cell-type
        names with no condition prefix).
        """
        for tag in _NAT_SHAPE_TAGS:
            for p in el.iter(tag):
                set_fill(p, color, opacity)
                add_tooltip(p, tip)
                tag_celltype(p, ct_label, umap_ct_label)

    if ds_key == "rice":
        # ── Runtime-derived SVG ID → expression_dict key matching ────────────
        # expression_dict keys are "{Condition}_{CellAnnotation}" built from
        # obs columns. We don't hardcode the obs value spellings; instead we
        # derive the mapping at runtime so any spelling works.
        #
        # Step 1: extract all unique (cond, ct) pairs from expression_dict.
        # Keys are "{cond}_{ct}"; cond has no underscore (WW, MS, S, MD, D)
        # and ct may have spaces (e.g. "Large Parenchyma").
        _all_conds = set()
        _all_cts = set()
        for k in expression_dict:
            parts = k.split("_", 1)
            if len(parts) == 2:
                _all_conds.add(parts[0])
                _all_cts.add(parts[1])

        print(f"  Rice conds in expr_dict: {sorted(_all_conds)}", file=sys.stderr)
        print(f"  Rice cts   in expr_dict: {sorted(_all_cts)}", file=sys.stderr)

        def _normalise(s):
            """Lower-case, replace dots/hyphens/underscores with spaces, collapse whitespace."""
            return " ".join(
                s.lower().replace(".", " ").replace("-", " ").replace("_", " ").split()
            )

        # Step 2: normalised-string → actual obs value lookup.
        _norm_to_cond = {_normalise(c): c for c in _all_conds}
        _norm_to_ct = {_normalise(c): c for c in _all_cts}

        def _strip_digit_suffix(svg_id):
            """'Phloem.CC-7-0' -> 'Phloem.CC',  'Epidermis-39' -> 'Epidermis'"""
            return re.sub(r"(-\d+)+$", "", svg_id)

        # Resolve the actual obs Condition value that means "well watered".
        # Try matching the normalised form of the SVG group name
        # "Well.Watered" directly against the obs values first, then fall
        # back to a set of common control aliases. This is only a first
        # guess — if the obs spelling isn't covered by either of those, the
        # elimination logic below (run once panel/group labels are known)
        # will resolve it definitively regardless of spelling.
        _ww_cond_val = _resolve_rice_control(_norm_to_cond)
        print(
            f"  Rice coloring: _ww_cond_val (alias guess)={_ww_cond_val!r}",
            file=sys.stderr,
        )

        def _resolve_panel_conds(label_norms):
            """
            label_norms: list of normalised label strings (or None) for
            every panel/group found in the SVG, in iteration order.

            Pass 1: direct match of each label against obs Condition values
            — this is what already resolves Mild/Moderate Drought and
            Mild/Moderate Salinity correctly, since their SVG text and obs
            spelling agree.

            Pass 2 (elimination): whichever obs Condition value was *not*
            claimed by any directly-matched label must be the control —
            the well-watered panel is drawn twice in the SVG but there's
            only one obs value left unclaimed once the other four panels
            are matched. This works no matter how the control happens to
            be spelled in obs ("WW", "Control", "CK", "Mock", "Baseline",
            ...) — no alias list needed.

            Returns (resolved, elim): resolved is a list aligned with
            label_norms giving the directly-matched cond_val (or None);
            elim is the single leftover obs value if exactly one remains,
            else None.
            """
            resolved = []
            matched_conds = set()
            for label_norm in label_norms:
                cond_val = _norm_to_cond.get(label_norm) if label_norm else None
                if cond_val:
                    matched_conds.add(cond_val)
                resolved.append(cond_val)
            leftover = _all_conds - matched_conds
            elim = next(iter(leftover)) if len(leftover) == 1 else None
            print(
                f"  Rice: directly-matched conds: {sorted(matched_conds)}",
                file=sys.stderr,
            )
            print(
                f"  Rice: leftover (unmatched) conds: {sorted(leftover)}",
                file=sys.stderr,
            )
            if elim:
                print(
                    f"  Rice: control resolved via elimination -> {elim!r}",
                    file=sys.stderr,
                )
            return resolved, elim

        def _colour_rice_ct_group(ct_g, cond_val):
            """Colour every <path> in one cell-type group, given the
            already-resolved obs Condition value for the panel it's in."""
            ct_prefix = _strip_digit_suffix(ct_g.get("id", ""))
            ct_val = _norm_to_ct.get(_normalise(ct_prefix))
            if ct_val is None:
                return

            # Record this cell type for the highlight dropdown regardless
            # of whether the current gene happens to colour it.
            cell_types_seen.add(ct_val)

            key = f"{cond_val}_{ct_val}"
            v = expression_dict.get(key)
            if v is None:
                return

            if control == "WW":
                ctrl_key = f"{_ww_cond_val}_{ct_val}" if _ww_cond_val else None
                ctrl_val = expression_dict.get(ctrl_key) if ctrl_key else None
                color = expression_to_color_relative(v, ctrl_val, log2_max)
                if ctrl_val is not None:
                    try:
                        log2_r = v - ctrl_val
                        tip = (
                            f"{key}\nAvg expression: {v:.4f}\n"
                            f"WW expression: {ctrl_val:.4f}\n"
                            f"log\u2082 fold change: {log2_r / _LN2:.4f}"
                        )
                    except (ValueError, ZeroDivisionError):
                        tip = f"{key}\nAvg expression: {v:.4f}"
                else:
                    tip = f"{key}\nAvg expression: {v:.4f}\nWW expression: N/A"
            else:
                color = get_color(key)
                tip = f"{key}\nAvg expression: {raw_val(key)}"

            if not color or color == "#ffffff":
                return
            for p in ct_g.iter(f"{{{SVG_NS}}}path"):
                set_fill(p, color, opacity)
                add_tooltip(p, tip)
                tag_celltype(p, ct_val, key)

        samples_g = root.find(f'{{{SVG_NS}}}g[@id="samples"]')

        if samples_g is not None:
            # ── Current eFP-standard template ────────────────────────────────
            # All cell-type groups for *every* condition sit flat as direct
            # children of <g id="samples"> (no per-condition wrapper group),
            # repeated once per panel — one panel per condition, laid out in
            # a row x column grid (e.g. top row = drought panels, bottom row
            # = salinity panels, with a "Well Watered" control panel re-drawn
            # in both rows). We figure out which condition each panel belongs
            # to from where it sits on the canvas, matched against the
            # condition names drawn as text in <g id="labels">.
            try:
                _vb = [float(x) for x in root.get("viewBox", "").split()]
                _canvas_w, _canvas_h = _vb[2], _vb[3]
            except (ValueError, IndexError):
                _canvas_w = float(
                    re.sub(r"[^0-9.]", "", root.get("width", "") or "") or 1000
                )
                _canvas_h = float(
                    re.sub(r"[^0-9.]", "", root.get("height", "") or "") or 1000
                )

            _NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
            _m_re = re.compile(r"^\s*[Mm]\s*(" + _NUM + r")[,\s]*(" + _NUM + r")")

            def _first_point(d_str):
                """Read the (x, y) of a path's first (absolute) moveto."""
                m = _m_re.match(d_str or "")
                if not m:
                    return None
                try:
                    return float(m.group(1)), float(m.group(2))
                except ValueError:
                    return None

            def _quadrant(x, y):
                col = 0 if x < _canvas_w / 3 else (1 if x < 2 * _canvas_w / 3 else 2)
                row = "top" if y < _canvas_h / 2 else "bottom"
                return row, col

            # (row, col) -> condition label, read straight off the aria-label
            # text drawn in the SVG, so panel↔condition assignment follows
            # the template even if the layout, labels, or the wrapper
            # group's id (seen as both "labels" and "label" across export
            # versions) change later. We deliberately don't look this up by
            # a specific group id — just scan the whole tree for any path
            # carrying an aria-label.
            _quad_to_label = {}
            for el in root.iter(f"{{{SVG_NS}}}path"):
                label = (el.get("aria-label") or "").strip()
                if not label:
                    continue
                pt = _first_point(el.get("d", ""))
                if pt is not None:
                    _quad_to_label[_quadrant(*pt)] = label
            print(f"  Rice quad->label: {_quad_to_label}", file=sys.stderr)

            # Chunk the flat list of cell-type groups under <g id="samples">
            # into panels: a new panel starts every time the first cell-type
            # category ("Epidermis") shows up again.
            panels = []
            current = []
            for ct_g in samples_g:
                if not hasattr(ct_g, "get") or ct_g.tag != f"{{{SVG_NS}}}g":
                    continue
                if _strip_digit_suffix(ct_g.get("id", "")) == "Epidermis" and current:
                    panels.append(current)
                    current = []
                current.append(ct_g)
            if current:
                panels.append(current)

            # Pass 1: figure out each panel's centroid/label without
            # colouring anything yet, so we can run elimination across all
            # panels before committing to any single panel's cond_val.
            _panel_labels = []  # normalised label per panel, aligned with `panels`
            for panel in panels:
                pts = []
                for g in panel:
                    for p in g.iter(f"{{{SVG_NS}}}path"):
                        pt = _first_point(p.get("d", ""))
                        if pt is not None:
                            pts.append(pt)
                if not pts:
                    _panel_labels.append(None)
                    continue
                cx = sum(p[0] for p in pts) / len(pts)
                cy = sum(p[1] for p in pts) / len(pts)
                label = _quad_to_label.get(_quadrant(cx, cy))
                _panel_labels.append(_normalise(label) if label else None)

            _resolved, _elim = _resolve_panel_conds(_panel_labels)
            if _elim and _ww_cond_val is None:
                _ww_cond_val = _elim

            # Pass 2: colour each panel using its directly-matched cond_val,
            # falling back to the alias guess or the elimination result for
            # whichever panel(s) couldn't be matched directly (this is
            # almost always the well-watered control, drawn twice).
            for panel, label_norm, cond_val in zip(panels, _panel_labels, _resolved):
                if cond_val is None:
                    if (
                            label_norm in (_RICE_CONTROL_ALIASES | {"well watered"})
                            and _ww_cond_val
                    ):
                        cond_val = _ww_cond_val
                    elif _elim is not None:
                        cond_val = _elim
                if cond_val is None:
                    print(
                        f"  Rice: unresolved panel condition (label_norm={label_norm!r})",
                        file=sys.stderr,
                    )
                    continue
                for ct_g in panel:
                    _colour_rice_ct_group(ct_g, cond_val)

        else:
            # ── Old template fallback ────────────────────────────────────────
            #   layer1 > <g id="Well.Watered-1"> > <g id="Epidermis-39"> > <path>
            layer1 = root.find(f'{{{SVG_NS}}}g[@id="layer1"]')
            cond_groups = [
                cond_g
                for cond_g in (layer1 if layer1 is not None else root)
                if hasattr(cond_g, "get") and cond_g.get("id", "")
            ]

            _group_labels = [
                _normalise(_strip_digit_suffix(cond_g.get("id", "")))
                for cond_g in cond_groups
            ]
            _resolved, _elim = _resolve_panel_conds(_group_labels)
            if _elim and _ww_cond_val is None:
                _ww_cond_val = _elim

            for cond_g, label_norm, cond_val in zip(
                    cond_groups, _group_labels, _resolved
            ):
                if cond_val is None:
                    if (
                            label_norm in (_RICE_CONTROL_ALIASES | {"well watered"})
                            and _ww_cond_val
                    ):
                        cond_val = _ww_cond_val
                    elif _elim is not None:
                        cond_val = _elim
                if cond_val is None:
                    continue  # top_bar, left_line, layer1, etc.

                for ct_g in cond_g:
                    if not hasattr(ct_g, "get") or ct_g.tag != f"{{{SVG_NS}}}g":
                        continue
                    _colour_rice_ct_group(ct_g, cond_val)

    elif ds_key == "arabidopsis_nat":
        id_to_el = {el.get("id"): el for el in root.iter() if el.get("id")}

        _CT_CONFIG = [
            ("Guard", lambda c: f"{c}_guard_cell"),
            ("Mesophyll", lambda c: f"{c}_mesophyll"),
            ("Epidermal", lambda c: f"{c}_epidermal_cell"),
            ("Trichome", lambda c: f"{c}_trichome"),
            ("Vascular", lambda c: _VASCULAR_CIRCLE_ID[c]),
            ("Phloem Parenchyma", lambda c: f"{c}_phloem_parenchyma_circle"),
            ("Phloem companion", lambda c: f"{c}_phloem_companion_circle"),
        ]

        _NAT_CELL_TYPES = [
            "Guard",
            "Mesophyll",
            "Epidermal",
            "Trichome",
            "Vascular",
            "Phloem Parenchyma",
            "Phloem companion",
        ]

        for ct, svg_id_fn in _CT_CONFIG:
            cell_types_seen.add(ct)
            w0_val = expression_dict.get(f"W0_{ct}")
            for c in conditions:
                key = f"{c}_{ct}"
                v = expression_dict.get(key)
                if v is None:
                    continue

                if control == "W0":
                    color = expression_to_color_relative(v, w0_val, log2_max)
                    try:
                        log2_r = v - w0_val
                        tip = f"{key}\nAvg expression: {v:.4f}\nW0 expression: {w0_val:.4f}\nlog\u2082 fold change: {log2_r / _LN2:.4f}"
                    except (ValueError, ZeroDivisionError):
                        tip = f"{key}\nAvg expression: {v:.4f}"
                else:
                    color = get_color(key)
                    tip = f"{key}\nAvg expression: {raw_val(key)}"

                if not color or color == "#ffffff":
                    continue
                el = id_to_el.get(svg_id_fn(c))
                if el is not None:
                    color_paths_in_element(el, color, tip, ct)

        # Phloem (averaged)
        cell_types_seen.add("Phloem (avg)")
        for c in conditions:
            pp_key = f"{c}_Phloem Parenchyma"
            pc_key = f"{c}_Phloem companion"
            if pp_key not in expression_dict or pc_key not in expression_dict:
                continue
            pp_raw = expression_dict[pp_key]
            pc_raw = expression_dict[pc_key]
            avg_raw = (pp_raw + pc_raw) / 2

            if control == "W0":
                w0_pp = expression_dict.get("W0_Phloem Parenchyma")
                w0_pc = expression_dict.get("W0_Phloem companion")
                if w0_pp and w0_pc:
                    ctrl_avg = (w0_pp + w0_pc) / 2
                    color = expression_to_color_relative(avg_raw, ctrl_avg, log2_max)
                    try:
                        log2_r = avg_raw - ctrl_avg
                        tip = (
                            f"{c}_Phloem (averaged)\n"
                            f"Phloem Parenchyma: {pp_raw:.4f}\n"
                            f"Phloem Companion: {pc_raw:.4f}\n"
                            f"Avg expression: {avg_raw:.4f}\n"
                            f"log\u2082 fold change: {log2_r / _LN2:.4f}"
                        )
                    except (ValueError, ZeroDivisionError):
                        tip = f"{c}_Phloem (averaged)\nAvg expression: {avg_raw:.4f}"
                else:
                    continue
            else:
                color = expression_to_color(avg_raw, colour_ceiling, "yellow_to_red")
                tip = (
                    f"{c}_Phloem (averaged)\n"
                    f"Phloem Parenchyma: {pp_raw:.4f}\n"
                    f"Phloem Companion: {pc_raw:.4f}\n"
                    f"Avg expression: {avg_raw:.4f}"
                )

            if not color or color == "#ffffff":
                continue
            el = id_to_el.get(f"{c}_phloem")
            if el is not None:
                color_paths_in_element(
                    el,
                    color,
                    tip,
                    "Phloem (avg)",
                    umap_ct_label="Phloem Parenchyma|Phloem companion",
                )

    elif ds_key == "at_root_rs":
        for el in root.iter():
            el_id = el.get("id")
            if el_id not in expression_dict:
                continue
            v = expression_dict[el_id]
            ct_label = root_celltype_label(el_id)
            umap_ct_label = root_umap_label(el_id)
            cell_types_seen.add(ct_label)

            if control == "Col-0":
                ctrl_val = None
                for mut_prefix in ("shr2", "scr4"):
                    if el_id.startswith(mut_prefix + "_"):
                        suffix = el_id[len(mut_prefix):]
                        ctrl_val = expression_dict.get(f"col0{suffix}")
                        break
                else:
                    ctrl_val = v
                color = expression_to_color_relative(v, ctrl_val, log2_max)
                if ctrl_val is not None:
                    try:
                        log2_r = v - ctrl_val
                        tip = f"{el_id}\nAvg expression: {v:.4f}\ncol0 expression: {ctrl_val:.4f}\nlog\u2082 fold change: {log2_r / _LN2:.4f}"
                    except (ValueError, ZeroDivisionError):
                        tip = f"{el_id}\nAvg expression: {v:.4f}"
                else:
                    tip = f"{el_id}\nAvg expression: {v:.4f}\ncol0 expression: N/A"
            else:
                color = get_color(el_id)
                tip = f"{el_id}\nAvg expression: {raw_val(el_id)}"

            if not color or color == "#ffffff":
                continue

            if el.tag in (
                    f"{{{SVG_NS}}}path",
                    f"{{{SVG_NS}}}circle",
                    f"{{{SVG_NS}}}rect",
                    f"{{{SVG_NS}}}ellipse",
            ):
                set_fill(el, color, opacity)
                add_tooltip(el, tip)
                tag_celltype(el, ct_label, umap_ct_label)

            elif el.tag == f"{{{SVG_NS}}}g":
                for child in el.iter():
                    if child is el:
                        continue
                    if child.tag in (
                            f"{{{SVG_NS}}}path",
                            f"{{{SVG_NS}}}circle",
                            f"{{{SVG_NS}}}rect",
                            f"{{{SVG_NS}}}ellipse",
                    ):
                        set_fill(child, color, opacity)
                        add_tooltip(child, tip)
                        tag_celltype(child, ct_label, umap_ct_label)

    elif ds_key == "at_seed_martin":
        for el in root.iter():
            el_id = el.get("id", "")
            if not el_id or el_id in _SEED_SKIP_IDS:
                continue
            if el.tag != f"{{{SVG_NS}}}g":
                continue
            if el_id not in expression_dict:
                continue

            ct_label = seed_celltype_label(el_id)
            cell_types_seen.add(ct_label)

            # The coarse 3DAP shapes ("3DAP Endosperm", "3DAP Seed coat", ...)
            # don't exist as per-cell UMAP labels — the UMAP keeps the fine
            # compartment codes ("3DAP MCE", "3DAP CZE", ...) that were
            # averaged together to color this shape. Tag with all of them
            # (pipe-separated) so hovering highlights every contributing
            # compartment's points instead of matching nothing. Every other
            # shape carries the pseudobulk name that coloured it.
            _umap_compartments = _SEED_3DAP_GROUP_TO_COMPARTMENTS.get(el_id)
            umap_ct_label = (
                "|".join(_umap_compartments)
                if _umap_compartments
                else pseudobulk_name.get(el_id, el_id)
            )

            v = expression_dict[el_id]
            if control == "median" and median_ctrl is not None:
                color = expression_to_color_relative(v, median_ctrl, log2_max)
                log2_r = v - median_ctrl
                tip = (
                    f"{el_id}\nAvg expression: {v:.4f}\n"
                    f"Mean control (CTRL): {median_ctrl:.4f}\n"
                    f"log\u2082 fold change: {log2_r / _LN2:.4f}"
                )
            else:
                color = get_color(el_id)
                tip = f"{el_id}\nAvg expression: {raw_val(el_id)}"

            if not color:
                continue

            for child in el.iter():
                if child is el:
                    continue
                if child.tag in (
                        f"{{{SVG_NS}}}path",
                        f"{{{SVG_NS}}}circle",
                        f"{{{SVG_NS}}}rect",
                        f"{{{SVG_NS}}}ellipse",
                ):
                    set_fill(child, color, opacity)
                    add_tooltip(child, tip)
                    tag_celltype(child, ct_label, umap_ct_label)

    elif ds_key in (
            "at_flower_lee",
            "at_silique_lee",
            "at_stem_lee",
            "at_shoot_zhang",
            "at_seed_0d_lee",
            "at_rosette_21d_lee",
            "at_rosette_30d_lee",
            "at_seedling_3d_lee",
            "at_seedling_6d_lee",
            "at_seedling_12d_lee",
    ):
        for el in root.iter():
            el_id = el.get("id", "")
            if not el_id or el_id not in expression_dict:
                continue

            # el_id is the underscore-joined SVG id; use a space-joined form
            # for the human-readable highlight-dropdown label / tooltip.
            # Both the dropdown option and the data-celltype attribute below
            # derive from this same ct_label, so the highlight matching in
            # applyHighlight() (which compares them verbatim) still works.
            ct_label = el_id.replace("_", " ")
            umap_ct_label = pseudobulk_name.get(el_id, el_id)
            cell_types_seen.add(ct_label)

            v = expression_dict[el_id]
            if control == "median" and median_ctrl is not None:
                color = expression_to_color_relative(v, median_ctrl, log2_max)
                log2_r = v - median_ctrl
                tip = (
                    f"{ct_label}\nAvg expression: {v:.4f}\n"
                    f"Mean control (CTRL): {median_ctrl:.4f}\n"
                    f"log\u2082 fold change: {log2_r / _LN2:.4f}"
                )
            else:
                color = get_color(el_id)
                tip = f"{ct_label}\nAvg expression: {raw_val(el_id)}"

            if not color:
                continue

            if el.tag in (
                    f"{{{SVG_NS}}}path",
                    f"{{{SVG_NS}}}circle",
                    f"{{{SVG_NS}}}rect",
                    f"{{{SVG_NS}}}ellipse",
                    f"{{{SVG_NS}}}polygon",
            ):
                set_fill(el, color, opacity)
                add_tooltip(el, tip)
                tag_celltype(el, ct_label, umap_ct_label)

            elif el.tag == f"{{{SVG_NS}}}g":
                # Clear group-level fill="none" so it doesn't cascade and override children
                if el.get("fill", "").lower() == "none":
                    el.attrib.pop("fill")
                for child in el.iter():
                    if child is el:
                        continue
                    if child.tag in (
                            f"{{{SVG_NS}}}path",
                            f"{{{SVG_NS}}}circle",
                            f"{{{SVG_NS}}}rect",
                            f"{{{SVG_NS}}}ellipse",
                            f"{{{SVG_NS}}}polygon",
                    ):
                        set_fill(child, color, opacity)
                        add_tooltip(child, tip)
                        tag_celltype(child, ct_label, umap_ct_label)

    if gene_name:
        add_gene_title(root, gene_name)

    # ── Legend — use per-control label ──────────────────────────────────────
    _CONTROL_LABELS = {
        "W0": "W0",
        "WW": "WW",
        "Col-0": "Col-0",
    }
    if control in _CONTROL_LABELS:
        add_relative_legend_labeled(
            root,
            gene_name or "Expression",
            log2_max,
            control_label=_CONTROL_LABELS[control],
        )
    elif control == "median":
        # Seed / Lee: diverging scale centred on Mean_CTRL from the pseudobulk
        # SQL dump (falls back to median of cell-type means if unavailable).
        # No reference circle here — matches the bardev version, which
        # dropped it since these datasets have no real experimental control
        # to anchor a circle to.
        add_relative_legend_labeled(
            root, gene_name or "Expression", log2_max, control_label="Mean CTRL"
        )
    else:
        add_legend(root, gene_name or "Expression", colour_ceiling)

    return tree, sorted(cell_types_seen), umap_labels_by_ct


# ──────────────────────────────────────────────────────────────────────────────
# Generic colouring (local mode, --data)
# ──────────────────────────────────────────────────────────────────────────────
# One path for any drawing. A tissue names an SVG id and the samples
# (pseudobulk names) behind it, as an eFP XML's <tissue> does. The tissues
# come from --xml, from --mapping, or from the #samples groups whose id is a
# label sanitised. Matching is exact: a near-miss name stays grey and is
# reported. color_svg()'s per-dataset branches are left as they are for API
# mode.

LOCAL_KEY = "local"
_LOCAL = {}  # local mode's popup text for build_html
# Where the page loads plotly.js from. None: the CDN, as on the server. Local
# mode serves the copy bundled with the plotly package, so the page works
# offline.
_PLOTLY_SRC = None
_SHAPE_TAGS = ("path", "circle", "rect", "ellipse", "polygon")


def _tag(el):
    return el.tag.rsplit("}", 1)[-1]


def sanitise_label(label):
    """svgcheck's R3 form of a label: every character other than a letter or
    digit becomes _, case kept."""
    return re.sub(r"[^A-Za-z0-9]", "_", label)


def read_efp_xml(path):
    """The tissues of an eFP XML: <view><group><control sample/><tissue id
    name colorKey><sample name/></tissue></group></view>."""
    tissues = []
    for group in ET.parse(path).getroot().iter("group"):
        controls = [c.get("sample") for c in group.findall("control") if c.get("sample")]
        for t in group.findall("tissue"):
            tissues.append({
                "id": t.get("id"),
                "name": t.get("name") or t.get("id"),
                "samples": [s.get("name") for s in t.findall("sample") if s.get("name")],
                "controls": controls,
            })
    return tissues


def read_mapping(path):
    """svgcheck's mapping list: 'group, label' or 'group<TAB>label' lines.
    Returns {group: [labels]} and the lines that aren't pairs."""
    mapping, bad = {}, []
    with open(path, encoding="utf-8-sig") as f:
        for n, line in enumerate(f.read().splitlines(), 1):
            if not line.strip():
                continue
            m = re.match(r"([^,\t]*)[,\t](.*)$", line)
            if not m or not m.group(1).strip() or not m.group(2).strip():
                bad.append((n, line))
                continue
            labels = mapping.setdefault(m.group(1).strip(), [])
            if m.group(2).strip() not in labels:
                labels.append(m.group(2).strip())
    return mapping, bad


# A samples layer: "samples", or a copy Inkscape renamed to keep ids unique
# when a library piece with its own samples layer was imported or pasted
# ("samples-6", then "samples-6-3"). Cell-type ids stay exact.
_SAMPLES_LAYER = re.compile(r"samples(-\d+)*")


def _samples_layers(root):
    return [el for el in root.iter()
            if _tag(el) == "g" and el.get("id") and _SAMPLES_LAYER.fullmatch(el.get("id"))]


def local_tissues(svg_file, labels, xml=None, mapping=None):
    """The tissues to colour, and the problems to report: groups that match
    no label, and labels that no group shows."""
    root = ET.parse(svg_file).getroot()
    ids = {el.get("id") for el in root.iter() if el.get("id")}
    problems = []
    if xml:
        tissues = read_efp_xml(xml)
    else:
        mapped = {}
        if mapping:
            mapped, bad = read_mapping(mapping)
            problems += [f"Mapping line {n} is not 'group, label': {line}" for n, line in bad]
        tissues = [{"id": gid, "name": labs[0] if len(labs) == 1 else gid, "samples": labs,
                    "controls": []} for gid, labs in mapped.items()]
        layers = _samples_layers(root)
        if not layers:
            problems.append("The drawing has no #samples layer, so groups are matched anywhere in it.")
        problems += [f'"{el.get("id")}" treated as part of the samples layer (Inkscape renamed a copy).'
                     for el in layers if el.get("id") != "samples"]
        by_name = {}
        for lab in labels:
            by_name.setdefault(sanitise_label(lab), []).append(lab)
        named = set(mapped)
        # each element once, even where one samples layer sits inside another
        for el in dict.fromkeys(d for layer in (layers or [root]) for d in layer.iter()):
            gid = el.get("id")
            if _tag(el) != "g" or not gid or gid in named or _SAMPLES_LAYER.fullmatch(gid):
                continue
            hits = by_name.get(gid, [])
            if len(hits) == 1:
                tissues.append({"id": gid, "name": hits[0], "samples": hits, "controls": []})
                named.add(gid)
            elif hits:
                problems.append(f'Group "{gid}" matches several labels ({", ".join(hits)}); '
                                "pair it with one in a mapping list.")
        for layer in layers:
            for el in layer:
                gid = el.get("id")
                if (_tag(el) == "g" and gid and not _SAMPLES_LAYER.fullmatch(gid)
                        and not any(d.get("id") in named for d in el.iter())):
                    problems.append(f'Group "{gid}" matches no label.')
    known = set(labels)
    problems += _grey_outside_samples(root, tissues, known)
    for t in tissues:
        if t["id"] not in ids:
            problems.append(f'No element in the drawing has the id "{t["id"]}".')
        missing = [s for s in t["samples"] + t["controls"] if s not in known]
        if missing:
            problems.append(f'"{t["id"]}" names {", ".join(missing)}, which the data has no label for.')
    shown = {s for t in tissues if t["id"] in ids for s in t["samples"]}
    unshown = [lab for lab in labels if lab not in shown]
    if unshown:
        problems.append("Labels no group shows: " + ", ".join(unshown) + ".")
    return tissues, problems


def _grey_outside_samples(root, tissues, labels):
    """Report groups that look like cell types but that nothing colours: a <g>
    outside every samples layer (samples, samples-6, ...) whose own shapes are
    the placeholder grey #E6E6E6 (by their style, fill attribute or an
    ancestor's), as an imported drawing's groups are. Without a samples layer
    every group is matched already."""
    layers = set(_samples_layers(root))
    if not layers:
        return []
    coloured = {t["id"] for t in tissues if set(t["samples"]) & labels}
    found = []

    def own_fill(el):
        m = re.search(r"fill\s*:\s*([^;]+)", el.get("style", ""))
        return (m.group(1) if m else el.get("fill") or "").strip().lower()

    def walk(el, fill, inside, covered):
        fill = own_fill(el) or fill
        inside = inside or el in layers
        covered = covered or el.get("id") in coloured
        if (_tag(el) == "g" and el.get("id") and not inside and not covered
                and any(_tag(c) in _SHAPE_TAGS and (own_fill(c) or fill) == "#e6e6e6" for c in el)):
            found.append(f'Group "{el.get("id")}" looks like a cell type but sits outside the '
                         "samples layer (an imported drawing?).")
        for c in el:
            walk(c, fill, inside, covered)

    walk(root, "", False, False)
    return found


def color_from_tissues(svg_file, expression_dict, tissues, gene_name=None, opacity=1.0,
                       relative=False):
    """Colour each tissue's element, found by id anywhere in the drawing, with
    the mean of its samples. Same return value as color_svg().

    The arithmetic is v1's (the Lee branch of color_svg): the colour ceiling
    is the largest coloured value; in relative mode log2_max is the largest
    |value - control|, where a tissue's control is the mean of its group's
    <control> samples, or Mean_CTRL, and for Mean_CTRL the zero values are
    left out of that maximum when any value is above zero."""
    tree = ET.parse(svg_file)
    root = tree.getroot()
    order, by_id = {}, {}
    for i, el in enumerate(root.iter()):
        order[el] = i
        if el.get("id") and el.get("id") not in by_id:
            by_id[el.get("id")] = el

    mean_ctrl = expression_dict.get("Mean_CTRL")
    rows = []
    for t in tissues:
        el = by_id.get(t["id"])
        vals = [expression_dict[s] for s in t["samples"] if s in expression_dict]
        if el is None or not vals:
            continue
        cvals = [expression_dict[s] for s in t["controls"] if s in expression_dict]
        ctrl = sum(cvals) / len(cvals) if cvals else mean_ctrl
        rows.append((el, t, sum(vals) / len(vals), ctrl, bool(cvals)))
    rows.sort(key=lambda r: order[r[0]])

    if rows:
        colour_ceiling = max(r[2] for r in rows)
    else:
        rest = [v for k, v in expression_dict.items() if k != "Mean_CTRL"]
        colour_ceiling = max(rest) if rest else 1.0

    log2_max = 1.0
    if relative:
        own = [(v, c) for _, _, v, c, has in rows if has]
        pooled = [v for _, _, v, _, has in rows if not has]
        if any(v > 0 for v in pooled):
            pooled = [v for v in pooled if v > 0]
        diffs = [abs(v - c) for v, c in own + [(v, mean_ctrl) for v in pooled if v >= 0]
                 if v is not None and c is not None]
        log2_max = max(diffs) if diffs else 1.0

    cell_types_seen, umap_labels_by_ct = set(), {}
    for el, t, v, ctrl, has in rows:
        n = sum(s in expression_dict for s in t["samples"])
        head = t["name"] if n == 1 else f'{t["name"]} (mean of {n} cell types)'
        if relative:
            if ctrl is None:
                continue
            color = expression_to_color_relative(v, ctrl, log2_max)
            ctrl_line = (f'Control ({", ".join(t["controls"])})' if has
                         else "Mean control (CTRL)")
            tip = (f"{head}\nAvg expression: {v:.4f}\n{ctrl_line}: {ctrl:.4f}\n"
                   f"log\u2082 fold change: {(v - ctrl) / _LN2:.4f}")
        else:
            color = expression_to_color(v, colour_ceiling, "yellow_to_red")
            tip = f"{head}\nAvg expression: {v:.4f}"
        umap_label = "|".join(s for s in t["samples"] if s in expression_dict)
        cell_types_seen.add(t["name"])
        umap_labels_by_ct.setdefault(t["name"], set()).update(umap_label.split("|"))

        if _tag(el) in _SHAPE_TAGS:
            targets = [el]
        else:
            if el.get("fill", "").lower() == "none":
                el.attrib.pop("fill")
            targets = [c for c in el.iter() if c is not el and _tag(c) in _SHAPE_TAGS]
        for c in targets:
            _set_fill(c, color, opacity)
            for child in list(c):
                if _tag(child) == "title":
                    c.remove(child)
            c.set("data-tooltip", tip)
            c.set("class", (c.get("class", "") + " hoverable").strip())
            c.set("data-umap-celltype", umap_label)
            c.set("data-celltype", t["name"])

    if gene_name:
        add_gene_title(root, gene_name)
    if relative:
        names = {", ".join(t["controls"]) if has else "Mean CTRL" for _, t, _, _, has in rows}
        add_relative_legend_labeled(root, gene_name or "Expression", log2_max,
                                    control_label=names.pop() if len(names) == 1 else "control")
    else:
        add_legend(root, gene_name or "Expression", colour_ceiling)
    return tree, sorted(cell_types_seen), umap_labels_by_ct


def _set_fill(elem, color, opacity_val):
    """color_svg()'s set_fill(), at module level for color_from_tissues()."""
    style = elem.get("style", "")
    if "fill" in style:
        style = re.sub(r"fill\s*:[^;]+", f"fill:{color}", style)
        elem.set("style", style)
    else:
        elem.set("fill", color)
    if elem.get("fill", "").lower() == "none":
        elem.set("fill", color)
    elem.set("fill-opacity", str(opacity_val))


# ──────────────────────────────────────────────────────────────────────────────
# H5AD loader
# ──────────────────────────────────────────────────────────────────────────────


# def load_all(
#         h5ad_path,
#         gene_list,
#         cell_type_column_1,
#         cell_type_column_2=None,
#         umap_col="label_majorXcondition",
# ):
#     import anndata as ad
#     import numpy as np
#     import pandas as pd
#     import scipy.sparse as sp
#
#     print(f"Loading full H5AD from {h5ad_path}", file=sys.stderr)
#     adata = ad.read_h5ad(h5ad_path)
#     print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes", file=sys.stderr)
#
#     # ── Use logcounts layer as X if X is empty (e.g. Lee datasets) ───────
#     if "logcounts" in adata.layers:
#         import scipy.sparse as sp_check
#
#         x = adata.X
#         if (
#                 x is None
#                 or (sp_check.issparse(x) and x.nnz == 0)
#                 or (not sp_check.issparse(x) and x.sum() == 0)
#         ):
#             print("  X matrix empty — using logcounts layer", file=sys.stderr)
#             adata.X = adata.layers["logcounts"]
#
#     if cell_type_column_1 not in adata.obs.columns:
#         raise ValueError(
#             f"Column '{cell_type_column_1}' not found. Available: {list(adata.obs.columns)}"
#         )
#
#     tair_col = None
#     for candidate in ("TAIR_ID", "tair_id", "gene_id"):
#         if candidate in adata.var.columns:
#             tair_col = candidate
#             break
#
#     sym_to_tair = {}
#     tair_to_sym = {}
#     if tair_col:
#         for sym, tair in zip(adata.var_names, adata.var[tair_col]):
#             if isinstance(tair, str) and tair:
#                 sym_to_tair[sym.upper()] = tair.upper()
#                 tair_to_sym[tair.upper()] = sym
#
#     var_names_upper = {v.upper(): v for v in adata.var_names}
#
#     def resolve(query):
#         q = query.strip().upper()
#         if q in var_names_upper:
#             return var_names_upper[q]
#         if q in tair_to_sym:
#             return tair_to_sym[q]
#         return None
#
#     resolved = [r for g in gene_list if (r := resolve(g))]
#     if not resolved:
#         raise ValueError("No valid genes found in dataset.")
#
#     gene = resolved[0]
#     tair_id = sym_to_tair.get(gene.upper(), "")
#     display_name = (
#         f"{gene}/{tair_id}" if tair_id and tair_id.upper() != gene.upper() else gene
#     )
#
#     gene_idx = adata.var_names.get_loc(gene)
#
#     if cell_type_column_2 == "level_1_annotation_timed":
#         X_col = adata.X[:, gene_idx]
#         if sp.issparse(X_col):
#             X_col = X_col.toarray().ravel()
#         else:
#             X_col = np.asarray(X_col).ravel()
#         X_col = X_col.astype(float)
#
#         cell_types_l2 = adata.obs[cell_type_column_1].astype(str).to_numpy()
#         expression_dict = {
#             str(ct): float(np.mean(X_col[cell_types_l2 == ct]))
#             for ct in pd.unique(cell_types_l2)
#             if (cell_types_l2 == ct).sum() > 0
#         }
#         std_dict = {
#             str(ct): float(np.std(X_col[cell_types_l2 == ct]))
#             for ct in pd.unique(cell_types_l2)
#             if (cell_types_l2 == ct).sum() > 0
#         }
#
#         if cell_type_column_2 in adata.obs.columns:
#             cell_types_l1 = adata.obs[cell_type_column_2].astype(str).to_numpy()
#             for ct in pd.unique(cell_types_l1):
#                 mask = cell_types_l1 == ct
#                 if mask.sum() > 0:
#                     expression_dict[str(ct)] = float(np.mean(X_col[mask]))
#                     std_dict[str(ct)] = float(np.std(X_col[mask]))
#
#         _add_underscore_id_aliases(expression_dict, std_dict)
#         print(
#             f"  Gene: {display_name}  ({len(expression_dict)} groups, L1+L2)",
#             file=sys.stderr,
#         )
#
#     elif cell_type_column_2 == "Condition":
#         X_col = adata.X[:, gene_idx]
#         if sp.issparse(X_col):
#             X_col = X_col.toarray().ravel()
#         else:
#             X_col = np.asarray(X_col).ravel()
#         X_col = X_col.astype(float)
#
#         cell_types = adata.obs[cell_type_column_1].astype(str).to_numpy()
#         condition = adata.obs[cell_type_column_2].astype(str).to_numpy()
#
#         # Keys: "{Condition}_{CellAnnotation}" — Condition is the first part
#         # so that splitting on the first underscore always gives (cond, ct).
#         expression_dict = {
#             f"{cond}_{ct}": float(
#                 np.mean(X_col[(cell_types == ct) & (condition == cond)])
#             )
#             for ct in pd.unique(cell_types)
#             for cond in pd.unique(condition)
#             if ((cell_types == ct) & (condition == cond)).sum() > 0
#         }
#         std_dict = {
#             f"{cond}_{ct}": float(
#                 np.std(X_col[(cell_types == ct) & (condition == cond)])
#             )
#             for ct in pd.unique(cell_types)
#             for cond in pd.unique(condition)
#             if ((cell_types == ct) & (condition == cond)).sum() > 0
#         }
#         print(
#             f"  Gene: {display_name}  ({len(expression_dict)} groups, CAxCondition)",
#             file=sys.stderr,
#         )
#         print(f"  Sample keys: {list(expression_dict.keys())[:6]}", file=sys.stderr)
#
#     elif cell_type_column_2 == "Genotype":
#         X_col = adata.X[:, gene_idx]
#         if sp.issparse(X_col):
#             X_col = X_col.toarray().ravel()
#         else:
#             X_col = np.asarray(X_col).ravel()
#         X_col = X_col.astype(float)
#
#         expression_dict = {}
#         std_dict = {}
#
#         h5ad_to_id = {
#             "Col-0 (shr2)_Root endodermis": [
#                 "shr2_top_endodermis",
#                 "shr2_side_endodermis",
#                 "shr2_tip_endodermis",
#             ],
#             "Col-0 (shr2)_Collumella root cap": ["shr2_tip_columella"],
#             "Col-0 (shr2)_Lateral root cap": ["shr2_tip_lateral_root_cap"],
#             "Col-0 (shr2)_Phloem": ["shr2_top_phloem", "shr2_side_phloem"],
#             "Col-0 (shr2)_Root procambium": [
#                 "shr2_top_procambium",
#                 "shr2_side_procambium",
#             ],
#             "Col-0 (shr2)_Root cortex": [
#                 "shr2_tip_cortex",
#                 "shr2_top_cortex",
#                 "shr2_side_cortex",
#             ],
#             "Col-0 (shr2)_Xylem pole pericycle": ["shr2_xpp_circle"],
#             "Col-0 (shr2)_Protoxylem": ["shr2_proto_circle"],
#             "Col-0 (shr2)_Phloem pole pericycle": ["shr2_ppp_circle"],
#             "Col-0 (shr2)_Metaxylem": ["shr2_meta_circle"],
#             "Ler (scr4)_Root endodermis": [
#                 "scr4_top_endodermis",
#                 "scr4_side_endodermis",
#                 "scr4_tip_endodermis",
#             ],
#             "Ler (scr4)_Collumella root cap": ["scr4_tip_columella"],
#             "Ler (scr4)_Lateral root cap": ["scr4_tip_lateral_root_cap"],
#             "Ler (scr4)_Phloem": ["scr4_top_phloem", "scr4_side_phloem"],
#             "Ler (scr4)_Root procambium": [
#                 "scr4_top_procambium",
#                 "scr4_side_procambium",
#             ],
#             "Ler (scr4)_Root cortex": [
#                 "scr4_tip_cortex",
#                 "scr4_top_cortex",
#                 "scr4_side_cortex",
#             ],
#             "Ler (scr4)_Xylem pole pericycle": ["scr4_xpp_circle"],
#             "Ler (scr4)_Protoxylem": ["scr4_proto_circle"],
#             "Ler (scr4)_Phloem pole pericycle": ["scr4_ppp_circle"],
#             "Ler (scr4)_Metaxylem": ["scr4_meta_circle"],
#             "Col-0_Root endodermis": [
#                 "col0_top_endodermis",
#                 "col0_side_endodermis",
#                 "col0_tip_endodermis",
#             ],
#             "Col-0_Collumella root cap": ["col0_tip_columella"],
#             "Col-0_Lateral root cap": ["col0_tip_lateral_root_cap"],
#             "Col-0_Phloem": ["col0_top_phloem", "col0_side_phloem"],
#             "Col-0_Root procambium": ["col0_top_procambium", "col0_side_procambium"],
#             "Col-0_Root cortex": [
#                 "col0_tip_cortex",
#                 "col0_top_cortex",
#                 "col0_side_cortex",
#             ],
#             "Col-0_Xylem pole pericycle": ["col0_xpp_circle"],
#             "Col-0_Protoxylem": ["col0_proto_circle"],
#             "Col-0_Phloem pole pericycle": ["col0_ppp_circle"],
#             "Col-0_Metaxylem": ["col0_meta_circle"],
#         }
#
#         cell_types = adata.obs[cell_type_column_1].astype(str).to_numpy()
#         genotype = adata.obs[cell_type_column_2].astype(str).to_numpy()
#         intermediate_avg = {
#             f"{geno}_{ct}": float(
#                 np.mean(X_col[(cell_types == ct) & (genotype == geno)])
#             )
#             for ct in pd.unique(cell_types)
#             for geno in pd.unique(genotype)
#             if ((cell_types == ct) & (genotype == geno)).sum() > 0
#                and f"{geno}_{ct}" in h5ad_to_id.keys()
#         }
#         intermediate_std = {
#             f"{geno}_{ct}": float(
#                 np.std(X_col[(cell_types == ct) & (genotype == geno)])
#             )
#             for ct in pd.unique(cell_types)
#             for geno in pd.unique(genotype)
#             if ((cell_types == ct) & (genotype == geno)).sum() > 0
#                and f"{geno}_{ct}" in h5ad_to_id.keys()
#         }
#
#         for key in intermediate_avg.keys():
#             for pov in h5ad_to_id[key]:
#                 expression_dict[pov] = intermediate_avg[key]
#                 std_dict[pov] = intermediate_std[key]
#
#         # Synthetic xylem/phloem std: std of the mean of two independent
#         # groups (equal-weight) = sqrt((std_a^2 + std_b^2) / 4) — the same
#         # formula generate_pseudobulk_dumps.py's post_process_root() uses,
#         # so the CGI/CLI path and the pseudobulk-dump path agree here too.
#         for prefix in ("shr2", "scr4", "col0"):
#             if (
#                     f"{prefix}_proto_circle" not in expression_dict
#                     or f"{prefix}_meta_circle" not in expression_dict
#             ):
#                 continue
#             expression_dict[f"{prefix}_top_xylem"] = (
#                                                              expression_dict[f"{prefix}_proto_circle"]
#                                                              + expression_dict[f"{prefix}_meta_circle"]
#                                                      ) / 2
#             std_dict[f"{prefix}_top_xylem"] = (
#                                                       (
#                                                               std_dict[f"{prefix}_proto_circle"] ** 2
#                                                               + std_dict[f"{prefix}_meta_circle"] ** 2
#                                                       )
#                                                       / 4
#                                               ) ** 0.5
#             expression_dict[f"{prefix}_side_xylem"] = expression_dict[
#                 f"{prefix}_top_xylem"
#             ]
#             std_dict[f"{prefix}_side_xylem"] = std_dict[f"{prefix}_top_xylem"]
#             expression_dict[f"{prefix}_top_phloem"] = (
#                                                               expression_dict[f"{prefix}_xpp_circle"]
#                                                               + expression_dict[f"{prefix}_ppp_circle"]
#                                                       ) / 2
#             std_dict[f"{prefix}_top_phloem"] = (
#                                                        (
#                                                                std_dict[f"{prefix}_xpp_circle"] ** 2
#                                                                + std_dict[f"{prefix}_ppp_circle"] ** 2
#                                                        )
#                                                        / 4
#                                                ) ** 0.5
#             expression_dict[f"{prefix}_side_phloem"] = expression_dict[
#                 f"{prefix}_top_phloem"
#             ]
#             std_dict[f"{prefix}_side_phloem"] = std_dict[f"{prefix}_top_phloem"]
#
#     else:
#         X_col = adata.X[:, gene_idx]
#         if sp.issparse(X_col):
#             X_col = X_col.toarray().ravel()
#         else:
#             X_col = np.asarray(X_col).ravel()
#         X_col = X_col.astype(float)
#
#         cell_types = adata.obs[cell_type_column_1].astype(str).to_numpy()
#         unique_cell_types = pd.unique(cell_types)
#
#         expression_dict = {
#             str(ct): float(np.mean(X_col[cell_types == ct]))
#             for ct in unique_cell_types
#             if (cell_types == ct).sum() > 0
#         }
#         std_dict = {
#             str(ct): float(np.std(X_col[cell_types == ct]))
#             for ct in unique_cell_types
#             if (cell_types == ct).sum() > 0
#         }
#         _add_underscore_id_aliases(expression_dict, std_dict)
#
#     print(
#         f"  Gene: {display_name}  ({len(expression_dict)} cell-type groups)",
#         file=sys.stderr,
#     )
#
#     # ── UMAP ─────────────────────────────────────────────────────────────────
#     umap_data = None
#
#     if "X_umap" in adata.obsm:
#         umap_col_actual = (
#             umap_col if umap_col in adata.obs.columns else cell_type_column_1
#         )
#         umap = np.asarray(adata.obsm["X_umap"])[:, :2].astype(float)
#         labels = adata.obs[umap_col_actual].astype(str).to_numpy()
#
#         X_col_full = adata.X[:, gene_idx]
#         if sp.issparse(X_col_full):
#             X_col_full = X_col_full.toarray().ravel()
#
#         umap_df = pd.DataFrame(
#             {
#                 "UMAP_1": umap[:, 0],
#                 "UMAP_2": umap[:, 1],
#                 "cell_type": labels,
#                 "gene_expression": X_col_full.astype(float),
#             }
#         )
#         umap_data = umap_df.replace([np.inf, -np.inf], np.nan).dropna(
#             subset=["UMAP_1", "UMAP_2", "gene_expression"]
#         )
#         print(f"  UMAP rows loaded: {len(umap_data):,}", file=sys.stderr)
#     else:
#         print(
#             "  Warning: X_umap not found — UMAP panel will be skipped", file=sys.stderr
#         )
#
#     print(
#         f"  Final UMAP dataframe size: {len(umap_data) if umap_data is not None else 0:,}",
#         file=sys.stderr,
#     )
#     return expression_dict, display_name, umap_data, std_dict


# ──────────────────────────────────────────────────────────────────────────────
# API-based loader — replaces load_all() in every mode
# ──────────────────────────────────────────────────────────────────────────────

# The one error string both endpoints share for a valid gene that has no
# data in this database. Any other failure means the service is unavailable,
# or (after gene validation) a wrong database name or a contract change.
_NO_DATA_ERROR = "There are no data found for the given gene"
_NO_DATA_MESSAGE = "No expression data for this gene in this dataset."
_UNAVAILABLE_MESSAGE = "The data service is unavailable; try again shortly."


class NoDataError(Exception):
    """The API has no data for this gene in this database."""


class ServiceError(Exception):
    """The API was unreachable, or failed with anything but no-data."""


def _api_get(url):
    """GET a BAR_API endpoint and return its "data". Failures are told apart
    by the error string, never the status code."""
    import requests

    try:
        resp = requests.get(url, timeout=(3, 15))
        body = resp.json()
    except (requests.RequestException, ValueError) as e:
        raise ServiceError(f"{url}: {e}")
    if body.get("wasSuccessful"):
        return body["data"]
    if body.get("error") == _NO_DATA_ERROR:
        raise NoDataError(url)
    raise ServiceError(f"{url}: HTTP {resp.status_code}: {body.get('error')}")


def _failure_message(e):
    """Log a failed page load to stderr and return the one-line message to
    show for it. Call from inside the except block."""
    if isinstance(e, NoDataError):
        print(f"  No data: {e}", file=sys.stderr)
        return _NO_DATA_MESSAGE
    if isinstance(e, ServiceError):
        print(f"  Data service error: {e}", file=sys.stderr)
    else:
        import traceback

        traceback.print_exc()
    return _UNAVAILABLE_MESSAGE


def load_all_from_api(ds_key, gene_id):
    """
    Fetch expression and UMAP data from BAR_API instead of reading h5ad
    files.  Returns an (expression_dict, gene_name, umap_df,
    std_dict) quadruple — std_dict adds a std_dict (see below) on top of
    the (expression_dict, gene_name, umap_df) triple load_all() returns.

    Expression endpoint:
        GET /gene_expression/expression/{expr_db}/{gene_id}
        Returns {"gene_id", "probset_id", "database", "record_count",
        "data": [{"name", "value", "value_std"}]}, with value and value_std
        as strings. std_dict is keyed identically to expression_dict, and
        gene_id is used as the display name.

    UMAP endpoints:
        GET /umap_gene_expression/{umap_db}
        Returns {cell_id: {"umap_1", "umap_2", "cell_type"}}, the same for
        every gene.
        GET /umap_gene_expression/{umap_db}/{gene_id}
        Returns {cell_id: value}. Sparse: an absent cell_id is a zero.

    expression_dict (and therefore std_dict) is the SAME pseudobulk source
    the SVG hover tooltips are built from (see color_svg's raw_val()) — so
    a UMAP cell-type row's mean/std and its SVG hover's "Avg expression"
    are guaranteed to agree; there is no separate computation from the
    per-cell UMAP sample.
    """
    import pandas as pd
    import numpy as np

    db_map = API_DATABASE_MAP.get(ds_key)
    if db_map is None:
        raise ValueError(f"Dataset '{ds_key}' has no API database mapping.")

    expr_db, umap_db = db_map

    # ── Expression (pseudobulk) ──────────────────────────────────────────
    expression_dict = {}
    std_dict = {}

    if expr_db is None:
        raise ValueError(
            f"No pseudobulk database configured for '{ds_key}'. "
            f"Load the SQL dump first or add the mapping to API_DATABASE_MAP."
        )

    expr_url = f"{BAR_API_BASE}/gene_expression/expression/{expr_db}/{gene_id}"
    print(f"  Fetching expression: {expr_url}", file=sys.stderr)
    data = _api_get(expr_url)
    gene_name = data["gene_id"]
    rows = data["data"]

    if not rows:
        raise ValueError(
            f"No expression data returned for {gene_id} in {expr_db}. "
            f"Is the gene ID correct and the SQL dump loaded?"
        )

    for row in rows:
        expression_dict[row["name"]] = float(row["value"])
        std_dict[row["name"]] = float(row["value_std"])

    if ds_key == "at_seed_martin":
        _aggregate_seed_3dap_groups(expression_dict)

    # Alias every space-containing data_bot_id with an underscore-joined
    # version too (e.g. "Shoot apical meristem" -> also usable as
    # "Shoot_apical_meristem"). SVG group ids across these single-column
    # datasets are underscore-joined, but the pseudobulk dump's data_bot_id
    # is the raw obs cell-type string verbatim (spaces intact) — this was
    # previously only applied for at_seed_martin, so any other dataset with
    # a multi-word cell-type name (e.g. Zhang's "Shoot apical meristem",
    # or Lee flower's "Developing ovule") never matched its SVG id at all.
    # Safe to apply unconditionally: setdefault only adds new alias keys,
    # never touches or overwrites an existing one.
    _add_underscore_id_aliases(expression_dict, std_dict)

    print(
        f"  Expression: {len(expression_dict)} cell-type groups from API",
        file=sys.stderr,
    )

    # ── UMAP ─────────────────────────────────────────────────────────────
    # Both responses key cells by string cell_id. The coordinates are the
    # same for every gene, so they're fetched once, and only after the gene
    # call succeeds; a coordinate with no expression key is a zero.
    umap_data = None

    if umap_db is not None:
        cells_url = f"{BAR_API_BASE}/umap_gene_expression/{umap_db}/{gene_id}"
        coords_url = f"{BAR_API_BASE}/umap_gene_expression/{umap_db}"
        print(f"  Fetching UMAP expression: {cells_url}", file=sys.stderr)

        try:
            cell_expr = _api_get(cells_url)
            print(f"  Fetching UMAP coordinates: {coords_url}", file=sys.stderr)
            coords = _api_get(coords_url)
            umap_data = pd.DataFrame(
                {
                    "UMAP_1": [float(c["umap_1"]) for c in coords.values()],
                    "UMAP_2": [float(c["umap_2"]) for c in coords.values()],
                    "cell_type": [str(c["cell_type"]) for c in coords.values()],
                    "gene_expression": [
                        float(cell_expr.get(cell_id, 0)) for cell_id in coords
                    ],
                }
            )
            umap_data = umap_data.replace([np.inf, -np.inf], np.nan).dropna(
                subset=["UMAP_1", "UMAP_2", "gene_expression"]
            )
            print(f"  UMAP rows loaded: {len(umap_data):,}", file=sys.stderr)
        except Exception as e:
            # No data or any failure: the eFP still renders, and build_html
            # shows the no-UMAP message in place of the plot.
            print(f"  UMAP skipped ({type(e).__name__}: {e})", file=sys.stderr)
    else:
        print(
            f"  No UMAP database configured for '{ds_key}' — skipping", file=sys.stderr
        )

    return expression_dict, gene_name, umap_data, std_dict


# ──────────────────────────────────────────────────────────────────────────────
# UMAP Plotly figure → HTML div string
# ──────────────────────────────────────────────────────────────────────────────


def build_umap_div(
    umap_df, gene_name, expression_dict=None, std_dict=None, conditions=None
):
    """
    expression_dict / std_dict, when supplied, are the SAME pseudobulk
    dicts color_svg() uses for SVG hover tooltips (see load_all_from_api's
    docstring) — looked up here by the UMAP row's cell_type string, which
    is expected to already match the pseudobulk data_bot_id naming
    convention. Passing them in means each dropdown row (other than
    "All Cells") shows a mean/std pulled directly from the pseudobulk
    dump rather than recomputed from the UMAP's own (sampled) per-cell
    points, so the two numbers can never disagree.

    conditions, when given, means each cell type has one pseudobulk row per
    condition, keyed "{condition}_{cell_type}" (NIE); the label then lists
    μ±σ for every condition instead of a single pair.
    """
    import plotly.graph_objects as go
    import numpy as np

    if umap_df is None or len(umap_df) == 0:
        return "<div style='padding:20px;color:#b00'>No UMAP points available.</div>"

    x_all = umap_df["UMAP_1"].to_numpy(dtype=float)
    y_all = umap_df["UMAP_2"].to_numpy(dtype=float)
    expr_all = umap_df["gene_expression"].to_numpy(dtype=float)
    labels_all = umap_df["cell_type"].astype(str).to_numpy()

    cell_types = sorted(umap_df["cell_type"].astype(str).unique())

    # ── Pseudobulk mean/std for each dropdown row (never for "All Cells") ──
    def _stats_label(ct):
        if conditions and expression_dict and std_dict:
            parts = []
            for c in conditions:
                key = f"{c}_{ct}"
                if key in expression_dict and key in std_dict:
                    parts.append(
                        f"{c} {expression_dict[key]:.3f}±{std_dict[key]:.3f}"
                    )
            joined = " · ".join(parts)
            return f"{ct}  ({joined})" if parts else ct
        mean = expression_dict.get(ct) if expression_dict else None
        std = std_dict.get(ct) if std_dict else None
        if mean is None:
            return ct
        if std is not None:
            return f"{ct}  (\u03bc={mean:.4f}, \u03c3={std:.4f})"
        return f"{ct}  (\u03bc={mean:.4f})"

    if expression_dict:
        n_matched = sum(1 for ct in cell_types if _stats_label(ct) != ct)
        print(
            f"  UMAP dropdown stats: {n_matched}/{len(cell_types)} cell "
            f"types matched pseudobulk rows",
            file=sys.stderr,
        )
        if n_matched < len(cell_types):
            unmatched = [ct for ct in cell_types if _stats_label(ct) == ct][:5]
            print(f"    unmatched (sample): {unmatched}", file=sys.stderr)

    fig = go.Figure()

    fig.add_trace(
        go.Scattergl(
            x=x_all,
            y=y_all,
            mode="markers",
            marker=dict(
                size=6,
                color=expr_all,
                colorscale=[[0.0, "#ffff00"], [1.0, "#ff0000"]],
                showscale=True,
                colorbar=dict(title=f"{gene_name}<br>Expression"),
                opacity=0.6,
                line=dict(width=0.5, color="rgba(0,0,0,0.35)"),
            ),
            # selected/unselected styling lets JS spotlight one cell type via
            # selectedpoints without needing a separate trace per cell type.
            selected=dict(marker=dict(opacity=0.95)),
            unselected=dict(marker=dict(opacity=0.08)),
            customdata=np.column_stack([labels_all, expr_all]),
            hovertemplate=(
                "<b>%{customdata[0]}</b><br>"
                "UMAP1: %{x:.2f}<br>"
                "UMAP2: %{y:.2f}<br>"
                "Expression: %{customdata[1]:.4f}<extra></extra>"
            ),
            name="All Cells",
            visible=True,
        )
    )

    for ct in cell_types:
        ct_mask = labels_all == ct
        fig.add_trace(
            go.Scattergl(
                x=x_all[ct_mask],
                y=y_all[ct_mask],
                mode="markers",
                marker=dict(
                    size=9,
                    color="#1a6fcc",
                    line=dict(width=0.5, color="#0a3d6b"),
                    opacity=1.0,
                ),
                customdata=np.column_stack([labels_all[ct_mask], expr_all[ct_mask]]),
                hovertemplate=(
                    "<b>%{customdata[0]}</b><br>"
                    "UMAP1: %{x:.2f}<br>"
                    "UMAP2: %{y:.2f}<br>"
                    "Expression: %{customdata[1]:.4f}<extra></extra>"
                ),
                name=ct,
                visible=False,
            )
        )

    pad = 0.5
    x_min = float(np.min(x_all)) - pad
    x_max = float(np.max(x_all)) + pad
    y_min = float(np.min(y_all)) - pad
    y_max = float(np.max(y_all)) + pad

    buttons = [
        {
            "label": "All Cells",
            "method": "update",
            "args": [
                {"visible": [True] + [False] * len(cell_types)},
                {
                    "title": {"text": f"UMAP - All Cells - {gene_name}"},
                    "xaxis": {"range": [x_min, x_max], "title": "UMAP_1"},
                    "yaxis": {"range": [y_min, y_max], "title": "UMAP_2"},
                },
            ],
        }
    ]

    for i, ct in enumerate(cell_types):
        visible = [True] + [False] * len(cell_types)
        visible[i + 1] = True

        buttons.append(
            {
                "label": _stats_label(ct),
                "method": "update",
                "args": [
                    {"visible": visible},
                    {
                        "title": {"text": f"UMAP - {ct} highlighted - {gene_name}"},
                        "xaxis": {"range": [x_min, x_max], "title": "UMAP_1"},
                        "yaxis": {"range": [y_min, y_max], "title": "UMAP_2"},
                    },
                ],
            }
        )

    fig.update_layout(
        updatemenus=[
            dict(
                buttons=buttons,
                direction="down",
                pad={"r": 10, "t": 10},
                showactive=True,
                x=0.01,
                xanchor="left",
                y=0.99,
                yanchor="top",
                bgcolor="white",
                bordercolor="gray",
                borderwidth=1,
            )
        ],
        title={"text": f"UMAP - All Cells - {gene_name}"},
        xaxis=dict(title="UMAP_1", range=[x_min, x_max]),
        yaxis=dict(title="UMAP_2", range=[y_min, y_max]),
        template="plotly_white",
        plot_bgcolor="#f2f2f2",
        paper_bgcolor="#ffffff",
        showlegend=False,
        height=650,
        margin=dict(t=60, b=40, l=40, r=40),
    )

    return fig.to_html(full_html=False, include_plotlyjs=_PLOTLY_SRC or "cdn", div_id="umap-plot")


def build_violin_div(umap_df, gene_name, groups=None):
    """
    Plotly violin plot showing per-cell expression distributions by cell type.
    Complements the pseudobulk eFP SVG by revealing distributional shape
    (bimodality, outliers, zero-inflation, spread).

    Handles zero-inflated scRNA-seq data by:
      - Using bandwidth > 0 so the KDE doesn't collapse to a line
      - Showing the % of expressing cells in hover annotations
      - Providing interactive buttons to toggle the point display

    Parameters
    ----------
    umap_df : pd.DataFrame
        Must have columns 'cell_type' and 'gene_expression'.
    gene_name : str
        Gene display name for the title.
    groups : dict[str, set[str]] | None
        Highlight option -> the UMAP labels its eFP shapes link to (from
        color_svg). One violin per option, holding exactly the cells that
        option highlights on the UMAP. Options with no UMAP labels, or whose
        labels all belong to other options (e.g. natanella's "Phloem (avg)"),
        are left out so no cell is counted twice. Without groups (or if none
        remain), one violin per UMAP cell type. Sorted by descending median.

    Returns an HTML div string (no full page, no plotly.js include —
    relies on the UMAP section having already loaded plotly via CDN).
    """
    import plotly.graph_objects as go
    import numpy as np

    if umap_df is None or len(umap_df) == 0:
        return ""

    ct_col = umap_df["cell_type"].astype(str)
    expr_col = umap_df["gene_expression"].to_numpy(dtype=float)

    # ── One violin per Highlight option ──────────────────────────────────
    available = set(ct_col.unique())
    labels_by_name = {}
    for name, labels in sorted((groups or {}).items()):
        if labels & available:
            labels_by_name[name] = labels & available
    # Largest first, so an aggregate option ("Xylem (combined)") is dropped
    # rather than the single cell types it covers.
    for name in sorted(labels_by_name, key=lambda n: -len(labels_by_name[n])):
        others = set().union(
            *(labels for other, labels in labels_by_name.items() if other != name)
        )
        if labels_by_name[name] <= others:
            del labels_by_name[name]
    if not labels_by_name:
        labels_by_name = {ct: {ct} for ct in sorted(available)}
    masks = {
        name: ct_col.isin(labels).to_numpy()
        for name, labels in labels_by_name.items()
    }
    cell_types = list(masks)

    # Sort by median expression descending so the most-expressed cell
    # types appear on the left — easier to scan visually.
    ct_medians = {}
    for ct in cell_types:
        vals = expr_col[masks[ct]]
        ct_medians[ct] = float(np.median(vals)) if len(vals) else 0.0
    cell_types = sorted(cell_types, key=lambda c: ct_medians[c], reverse=True)

    if not cell_types:
        return ""

    # ── Compute stats for annotations ────────────────────────────────────
    ct_stats = {}
    for ct in cell_types:
        vals = expr_col[masks[ct]]
        n = len(vals)
        n_expr = int(np.sum(vals > 0))
        pct = (n_expr / n * 100) if n else 0.0
        ct_stats[ct] = {
            "n": n,
            "n_expr": n_expr,
            "pct": pct,
            "mean": float(np.mean(vals)) if n else 0.0,
            "median": float(np.median(vals)) if n else 0.0,
            "max": float(np.max(vals)) if n else 0.0,
        }

    # ── Compute a sensible global bandwidth ──────────────────────────────
    # When data is zero-inflated, the default Plotly bandwidth collapses
    # to near-zero, rendering a flat line instead of a violin shape.
    # We set a minimum bandwidth based on the global range of non-zero
    # expression values so the KDE always produces a visible curve.
    all_nonzero = expr_col[expr_col > 0]
    if len(all_nonzero) > 1:
        global_range = float(np.ptp(all_nonzero))
        global_std = float(np.std(all_nonzero))
        # Silverman-like minimum: ensure visible width even for sparse data
        min_bw = max(global_range * 0.05, global_std * 0.3, 0.01)
    else:
        min_bw = 0.1

    # ── Build figure ─────────────────────────────────────────────────────
    fig = go.Figure()

    colors = [
        "#636EFA",
        "#EF553B",
        "#00CC96",
        "#AB63FA",
        "#FFA15A",
        "#19D3F3",
        "#FF6692",
        "#B6E880",
        "#FF97FF",
        "#FECB52",
    ]

    for i, ct in enumerate(cell_types):
        vals = expr_col[masks[ct]]
        s = ct_stats[ct]
        color = colors[i % len(colors)]

        # Per-cell-type bandwidth: use the larger of the per-group
        # Silverman estimate and the global minimum so the violin is
        # always visible.
        nz = vals[vals > 0]
        if len(nz) > 1:
            ct_bw = max(float(np.std(nz)) * 0.5, min_bw)
        else:
            ct_bw = min_bw

        fig.add_trace(
            go.Violin(
                y=vals,
                name=ct,
                box_visible=True,
                meanline_visible=True,
                points="outliers",
                pointpos=0,
                jitter=0.4,
                bandwidth=ct_bw,
                hoveron="violins+points",
                hoverinfo="y+name",
                scalemode="width",
                spanmode="soft",
                marker=dict(size=3, color=color, opacity=0.5),
                line=dict(color=color),
                fillcolor=color,
                opacity=0.7,
                customdata=[
                               [s["n"], s["n_expr"], s["pct"], s["mean"], s["median"], s["max"]]
                           ]
                           * len(vals),
                hovertemplate=(
                    "<b>%{fullData.name}</b><br>"
                    "Expression: %{y:.3f}<br>"
                    "Cells: %{customdata[0]:,} "
                    "(%{customdata[2]:.1f}% expressing)<br>"
                    "Mean: %{customdata[3]:.3f} · "
                    "Median: %{customdata[4]:.3f}<br>"
                    "<extra></extra>"
                ),
            )
        )

    # ── Annotation bar: % expressing per cell type ───────────────────────
    annotations = []
    for i, ct in enumerate(cell_types):
        s = ct_stats[ct]
        annotations.append(
            dict(
                x=i,
                y=s["max"] + (s["max"] * 0.08 if s["max"] > 0 else 0.05),
                text=f"<b>{s['pct']:.0f}%</b>",
                showarrow=False,
                font=dict(size=10, color="#555"),
                yanchor="bottom",
            )
        )

    # ── Interactive buttons ──────────────────────────────────────────────
    fig.update_layout(
        title=dict(
            text=(
                f"Per-Cell Expression Distribution — {gene_name}"
                f"<br><sup style='color:#888'>Percentages show fraction "
                f"of expressing cells (> 0) per cell type</sup>"
            ),
            font=dict(size=15),
        ),
        yaxis_title="ln(1 + CP10K)",
        xaxis_title="Cell Type",
        template="plotly_white",
        showlegend=False,
        height=520,
        margin=dict(t=90, b=140, l=60, r=40),
        xaxis=dict(tickangle=-45),
        violinmode="group",
        annotations=annotations,
        # Toggle buttons for point display
        updatemenus=[
            # Points toggle
            dict(
                type="buttons",
                direction="left",
                x=1.0,
                xanchor="right",
                y=1.15,
                yanchor="top",
                showactive=True,
                buttons=[
                    dict(
                        label="Outliers",
                        method="restyle",
                        args=[{"points": "outliers", "jitter": 0.4, "pointpos": 0}],
                    ),
                    dict(
                        label="All Points",
                        method="restyle",
                        args=[{"points": "all", "jitter": 0.4, "pointpos": 0}],
                    ),
                    dict(label="No Points", method="restyle", args=[{"points": False}]),
                ],
                font=dict(size=11),
                pad=dict(r=5, t=0),
            ),
        ],
    )

    # include_plotlyjs=False because the UMAP div above already loads it
    # via CDN.  If UMAP is absent, we fall back to 'cdn' so the script
    # tag is still emitted (see build_html integration below).
    return fig.to_html(full_html=False, include_plotlyjs=False)


TOOLTIP_JS = """
<style>
  #efp-tooltip {
    position: fixed;
    background: rgba(30,30,30,0.92);
    color: #fff;
    padding: 7px 11px;
    border-radius: 5px;
    font-size: 13px;
    font-family: monospace;
    pointer-events: none;
    white-space: pre;
    z-index: 9999;
    display: none;
    box-shadow: 0 2px 8px rgba(0,0,0,0.35);
    line-height: 1.5;
  }
  .hoverable {
    cursor: pointer;
  }
  .group-hover-active {
    transition: stroke-width 0.1s, stroke 0.1s;
  }
  .celltype-dim {
    opacity: 0.12;
    transition: opacity 0.15s;
  }
  .celltype-highlight {
    stroke: #111111 !important;
    stroke-width: 2.5px !important;
    filter: drop-shadow(0 0 4px rgba(0,0,0,0.55));
    transition: opacity 0.15s;
  }
</style>
<div id="efp-tooltip"></div>
<script>
  const tooltip = document.getElementById('efp-tooltip');

  document.addEventListener('mousemove', function(e) {
    const el = e.target;
    const tip = el.getAttribute('data-tooltip');
    if (tip) {
      tooltip.textContent = tip;
      tooltip.style.display = 'block';
      const pad = 14;
      let x = e.clientX + pad;
      let y = e.clientY + pad;
      if (x + tooltip.offsetWidth > window.innerWidth)  x = e.clientX - tooltip.offsetWidth - pad;
      if (y + tooltip.offsetHeight > window.innerHeight) y = e.clientY - tooltip.offsetHeight - pad;
      tooltip.style.left = x + 'px';
      tooltip.style.top  = y + 'px';
    } else {
      tooltip.style.display = 'none';
    }
  });

  document.addEventListener('mouseleave', function() {
    tooltip.style.display = 'none';
  }, true);

  function attachHoverableListeners() {
    // Listen on every <path>, <circle> and <polygon> inside the SVG container
    // (the rosette 21d template draws its cells as polygons).
    // Only shapes color_svg actually colored get the 'hoverable' class
    // (added by add_tooltip). Some SVGs — natanella's included — render
    // legend captions as <path> text outlines too; without this scoping
    // those decorative paths would also get mouseenter/mouseleave
    // listeners, bolding every sibling caption's stroke and firing a
    // spurious scheduleUmapHighlight(null) on hover.
    document.querySelectorAll('#svg-string path.hoverable, #svg-string circle.hoverable, #svg-string polygon.hoverable').forEach(function(el) {
      if (el.dataset.hoverBound) return;
      el.dataset.hoverBound = '1';

      el.addEventListener('mouseenter', function() {
        // Immediate parent <g> — this is the cell-type group
        var group = el.parentElement;
        if (!group || group.tagName.toLowerCase() !== 'g') return;

        // Highlight all direct child paths/circles/polygons in this <g>
        group.querySelectorAll(':scope > path, :scope > circle, :scope > polygon').forEach(function(sib) {
          if (!sib.dataset.origStroke) {
            sib.dataset.origStroke = sib.getAttribute('stroke-width') || '1';
            sib.dataset.origStrokeColor = sib.getAttribute('stroke') || '';
          }
          sib.setAttribute('stroke-width', parseFloat(sib.dataset.origStroke) + 2);
          sib.setAttribute('stroke', '#333');
          sib.classList.add('group-hover-active');
        });

        // Mirror the hover onto the UMAP below (debounced — see
        // scheduleUmapHighlight — so fast mouse movement across many
        // SVG shapes doesn't fire a Plotly restyle per pixel).
        // data-umap-celltype takes priority over the plain data-celltype
        // when set: it is the pseudobulk name that coloured the shape (the
        // UMAP labels are pseudobulk names), or a pipe-separated list where
        // one shape stands for several labels (the seed dataset's coarse
        // 3DAP shapes, natanella's combined Phloem). Natanella's other
        // shapes fall back to data-celltype, which matches its plain UMAP
        // cell-type labels.
        scheduleUmapHighlight(el.getAttribute('data-umap-celltype') || el.getAttribute('data-celltype'));
      });

      el.addEventListener('mouseleave', function() {
        document.querySelectorAll('.group-hover-active').forEach(function(sib) {
          sib.setAttribute('stroke-width', sib.dataset.origStroke || '1');
          if (sib.dataset.origStrokeColor) {
            sib.setAttribute('stroke', sib.dataset.origStrokeColor);
          } else {
            sib.removeAttribute('stroke');
          }
          sib.classList.remove('group-hover-active');
        });

        scheduleUmapHighlight(null);
      });
    });
  }
  attachHoverableListeners();

  /* ── SVG-hover → UMAP highlight ─────────────────────────────────────
     Debounced so rapidly sweeping the mouse across many SVG shapes
     coalesces into a single Plotly.restyle call instead of one per
     mouseenter/mouseleave, which is what actually causes the UI to
     lag when someone hovers quickly. */
  let __umapCellIndex = null;   // { cellType: [pointIndices...] }
  let __umapHoverTimer = null;
  let __umapBase = null;        // the Highlight dropdown's UMAP label(s), if any
  const UMAP_HOVER_DEBOUNCE_MS = 45;

  function buildUmapCellIndex() {
    const gd = document.getElementById('umap-plot');
    if (!gd || !gd.data || !gd.data[0] || !gd.data[0].customdata) return;
    const cd = gd.data[0].customdata;
    const idx = {};
    for (let i = 0; i < cd.length; i++) {
      const ct = cd[i][0];
      (idx[ct] || (idx[ct] = [])).push(i);
    }
    __umapCellIndex = idx;
  }

  // cellType may be a single label or several pipe-separated ones (e.g. the
  // seed dataset's coarse 3DAP shapes) — gather every matching point.
  function umapPoints(cellType) {
    let points = [];
    (cellType || '').split('|').forEach(function(k) {
      const idx = __umapCellIndex[k];
      if (idx) points = points.concat(idx);
    });
    return points;
  }

  function scheduleUmapHighlight(cellType) {
    const gd = document.getElementById('umap-plot');
    if (!gd) return;
    if (__umapHoverTimer) clearTimeout(__umapHoverTimer);
    __umapHoverTimer = setTimeout(function() {
      __umapHoverTimer = null;
      if (!__umapCellIndex) buildUmapCellIndex();
      if (!__umapCellIndex) return;
      // Leaving a shape, or hovering one with no UMAP label, returns to the
      // Highlight dropdown's selection (or no highlight) instead of dimming
      // every point.
      let points = umapPoints(cellType);
      if (!points.length) points = umapPoints(__umapBase);
      Plotly.restyle(gd, { selectedpoints: [points.length ? points : null] }, [0]);
    }, UMAP_HOVER_DEBOUNCE_MS);
  }

  // The Highlight dropdown's UMAP selection, which hovering returns to.
  function setUmapBase(cellType) {
    __umapBase = cellType || null;
    scheduleUmapHighlight(null);
  }
</script>
"""


# ──────────────────────────────────────────────────────────────────────────────
# HTML page builder
# ──────────────────────────────────────────────────────────────────────────────


def build_html(
        svg_string,
        umap_div,
        gene_name,
        active_ds_key,
        active_col,
        relative_svg_string=None,
        cell_types=None,
        violin_div=None,
        message=None,
        note=None,
        gene_box=True,
):
    # A message page keeps the header and search form, shows the message
    # where the eFP would be, and has no UMAP or violin sections.
    if message:
        svg_string = f'<div class="page-message">{message}</div>'
    svg_container_class = ' class="message"' if message else ""
    title_suffix = f" - {gene_name}" if gene_name else ""
    # Navbar: the gene (when there is one) and the dataset it's shown for.
    header_context = " · ".join(
        part for part in (gene_name, DATASETS[active_ds_key]["label"]) if part
    )

    cellxgene_link = ""
    pub_link = ""
    art_source_info = ""

    if active_ds_key == "arabidopsis_nat":
        pub_link = "https://www.nature.com/articles/s41467-025-63467-2"
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/view/Natanella_integrated_object.h5ad/"
    elif active_ds_key == "rice":
        pub_link = "<i>publication not yet released</i>"
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/view/OsLeafStressIntegrated.h5ad/"
    elif active_ds_key == "at_root_rs":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/view/at_root_shahan.h5ad/"
        pub_link = "https://www.cell.com/developmental-cell/fulltext/S1534-5807(22)00033-8"
    elif active_ds_key == "at_seed_martin":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/view/at_seed_martin.h5ad/"
        pub_link = "https://www.nature.com/articles/s41477-026-02295-8"
    elif active_ds_key == "at_flower_lee":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/view/at_flower_lee.h5ad/"
        pub_link = "https://www.nature.com/articles/s41477-025-02072-z"
        art_source_info = \
            f"""
            The flower illustration template is obtained from the following resource:
            <ul>
                <li>
                    <a href="https://link.springer.com/article/10.1007/s00497-018-0324-7">
                        https://link.springer.com/article/10.1007/s00497-018-0324-7
                    </a>
                </li>
            </ul>
            """
    elif active_ds_key == "at_silique_lee":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/view/at_silique_lee.h5ad/"
        pub_link = "https://www.nature.com/articles/s41477-025-02072-z"
        art_source_info = \
            f"""
            The silique illustration templates are obtained from the following resources:
            <ul>
                <li>
                    <a href="https://www.sciencedirect.com/science/chapter/bookseries/abs/pii/S0091679X2030128X">
                        https://www.sciencedirect.com/science/chapter/bookseries/abs/pii/S0091679X2030128X
                    </a>
                </li>
                <li>
                    <a href="https://seedgenes.org/Tutorial.html">
                        https://seedgenes.org/Tutorial.html
                    </a>
                </li>
            </ul>
            """
    elif active_ds_key == "at_stem_lee":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/view/at_stem_lee.h5ad/"
        pub_link = "https://www.nature.com/articles/s41477-025-02072-z"
        art_source_info = \
            f"""
            The stem epidermis illustration template is obtained from the following resource:
            <ul>
                <li>
                    <a href="https://academic.oup.com/aob/article/128/2/137/6240180?login=true">
                        https://academic.oup.com/aob/article/128/2/137/6240180?login=true
                    </a>
                </li>
            </ul>
            """
    elif active_ds_key == "at_shoot_zhang":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/"
        popup_info = "https://www.cell.com/developmental-cell/fulltext/S1534-5807(21)00161-1"
    elif active_ds_key == "at_seed_0d_lee":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/"
        pub_link = "https://www.nature.com/articles/s41477-025-02072-z"
        art_source_info = \
            f"""
            The stem epidermis illustration template is obtained from the following resource:
            <ul>
                <li>
                    <a href="https://link.springer.com/article/10.1007/s00497-017-0304-3">
                        https://link.springer.com/article/10.1007/s00497-017-0304-3
                    </a>
                </li>
            </ul>
            """
    elif active_ds_key == "at_rosette_21d_lee":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/"
        pub_link = "https://www.nature.com/articles/s41477-025-02072-z"
    elif active_ds_key == "at_rosette_30d_lee":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/"
        pub_link = "https://www.nature.com/articles/s41477-025-02072-z"
    elif active_ds_key == "at_seedling_3d_lee":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/"
        pub_link = "https://www.nature.com/articles/s41477-025-02072-z"
    elif active_ds_key == "at_seedling_6d_lee":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/"
        pub_link = "https://www.nature.com/articles/s41477-025-02072-z"
    elif active_ds_key == "at_seedling_12d_lee":
        cellxgene_link = "https://bar.utoronto.ca/cellxgene/"
        pub_link = "https://www.nature.com/articles/s41477-025-02072-z"
    elif active_ds_key == LOCAL_KEY:
        # Local mode (--data): the submitter's own file, with --about's text.
        art_source_info = _LOCAL.get("about_html", "")

    pub_info = (
        ""
        if active_ds_key == LOCAL_KEY
        else f'We retrieved the data information from this dataset: <a href="{pub_link}">{pub_link}</a>'
    )
    # Local mode has no CELLxGENE copy of the file; it states its own sample.
    if active_ds_key == LOCAL_KEY:
        shown, total = _LOCAL.get("umap_cells", 0), _LOCAL.get("n_cells", 0)
        sample = (
            f"This UMAP is subsampled to n={shown:,} of {total:,} cells, as on the BAR"
            if _LOCAL.get("sampled")
            else f"This UMAP shows {shown:,} cells"
        )
        cellxgene_div = f"""
                <div id="cellxgene_link">
                    {sample}. The eFP values and the means in the menu use every cell.
                </div>"""
    else:
        cellxgene_div = f"""
                <div id="cellxgene_link">
                    This UMAP is subsampled to n=10000 cells, for the full UMAP with all points from the original
                    h5ad dataset, please go to the <a href="{cellxgene_link}">BAR’s CELLxGENE data portal</a>.
                </div>"""
    # A static export (--export) has no server to search, so its gene box is
    # hidden; it stays in the page because the autocomplete script uses it.
    gene_box_style = "" if gene_box else ' style="display:none"'
    note_div = (
        f'<div class="page-note" style="margin:6px 0;font-size:13px;color:#8a5a00;">{note}</div>'
        if note
        else ""
    )

    umap_section = ""
    if umap_div:
        umap_section = f"""
            <div class="section-title">Single-Cell UMAP - {gene_name}</div>
            <div id="umap-container">
                {umap_div}
                {cellxgene_div}
            <div>
            </div>
        """
    elif not message:
        umap_section = f"""
            <div class="section-title">Single-Cell UMAP - {gene_name}</div>
            <div id="umap-container">
                No single-cell UMAP data for this gene in this dataset
            </div>
        """

    violin_section = ""
    if violin_div:
        # If there's no UMAP (and thus no plotly CDN tag), we need to load
        # plotly ourselves for the violin to render.
        plotly_cdn = ""
        if not umap_div:
            plotly_cdn = (
                f'<script src="{_PLOTLY_SRC or "https://cdn.plot.ly/plotly-latest.min.js"}"></script>'
            )
        violin_section = f"""
            {plotly_cdn}
            <div class="section-title">Expression Distribution — {gene_name}</div>
            <div id="violin-container" style="background:white; border:1px solid #ddd;
                 border-radius:6px; padding:8px; overflow:hidden;">
                {violin_div}
            </div>
        """

    # Tissue starts on the active dataset's tissue and Dataset lists that
    # tissue's datasets, so the two agree; "All tissues" lists every dataset.
    active_tissue = next(
        (t for t, dss in DATASET_TISSUES.items() if active_ds_key in dss), ""
    )
    tissue_options = '            <option value="">All tissues</option>\n'
    for tissue in DATASET_TISSUES:
        sel = " selected" if tissue == active_tissue else ""
        tissue_options += (
            f'            <option value="{tissue}"{sel}>{tissue}</option>\n'
        )

    ds_options = ""
    for key, meta in DATASETS.items():
        if active_tissue and key not in DATASET_TISSUES[active_tissue]:
            continue
        sel = " selected" if key == active_ds_key else ""
        ds_options += (
            f'            <option value="{key}"{sel}>{meta["label"]}</option>\n'
        )

    js_col_map = json.dumps(DATASET_COLUMNS)
    js_default_genes = json.dumps(DATASET_DEFAULT_GENES)
    js_marker_genes = json.dumps(DATASET_MARKER_GENES)
    js_dataset_tissues_authors = json.dumps(DATASET_TISSUES)
    js_dataset_labels = json.dumps({k: v["label"] for k, v in DATASETS.items()})

    svg_absolute_js = json.dumps(svg_string)
    svg_relative_js = json.dumps(relative_svg_string or "")

    absrel_btn = (
        '<button id="absrel" onclick="toggleView(this.textContent)">absolute</button>'
        if relative_svg_string
        else ""
    )

    highlight_dropdown = ""
    if cell_types:
        ct_options = "\n".join(
            f'                <option value="{ct}">{ct}</option>' for ct in cell_types
        )
        highlight_dropdown = \
            f"""
            <div class="ctrl-group" id="highlight-group">
                <label for="highlight-select">Highlight:</label>
                <select id="highlight-select" onchange="currentHighlight=this.value; applyHighlight(this.value);">
                    <option value="">None</option>
                    {ct_options}
                </select>
            </div>
            """

    return \
        f"""
        <!DOCTYPE html>
        <html lang="en">
        <head>
            <meta charset="UTF-8">
            <meta name="viewport" content="width=device-width, initial-scale=1.0">
            <title>eFP Viewer{title_suffix}</title>
            <style>
                * {{ box-sizing: border-box; margin: 0; padding: 0; }}
                body {{
                    font-family: Arial, sans-serif;
                    background: #f5f5f5;
                    color: #222;
                }}
                header {{
                    background: #2c5f2e;
                    color: white;
                    padding: 16px 32px;
                    display: flex;
                    align-items: center;
                    justify-content: space-between;
                    gap: 24px;
                    flex-wrap: wrap;
                }}
                .header-title {{
                    font-size: 20px;
                    font-weight: bold;
                    letter-spacing: 0.5px;
                    white-space: nowrap;
                }}
                .header-title span {{
                    font-weight: normal;
                    font-style: italic;
                    margin-left: 12px;
                    font-size: 16px;
                    opacity: 0.85;
                }}
                .header-controls {{
                    display: flex;
                    align-items: center;
                    gap: 16px;
                    flex-wrap: wrap;
                }}
                /* Tissue + Dataset and Gene ID + Search each stay on one
                   line; when the row is too narrow it wraps between them. */
                .ctrl-pair {{
                    display: flex;
                    align-items: center;
                    gap: 16px;
                }}
                .ctrl-group {{
                    display: flex;
                    align-items: center;
                    gap: 6px;
                }}
                .ctrl-group label {{
                    font-size: 13px;
                    opacity: 0.9;
                    white-space: nowrap;
                }}
                .ctrl-group select {{
                    padding: 6px 10px;
                    font-size: 14px;
                    border: none;
                    border-radius: 4px;
                    background: white;
                    color: #222;
                    outline: none;
                    cursor: pointer;
                    min-width: 130px;
                }}
                .ctrl-group select:focus {{
                    box-shadow: 0 0 0 2px #a8d5a2;
                }}
                #gene-input {{
                    padding: 6px 10px;
                    font-size: 14px;
                    border: none;
                    border-radius: 4px;
                    width: 160px;
                    outline: none;
                    font-family: monospace;
                    letter-spacing: 0.5px;
                }}
                #gene-input:focus {{
                    box-shadow: 0 0 0 2px #a8d5a2;
                }}
                #gene-input.invalid {{
                    box-shadow: 0 0 0 2px #e05c5c;
                    background: #fff5f5;
                }}
                /* ── Autocomplete dropdown ─────────────────────────────────── */
                .gene-input-wrapper {{
                    position: relative;
                }}
                #gene-suggestions {{
                    display: none;
                    position: absolute;
                    top: 100%;
                    left: 0;
                    right: 0;
                    background: #fff;
                    border: 1px solid #ccc;
                    border-top: none;
                    border-radius: 0 0 6px 6px;
                    box-shadow: 0 4px 12px rgba(0,0,0,0.15);
                    z-index: 1000;
                    max-height: 240px;
                    overflow-y: auto;
                    font-family: monospace;
                    font-size: 13px;
                    min-width: 280px;
                }}
                #gene-suggestions .sg-item {{
                    padding: 7px 10px;
                    cursor: pointer;
                    border-bottom: 1px solid #f0f0f0;
                    white-space: nowrap;
                }}
                #gene-suggestions .sg-item:last-child {{
                    border-bottom: none;
                }}
                #gene-suggestions .sg-item:hover,
                #gene-suggestions .sg-item.sg-active {{
                    background: #e8f5e9;
                }}
                #gene-suggestions .sg-item .sg-gene {{
                    font-weight: bold;
                    color: #2e7d32;
                }}
                #gene-suggestions .sg-item .sg-label {{
                    color: #777;
                    margin-left: 4px;
                }}
                #gene-suggestions .sg-header {{
                    padding: 5px 10px;
                    font-size: 11px;
                    color: #999;
                    background: #fafafa;
                    border-bottom: 1px solid #eee;
                    font-family: sans-serif;
                }}
                .search-btn {{
                    padding: 6px 14px;
                    background: #4a8f4c;
                    color: white;
                    border: none;
                    border-radius: 4px;
                    font-size: 14px;
                    cursor: pointer;
                    white-space: nowrap;
                    transition: background 0.15s;
                }}
                .search-btn:hover {{ background: #3a7a3c; }}
                .container {{
                    max-width: 1600px;
                    margin: 0 auto;
                    padding: 24px 32px;
                }}
                .section-title {{
                    font-size: 15px;
                    font-weight: bold;
                    color: #444;
                    margin: 28px 0 10px 0;
                    padding-bottom: 6px;
                    border-bottom: 2px solid #ddd;
                }}
                #svg-toolbar {{
                    display: flex;
                    align-items: center;
                    gap: 16px;
                    margin-bottom: 10px;
                    flex-wrap: wrap;
                }}
                #svg-container {{
                    background: white;
                    border: 1px solid #ddd;
                    border-radius: 6px;
                    padding: 16px;
                    min-height: 500px;
                    overflow-x: auto;
                }}
                #svg-container svg {{
                    max-height: 100%;
                    max-width: 100%;
                    display: block;
                    height: auto;
                    margin: 0 auto;
                }}
                #umap-container {{
                    background: white;
                    border: 1px solid #ddd;
                    border-radius: 6px;
                    padding: 8px;
                    overflow: hidden;
                }}
                #absrel {{
                    margin-bottom: 0;
                    padding: 4px 12px;
                    font-size: 13px;
                    cursor: pointer;
                    border: 1px solid #aaa;
                    border-radius: 4px;
                    background: #f0f0f0;
                }}
                #absrel:hover {{ background: #e0e0e0; }}
                .page-message {{
                    padding: 24px 8px;
                    font-size: 15px;
                    line-height: 1.8;
                }}
                #svg-container.message {{
                    min-height: 0;
                }}
                #highlight-group select {{
                    padding: 4px 10px;
                    font-size: 13px;
                    border: 1px solid #aaa;
                    border-radius: 4px;
                    background: white;
                    color: #222;
                    cursor: pointer;
                    min-width: 160px;
                }}
                #highlight-group label {{
                    font-size: 13px;
                    color: #444;
                }}
        
                /* Hide the popup by default */
                .popup-overlay {{
                    display: none;
                    position: fixed;
                    top: 0;
                    left: 0;
                    width: 100%;
                    height: 100%;
                    background-color: rgba(0, 0, 0, 0.5); /* Semi-transparent background */
                    justify-content: center;
                    align-items: center;
                    z-index: 1000;
                }}

                /* Show the popup */
                .popup-overlay.active {{
                    display: flex;
                }}
        
                /* Popup Box Styling */
                .popup-content {{
                    background: white;
                    padding: 30px;
                    border-radius: 8px;
                    position: relative;
                    width: 40vw;
                }}
        
                /* Close Button Styling */
                .close-btn {{
                    position: absolute;
                    top: 10px;
                    right: 15px;
                    font-size: 24px;
                    background: none;
                    border: none;
                    cursor: pointer;
                }}
                
            </style>
        </head>

        <body>
            <header>
                <div class="header-title">
                    SUPeR Viewer
                    <span>{header_context}</span>
                </div>

                <form class="header-controls" method="GET">
        
                    <div class="ctrl-pair">
                        <div class="ctrl-group">
                            <label for="tissue-select">Tissue:</label>
                            <select id="tissue-select" onchange="updateDatasetDropdown();">{tissue_options}</select>
                        </div>

                        <div class="ctrl-group">
                            <label for="ds-select">Dataset:</label>
                            <select id="ds-select" name="ds" onchange="updateColumn(this.value); updateDefaultGene(this.value);">{ds_options}</select>
                        </div>
                    </div>
        
                    <input type="hidden" id="col-input" name="col" value="{active_col}">

                    <div class="ctrl-pair"{gene_box_style}>
                        <div class="ctrl-group">
                            <label for="gene-input">Gene ID:</label>
                            <div class="gene-input-wrapper">
                                <input
                                    type="text"
                                    id="gene-input"
                                    name="gene"
                                    value="{gene_name.split('/')[0]}"
                                    placeholder="e.g. AT3G05727"
                                    spellcheck="false"
                                    autocomplete="off"
                                    autocorrect="off"
                                    autocapitalize="characters"
                                >
                                <div id="gene-suggestions"></div>
                            </div>
                        </div>

                        <button type="submit" class="search-btn">&#x1F50D; Search</button>
                    </div>
                </form>
            </header>

            <div class="container">
                <div class="section-title">Tissue eFP{title_suffix}</div>
        
                <div id="svg-toolbar">
                    {absrel_btn}
                    {highlight_dropdown}
                </div>{note_div}
        
                <div id="svg-container"{svg_container_class}>
                    <button id="openPopupBtn">Citation and Experiment Information</button>
                    <div id="popupOverlay" class="popup-overlay">
                        <div class="popup-content">
                            <button id="closePopupBtn" class="close-btn">&times;</button>
                            <div id="pub-info">
                                {pub_info}
                            </div>
                            <div id="art-source-info">
                                {art_source_info}
                            </div>
                        </div>
                    </div>
        
                    <div id="svg-string">
                        {svg_string}
                    </div>
                </div>
                {umap_section}
                {violin_section}
            </div>

            {TOOLTIP_JS}
        
            <script>
                const DATASET_COLUMNS = {js_col_map};
                const DATASET_DEFAULT_GENES = {js_default_genes};
                const DATASET_MARKER_GENES = {js_marker_genes};
                const DATASET_TISSUES = {js_dataset_tissues_authors};
                const DATASET_LABELS = {js_dataset_labels};
                const SVG_ABSOLUTE = {svg_absolute_js};
                const SVG_RELATIVE = {svg_relative_js};
                let currentHighlight = "";
        
                /* ── Gene autocomplete / marker suggestions ──────────────── */
                (function() {{
                    const input = document.getElementById('gene-input');
                    const dropdown = document.getElementById('gene-suggestions');
                    const dsSelect = document.getElementById('ds-select');
                    let activeIdx = -1;
                
                    function getMarkers() {{
                        return DATASET_MARKER_GENES[dsSelect.value] || [];
                }}
        
                function renderSuggestions(items, showAll) {{
                    if (!items.length) {{ dropdown.style.display = 'none'; return; }}
                    let html = '<div class="sg-header">'
                           + (showAll ? 'Marker genes for this dataset'
                                      : 'Matching markers')
                           + '</div>';
                    items.forEach(function(m, i) {{
                    html += '<div class="sg-item" data-gene="' + m.gene + '" data-idx="' + i + '">'
                          + '<span class="sg-gene">' + m.gene + '</span>'
                          + '<span class="sg-label">' + m.label.replace(m.gene + ' — ', '— ') + '</span>'
                          + '</div>';
                    }});
                    dropdown.innerHTML = html;
                    dropdown.style.display = 'block';
                    activeIdx = -1;
                }}
        
                function pick(gene) {{
                    input.value = gene;
                    input.classList.remove('invalid');
                    dropdown.style.display = 'none';
                }}
        
                function setActive(idx, items) {{
                    const nodes = dropdown.querySelectorAll('.sg-item');
                    nodes.forEach(function(n) {{ n.classList.remove('sg-active'); }});
                    if (idx >= 0 && idx < nodes.length) {{
                        nodes[idx].classList.add('sg-active');
                        nodes[idx].scrollIntoView({{ block: 'nearest' }});
                    }}
                    activeIdx = idx;
                }}
        
                input.addEventListener('focus', function() {{
                    const q = input.value.trim().toUpperCase();
                    const markers = getMarkers();
                    if (!q) {{ renderSuggestions(markers, true); return; }}
                        const filtered = markers.filter(function(m) {{
                        return m.gene.toUpperCase().indexOf(q) !== -1
                            || m.label.toUpperCase().indexOf(q) !== -1;
                    }});
                    renderSuggestions(filtered.length ? filtered : markers, !filtered.length);
                }});
        
                input.addEventListener('input', function() {{
                    const q = input.value.trim().toUpperCase();
                    const markers = getMarkers();
                    if (!q) {{ renderSuggestions(markers, true); return; }}
                    const filtered = markers.filter(function(m) {{
                        return m.gene.toUpperCase().indexOf(q) !== -1
                            || m.label.toUpperCase().indexOf(q) !== -1;
                    }});
                    if (filtered.length) {{
                        renderSuggestions(filtered, false);
                    }} else {{
                        dropdown.style.display = 'none';
                    }}
                }});
        
                input.addEventListener('keydown', function(e) {{
                    const items = dropdown.querySelectorAll('.sg-item');
                    if (!items.length || dropdown.style.display === 'none') return;
                    if (e.key === 'ArrowDown') {{
                        e.preventDefault();
                        setActive(Math.min(activeIdx + 1, items.length - 1), items);
                    }} else if (e.key === 'ArrowUp') {{
                        e.preventDefault();
                        setActive(Math.max(activeIdx - 1, 0), items);
                    }} else if (e.key === 'Enter' && activeIdx >= 0) {{
                        e.preventDefault();
                        pick(items[activeIdx].getAttribute('data-gene'));
                    }} else if (e.key === 'Escape') {{
                        dropdown.style.display = 'none';
                    }}
                }});
        
                dropdown.addEventListener('mousedown', function(e) {{
                    // mousedown (not click) so it fires before blur
                    const item = e.target.closest('.sg-item');
                    if (item) {{
                        e.preventDefault();
                        pick(item.getAttribute('data-gene'));
                    }}
                }});
        
                input.addEventListener('blur', function() {{
                    setTimeout(function() {{ dropdown.style.display = 'none'; }}, 150);
                    }});
                }})();
        
                // The column is a hidden field: keep it if the dataset has
                // it, otherwise use the dataset's first column.
                function updateColumn(dsKey) {{
                    const input = document.getElementById('col-input');
                    const cols = Object.keys(DATASET_COLUMNS[dsKey] || {{}});
                    if (!cols.includes(input.value)) input.value = cols[0] || '';
                }}
        
                // Pre-fills the Gene ID box with a sensible default gene for whichever
                // dataset was just selected. Only fires on user-initiated dataset
                // changes (onchange), so it never overwrites the gene on initial load.
                function updateDefaultGene(dsKey) {{
                    const geneInput = document.getElementById('gene-input');
                    const defaultGene = DATASET_DEFAULT_GENES[dsKey];
                    if (defaultGene) {{
                        geneInput.value = defaultGene;
                        geneInput.classList.remove('invalid');
                    }}
                }}
        
                // Tissue filters the Dataset list ("All tissues" lists every
                // dataset) and selects its first dataset, updating the column
                // and default gene the same way a Dataset change does.
                function updateDatasetDropdown() {{
                    const sel = document.getElementById('ds-select');
                    const tissueMap = DATASET_TISSUES[document.getElementById('tissue-select').value];
                    const keys = Object.keys(DATASET_LABELS).filter(k => !tissueMap || k in tissueMap);

                    sel.innerHTML = '';
                    keys.forEach(function(key) {{
                        const opt = document.createElement('option');
                        opt.value = key;
                        opt.textContent = DATASET_LABELS[key];
                        sel.appendChild(opt);
                    }});

                    const firstKey = keys[0];
                    updateColumn(firstKey);
                    updateDefaultGene(firstKey);
                }}
        
                function toggleView(curr) {{
                    const container = document.getElementById('svg-string');
                    const btn = document.getElementById('absrel');
                    if (curr === 'absolute') {{
                        container.innerHTML = SVG_RELATIVE;
                        btn.textContent = 'relative';
                    }} else {{
                        container.innerHTML = SVG_ABSOLUTE;
                        btn.textContent = 'absolute';
                    }}
                    attachHoverableListeners();
                    applyHighlight(currentHighlight);
                }}
        
                function applyHighlight(ct) {{
                    const umapLabels = new Set();
                    document.querySelectorAll('#svg-string [data-celltype]').forEach(function(el) {{
                        el.classList.remove('celltype-highlight', 'celltype-dim');
                        if (ct) {{
                            if (el.getAttribute('data-celltype') === ct) {{
                                el.classList.add('celltype-highlight');
                                umapLabels.add(el.getAttribute('data-umap-celltype') || ct);
                            }} else {{
                                el.classList.add('celltype-dim');
                            }}
                        }}
                    }});
                    // Highlight the same cells on the UMAP that hovering these
                    // shapes would.
                    setUmapBase([...umapLabels].join('|'));
                }}
        
                const openBtn = document.getElementById('openPopupBtn');
                const closeBtn = document.getElementById('closePopupBtn');
                const overlay = document.getElementById('popupOverlay');
        
                openBtn.addEventListener('click', () => {{
                    overlay.classList.add('active');
                }});
        
                closeBtn.addEventListener('click', () => {{
                    overlay.classList.remove('active');
                }});
        
                overlay.addEventListener('click', (e) => {{
                    if (e.target === overlay) {{
                        overlay.classList.remove('active');
                    }}
                }});
            </script>
        </body>
    </html>"""


# ──────────────────────────────────────────────────────────────────────────────
# Shared rendering pipeline — used by all three modes (CGI, CLI, Flask/local)
# ──────────────────────────────────────────────────────────────────────────────

_RELATIVE_CONTROL = {
    "arabidopsis_nat": "W0",
    "rice": "WW",
    "at_root_rs": "Col-0",
    "at_seed_martin": "median",
    "at_flower_lee": "median",
    "at_silique_lee": "median",
    "at_stem_lee": "median",
    "at_shoot_zhang": "median",
    "at_seed_0d_lee": "median",
    "at_rosette_21d_lee": "median",
    "at_rosette_30d_lee": "median",
    "at_seedling_3d_lee": "median",
    "at_seedling_6d_lee": "median",
    "at_seedling_12d_lee": "median",
}


def render_page(
        ds_key,
        col_key,
        expression_dict,
        gene_name,
        umap_df,
        svg_template,
        opacity,
        std_dict=None,
        tissues=None,
        note=None,
        gene_box=True,
):
    """Given loaded data, produce the full HTML page string.

    tissues (local mode, --data) colours through color_from_tissues()
    instead of color_svg(), relative to Mean_CTRL or each group's control;
    note is HTML shown under the eFP toolbar; gene_box=False hides the gene
    search (--export's static pages).

    std_dict is passed through to build_umap_div() along with
    expression_dict so the UMAP dropdown's mean/std matches the SVG hover
    values exactly — both come from load_all_from_api() (the pseudobulk
    MySQL dump, via BAR API).
    """
    relative_svg_string = None

    def colour(control=None):
        if tissues is not None:
            return color_from_tissues(svg_template, expression_dict, tissues, gene_name,
                                      opacity, relative=control is not None)
        return color_svg(svg_template, expression_dict, ds_key, gene_name=gene_name,
                         opacity=opacity, control=control)

    # ── Absolute SVG ─────────────────────────────────────────────────────
    ET.register_namespace("", "http://www.w3.org/2000/svg")
    svg_tree, cell_types, umap_labels_by_ct = colour()
    buf = io.BytesIO()
    svg_tree.write(buf, encoding="utf-8", xml_declaration=False)
    svg_string = buf.getvalue().decode("utf-8")

    # ── Relative SVG ─────────────────────────────────────────────────────
    rel_control = "Mean_CTRL" if tissues is not None else _RELATIVE_CONTROL.get(ds_key)
    if rel_control:
        ET.register_namespace("", "http://www.w3.org/2000/svg")
        svg_tree_rel, _, _ = colour(control=rel_control)
        buf_rel = io.BytesIO()
        svg_tree_rel.write(buf_rel, encoding="utf-8", xml_declaration=False)
        relative_svg_string = buf_rel.getvalue().decode("utf-8")

    umap_div = (
        build_umap_div(
            umap_df,
            gene_name,
            expression_dict=expression_dict,
            std_dict=std_dict,
            conditions=_NAT_CONDITIONS if ds_key == "arabidopsis_nat" else None,
        )
        if umap_df is not None
        else None
    )
    violin_div = (
        build_violin_div(umap_df, gene_name, groups=umap_labels_by_ct)
        if umap_df is not None
        else None
    )

    return build_html(
        svg_string,
        umap_div,
        gene_name,
        active_ds_key=ds_key,
        active_col=col_key,
        relative_svg_string=relative_svg_string,
        cell_types=cell_types,
        violin_div=violin_div,
        note=note,
        gene_box=gene_box,
    )


# def _load_h5ad_dispatch(ds_key, col_key, cfg, gene_list):
#     """Dispatch to load_all() with the right column arguments per dataset."""
#     h5ad_path = cfg["h5ad"]
#     umap_col = cfg["umap_col"]
#
#     if ds_key == "rice" and col_key == "CAxCondition":
#         return load_all(h5ad_path, gene_list, "CellAnnotation", "Condition", umap_col)
#     elif ds_key == "at_root_rs" and col_key == "TypexGenotype":
#         return load_all(h5ad_path, gene_list, "Celltype", "Genotype", umap_col)
#     elif ds_key == "at_seed_martin":
#         if col_key == "level_3_annotation_full_timed":
#             return load_all(
#                 h5ad_path, gene_list, "level_3_annotation_full_timed", None, umap_col
#             )
#         else:
#             return load_all(
#                 h5ad_path,
#                 gene_list,
#                 "level_2_annotation_timed",
#                 "level_1_annotation_timed",
#                 umap_col,
#             )
#     elif ds_key == "at_flower_lee":
#         return load_all(h5ad_path, gene_list, "CellType", None, umap_col)
#     elif ds_key == "at_silique_lee":
#         return load_all(h5ad_path, gene_list, "CellType", None, umap_col)
#     elif ds_key == "at_stem_lee":
#         return load_all(h5ad_path, gene_list, "CellType", None, umap_col)
#     elif ds_key == "at_shoot_zhang":
#         return load_all(h5ad_path, gene_list, "celltype_after", None, umap_col)
#     elif ds_key == "at_seed_0d_lee":
#         return load_all(h5ad_path, gene_list, "CellType", None, umap_col)
#     elif ds_key == "at_rosette_21d_lee":
#         return load_all(h5ad_path, gene_list, "CellType", None, umap_col)
#     elif ds_key == "at_rosette_30d_lee":
#         return load_all(h5ad_path, gene_list, "CellType", None, umap_col)
#     elif ds_key == "at_seedling_3d_lee":
#         return load_all(h5ad_path, gene_list, "CellType", None, umap_col)
#     elif ds_key == "at_seedling_6d_lee":
#         return load_all(h5ad_path, gene_list, "CellType", None, umap_col)
#     elif ds_key == "at_seedling_12d_lee":
#         return load_all(h5ad_path, gene_list, "CellType", None, umap_col)
#     else:
#         return load_all(h5ad_path, gene_list, col_key, None, umap_col)


# ──────────────────────────────────────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────────────────────────────────────


def main():
    is_cgi = "REQUEST_METHOD" in os.environ

    if is_cgi:
        # ── CGI mode (bardev) ────────────────────────────────────────────
        sys.stdout.write("Content-Type: text/html\r\n\r\n")
        sys.stdout.flush()

        from urllib.parse import parse_qs

        params = parse_qs(os.environ.get("QUERY_STRING", ""), keep_blank_values=True)

        ds_key = params.get("ds", [DEFAULT_DATASET])[0]
        col_key = params.get("col", [DEFAULT_COLUMN])[0]

        if ds_key not in DATASETS:
            ds_key = DEFAULT_DATASET

        gene_id = params.get(
            "gene", [DATASET_DEFAULT_GENES.get(ds_key, DEFAULT_GENE)]
        )[0]

        allowed_cols = DATASET_COLUMNS.get(ds_key, {})
        if col_key not in allowed_cols:
            col_key = next(iter(allowed_cols), DEFAULT_COLUMN)

        gene_id = _check_gene(ds_key, gene_id)
        if gene_id is None:
            print(f"  invalid gene ID for {ds_key}", file=sys.stderr)
            sys.stdout.write(message_page(ds_key, col_key, _gene_hint(ds_key)))
            sys.stdout.flush()
            return

        cfg = DATASETS[ds_key]
        svg_template = cfg["svg"]
        opacity = cfg["opacity"]

        def html_error(msg):
            sys.stdout.write(
                f"<html><body><pre style='color:red'>Error: {msg}</pre></body></html>"
            )
            sys.stdout.flush()

        try:
            if not os.path.exists(svg_template):
                html_error(f"SVG template not found: {svg_template}")
                return

            expression_dict, gene_name, umap_df, std_dict = load_all_from_api(
                ds_key, gene_id
            )
            html = render_page(
                ds_key,
                col_key,
                expression_dict,
                gene_name,
                umap_df,
                svg_template,
                opacity,
                std_dict=std_dict,
            )

            sys.stdout.write(html)
            sys.stdout.flush()

        except Exception as e:
            msg = _failure_message(e)
            sys.stdout.write(message_page(ds_key, col_key, msg, gene_id))
            sys.stdout.flush()

    else:
        import argparse

        parser = argparse.ArgumentParser(description="eFP SVG + UMAP HTML viewer")
        parser.add_argument(
            "--local",
            action="store_true",
            help="Start a local web server that fetches from BAR_API",
        )
        parser.add_argument(
            "--port",
            type=int,
            default=8080,
            help="Port for local server (default: 8080)",
        )
        parser.add_argument(
            "--api-base",
            type=str,
            default=None,
            help=f"Override BAR_API base URL (default: {BAR_API_BASE})",
        )
        # CLI-only args (ignored in --local mode)
        parser.add_argument(
            "ds_key",
            nargs="?",
            choices=list(DATASETS.keys()),
            help="Dataset key (CLI mode only)",
        )
        parser.add_argument("gene", nargs="*", help="Gene ID(s) (CLI mode only)")
        parser.add_argument("--output", default="efp_viewer.html")
        parser.add_argument(
            "--col",
            choices=list(COLUMNS.keys()),
            default=DEFAULT_COLUMN,
        )
        # Local mode: the submitter's own data, on the --local server
        lm = parser.add_argument_group(
            "local mode (--data)",
            "Serve SUPeR's page for your own h5ad (or a folder export_rds.R wrote from a Seurat RDS) "
            "and drawing, with no BAR API.",
        )
        lm.add_argument("--data", metavar="PATH", help="an .h5ad, or a folder export_rds.R wrote from a Seurat .rds")
        lm.add_argument("--svg", metavar="PATH", help="the drawing to colour")
        lm.add_argument("--celltype", metavar="COLUMN",
                        help="obs column with the cell-type labels (without it, lists the candidates)")
        lm.add_argument("--xml", metavar="FILE", help="an eFP XML naming each tissue's SVG id and samples")
        lm.add_argument("--mapping", metavar="FILE",
                        help="svgcheck's 'group, label' list; without it or --xml a group id must equal "
                             "its label with every non-alphanumeric character as _")
        lm.add_argument("--embedding", metavar="KEY", default="X_umap", help="obsm key for the UMAP (default: X_umap)")
        lm.add_argument("--title", metavar="TEXT", help="dataset name on the page (default: the file name)")
        lm.add_argument("--gene", metavar="ID", dest="first_gene",
                        help="gene shown first (default: the first gene with any expression)")
        lm.add_argument("--markers", metavar="ID,ID,...", help="genes offered as suggestions in the gene box")
        lm.add_argument("--max-cells", type=int, default=10000, metavar="N",
                        help="UMAP sample size, drawn as the BAR API does (default: 10000); "
                             "pseudobulk always uses every cell")
        lm.add_argument("--matrix", metavar="X|layer:NAME|raw", help="override the automatic matrix choice")
        lm.add_argument("--gene-ids", metavar="COLUMN",
                        help="var column with AGI ids when var_names are symbols (TAIR_ID and gene_id are found anyway)")
        lm.add_argument("--about", metavar="FILE", help="text for the Citation and Experiment Information popup")
        lm.add_argument("--no-browser", action="store_true", help="don't open a browser")
        lm.add_argument("--export", metavar="DIR",
                        help="instead of serving, write a static page per --genes gene, index.html and "
                             "plotly.min.js into DIR; it opens from the file system with no server or network")
        lm.add_argument("--genes", metavar="ID,ID,...", help="the genes --export writes pages for")
        lm.add_argument("--labels", action="store_true",
                        help="list the cell types in each label column of --data (or in --celltype's), "
                             "with cell counts and the SVG group id each needs; reads only obs")
        lm.add_argument("--demo", action="store_true",
                        help="the Lee 2025 flower demo: demo/at_flower_lee.h5ad with its drawing")
        lm.add_argument("--save-config", metavar="FILE", help="write the options used to a YAML file")
        lm.add_argument("--config", metavar="FILE",
                        help="read options from a YAML file; flags on the command line override it")
        args = parser.parse_args()

        if args.data or args.config or args.demo:
            _run_data_mode(parser, args)
        elif args.local:
            # ── Local server mode — interactive, like bardev ─────────────
            _run_local_server(port=args.port, api_base=args.api_base)
        else:
            # ── CLI mode (bardev) — write a single HTML file ─────────────
            if not args.ds_key:
                parser.error("ds_key is required in CLI mode (or use --local)")
            if not args.gene:
                parser.error("gene is required in CLI mode (or use --local)")

            cfg = DATASETS[args.ds_key]
            svg_template = cfg["svg"]
            opacity = cfg["opacity"]

            allowed_cols = DATASET_COLUMNS.get(args.ds_key, {})
            col_key = (
                args.col
                if args.col in allowed_cols
                else next(iter(allowed_cols), DEFAULT_COLUMN)
            )

            gene_id = _check_gene(args.ds_key, args.gene[0])
            if gene_id is None:
                hint = _gene_hint(args.ds_key)
                print(hint, file=sys.stderr)
                with open(args.output, "w", encoding="utf-8") as f:
                    f.write(message_page(args.ds_key, col_key, hint))
                sys.exit(1)

            if not os.path.exists(svg_template):
                print(f"Error: file not found: {svg_template}")
                sys.exit(1)

            try:
                expression_dict, gene_name, umap_df, std_dict = load_all_from_api(
                    args.ds_key, gene_id
                )
                html = render_page(
                    args.ds_key,
                    col_key,
                    expression_dict,
                    gene_name,
                    umap_df,
                    svg_template,
                    opacity,
                    std_dict=std_dict,
                )
            except Exception as e:
                msg = _failure_message(e)
                print(msg, file=sys.stderr)
                with open(args.output, "w", encoding="utf-8") as f:
                    f.write(message_page(args.ds_key, col_key, msg, gene_id))
                sys.exit(1)

            with open(args.output, "w", encoding="utf-8") as f:
                f.write(html)

            print(f"Written to: {args.output}")


# ──────────────────────────────────────────────────────────────────────────────
# Local Flask server — replaces Apache/CGI for local testing
# ──────────────────────────────────────────────────────────────────────────────


def _run_local_server(port=8080, api_base=None):
    """
    Serve the eFP viewer locally.  The HTML form already submits
    GET /?ds=...&col=...&gene=...  — Flask just catches those params
    the same way CGI does, but fetches data from BAR_API instead of
    reading h5ad files.
    """
    global BAR_API_BASE
    if api_base:
        BAR_API_BASE = api_base

    from flask import Flask, request as req

    app = Flask(__name__)

    @app.route("/")
    def viewer():
        ds_key = req.args.get("ds", DEFAULT_DATASET)
        col_key = req.args.get("col", DEFAULT_COLUMN)
        gene_id = req.args.get("gene", DATASET_DEFAULT_GENES.get(ds_key, DEFAULT_GENE))

        if ds_key not in DATASETS:
            ds_key = DEFAULT_DATASET

        allowed_cols = DATASET_COLUMNS.get(ds_key, {})
        if col_key not in allowed_cols:
            col_key = next(iter(allowed_cols), DEFAULT_COLUMN)

        gene_id = _check_gene(ds_key, gene_id)
        if gene_id is None:
            print(f"  invalid gene ID for {ds_key}", file=sys.stderr)
            return message_page(ds_key, col_key, _gene_hint(ds_key))

        cfg = DATASETS[ds_key]
        opacity = cfg["opacity"]

        svg_template = cfg["svg"]

        if not os.path.exists(svg_template):
            return (
                f"<pre style='color:red'>SVG not found: {svg_template}\n"
                f"Put SVGs in: {os.path.join(_SCRIPT_DIR, 'svg_templates')}</pre>"
            ), 404

        try:
            expression_dict, gene_name, umap_df, std_dict = load_all_from_api(
                ds_key, gene_id
            )
            return render_page(
                ds_key,
                col_key,
                expression_dict,
                gene_name,
                umap_df,
                svg_template,
                opacity,
                std_dict=std_dict,
            )
        except Exception as e:
            return message_page(ds_key, col_key, _failure_message(e), gene_id)

    print(f"\n  eFP Viewer running on http://localhost:{port}/")
    print(f"  BAR API:  {BAR_API_BASE}")
    print(f"  SVGs:     {os.path.join(_SCRIPT_DIR, 'svg_templates')}")
    print(f"  Ctrl+C to stop.\n")
    app.run(host="127.0.0.1", port=port, debug=True)


# ──────────────────────────────────────────────────────────────────────────────
# Local mode (--data) — the submitter's own h5ad or RDS export, no BAR API
# ──────────────────────────────────────────────────────────────────────────────

# --config / --save-config keys (the names datasets.yaml will use) -> argparse dests
_CONFIG_KEYS = {
    "data": "data",
    "svg": "svg",
    "efp_xml": "xml",
    "mapping": "mapping",
    "umap_col": "celltype",
    "embedding": "embedding",
    "label": "title",
    "default_gene": "first_gene",
    "marker_genes": "markers",
    "max_cells": "max_cells",
    "matrix": "matrix",
    "gene_ids": "gene_ids",
    "about": "about",
    "port": "port",
}
_CONFIG_PATHS = ("data", "svg", "efp_xml", "mapping", "about")
_LOCAL_NO_GENE_MESSAGE = "This gene is not in the data file."
# --demo: the flower file, which ships with the repository
_DEMO_FILE = os.path.join(_SCRIPT_DIR, "demo", "at_flower_lee.h5ad")
_LOCAL_ERROR_MESSAGE = "Something went wrong with this gene; the console has the details."


def _export_pages(out_dir, genes, data, svg, tissues, problems, title):
    """--export: one static page per gene, index.html linking them and one
    shared plotly.min.js, so the folder opens from the file system with no
    server and no network. Returns an error message, or None."""
    import html as _html
    import shutil
    import time
    import plotly

    global _PLOTLY_SRC
    import local_data

    wanted, missing = [], []
    for q in (genes or "").split(","):
        if q.strip():
            try:
                name = data.genes[data.find_gene(q)]
            except local_data.UnknownGene:
                missing.append(q.strip())
                continue
            if name not in wanted:
                wanted.append(name)
    if missing:
        return f"--genes: not in the file: {', '.join(missing)}. Nothing was written."
    if not wanted:
        return "--export needs --genes ID,ID,... (the genes to write pages for)."

    os.makedirs(out_dir, exist_ok=True)
    plotly_js = os.path.join(os.path.dirname(plotly.__file__), "package_data", "plotly.min.js")
    shutil.copyfile(plotly_js, os.path.join(out_dir, "plotly.min.js"))
    _PLOTLY_SRC = "plotly.min.js"  # beside the pages

    back = '<a href="index.html">All genes in this preview</a>'
    note = "<br>".join([back] + [_html.escape(p) for p in problems])
    pages = []
    for name in wanted:
        g = data.gene(name)
        page = render_page(LOCAL_KEY, data.celltype, g.mean, g.display, data.umap_frame(g), svg, 1.0,
                           std_dict=g.sd, tissues=tissues, note=note, gene_box=False)
        fname = re.sub(r"[^A-Za-z0-9._-]", "_", name) + ".html"
        with open(os.path.join(out_dir, fname), "w", encoding="utf-8") as f:
            f.write(page)
        pages.append((fname, g.display))
        print(f"  wrote {os.path.join(out_dir, fname)}")

    esc = _html.escape
    items = "\n".join(f'      <li><a href="{esc(f)}">{esc(d)}</a></li>' for f, d in pages)
    issues = "".join(f"<li>{esc(p)}</li>" for p in problems)
    index = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <title>SUPeR preview - {esc(title)}</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2em auto; max-width: 46em; color: #222; }}
    h1 {{ font-size: 1.4em; }} li {{ margin: .3em 0; }} .meta {{ color: #555; font-size: .9em; }}
  </style>
</head>
<body>
  <h1>SUPeR preview: {esc(title)}</h1>
  <p>One page per gene. Each opens from this folder, with no server and no network.</p>
  <ul>
{items}
  </ul>
  <p class="meta">Data: {esc(os.path.basename(os.path.normpath(str(data.path))))}, {data.n_cells:,} cells,
    cell types from obs['{esc(data.celltype)}'] ({len(data.labels)} labels).<br>
    Drawing: {esc(os.path.basename(svg))}.<br>
    Values: mean ln(1 + CP10K) per cell type over all cells; relative view against Mean_CTRL.<br>
    Written {time.strftime("%Y-%m-%d")} by SUPeR local mode (mini_app.py --export).</p>
  {"<h2 style='font-size:1.1em'>Drawing and data</h2><ul class='meta'>" + issues + "</ul>" if issues else ""}
</body>
</html>
"""
    with open(os.path.join(out_dir, "index.html"), "w", encoding="utf-8") as f:
        f.write(index)
    print(f"  wrote {os.path.join(out_dir, 'index.html')} and plotly.min.js")
    return None


def _print_labels(path, column, local_data):
    """--labels: each label column's cell types, with their cell counts and
    the SVG group id each needs to match by name. Reads only obs."""
    obs = local_data.read_obs(path)
    cols = local_data.label_columns(obs, column)
    print(f"{os.path.basename(os.path.normpath(str(path)))}: {len(obs):,} cells")
    if not cols:
        print("  No obs column looks like cell-type labels (2 to 100 distinct values). "
              f"Columns: {', '.join(map(str, obs.columns))}. Name one with --celltype.")
    for col, items, missing in cols:
        print(f"\nobs['{col}']: {len(items)} cell types")
        if not items:
            continue
        ids = {}
        for lab, _ in items:
            ids.setdefault(sanitise_label(lab), []).append(lab)
        w = max(len("cell type"), *(len(lab) for lab, _ in items))
        print(f"  {'cells':>8}  {'cell type':<{w}}  SVG group id")
        for lab, n in items:
            gid = sanitise_label(lab)
            clash = [o for o in ids[gid] if o != lab]
            print(f"  {n:>8,}  {lab:<{w}}  {gid}" + (f"  (same id as {', '.join(clash)}: needs a mapping)" if clash else ""))
        if missing:
            print(f"  {missing:>8,}  {'(no label)':<{w}}")
    if column is None and len(cols) > 1:
        print("\nChoose the column with --celltype COLUMN.")


def _run_data_mode(parser, args):
    """mini_app.py --data PATH --svg PATH [options]: read the file with
    local_data.py and serve SUPeR's page for it on the --local server."""
    global DATASETS, DATASET_TISSUES, DATASET_COLUMNS, DATASET_DEFAULT_GENES, DATASET_MARKER_GENES
    import time
    import html as _html

    started = time.perf_counter()

    def stop(msg):
        print(msg, file=sys.stderr)
        sys.exit(2)

    if args.demo:  # the flower dataset; flags and --config override these
        parser.set_defaults(
            data=_DEMO_FILE,
            svg=os.path.join(_SCRIPT_DIR, "svg_templates", "lee_2025_at_flower.svg"),
            celltype="CellType",
            title="Arabidopsis Flower (Lee et al., 2025) — demo",
            first_gene=DATASET_DEFAULT_GENES["at_flower_lee"],
            markers=",".join(m["gene"] for m in DATASET_MARKER_GENES["at_flower_lee"]),
        )
        args = parser.parse_args()

    if args.config:
        import yaml

        try:
            with open(args.config, encoding="utf-8") as f:
                cfg = yaml.safe_load(f) or {}
        except (OSError, yaml.YAMLError) as e:
            stop(f"Can't read --config {args.config}: {e}")
        if unknown := sorted(set(cfg) - set(_CONFIG_KEYS)):
            stop(f"--config {args.config}: unknown keys {', '.join(unknown)}. "
                 f"Known: {', '.join(_CONFIG_KEYS)}.")
        base = os.path.dirname(os.path.abspath(args.config))
        for k in _CONFIG_PATHS:
            if cfg.get(k):
                cfg[k] = os.path.join(base, os.path.expanduser(str(cfg[k])))
        if isinstance(cfg.get("marker_genes"), list):
            cfg["marker_genes"] = ",".join(map(str, cfg["marker_genes"]))
        parser.set_defaults(**{_CONFIG_KEYS[k]: v for k, v in cfg.items()})
        args = parser.parse_args()  # flags on the command line override the file

    if args.demo and os.path.abspath(args.data) == _DEMO_FILE and not os.path.isfile(_DEMO_FILE):
        stop(f"The demo file {_DEMO_FILE} is missing. It ships with the repository; "
             "a partial or shallow clone may have left it out.")
    if not args.data:
        stop("--data is required: an .h5ad, or a folder export_rds.R wrote from a Seurat .rds.")
    try:
        import local_data
    except ImportError as e:
        stop(f"Local mode needs anndata, h5py and scipy ({e}). "
             "Run it with uv, which installs them: uv run mini_app.py --data ...")

    if args.labels:
        try:
            _print_labels(args.data, args.celltype, local_data)
        except local_data.LocalDataError as e:
            stop(str(e))
        return
    if not args.svg:
        stop("--svg is required: the drawing to colour.")
    if args.xml and args.mapping:
        stop("Give --xml or --mapping, not both.")
    for opt, path in (("--svg", args.svg), ("--xml", args.xml), ("--mapping", args.mapping),
                      ("--about", args.about)):
        if path and not os.path.isfile(path):
            stop(f"{opt} {path}: no such file.")

    try:
        data = local_data.LocalData(
            args.data,
            celltype=args.celltype,
            embedding=args.embedding,
            matrix=args.matrix,
            gene_ids=args.gene_ids,
            max_cells=args.max_cells,
        )
        first = data.genes[data.find_gene(args.first_gene)] if args.first_gene else data.first_expressed_gene()
    except local_data.LocalDataError as e:
        stop(str(e))
    print(data.summary())

    try:
        tissues, problems = local_tissues(args.svg, data.labels, xml=args.xml, mapping=args.mapping)
    except (ET.ParseError, OSError) as e:
        stop(f"Can't read the drawing or its XML: {e}")
    source = "--xml" if args.xml else "--mapping and names" if args.mapping else "names (group id = label sanitised)"
    found = sum(1 for t in tissues if t["samples"])
    print(f"  drawing:   {os.path.basename(args.svg)}, {found} groups matched by {source}")
    for p in problems:
        print(f"  {p}")
    note = "<br>".join(_html.escape(p) for p in problems) or None

    markers = []
    for g in (args.markers or "").split(","):
        if g.strip():
            try:
                markers.append(data.genes[data.find_gene(g)])
            except local_data.UnknownGene:
                print(f"  --markers: {g.strip()} is not in the file; left out.")

    # One local entry in the tables build_html reads.
    title = args.title or os.path.basename(os.path.normpath(args.data))
    DATASETS = {LOCAL_KEY: {"label": _html.escape(title), "svg": args.svg, "opacity": 1.0}}
    DATASET_TISSUES = {"Local data": {LOCAL_KEY: _html.escape(title)}}
    DATASET_COLUMNS = {LOCAL_KEY: {data.celltype: "cell type"}}
    DATASET_DEFAULT_GENES = {LOCAL_KEY: first}
    DATASET_MARKER_GENES = {LOCAL_KEY: [{"gene": g, "label": g} for g in markers]}
    if data.umap is not None:
        _LOCAL["umap_cells"] = len(data.umap_frame(data.gene(first)))
        _LOCAL["n_cells"] = data.n_cells
        _LOCAL["sampled"] = len(data.umap_cells) < data.n_cells
    if args.about:
        with open(args.about, encoding="utf-8") as f:
            paras = [p.strip() for p in f.read().split("\n\n") if p.strip()]
        _LOCAL["about_html"] = "".join(f"<p>{_html.escape(p)}</p>" for p in paras)

    if args.export:
        if err := _export_pages(args.export, args.genes, data, args.svg, tissues, problems, title):
            stop(err)
        print(f"\n  Open {os.path.join(args.export, 'index.html')} in a browser; the folder can be sent as it is.")
        return
    if args.genes:
        stop("--genes goes with --export DIR.")

    if args.save_config:
        import yaml

        base = os.path.dirname(os.path.abspath(args.save_config))
        out = {}
        for key, dest in _CONFIG_KEYS.items():
            v = getattr(args, dest, None)
            if v in (None, ""):
                continue
            if key in _CONFIG_PATHS:  # relative when beside or below the file
                v = os.path.abspath(v)
                if os.path.commonpath([v, base]) == base:
                    v = os.path.relpath(v, base)
            if key == "marker_genes":
                v = markers
            out[key] = v
        with open(args.save_config, "w", encoding="utf-8") as f:
            yaml.safe_dump(out, f, sort_keys=False, allow_unicode=True)
        print(f"  saved options to {args.save_config}")

    from flask import Flask, request as req, send_file
    import plotly

    global _PLOTLY_SRC
    plotly_js = os.path.join(os.path.dirname(plotly.__file__), "package_data", "plotly.min.js")
    _PLOTLY_SRC = "/plotly.min.js"

    app = Flask(__name__)
    col_key = data.celltype

    @app.route("/plotly.min.js")
    def plotly_bundle():
        return send_file(plotly_js, mimetype="application/javascript", max_age=86400)

    @app.route("/")
    def viewer():
        query = req.args.get("gene") or first
        try:
            g = data.gene(query)
        except local_data.UnknownGene:
            print(f"  gene not in the file", file=sys.stderr)
            return message_page(LOCAL_KEY, col_key, _LOCAL_NO_GENE_MESSAGE)
        try:
            return render_page(
                LOCAL_KEY,
                col_key,
                g.mean,
                g.display,
                data.umap_frame(g),
                args.svg,
                1.0,
                std_dict=g.sd,
                tissues=tissues,
                note=note,
            )
        except Exception:
            import traceback

            traceback.print_exc()
            return message_page(LOCAL_KEY, col_key, _LOCAL_ERROR_MESSAGE, g.display)

    url = f"http://localhost:{args.port}/"
    print(f"\n  Ready in {time.perf_counter() - started:.1f} s: {url}")
    print("  The data stays on this machine; the page loads nothing from elsewhere "
          "(plotly.js comes from the installed plotly package).")
    print("  Ctrl+C to stop.\n")
    if not args.no_browser:
        import threading
        import webbrowser

        threading.Timer(0.5, webbrowser.open, (url,)).start()
    try:
        app.run(host="127.0.0.1", port=args.port, debug=False)
    except OSError as e:
        stop(f"Can't serve on port {args.port} ({e}); try another with --port.")


if __name__ == "__main__":
    main()
