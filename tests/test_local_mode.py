"""Tests for local mode's generic colouring in mini_app.py (local_tissues()
and color_from_tissues()), and --export. Offline; the colouring needs only
the standard library, the export tests run mini_app.py --data.

    uv run --with-requirements requirements-local.txt --with pytest python -m pytest tests/test_local_mode.py
"""
import json
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest

import mini_app as M

ROOT = Path(__file__).parent.parent
FIXTURES = Path(__file__).parent / "fixtures"
FLOWER_SVG = ROOT / "svg_templates" / "lee_2025_at_flower.svg"
SEED_SVG = ROOT / "svg_templates" / "martin_2026_at_seed.svg"
NS = "http://www.w3.org/2000/svg"
FLOWER_LABELS = ["Anther", "Developing ovule", "Epidermal", "Gynoecium and developing ovule",
                 "Male meiocyte", "Pollen", "Tapetum", "Unknown", "Vascular"]


def coloured(tree):
    """Every coloured element's attributes, in document order."""
    return [(el.get("id"), el.get("fill"), el.get("style"), el.get("fill-opacity"), el.get("data-tooltip"),
             el.get("data-celltype"), el.get("data-umap-celltype"), el.get("class"))
            for el in tree.getroot().iter() if el.get("data-tooltip")]


def legend(tree):
    return ["".join(t.itertext()) for t in tree.getroot().iter(f"{{{NS}}}text")]


@pytest.mark.parametrize("gene", ["AT1G04270", "AT3G15510", "AT1G17020"])
@pytest.mark.parametrize("control", [None, "median"])
def test_flower_same_as_v1(gene, control):
    """The flower drawing coloured by names gives color_svg()'s output."""
    rows = json.loads((FIXTURES / f"gene_expression__arabidopsis_flower_lee_pseudobulk__{gene}.json")
                      .read_text())["data"]["data"]
    expr = {r["name"]: float(r["value"]) for r in rows}
    v1 = M._add_underscore_id_aliases(dict(expr))
    tissues, _ = M.local_tissues(FLOWER_SVG, FLOWER_LABELS)
    old = M.color_svg(FLOWER_SVG, v1, "at_flower_lee", gene, 1.0, control=control)
    new = M.color_from_tissues(FLOWER_SVG, expr, tissues, gene, 1.0, relative=control is not None)
    assert len(coloured(old[0])) == 49
    assert coloured(new[0]) == coloured(old[0])
    assert legend(new[0]) == legend(old[0])
    assert new[1] == old[1]  # Highlight dropdown
    assert new[2] == old[2]  # violin groups


def test_flower_report():
    tissues, problems = M.local_tissues(FLOWER_SVG, FLOWER_LABELS)
    assert sorted(t["id"] for t in tissues) == ["Anther", "Developing_ovule", "Epidermal",
                                                "Male_meiocyte", "Pollen", "Tapetum"]
    assert problems == ["Labels no group shows: Gynoecium and developing ovule, Unknown, Vascular."]


def seed_with_nested_leaf(tmp_path):
    """Vin's case: a library leaf imported into the Martin seed drawing. Inkscape
    nests it in a wrapper group with the leaf file's own three layers; the
    leaf is given the id 3DAP_endosperm and the original group is renamed."""
    tree = ET.parse(SEED_SVG)
    samples = next(el for el in tree.getroot().iter() if el.get("id") == "samples")
    next(el for el in samples if el.get("id") == "3DAP_Endosperm").set("id", "old_endosperm")
    wrap = ET.SubElement(samples, f"{{{NS}}}g", id="g4021")
    for i in range(3):
        ET.SubElement(wrap, f"{{{NS}}}g", id=f"layer{i + 1}")
    leaf = ET.SubElement(wrap[1], f"{{{NS}}}g", id="3DAP_endosperm", fill="none")
    ET.SubElement(leaf, f"{{{NS}}}path", d="M0 0h10v10z", style="fill:#cccccc;stroke:#000")
    ET.SubElement(leaf, f"{{{NS}}}polygon", points="0,0 5,5 0,5")
    p = tmp_path / "seed_leaf.svg"
    tree.write(p)
    return p


def test_nested_leaf_coloured_once_mapped(tmp_path):
    svg = seed_with_nested_leaf(tmp_path)
    mapping = tmp_path / "mapping.txt"
    mapping.write_text("3DAP_endosperm, 3DAP MCE\n3DAP_endosperm\t3DAP PEN\n5DAP_FUN, 5DAP FUN\n")
    labels = ["3DAP MCE", "3DAP PEN", "5DAP FUN"]
    expr = {"3DAP MCE": 0.2, "3DAP PEN": 0.6, "5DAP FUN": 0.8, "Mean_CTRL": 0.5}

    tissues, problems = M.local_tissues(svg, labels, mapping=mapping)
    assert not any("g4021" in p or "3DAP_endosperm" in p for p in problems)
    tree, cts, groups = M.color_from_tissues(svg, expr, tissues, "AT1G01010")
    leaf = next(el for el in tree.getroot().iter() if el.get("id") == "3DAP_endosperm")
    shapes = list(leaf)
    assert "fill" not in leaf.attrib  # the group's fill="none" is cleared
    assert shapes[0].get("style") == "fill:#ff7f00;stroke:#000"  # 0.4 of 0.8; stroke kept
    assert shapes[1].get("fill") == "#ff7f00"
    assert shapes[0].get("data-tooltip") == "3DAP_endosperm (mean of 2 cell types)\nAvg expression: 0.4000"
    assert shapes[0].get("data-umap-celltype") == "3DAP MCE|3DAP PEN"
    assert cts == ["3DAP_endosperm", "5DAP FUN"]
    assert groups["3DAP_endosperm"] == {"3DAP MCE", "3DAP PEN"}


def test_nested_leaf_grey_without_mapping(tmp_path):
    svg = seed_with_nested_leaf(tmp_path)
    # The label sanitised is 3DAP_Endosperm; the leaf's id differs in case.
    tissues, problems = M.local_tissues(svg, ["3DAP Endosperm"])
    assert tissues == [] and 'Group "g4021" matches no label.' in problems
    tree, cts, _ = M.color_from_tissues(svg, {"3DAP Endosperm": 1.0}, tissues)
    assert cts == [] and coloured(tree) == []


SMALL = f"""<svg xmlns="{NS}"><g id="samples">
  <g id="W0_Guard_cell"><path d="M0 0h1v1z"/></g>
  <g id="D0_Guard_cell"><circle r="1"/></g>
  <g id="guard_cell"><rect width="1" height="1"/></g>
</g></svg>"""


def test_near_miss_is_reported_not_matched(tmp_path):
    svg = tmp_path / "s.svg"
    svg.write_text(SMALL)
    tissues, problems = M.local_tissues(svg, ["W0_Guard cell", "D0_Guard cell", "Guard cell"])
    assert [t["id"] for t in tissues] == ["W0_Guard_cell", "D0_Guard_cell"]
    assert 'Group "guard_cell" matches no label.' in problems
    assert "Labels no group shows: Guard cell." in problems


def test_xml_with_group_control(tmp_path):
    svg = tmp_path / "s.svg"
    svg.write_text(SMALL)
    xml = tmp_path / "v.xml"
    xml.write_text("""<view db="x"><group name="Guard cell">
      <control sample="W0_Guard cell"/>
      <tissue id="W0_Guard_cell" name="W0 guard cell" colorKey="#3A7D44"><sample name="W0_Guard cell"/></tissue>
      <tissue id="D0_Guard_cell" name="D0 guard cell" colorKey="#B5562B"><sample name="D0_Guard cell"/></tissue>
    </group></view>""")
    expr = {"W0_Guard cell": 0.5, "D0_Guard cell": 1.5, "Mean_CTRL": 9.0}
    tissues, problems = M.local_tissues(svg, list(expr)[:2], xml=xml)
    assert problems == []
    tree, cts, _ = M.color_from_tissues(svg, expr, tissues, "G", relative=True)
    d0 = next(el for el in tree.getroot().iter() if el.get("data-celltype") == "D0 guard cell")
    assert d0.get("fill") == "#ff0000"  # +1.0, the largest difference
    # +1.0 in ln(1 + CP10K) is a log2 fold change of 1 / ln 2
    assert "Control (W0_Guard cell): 0.5000\nlog\u2082 fold change: 1.4427" in d0.get("data-tooltip")
    assert "W0_Guard cell" in legend(tree)[-1] or any("W0_Guard cell" in t for t in legend(tree))


@pytest.mark.parametrize("src,expect", [(None, "https://cdn.plot.ly/plotly-latest.min.js"),
                                         ("/plotly.min.js", "/plotly.min.js")])
def test_plotly_source_for_violin_without_umap(monkeypatch, src, expect):
    """With no UMAP the page loads plotly.js itself for the violin: from the
    CDN in API mode, from the local route in local mode."""
    monkeypatch.setattr(M, "_PLOTLY_SRC", src)
    page = M.build_html("<svg/>", None, "AT1G04270", "at_flower_lee", "CellType", violin_div="<div></div>")
    assert f'<script src="{expect}"></script>' in page
    assert page.count("<script src=") == 1


def test_mapping_bad_lines_and_unknown_ids(tmp_path):
    svg = tmp_path / "s.svg"
    svg.write_text(SMALL)
    mapping = tmp_path / "m.txt"
    mapping.write_text("W0_Guard_cell, W0_Guard cell\nno comma here\nnot_in_drawing, D0_Guard cell\n")
    tissues, problems = M.local_tissues(svg, ["W0_Guard cell", "D0_Guard cell"], mapping=mapping)
    assert "Mapping line 2 is not 'group, label': no comma here" in problems
    assert 'No element in the drawing has the id "not_in_drawing".' in problems
    assert [t["id"] for t in tissues] == ["W0_Guard_cell", "not_in_drawing", "D0_Guard_cell"]



INKSCAPE_SEED = next((p for p in (Path.home() / d / "inkscape_test_seed__martin_2026_at_seed.svg"
                                   for d in ("test-SVGs", "dev/test-SVGs")) if p.exists()),
                     Path("missing"))
ENDO = ["3DAP MCE", "3DAP PEN", "3DAP CZE"]


def endosperm_mapping(tmp_path, *ids):
    p = tmp_path / "mapping.txt"
    p.write_text("".join(f"{gid}, {lab}\n" for gid in ids for lab in ENDO))
    return p


def test_grey_group_outside_samples_is_reported(tmp_path):
    """An imported group outside #samples, grey by inheritance, that nothing
    colours is reported; once mapped it isn't. Coloured outlines aren't."""
    svg = tmp_path / "s.svg"
    svg.write_text(f"""<svg xmlns="{NS}">
      <g id="samples"><g id="3DAP_Endosperm" fill="#E6E6E6"><path d="M0 0h1v1z"/></g></g>
      <g id="outlines" fill="none"><path d="M0 0h1v1z"/></g>
      <g id="g1"><g id="imported" fill="#e6e6e6"><g id="leaf"><path d="M0 0h1v1z"/></g></g></g>
    </svg>""")
    _, problems = M.local_tissues(svg, ["3DAP Endosperm"] + ENDO)
    assert 'Group "leaf" looks like a cell type but sits outside the samples layer (an imported drawing?).' in problems
    assert not any('"imported"' in p or '"outlines"' in p or '"g1"' in p for p in problems)
    _, problems = M.local_tissues(svg, ["3DAP Endosperm"] + ENDO, mapping=endosperm_mapping(tmp_path, "leaf"))
    assert not any("outside the samples layer" in p for p in problems)


SAMPLES_N = "{0} treated as part of the samples layer (Inkscape renamed a copy)."


def test_inkscape_renamed_samples_layers(tmp_path):
    """Inkscape renames an imported piece's samples layer to samples-6, then
    samples-6-3; groups in those layers match by name like any other."""
    svg = tmp_path / "s.svg"
    svg.write_text(f"""<svg xmlns="{NS}">
      <g id="samples"><g id="Anther" fill="#E6E6E6"><path d="M0 0h1v1z"/></g></g>
      <g id="g1"><g id="samples-6"><g id="Pollen" fill="#E6E6E6"><path d="M0 0h1v1z"/></g></g></g>
      <g id="g2"><g id="samples-6-3"><g id="Tapetum" fill="#E6E6E6"><path d="M0 0h1v1z"/></g></g></g>
    </svg>""")
    tissues, problems = M.local_tissues(svg, ["Anther", "Pollen", "Tapetum"])
    assert sorted(t["id"] for t in tissues) == ["Anther", "Pollen", "Tapetum"]
    assert problems == [SAMPLES_N.format('"samples-6"'), SAMPLES_N.format('"samples-6-3"')]
    tree, cts, _ = M.color_from_tissues(svg, {"Anther": 1.0, "Pollen": 0.5, "Tapetum": 0.0}, tissues)
    assert cts == ["Anther", "Pollen", "Tapetum"]


def test_ids_in_renamed_layers_stay_exact(tmp_path):
    """Only the layer name is lenient: Anther-3, anther or "Developing ovule"
    inside samples-6 are reported, never matched."""
    svg = tmp_path / "s.svg"
    svg.write_text(f"""<svg xmlns="{NS}">
      <g id="samples"><g id="Pollen"><path d="M0 0h1v1z"/></g></g>
      <g id="g1"><g id="samples-6">
        <g id="Anther-3"><path d="M0 0h1v1z"/></g>
        <g id="anther"><path d="M0 0h1v1z"/></g>
        <g id="Developing ovule"><path d="M0 0h1v1z"/></g>
      </g></g>
    </svg>""")
    tissues, problems = M.local_tissues(svg, ["Anther", "Developing ovule", "Pollen"])
    assert [t["id"] for t in tissues] == ["Pollen"]
    for gid in ("Anther-3", "anther", "Developing ovule"):
        assert f'Group "{gid}" matches no label.' in problems
    assert "Labels no group shows: Anther, Developing ovule." in problems


@pytest.mark.parametrize("layer", ["samplesX", "my_samples", "samples_6", "samples-", "Samples-6"])
def test_other_names_are_not_samples_layers(tmp_path, layer):
    svg = tmp_path / "s.svg"
    svg.write_text(f"""<svg xmlns="{NS}">
      <g id="samples"><g id="Pollen"><path d="M0 0h1v1z"/></g></g>
      <g id="{layer}"><g id="Anther" fill="#E6E6E6"><path d="M0 0h1v1z"/></g></g>
    </svg>""")
    tissues, problems = M.local_tissues(svg, ["Anther", "Pollen"])
    assert [t["id"] for t in tissues] == ["Pollen"]  # names aren't matched outside a samples layer
    assert not any("treated as part of the samples layer" in p for p in problems)
    assert 'Group "Anther" looks like a cell type but sits outside the samples layer (an imported drawing?).' in problems


def inkscape_seed_with(tmp_path, leaf_id):
    """Vin's drawing with the group Inkscape put in samples-6 renamed."""
    tree = ET.parse(INKSCAPE_SEED)
    layer = next(el for el in tree.getroot().iter() if el.get("id") == "samples-6")
    next(c for c in layer if c.tag == f"{{{NS}}}g").set("id", leaf_id)
    p = tmp_path / f"seed_{leaf_id}.svg"
    tree.write(p)
    return p


@pytest.mark.skipif(not INKSCAPE_SEED.exists(), reason="Vin's Inkscape test drawing isn't on this machine")
def test_inkscape_seed_leaf(tmp_path):
    """Vin's drawing: the imported leaf stays at g1 > samples-6. Named after a
    level_2 label it colours with no mapping; otherwise it's reported."""
    labels = ENDO + ["5DAP FUN"]
    svg = inkscape_seed_with(tmp_path, "3DAP_MCE")
    tissues, problems = M.local_tissues(svg, labels)
    assert SAMPLES_N.format('"samples-6"') in problems
    assert not any("outside the samples layer" in p for p in problems)
    tree, cts, _ = M.color_from_tissues(svg, {"3DAP MCE": 0.4, "5DAP FUN": 0.8, "Mean_CTRL": 0.2}, tissues, "G")
    leaf = next(el for el in tree.getroot().iter() if el.get("id") == "3DAP_MCE")
    assert {c.get("data-tooltip") for c in leaf.iter() if c is not leaf} == {"3DAP MCE\nAvg expression: 0.4000"}
    assert "3DAP MCE" in cts

    tissues, problems = M.local_tissues(inkscape_seed_with(tmp_path, "leaf"), labels)
    assert 'Group "leaf" matches no label.' in problems
    assert not any("outside the samples layer" in p for p in problems)
    assert "leaf" not in {t["id"] for t in tissues}


def run_app(*args):
    import subprocess
    import sys

    return subprocess.run([sys.executable, str(ROOT / "mini_app.py"), "--data", str(FIXTURES / "at_flower_lee_6genes.h5ad"),
                           "--svg", str(FLOWER_SVG), "--celltype", "CellType", *args],
                          capture_output=True, text=True, cwd=ROOT, timeout=120)


def test_export_static_pages(tmp_path):
    """--export writes one page per gene, index.html and one plotly.min.js,
    with nothing loaded from the network."""
    pytest.importorskip("plotly")
    out = tmp_path / "preview"
    r = run_app("--export", str(out), "--genes", "AT1G04270,at3g15510,AT1G04270")
    assert r.returncode == 0, r.stderr
    assert sorted(p.name for p in out.iterdir()) == ["AT1G04270.html", "AT3G15510.html", "index.html", "plotly.min.js"]
    import plotly
    bundle = Path(plotly.__file__).parent / "package_data" / "plotly.min.js"
    assert (out / "plotly.min.js").read_bytes() == bundle.read_bytes()
    index = (out / "index.html").read_text()
    assert '<a href="AT1G04270.html">AT1G04270</a>' in index and '<a href="AT3G15510.html">AT3G15510</a>' in index
    for name in ("AT1G04270.html", "AT3G15510.html"):
        page = (out / name).read_text()
        assert '<script charset="utf-8" src="plotly.min.js"></script>' in page
        assert "cdn.plot.ly" not in page
        assert '<div class="ctrl-pair" style="display:none">' in page  # gene box hidden
        assert '<a href="index.html">All genes in this preview</a>' in page
        assert 'data-celltype="Anther"' in page


def test_export_unknown_gene_writes_nothing(tmp_path):
    out = tmp_path / "preview"
    r = run_app("--export", str(out), "--genes", "AT1G04270,AT9G99999")
    assert r.returncode == 2 and "--genes: not in the file: AT9G99999. Nothing was written." in r.stderr
    assert "Traceback" not in r.stderr and not out.exists()
    r = run_app("--genes", "AT1G04270")
    assert r.returncode == 2 and "--genes goes with --export DIR." in r.stderr


def test_labels_lists_cell_types_and_group_ids():
    """--labels reads only obs: cell types, cells and the SVG group id each needs."""
    r = run_app("--labels")
    assert r.returncode == 0, r.stderr
    out = r.stdout
    assert "at_flower_lee_6genes.h5ad: 11,888 cells" in out and "obs['CellType']: 9 cell types" in out
    assert "     2,016  Anther                          Anther" in out
    assert "Gynoecium and developing ovule  Gynoecium_and_developing_ovule" in out
    r = run_app("--labels", "--celltype", "nope")
    assert r.returncode == 2 and "Column 'nope' is not in obs." in r.stderr and "Traceback" not in r.stderr


def test_labels_rds_export_every_column_and_clashes(tmp_path):
    """An rds_tutorial.R folder; no --celltype lists every label column, in
    natural order; labels that sanitise to one id are flagged."""
    import subprocess
    import sys

    d = tmp_path / "export"
    d.mkdir()
    (d / "obs.csv").write_text("cell,seurat_clusters,celltype,nCount_RNA\n"
                               + "".join(f"c{i},{i % 11},{['Guard cell', 'Guard-cell', 'Mesophyll'][i % 3]},{100 + i}\n"
                                         for i in range(33))
                               + "c33,10,,133\n")
    r = subprocess.run([sys.executable, str(ROOT / "mini_app.py"), "--data", str(d), "--labels"],
                       capture_output=True, text=True, cwd=ROOT, timeout=120)
    assert r.returncode == 0, r.stderr
    out = r.stdout
    assert "export: 34 cells" in out
    assert "obs['celltype']: 3 cell types" in out and "obs['seurat_clusters']: 11 cell types" in out
    assert "nCount_RNA" not in out.split("cells\n", 1)[1]  # a QC column, not labels
    assert "Guard_cell  (same id as Guard-cell: needs a mapping)" in out
    assert "(no label)" in out
    order = [line.split()[1] for line in out.split("obs['seurat_clusters']")[1].splitlines()[2:13]]
    assert order == [str(i) for i in range(11)]  # 2 before 10
    assert "Choose the column with --celltype COLUMN." in out
