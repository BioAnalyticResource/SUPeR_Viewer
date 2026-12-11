"""Tests for local mode's generic colouring in mini_app.py (local_tissues()
and color_from_tissues()). Offline; mini_app.py needs only the standard
library for these.

    uv run --with pytest python -m pytest tests/test_local_mode.py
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
    assert "Control (W0_Guard cell): 0.5000\nLog fold-change: 1.0000" in d0.get("data-tooltip")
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


def test_demo_download_checks_sha256(tmp_path, monkeypatch):
    """--demo's download, from a file:// URL: kept when the sha256 matches,
    deleted when it doesn't."""
    src = FIXTURES / "at_flower_lee_6genes.h5ad"
    dest = tmp_path / "data" / "demo.h5ad"
    monkeypatch.setattr(M, "_DEMO_URL", src.as_uri())
    monkeypatch.setattr(M, "_DEMO_FILE", str(dest))
    monkeypatch.setattr(M, "_DEMO_SHA256", "0" * 64)
    assert "not " + "0" * 64 in M._fetch_demo()
    assert not dest.exists() and not (tmp_path / "data" / "demo.h5ad.part").exists()
    monkeypatch.setattr(M, "_DEMO_SHA256", M._sha256(src))
    assert M._fetch_demo() is None and dest.read_bytes() == src.read_bytes()
    assert M._fetch_demo() is None  # already there: no download


INKSCAPE_SEED = Path.home() / "dev" / "test-SVGs" / "inkscape_test_seed__martin_2026_at_seed.svg"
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


@pytest.mark.skipif(not INKSCAPE_SEED.exists(), reason="Vin's Inkscape test drawing isn't on this machine")
def test_inkscape_seed_leaf(tmp_path):
    """Vin's drawing: the imported leaf (id "leaf", at g1 > samples-6 > leaf)."""
    labels = ENDO + ["5DAP FUN"]
    _, problems = M.local_tissues(INKSCAPE_SEED, labels, mapping=endosperm_mapping(tmp_path, "3DAP_endosperm"))
    assert [p for p in problems if "outside" in p] == [
        'Group "leaf" looks like a cell type but sits outside the samples layer (an imported drawing?).']
    mapping = endosperm_mapping(tmp_path, "3DAP_endosperm", "leaf")
    tissues, problems = M.local_tissues(INKSCAPE_SEED, labels, mapping=mapping)
    assert not any("outside" in p for p in problems)
    expr = {"3DAP MCE": 0.1, "3DAP PEN": 0.2, "3DAP CZE": 0.6, "5DAP FUN": 0.3, "Mean_CTRL": 0.2}
    tree, cts, _ = M.color_from_tissues(INKSCAPE_SEED, expr, tissues, "G")
    leaf = next(el for el in tree.getroot().iter() if el.get("id") == "leaf")
    tips = {c.get("data-tooltip") for c in leaf.iter() if c is not leaf}
    assert tips == {"leaf (mean of 3 cell types)\nAvg expression: 0.3000"}
