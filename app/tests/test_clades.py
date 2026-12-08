"""Nextstrain clades in the tree (2026-12-01): the lineage a clade starts at
gets the clade's code after its name; a clade the checked-in tree does not
have is marked new, and its lineage keeps a row."""
import importlib.util
import json
from pathlib import Path

import api.pango_loader as pango_loader
from api.pango_loader import clade_lineages, new_clades

_spec = importlib.util.spec_from_file_location(
    "vt_clades", Path(__file__).resolve().parents[1] / "components" / "variants_table.py")
vt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(vt)


def _e(parent, clade, unaliased=None):
    return {"parent": parent, "nextstrainClade": clade, "unaliased": unaliased or ""}


TREE = {"XFG": _e("", "25C", "XFG"), "XFG.6": _e("XFG", "25C", "XFG.6"),
        "ST.1": _e("XFG.6", "25C", "XFG.6.5.1.1"),
        "XFG.1.1": _e("XFG", "26A", "XFG.1.1"),
        "XEC": _e("", "recombinant", "XEC"), "A": _e("", "", "A")}


def test_a_clade_starts_at_the_lineage_whose_parent_has_another_clade():
    assert clade_lineages(TREE) == {"25C": "XFG", "26A": "XFG.1.1"}     # "recombinant" is no clade
    assert clade_lineages({}) == {}


def test_a_clade_that_starts_at_several_lineages_takes_the_highest():
    t = {"B.1": _e("", "20A", "B.1"), "X.9": _e("", "20A", "B.1.1.7.9"), "A": _e("", "19B", "A")}
    assert clade_lineages(t)["20A"] == "B.1"


def test_new_is_measured_against_the_checked_in_tree(tmp_path):
    use = dict(TREE, **{"PJ.2.1": _e("A", "26F", "PJ.2.1")})
    (tmp_path / "use.json").write_text(json.dumps(use))
    (tmp_path / "base.json").write_text(json.dumps(TREE))
    assert new_clades(tmp_path / "use.json", tmp_path / "base.json") == {"26F": "PJ.2.1"}
    # the last clade the checked-in tree has: what "new" is worded against. Read from
    # the memo of this call; clades_known_last() itself looks at the app's real tree files
    assert pango_loader._CLADE_MEMO.get("last") == "26A"
    # the same file on both sides, a missing file, a tree without clades: nothing is new
    assert new_clades(tmp_path / "use.json", tmp_path / "use.json") == {}
    assert new_clades(tmp_path / "use.json", tmp_path / "missing.json") == {}
    (tmp_path / "bare.json").write_text(json.dumps({k: _e(v["parent"], "") for k, v in TREE.items()}))
    assert new_clades(tmp_path / "use.json", tmp_path / "bare.json") == {}


C = ["Basel (BS)", "Zürich (ZH)"]


def _row(node, depth=0, kind="finding", children=False):
    return {"node": node, "kind": kind, "depth": depth, "guides": [], "last": False,
            "has_children": children}


def _rows(html):
    return html.split("<tbody>")[1]


def test_the_tag_is_the_code_and_new_is_violet():
    rows = [_row("XFG", kind="tracked"), _row("PJ.2.1", kind="tracked"), _row("ST.1", kind="tracked")]
    h = _rows(vt.build(C, C[0], rows, {}, {}, set(), clades={"XFG": "25C", "PJ.2.1": "26F"},
                       new_clades={"PJ.2.1": "26F"},
                       clades_since="26B, the last clade in the tree this app was set up with"))
    assert "class='ncl'" in h and ">25C</span>" in h
    assert "class='ncl new'" in h and ">26F new</span>" in h
    assert "New: named after 26B, the last clade" in h
    assert h.count("class='ncl") == 2              # ST.1, inside 25C, gets no tag


def test_the_lineage_of_a_new_clade_keeps_its_row_and_names_the_rows_below():
    from process.variant_explorer import check_in_data
    days = ["2026-11-03", "2026-11-10"]
    well = {d: {"median": 5000, "share_100": 0.9} for d in days}

    def chk(on):
        h = 9000 if on else 0
        cells = {"100A": [5000, h // 10, h // 10, h // 10], "200C": [5000, h // 10, h // 10, h // 10],
                 "22865T+22883A": [20000, h, h, h], "23601A+23758T": [20000, h, h, h]}
        return check_in_data(["100A", "200C"], {d: cells for d in days}, days, quality=well)
    seen, not_seen = chk(True), chk(False)
    fin = lambda chk, **k: dict({"status": "1 day", "per_city": {                       # noqa: E731
        c: {"days": 0, "check": chk, "xcheck": True, "found_in": []} for c in C}}, **k)
    findings = {"RF.5": fin(not_seen, clade="26D"), "RF.5.4": fin(seen), "RF.5.3": fin(not_seen),
                "RK.1": dict(fin(not_seen, clade="26E"), per_city={})}
    rows = [_row("RF.5", children=True), _row("RF.5.4", 1), _row("RF.5.3", 1), _row("RK.1")]
    parent = {"RF.5.4": "RF.5", "RF.5.3": "RF.5", "RF.5": "RF", "RK.1": "RK"}
    assert vt._rows_below("RF.5", rows, {}, findings, C, parent) == {
        "seen": ["RF.5.4"], "not counted": ["RF.5.3"]}
    h = _rows(vt.build(C, C[0], rows, {}, findings, set(), new_clades={"RF.5": "26D", "RK.1": "26E"},
                       pango_parent=parent))
    assert "below it · seen: RF.5.4 · not counted: RF.5.3" in h
    # no marker to read in any city: said once across the city columns
    assert "no mutation of its own — all are shared with other lineages checked" in h
    assert "can&#x27;t be checked" in h
    # neither goes into the closed line under the tree
    assert "more name" not in h or "RF.5," not in h.split("more name")[1][:120]
