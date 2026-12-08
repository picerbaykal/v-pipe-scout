"""Phase 3, cross-check: a lineage named in another city gets the check here
too; its cell is drawn like every other and its hover says why it was checked
(components.variants_table). Until 2026-10-20 such a cell had a dashed border."""
import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "variants_table_xcheck",
    Path(__file__).resolve().parents[1] / "components" / "variants_table.py")
vt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(vt)

CHK = {"n_markers": 3, "n_measured": 1, "n_present": 1, "state": "present",
       "timeline": [["2026-08-03", "absent"], ["2026-08-10", "present"]]}
F = {"per_city": {
    "Zürich (ZH)": {"days": 3, "stars": ["25461G"], "regions": [(1, 300)], "check": CHK},
    "Basel (BS)": {"days": 0, "check": CHK, "xcheck": True, "found_in": ["Zürich (ZH)"]}}}


def test_cross_checked_cell_says_why_it_was_checked():
    cells = vt._finding_cells("PQ.16.1.1", F, ["Basel (BS)"], "Basel (BS)")
    assert "checked here because found in Zürich" in cells and "dashed" not in cells
    # a result without pair counts shows the old vote: seen : not seen (couldn't answer)
    assert ">1:0<span class='cu'>(2)</span><" in cells


def test_a_lineage_checked_for_its_clade_gives_no_empty_reason():
    # 2026-12-01: the lineage of a new Nextstrain clade is checked in every
    # city, found anywhere or not; "found in" is then empty and left out
    f = {"per_city": {"Basel (BS)": {"days": 0, "check": CHK, "xcheck": True, "found_in": []}}}
    cells = vt._finding_cells("RF.5", f, ["Basel (BS)"], "Basel (BS)")
    assert "checked here" not in cells and ">1:0<" in cells