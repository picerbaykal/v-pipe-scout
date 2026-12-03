"""Step 7 (2026-10-02): one measure for every lineage cell, a day calendar in
Evidence for every row, clues on novel rows."""
import importlib.util
from pathlib import Path

# app/tests/components/ (a test package) shadows app/components/ on the test
# path, so load the module from its file — tidy in the test cleanup (step 8)
_spec = importlib.util.spec_from_file_location(
    "variants_table_under_test",
    Path(__file__).resolve().parents[1] / "components" / "variants_table.py")
vt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(vt)

from process.scanner import _novel_clues, _novel_groups

DAY = {"2026-08-01": 10_000, "2026-08-05": 10_000, "2026-08-09": 10_000}


def test_phrase_present_latest_and_gone():
    tl = [["2026-08-01", "absent"], ["2026-08-05", "present"], ["2026-08-09", "present"]]
    assert vt._cal_phrase(tl) == "present 2 of 3 samples · in the latest sample"
    tl = [["2026-08-01", "present"], ["2026-08-05", "absent"], ["2026-08-09", "uncovered"]]
    # a sample with too few reads is still a sample (it was left out of the count)
    assert vt._cal_phrase(tl) == "present 1 of 3 samples · last 1 Aug"
    assert vt._cal_phrase([["2026-08-01", "uncovered"]]) == "too few reads in all 1 sample"
    assert vt._cal_phrase([["2026-08-01", "absent"]]) == "absent all 1 sample"


def test_strip_shows_the_newest_samples_one_square_each():
    tl = [[f"2026-08-{i:02d}", m] for i, m in enumerate(
        ["present"] * 6 + ["uncovered", "absent", "uncovered", "absent", "absent", "present",
                           "absent"], start=1)]
    cal = vt._day_cal(tl, vt.GREEN)                  # 13 samples, the newest 12 are drawn
    assert cal.count("<i style='" + vt.D_PALE) == 4                    # absent: pale
    assert cal.count("<i style='background:" + vt.GREEN) == 6          # present
    assert cal.count("dotted") == 2 and "too few reads" in cal         # a dotted square, not left out


def test_found_cell_uses_the_check():
    chk = {"n_markers": 3, "n_measured": 3, "n_present": 3, "state": "present",
           "timeline": [["2026-08-01", "present"]]}
    f = {"per_city": {"Zürich (ZH)": {"days": 4, "stars": ["1A"], "regions": [(1, 300)],
                                      "check": chk}}}
    cells = vt._finding_cells("PY.1.1.1", f, ["Zürich (ZH)"], "Zürich (ZH)")
    # a result without pair counts: the vote, seen : not seen
    assert ">3:0<" in cells and "lineage search: evidence on 4 samples" in cells


def test_older_results_still_show_days():
    f = {"per_city": {"Zürich (ZH)": {"days": 4, "stars": ["1A"], "regions": [(1, 300)]}}}
    assert ">4<" in vt._finding_cells("PY.1.1.1", f, ["Zürich (ZH)"], "Zürich (ZH)")


def test_novel_timeline_marks():
    pats = [{"mutations": ["30000A", "30010C"], "count": 100, "date": "2026-08-01"},
            {"mutations": ["30000A", "30010C"], "count": 5, "date": "2026-08-05"}]
    cov = {"2026-08-01": {"30000": 500, "30010": 500}, "2026-08-05": {"30000": 500, "30010": 500},
           "2026-08-09": {"30000": 500, "30010": 40}}
    g = _novel_groups(pats, DAY, sorted(DAY), cov)[0]
    assert [m for _d, m in g["timeline"]] == ["day", "seen", "uncovered"]


def test_clue_real_mutation_plus_misread():
    # 11851T (RF.6's) on 10,000 reads covering 11929; 11929A on 100 of them
    pats = [{"mutations": ["11851T", "11929A"], "count": 100, "date": "2026-08-01"},
            {"mutations": ["11851T", "12071A"], "count": 80, "date": "2026-08-01"}]
    obs = [(frozenset({"11851T", "11929A"}), frozenset(), 100, "2026-08-01"),
           (frozenset({"11851T"}), frozenset({"11929A"}), 9_900, "2026-08-01")]
    groups = [{"mutations": ["11851T", "11929A"]}]

    class _T:
        def dominant_clade(self, cs, f):
            return None
    _novel_clues(groups, pats, obs, {"11851T": {"RF.6"}}, _T())
    c = groups[0]["clue"]
    assert c["anchor"] == "11851T" and c["lineage"] == "RF.6" and c["partners"] == 2
    assert c["n_lineages"] == 1
    assert abs(c["together"] - 0.01) < 1e-6
    ev = vt._novel_evidence(["11851T", "11929A"], {"timeline": [], "clue": c})
    assert "RF.6" in ev and "likely" not in ev      # the shares, no conclusion (2026-12-03)