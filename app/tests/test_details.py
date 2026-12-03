"""The row's details, reworked (2026-10-27): links, one column per week
(wastewater, Europe / World clinical, each city's samples), its coocs seen per
city, its mutations x city; clinical counts from process.clinical."""
import importlib.util
import sys
from pathlib import Path

sys.path.insert(0, "/app_shared")

import test_counted_samples as cs                  # noqa: E402
from process.clinical import family, lineage_weeks  # noqa: E402


def _vt():
    path = Path(__file__).resolve().parents[1] / "components" / "variants_table.py"
    spec = importlib.util.spec_from_file_location("vt_details", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


C = ["Genève (GE)", "Zürich (ZH)"]


def _per():
    return {c: cs._city(cs.D, cs.POS[c[-3:-1]], gone=("9000A",)) for c in C}


def test_clinical_counts_include_the_lineage_below():
    parent = {"TK.1": "RV.2.1.1", "RV.2.1.1": "RV.2.1", "TK.1.1": "TK.1"}
    assert family("RV.2.1.1", parent) == {"RV.2.1.1", "TK.1", "TK.1.1"}
    weekly = {"2026-09-07": {"": 50, "TK.1": 3, "RV.2.1.1": 1, "XFG": 20}}
    assert lineage_weeks(weekly, family("RV.2.1.1", parent), ["2026-09-07", "2026-09-14"]) == {
        "2026-09-07": (4, 50), "2026-09-14": (0, 0)}
    assert lineage_weeks(None, {"X"}, ["2026-09-07"]) is None


def test_details_are_a_recap_of_weeks_clinical_and_cities():
    # 2026-12-01: three blocks that each name their number; the two tables that
    # followed (coocs by amplicon, mutations by city) moved to step 4, Evidence
    vt = _vt()
    clin = {"Europe": {"2026-09-07": {"": 52, "X": 6}}, "World": {"2026-09-07": {"": 350, "X": 58}}}
    html = vt._detail_row("g", "X", _per(), C, C[0], 8, found=True, clin=clin, parent={})
    for w in ("7 Sep", "14 Sep", "21 Sep", "28 Sep"):
        assert f"<th>{w}</th>" in html
    assert "Wastewater · samples counted / samples read" in html and "all 2 cities" in html
    assert "Clinical · share of sequences, X and below" in html
    assert ">Europe</td>" in html and ">World</td>" in html
    # a share, as a percentage; the counts are in the hover
    assert "12 %" in html and "17 %" in html
    assert "6 of 52 clinical sequences (Europe) are X or below it" in html
    assert "58 of 350 clinical sequences (World)" in html
    # a week under 20 sequences gives no share
    assert "– (0 seq.)" in html
    assert "Each city · one square per sample" in html and "Genève, 12 Sep: counted" in html
    assert "Its co-occurrences seen" not in html and "Its mutations, share of counted reads" not in html
    assert "nucMutations=" in html and "/Europe/" in html


def test_without_clinical_data_the_rows_are_left_out():
    vt = _vt()
    html = vt._detail_row("g", "X", _per(), C, C[0], 8)
    assert "Wastewater · samples counted" in html and "Clinical ·" not in html


def test_coocs_table_counts_every_pair_and_marks_common_partners():
    vt = _vt()
    d = {"pairs": {"per_date_all": {"2026-09-12": [["24469A+24604G", 0.66, 300, False],
                                                    ["6183G+6196A", 0.98, 900, True]],
                                     "2026-09-19": [["6183G+6196A", 0.90, 500, True]]}}}
    html = vt._cooc_table({C[0]: d}, [C[0]])
    # 2026-10-27: one row per genome region; a region whose pairs all have a
    # backbone mutation is marked; pairs in the hover. 2026-10-28: the label
    # counts mutations, the rows are in genome order
    assert "6,183–6,196 · 2 mutations" in html and "2 · 98 %" in html
    assert "24,469–24,604 · 2 mutations · with a backbone mutation" in html
    assert html.index("6,183–6,196") < html.index("24,469–24,604")
    assert "24469A + 24604G (backbone mutation)" in html


def test_pairs_closer_than_a_read_are_one_region():
    vt = _vt()
    d = {"pairs": {"per_date_all": {"2026-09-12": [["22792T+22896G", 1.0, 900, True],
                                                    ["22893G+23021G", 1.0, 900, True],
                                                    ["23021G+23039G", 1.0, 900, True],
                                                    ["8350C+8393A", 0.99, 900, True]]}}}
    html = vt._cooc_table({C[0]: d}, [C[0]])
    assert "22,792–23,039 · 5 mutations (3 pairs)" in html and "8,350–8,393 · 2 mutations" in html
    assert "amplicon" in html and "stretch" not in html


def test_couldnt_answer_says_why():
    vt = _vt()
    base = {"status": "unmeasured", "freq": 0.3, "why": ""}
    assert vt._why_short(dict(base, cov=65, cov_raw=142546)) == "<100"
    assert vt._why_short(dict(base, cov=500, cov_raw=500, freq=0.02)) == "1–5 %"
    assert vt._why_short(dict(base, cov=500, cov_raw=500, link_n=8)) == "link"
