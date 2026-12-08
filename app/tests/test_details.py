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




def test_the_links_point_at_the_dashboard_with_the_city_and_the_lineage():
    """2026-12-08: the wastewater link is the dashboard's variant view (city in
    `locations`, lineage in `variant`), and beside it the co-occurrence view of
    the pair the city counted last (city in `locationName`, positions joined by
    "|", the lower one as the anchor)."""
    vt = _vt()
    import datetime
    dates = (datetime.date(2026, 10, 19), datetime.date(2026, 11, 16))
    assert vt._ww_link("ST.1", "Zürich (ZH)", dates) == (
        "https://dashboard.wasap.genspectrum.org/covid/variant"
        "?locations=Z%C3%BCrich+%28ZH%29&variant=ST.1&date=2026-10-19--2026-11-16")
    # without dates the dashboard opens its own 90 days
    assert "date=" not in vt._ww_link("ST.1", "Zürich (ZH)")

    ds = {"pairs": {"per_date": {
        "2026-09-20": [["11111A+11222C", 0.5, 99, True]],
        # the day the link takes: its newest. 241T+297G has more reads but a
        # common mutation (true=False), so the pair of its own comes first
        "2026-10-03": [["22865T+22883A", 0.43, 1200, True],
                       ["241T+297G", 0.9, 9000, False]]}}}
    import html as _html
    link = _html.unescape(vt._cooc_link(ds, "Zürich (ZH)", dates))  # the href is escaped
    assert ("https://dashboard.wasap.genspectrum.org/covid/cooccurrence"
            "?locationName=Z%C3%BCrich+%28ZH%29&positionSource=manual"
            "&positions=22865%7C22883&anchorPosition=22865"
            "&date=2026-10-19--2026-11-16") in link
    assert "22865 + 22883" in link and "3 Oct" in link
    # a city that counts nothing has no such link
    assert vt._cooc_link({}, "Basel (BS)") == ""
