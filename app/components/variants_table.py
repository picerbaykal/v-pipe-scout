"""
components/variants_table.py

The tree of step 3 (Lineages) on the Abundance & Co-occurrence page: the
panel's lineages and the lineages found outside it, in one table.

  Lineage   the Pango tree down to the rows shown; recombinant families
            (XEC, XFG, XDV → NB.1.8.1 …) under their own root, not under B.
            Tags after the name: "OT" (officially tracked),
            a Nextstrain clade at the lineage it starts with, violet with
            "new" when the clade is not in the repository's tree file yet
  Overview  all cities together: the status on calendar weeks (Add, Watch,
            Fading, Earlier only, In panel; process.national.weekly) and one
            bar per week; "+ Add" where the status offers it
  cities    one cell per city: k/n, samples counted / samples read. Counted =
            the lineage's co-occurrences (two of its own mutations on the same
            read) on 2 or more amplicons of the sample. A click opens the
            cell's details; a click on the name opens step 4 (Evidence)

Under the table: the short legend (_short_legend: Cells, Rows, Tags), then
closed lines for what is not a row: names without co-occurrences of their
own, unassigned patterns that recur, patterns too broad to name.

Words on the page (2026-12-03): lineage search, co-occurrence, amplicon,
counted, found, markers. Facts only: no sentence draws a conclusion.

Rendered as a small bidirectional component (plain HTML + the Streamlit
component message protocol, no build step): hover works inside it, and a
click returns {"add": node, "t": ms}, {"city": name, "t": ms} or (a row's
name, 2026-11-20) {"assess": node, "t": ms} to Python.
"""
from __future__ import annotations

import html
import re
from urllib.parse import quote_plus
from pathlib import Path

# one palette for cells, tree dots and legend
GREEN = "#16a34a"          # panel variant present
AMBER = "#f59e0b"          # panel variant not found (fill / dot)
AMBER_T = "#b45309"        # … as text
VIOLET = "#7c3aed"         # a new Nextstrain clade's tag (.ncl, 2026-12-01); nothing else
GREY = "#9ca3af"           # no ★ marker / no data
RED = "#dc2626"            # found, not in panel
BLUE = "#2563eb"           # novel
SLATE = "#64748b"          # too broad to name
TRACKED = "#1f2430"        # officially tracked, not selected: hollow ring in the
                           #   panel ink (filled = in your panel); blue means novel

CSS = """
<style>
/* narrow screens (2026-10-22): the table scrolls sideways inside its box
   instead of being cut at the right, and the lineage column stays put */
.vtw { overflow-x:auto; max-width:100%; -webkit-overflow-scrolling:touch; }
.vt { border-collapse:collapse; font-size:15px; width:100%; }
.vt td.tr, .vt th:first-child { position:sticky; left:0; z-index:2; background:#fff; }
.vt tr.dt td, .vt tr.sec td, .vt tr.grp td, .vt tr.note td { position:static; }
@media (max-width: 1100px) {
  .vt { font-size:14px; }
  .vt td.ov { min-width:160px; max-width:220px; }
  .vt th.cc, .vt td.cc { width:54px; }
  .vt td.cc .c { width:50px; font-size:11.5px; }
  .vt .spl { max-width:160px; }
}
.vt th { text-align:left; font-size:12px; letter-spacing:.03em; text-transform:uppercase; color:#6b7280;
         font-weight:600; padding:0 8px 6px; border-bottom:1px solid #e6e8ec; white-space:nowrap; }
.vt th.cc { width:66px; padding:0 2px 6px; text-align:center; letter-spacing:0; }
.vt th.cc button { font:inherit; font-size:12px; font-weight:700; color:#6b7280; background:none; border:0;
                   border-radius:5px; padding:2px 5px; cursor:pointer; }
.vt th.cc button:hover { background:#eef0f3; color:#31333f; }
.vt th.cc.sel button { background:#31333f; color:#fff; }
.vt td { padding:0 8px; height:34px; border-bottom:1px solid #eef0f2; white-space:nowrap; vertical-align:middle; }
.vt td.cc { padding:0 2px; width:66px; text-align:center; cursor:pointer; }
.vt td.nomk { color:#8b8f97; font-size:13px; padding-left:8px; }
.vt td.ov { white-space:normal; padding:2px 8px; min-width:250px; max-width:300px; }
.vt .ovb { display:inline-block; font-size:12.5px; line-height:1.3; padding:2px 7px; border-radius:5px; }
/* the weeks squares go under the status when both don't fit the column
   (2026-10-28: Feb-Oct, 'Watch · 1 of 3 weeks' + 12 squares ran into the
   first city cell) */
.vt .ovw { display:flex; flex-wrap:wrap; justify-content:space-between; align-items:center;
           column-gap:10px; row-gap:3px; }
.vt .ovw .wks { margin-left:auto; }
.vt .wkbox { overflow-x:auto; max-width:1100px; -webkit-overflow-scrolling:touch;
             padding-bottom:2px; }
.vt table.wkt { border-collapse:separate; border-spacing:2px 2px; font-size:12px; margin:4px 0 2px; width:auto; }
.vt table.wkt th { font-weight:400; color:#6b7280; padding:1px 5px; text-align:center;
                   text-transform:none; letter-spacing:0; border:0 !important; background:none; }
.vt table.wkt td, .vt tr.dt table.wkt td { padding:2px 6px; text-align:center; border-radius:3px; border:0 !important;
                   height:auto; line-height:1.35; vertical-align:middle; }
.vt table.wkt td.rl, .vt tr.dt table.wkt td.rl { text-align:left; padding-right:10px; white-space:nowrap; }
.vt table.wkt td.rr, .vt tr.dt table.wkt td.rr { text-align:left; color:#6b7280; padding-left:10px; white-space:nowrap; }
.vt table.wkt tr.sep0:first-of-type td, .vt table.wkt tr.sep0 td { }
.vt table.wkt i.sq { display:inline-block; width:10px; height:10px; border-radius:2px; margin:0 1px; vertical-align:-1px; }
.vt .dim i.sq { display:inline-block; width:10px; height:10px; border-radius:2px; margin:0 2px 0 6px; vertical-align:-1px; }
.vt .dh { font-size:12.5px; font-weight:600; margin:10px 0 2px; }
.vt .ovw .ovb { white-space:nowrap; min-width:0; }
/* the share line may be long (up to 3 cities, 2026-11-05): let it wrap inside
   the overview cell while the status line above it stays on one line */
.vt .ovw .ovb .shr { white-space:normal; }
.vt .ovb .shr { display:block; font-size:11.5px; color:#6b7280; font-weight:400; }
/* the panel row's second line: which cities, confirmed or not (2026-11-10) */
.vt .ovb .ovn { display:block; font-size:11.5px; color:#374151; white-space:normal; }
.vt .ovb .ovn.nc { color:#6b7280; }
.vt td.ov .shr { display:block; font-size:11.5px; color:#6b7280; font-weight:400; }
.vt .nny { display:inline-block; border:1px dashed #9ca3af; border-radius:6px; padding:0 6px;
  font-size:11.5px; color:#4b5563; }
.vt .wks { display:inline-flex; gap:2px; align-items:center; white-space:nowrap; flex:none; }
.vt .wks i { display:inline-block; width:10px; height:13px; border-radius:2px; }
.vt .wks .wkm { font-size:12px; color:#9ca3af; margin-right:2px; }
.vt .ovb b { font-weight:600; }
.vt .ovb .add { margin-left:6px; }
.vt td.cc .c { cursor:pointer; }
.vt td.cc:not(.sel):hover { background:rgba(49,51,63,.04); }
.vt td.cc.sel { background:rgba(49,51,63,.07); }
.vt tr.sp td { height:24px; border-bottom:none; }
.vt td.tr { padding-right:12px; }   /* sticky (top of CSS) also anchors the tree lines */
.vt .v { position:absolute; top:0; bottom:0; border-left:1.5px solid #d3d1c7; }
.vt .v.half { bottom:50%; }
.vt .v.down { top:50%; }
.vt .h { position:absolute; top:50%; height:0; border-top:1.5px solid #d3d1c7; }
.vt .dot { position:absolute; top:50%; border-radius:50%; box-sizing:border-box; }
.vt .nm { font-weight:600; }
/* a row's name opens the lineage in step 4, Assess (2026-11-20) */
.vt .nm[data-assess] { cursor:pointer; }
.vt .nm[data-assess]:hover { text-decoration:underline; }
.vt .spl { color:#9a988f; font-size:12.5px; display:inline-block; max-width:280px; overflow:hidden;
           text-overflow:ellipsis; vertical-align:middle; }
.vt .par { color:#6b7280; font-size:12.5px; margin-left:8px; }
.vt .near-tag { font-size:12px; font-weight:600; margin-left:9px; padding:0 8px; line-height:19px;
                border-radius:10px; background:#dcfce7; color:#166534; cursor:pointer; vertical-align:1px; }
.vt .near-tag:hover { background:#bbf7d0; }
.vt .near-tag.off { background:#f3f4f6; color:#9ca3af; font-weight:500; }
.vt .near-tag.br-tag { background:#eff6ff; color:#1d4ed8; }
.vt .near-tag.br-tag:hover { background:#dbeafe; }
.vt tr.near td { height:28px; }
.vt .nl { color:#166534; font-size:13.5px; }
.vt .nl .mono { font-size:13px; }
.vt .grp-root { color:#6b7280; font-size:12.5px; font-weight:700; letter-spacing:.02em; }
/* the Nextstrain clade that starts at a lineage (2026-12-01): its code only,
   grey outline; violet when the checked-in tree does not have it yet. Violet
   is used for nothing else on the page */
.vt .ncl, .lg .ncl { font-size:11px; padding:0 5px; border-radius:8px; margin-left:6px; vertical-align:1px;
           color:#6b7280; box-shadow:inset 0 0 0 1px #d1d5db; white-space:nowrap; }
.vt .ncl.new, .lg .ncl.new { background:#ede9fe; color:#5b21b6; font-weight:600; box-shadow:none; }
.vt .chip, .lg .chip { font-size:11px; padding:0 7px; border-radius:8px; margin-left:6px; vertical-align:1px;
            background:#f1efe8; color:#5f5e5a; }
.vt .add { font:inherit; font-size:12.5px; font-weight:600; margin-left:9px; padding:0 9px; line-height:20px;
           border-radius:10px; border:1.5px solid #dc2626; color:#dc2626; background:#fff; cursor:pointer;
           vertical-align:1px; }
.vt .add:hover { background:#dc2626; color:#fff; }
.vt .added { font-size:12.5px; margin-left:9px; color:#6b7280; }
.vt .c { display:inline-flex; align-items:center; justify-content:center; min-width:28px; padding:0 3px; height:22px;
         border-radius:5px; font-size:12.5px; font-weight:700; box-sizing:border-box; color:#c4c7cd; cursor:default;
         white-space:nowrap; font-variant-numeric:tabular-nums; }
.vt td.cc .c { width:62px; padding:0 2px; }   /* one width for every city cell (2026-10-20) */
.vt .c .cu, .lg .c .cu { font-weight:400; font-size:10.5px; margin-left:2px; opacity:.8; }
.vt td.ev { white-space:normal; line-height:1.3; padding-left:12px; font-size:14.5px; }
.vt .dim { color:#8b8f97; }
.vt .tr-a { font-size:11px; margin-left:2px; }
.vt .det { color:#2563eb; font-size:12.5px; cursor:pointer; margin-left:6px; white-space:nowrap; }
.vt tr.dt td { height:auto; padding:8px 12px 10px; background:#f8fafc; white-space:normal;
               font-size:13px; line-height:1.55; border-left:3px solid #e2e8f0; }
.vt .dl { display:flex; align-items:center; gap:10px; margin:2px 0; }
.vt .dl b, .vt .dl .dn { min-width:84px; }
.vt .dl b { font-weight:600; }
.vt .gap { color:#9ca3af; font-size:11px; margin:0 3px; }
.vt table.mk { border-collapse:collapse; margin-top:6px; }
.vt table.mk td, .vt table.mk th { height:auto; padding:1px 14px 1px 0; border:0; font-size:12.5px;
                                   text-transform:none; letter-spacing:0; background:none; }
.vt tr.sec td { height:auto; padding:16px 8px 6px; font-size:12px; font-weight:700; color:#6b7280;
                letter-spacing:.03em; text-transform:uppercase; border-bottom:1px solid #e6e8ec; }
.vt tr.grp td { height:30px; cursor:pointer; color:#31333f; font-size:14px; background:#f7f8fa; }
.vt tr.grp td b { font-weight:600; }
.vt tr.grp .arr { display:inline-block; width:14px; color:#6b7280; }
.vt tr.hid { display:none; }
.vt tr.note td { height:auto; padding:6px 8px; color:#6b7280; font-size:13.5px; white-space:normal; }
.vt .mono { font-family:ui-monospace,Menlo,monospace; font-size:13px; }
.vt .cal { display:inline-flex; gap:3px; vertical-align:-1px; margin-left:6px; }
.vt .cal i, .lg .cal i { display:inline-block; width:11px; height:11px; border-radius:2px; box-sizing:border-box; }
.vt .calw { font-size:12.5px; margin-left:5px; color:#6b7280; }
.lg { font-size:13.5px; color:#4b5563; margin:12px 0 2px; line-height:1.9; }
.lg .lgt { cursor:pointer; font-weight:600; color:#31333f; }
.lg .hid { display:none; }
.lg .row { display:flex; flex-wrap:wrap; gap:2px 18px; align-items:center; }
.lg .wks { display:inline-flex; gap:2px; vertical-align:middle; margin:0 3px; }
.lg .wks i { display:inline-block; width:10px; height:13px; border-radius:2px; }
.lg .t { color:#6b7280; font-weight:600; font-size:12px; text-transform:uppercase; letter-spacing:.03em;
         min-width:52px; }
.lg.lgs .t { font-size:11px; min-width:40px; }
.lg span.i { display:inline-flex; align-items:center; gap:6px; }
.lg .c { font-style:normal; display:inline-flex; align-items:center; justify-content:center; width:24px; height:19px;
         border-radius:4px; font-size:12px; font-weight:700; box-sizing:border-box; }
.lg .d { display:inline-block; width:11px; height:11px; border-radius:50%; box-sizing:border-box; }
.lg.lgs { margin:0 0 6px; padding:4px 8px; border:1px solid #e5e7eb; border-radius:8px; background:#f8fafc; font-size:12.5px; line-height:1.7; }
.lg.lgs .row { gap:2px 14px; }
.lg .cal { display:inline-flex; }
</style>
"""


def _e(s) -> str:
    return html.escape(str(s), quote=True)


def city_code(city: str) -> str:
    m = re.search(r"\(([A-Z]{2})\)", city or "")
    return m.group(1) if m else (city or "?")[:2].upper()


def city_name(city: str) -> str:
    return (city or "").split("(")[0].strip()


def _fill(bg, fg):
    return f"background:{bg};color:{fg};"


def _dashed(color):
    return f"background:#fff;border:1.5px dashed {color};color:{color};"


S_NOMARK = _fill("#e5e7eb", "#4b5563")
S_FOUND = _fill(RED, "#fff")
S_ONEDAY = _dashed(RED)
S_NAMED = _fill("#f3f4f6", "#6b7280")   # not confirmed: grey, neither yes nor no
S_NOVEL = _fill(BLUE, "#fff")
S_NOVEL1 = _dashed(BLUE)
S_BROAD = _fill("#e2e8f0", "#334155")
LIGHT_GREEN = "#4ade80"    # panel variant ± 1 change (as in the completeness graph)
S_NEAR = _fill("#bbf7d0", "#14532d")
S_NEAR1 = _dashed("#16a34a")


def _lab_html(label) -> str:
    """'0:24 (15)' with the bracket smaller and lighter: the score stands out.
    '3\non 2 samples' (specific co-occurrences, 2026-10-26): the second line
    small, under the number."""
    if "\n" in str(label):
        top, sub = str(label).split("\n", 1)
        return (f"{_e(top)}<span class='cu' style='display:block;font-size:10px;"
                f"line-height:1.1'>{_e(sub)}</span>")
    return re.sub(r" \((\d+)\)$", r"<span class='cu'>(\1)</span>", _e(label))


def _cell(label, style, tip, sel) -> str:
    return (f"<td class='cc{' sel' if sel else ''}'><span class='c' style='{style}' "
            f"data-tip='{_e(tip).replace(chr(10), '&#10;')}'>{_lab_html(label)}</span></td>")


def _empty(tip, sel):
    return _cell("–", "", tip, sel)


def _pl(n, word):
    if n == 1:
        return word
    if word.endswith("y") and word[-2:-1] not in "aeiou":
        return word[:-1] + "ies"           # city → cities, but day → days
    if word.endswith(("ch", "sh", "s", "x")):
        return word + "es"                 # stretch → stretches
    return word + "s"


# ── per-row pieces ─────────────────────────────────────────────────────────

# ── cells: one fixed colour per answer of the ★ check (2026-10-09) ─────────
# The check answers present / mixed / absent (process.cooc.check_verdicts);
# the cell shows that answer, the count says how many markers voted.
#                 in your panel                  not in your panel
#   present       green: fine                    red: missing from your panel
#   mixed         grey                           grey
#   absent        orange: in the panel, not in   pale: nothing to do
#                 the wastewater
# (Until 2026-10-09 a gradient by the share present, on two different scales
# for panel and found rows, so the same 2/5 had two colours.)
# Present in the sum, but clearly present in fewer than evidence.min_days
# samples on their own (2026-10-09): a light fill with a thin solid edge of
# the same hue (XFZ in Lugano: 2/2 from one sample, 24 Aug).
# (2026-10-20) The cell shows the check's answer only, in three colours, and
# its label counts every marker: "2✓ 1~ 1✗" (present · no vote · absent), so
# no marker drops out of view (the old "1/1" for XFG in Lugano hid 4214C, in
# between). Whether the lineage is in your panel is said once in the row
# ("in your panel · absent in 6 of 6 cities"), not by the cell's colour; the
# light shades are gone (their two meanings go into the hover in words).
#   S_YES   present                     green
#   S_NO    absent                      grey
#   S_OPEN  tie, or not called (fewer   white, dashed grey edge (orange is
#           than min_present present),  kept for one meaning only: a lineage
#           or nothing decided          of your panel no city calls present)
S_YES = _fill(GREEN, "#fff")
S_NO = _fill("#f3f4f6", "#4b5563") + "box-shadow:inset 0 0 0 1px #d1d5db;"
S_OPEN = "background:#fff;color:#374151;border:1.5px dashed #9ca3af;"
# seen by its single mutations, but no sample with specific co-occurrences
# (2026-10-26): light, outlined green, weaker than the filled green
S_SINGLE = "background:#f0fdf4;color:#15803d;box-shadow:inset 0 0 0 1.5px #86efac;"
MIXED_BG, PALE_BG, PALE_FG = "#b4bac3", "#f3f4f6", "#6b7280"
D_PALE = f"background:{PALE_BG};box-shadow:inset 0 0 0 1px #d1d5db;"   # a pale day square


def _state(d):
    """The check's answer for one cell: the result's own state, or (for
    results without one, e.g. the legend) the vote from its counts.
    "few" (2026-10-16): "mixed" with no marker absent — every measured marker
    present, but fewer than check.min_present measured: too little data, not
    markers that disagree."""
    st = d.get("state")
    n_mk, p, a, u = _vote_counts(d)
    if st not in ("present", "absent", "mixed"):
        if p + a == 0:
            return "not_covered"
        # the same majority vote as process.cooc.check_verdicts (2026-10-20)
        if p > a and p >= _min_present():
            st = "present"
        else:
            st = "absent" if a > p else "mixed"
    if st == "mixed" and a == 0 and 0 < p < _min_present():
        return "few"
    return st


def _clear_samples(d):
    """Samples where the lineage is clearly present on its own (the
    calendar's present squares); None for results without a calendar."""
    tl = d.get("timeline")
    if tl is None:
        return None
    return [x for x, mk in tl if mk == "present"]


def _few_clear(d):
    """Present in the sum, but clear in fewer than evidence.min_days samples."""
    c = _clear_samples(d)
    return c is not None and len(c) < _num()["ed"]


def _clear_note(d):
    """Hover words for a light cell: on which sample(s) it was clear."""
    if _state(d) != "present" or not _few_clear(d):
        return ""
    c = _clear_samples(d) or []
    when = (f"only {len(c)} {_pl(len(c), 'sample')} on its own ("
            + ", ".join(_short_date(x) for x in c) + ")") if c else "no sample on its own"
    return (f" — clearly present in {when}; the sum of the samples says present, the "
            "single samples were too thin, mixed or absent")


def _counts_label(d):
    """'2:1 (1)': markers present : absent, and in brackets those that
    couldn't answer (too few reads, between 1 and 5 %, or reads unlike the
    lineage) — like a score, nothing left out (2026-10-20)."""
    n_mk, p, a, u = _vote_counts(d)
    if n_mk == 0:
        return "–"
    return f"{p}:{a}" + (f" ({u})" if u else "")


def _thin(d):
    """A city whose samples in the chosen dates are mostly thin: fewer than
    check.thin_well_min well covered (None when the result has no coverage
    data)."""
    nw = d.get("n_well")
    return nw is not None and nw < int(_check_cfg_safe().get("thin_well_min", 2))


def _no_pairs(d):
    """pair counts looked for, none read (2026-10-27): no pair of its own
    mutations, or no reads at them — the co-occurrences can't judge this city"""
    pev = (d or {}).get("pairs") or {}
    return bool((d or {}).get("pairs_checked")) and not (pev.get("measured") or pev.get("positive"))


def _scale(d, found=False):
    """(cell style, label, dot colour, name colour, share present or None)
    for one city's check result. found: a lineage not in the panel.
    The cell (style, label) shows the answer only (2026-10-20); the dot and
    name colours of the tree are unchanged."""
    n_mk, p, a, u = _vote_counts(d)
    pev = d.get("pairs") or {}
    if pev.get("positive"):
        # specific co-occurrences (2026-10-26): how many stretches of genome
        # carried the lineage's own combinations, on how many samples
        # one short label for every cell with pair counts (2026-10-26): samples
        # carrying its own combinations on 2+ stretches / samples where pairs
        # were read. The stretches are in the hover.
        k, n = len(pev["positive"]), len(pev.get("measured") or pev["positive"])
        lab = f"{k}/{n}"
        thin = not pev.get("positive_well")
        sty = S_YES + _LOWQ_CELL if thin else S_YES
        col = RED if found else GREEN
        return (sty, lab, (("#fca5a5" if found else "#86efac") if thin else col),
                (RED if found else "#15803d"), None)
    if pev and pev.get("measured"):
        # pairs counted, no sample with 2 stretches (2026-10-26): one measure
        # in every cell. Seen by single mutations only -> light green with the
        # old count; otherwise 0 and on how many samples the pairs were read
        k = len(pev["measured"])
        lab = f"0/{k}"
        if d.get("state_markers") == "present":
            return (S_SINGLE, lab, ("#fca5a5" if found else "#86efac"),
                    (RED if found else "#15803d"), None)
        if d.get("state_markers") != "absent":
            # single mutations undecided (a tie, too few reads): no answer,
            # not "not seen" (XFG in Basel, Sep-Oct: 1:0 (1), dominant there)
            return S_OPEN, lab, GREY, (RED if found else "#6b7280"), None
        if not found:
            return S_NO, lab, AMBER, AMBER_T, 0.0
        return S_NO, lab, PALE_BG, RED, 0.0
    if n_mk == 0 or _no_pairs(d):
        # no pairs read (2026-10-27): grey "·", the single mutations are in
        # the hover and the details only, never counted
        return S_NOMARK, "·", GREY, "#6b7280", None
    lab = _counts_label(d)
    m = p + a
    if m == 0:
        return S_OPEN, lab, GREY, "#6b7280", None
    share, st = p / m, _state(d)
    weak = d.get("basis") == "all"          # no well-covered sample decided it
    if st == "present":
        col = RED if found else GREEN
        # seen in a city with fewer than check.thin_well_min well-covered
        # samples: striped, as a low-coverage square (2026-10-23, display only)
        sty = S_YES + _LOWQ_CELL if _thin(d) else S_YES
        if weak or _few_clear(d):
            return (sty, lab, ("#fca5a5" if found else "#86efac"),
                    (RED if found else "#15803d"), share)
        return sty, lab, col, (RED if found else "#15803d"), share
    if st == "absent" and not found:
        return S_NO, lab, ("#fcd9a3" if weak else AMBER), AMBER_T, share
    if st == "absent":
        return S_NO, lab, PALE_BG, RED, share
    if st == "few":
        return S_OPEN, lab, PALE_BG, (RED if found else "#6b7280"), share
    return S_OPEN, lab, MIXED_BG, (RED if found else "#4b5563"), share


def _basis_samples(d):
    """(samples the vote used, as [(date, mark)], 'weighted' / 'well' /
    'all'): every sample, weighted by coverage (2026-10-16); the well-covered
    ones for results saved before; all when there's no coverage data."""
    tl = [(x, m) for x, m in (d.get("timeline") or []) if m != "unknown"]
    if d.get("basis") == "weighted":
        return tl, "weighted"
    if d.get("basis") != "well":
        return tl, "all"
    try:
        from process.sample_qc import well_covered
    except Exception:
        return tl, "all"
    q = d.get("quality") or {}
    return [(x, m) for x, m in tl if well_covered(q.get(x))], "well"


def _cell_tip(v, city, d, extra=""):
    """'XFG · Basel — mixed (1 ✓ 1 ✗ of 2 ★) · 2 well-covered samples · 4214C
    50 % ✓ · 8350C 0 % ✗' (+ why it was checked)."""
    pev = d.get("pairs") or {}
    if _no_pairs(d):
        nk, sp, sa, su = _vote_counts(d)
        return (f"{v} · {city} — can't be checked: no co-occurrence can be read (no reads at "
                "two of its own mutations within 300 bases, or it has none)"
                + (f"\nIts single mutations: {sp} seen, {sa} not seen"
                   + (f", {su} couldn't answer" if su else "") + f" — of {nk}, not counted"
                   if nk else "") + extra)
    if pev.get("positive") or pev.get("measured"):
        # one line per point (2026-10-26; the tip keeps line breaks)
        nk, sp, sa, su = _vote_counts(d)
        # short (2026-12-01): the pairs themselves are in the details
        single = (f"markers: {sp} of {nk} seen" + (f", {su} without answer" if su else "")
                  ) if nk else "no marker of its own"
        n_read = len(pev.get("measured") or [])
        if pev.get("positive"):
            k = len(pev["positive"])
            lines = [f"{v} · {city} — counted on {k} of {n_read} {_pl(n_read, 'sample')}"]
            q = pev.get("positive_well") or []
            for dt in sorted(pev["positive"], reverse=True)[:4]:
                xs = pev["per_date"].get(dt, [])
                sh = sorted(100 * x[1] for x in xs)
                rng = (f"{sh[0]:.0f} %" if len(sh) == 1 or round(sh[0]) == round(sh[-1])
                       else f"{sh[0]:.0f}–{sh[-1]:.0f} %") if sh else ""
                lines.append(f"{_short_date(dt)}: {len(xs)} {_pl(len(xs), 'amplicon')}"
                             + (f" · {rng}" if rng else "") + ("" if dt in q else " · thin sample"))
            if k > 4:
                lines.append(f"+ {k - 4} more")
            if pev.get("seen"):
                lines.append(f"its co-occurrences in {len(pev['seen'])} of {n_read} {_pl(n_read, 'sample')}")
            lines.append(single + " · the pairs: details")
        elif pev.get("seen"):
            # pairs were seen, no sample counts (2026-12-01)
            s1, s2 = len(pev["seen"]), len(pev.get("seen_two") or [])
            lines = [f"{v} · {city} — its co-occurrences in {s1} of {n_read} {_pl(n_read, 'sample')} · on 2 "
                     f"amplicons in {s2} · counted 0", single]
        elif d.get("state_markers") == "present":
            lines = [f"{v} · {city} — single mutations only, not counted", single,
                     f"Its co-occurrences: none on 2 or more amplicons of one "
                     f"sample ({n_read} {_pl(n_read, 'sample')} read)"]
        elif d.get("state_markers") != "absent":
            lines = [f"{v} · {city} — undecided",
                     f"Its co-occurrences: none on 2 or more amplicons of one "
                     f"sample ({n_read} {_pl(n_read, 'sample')} read)", single]
        else:
            lines = [f"{v} · {city} — not seen",
                     f"Its co-occurrences: none on 2 or more amplicons of one "
                     f"sample ({n_read} {_pl(n_read, 'sample')} read)", single]
        return "\n".join(lines) + extra
    n_mk, p, a, u = _vote_counts(d)
    if n_mk == 0:
        return f"{v} · {city} — no mutation of its own"
    # plain words (2026-10-21): the old ✓ ✗ ? ★ symbols are gone from the page
    word = {"present": "seen", "absent": "not seen"}.get(_state(d), "undecided")
    counts = (f"{p} seen, {a} not seen" + (f", {u} couldn't answer" if u else "")
              + f", of {n_mk} own {_pl(n_mk, 'mutation')}")
    samples, basis = _basis_samples(d)
    base = (f"{len(samples)} {_pl(len(samples), 'sample')} weighted by coverage (each ≤ "
            f"{_cov_factor():g} × its median depth, ≤ {_cap_reads():,} reads)" if basis == "weighted"
            else f"{len(samples)} well-covered {_pl(len(samples), 'sample')}" if basis == "well"
            else "weak: no coverage data (all counted, ≤ "
                 f"{_cap_reads():,} reads each)")
    if _state(d) == "few":
        base += f" · only {p} seen, {_min_present()} needed"
    ms = " · ".join(f"{x['marker']}: {_answer_text(x)}" for x in (d.get("detail") or [])[:6])
    if len(d.get("detail") or []) > 6:
        ms += f" · +{len(d['detail']) - 6} more"
    # what the light shades said until 2026-10-20 is in words: "weak: no
    # coverage data" in base, and on how few samples it was clear
    if _state(d) == "present" and _thin(d):
        base += (f" · striped: {d.get('n_well')} of {d.get('n_samples')} samples well covered, "
                 "so this city alone is weak evidence")
    if d.get("own_missing"):
        own, n_o = ", ".join(d.get("own") or []), len(d.get("own") or [])
        base += (f" · {'the mutation' if n_o == 1 else 'the mutations'} new in {v} ({own}) "
                 f"not seen: the seen ones {d.get('parent') or 'its parent'} carries too")
    return (f"{v} · {city} — {word} ({counts}) · {base}" + _clear_note(d)
            + (f" · {ms}" if ms else "") + extra)


def _det_link(gid):
    return f"<span class='det' data-grp='{gid}'>details <span class='arr'>▸</span></span>"


# Outside links: the lineage's wastewater page and the co-occurrence view on
# the WASAP dashboard, and its markers in clinical sequences on CoV-Spectrum
# (which lineages carry them, alone or together).
#
# 2026-12-08: the two dashboard links replace the former
# genspectrum.org/swiss-wastewater/covid?... page. The variant view takes the
# city in `locations` and the lineage in `variant`, both spelled as here
# ("Zürich (ZH)", "ST.1"); the co-occurrence view takes the city in
# `locationName` and the positions in `positions`, separated by "|". The old
# link carried the lineage with a star ("ST.1*", it and everything below it);
# the dashboard shows the same with and without, so the star is gone.
_DASHBOARD = "https://dashboard.wasap.genspectrum.org/covid"
DASHBOARD_WW = _DASHBOARD + "/variant?locations={city}&variant={lineage}"
DASHBOARD_COOC = (_DASHBOARD + "/cooccurrence?locationName={city}&positionSource=manual"
                  "&positions={positions}&anchorPosition={anchor}")
_POS_RE = re.compile(r"^(\d+)")


def _date_param(dates):
    """'&date=2026-08-24--2026-11-15', the dates the page was run on
    (2026-12-08). Without it the dashboard opens its own 90 days, which is
    not the period the tree was built on."""
    d0, d1 = (dates or (None, None))[:2] if dates else (None, None)
    if not d0 or not d1:
        return ""
    return f"&date={str(d0)[:10]}--{str(d1)[:10]}"


def _ext(url, text, tip=""):
    t = f" data-tip='{_e(tip)}'" if tip else ""
    return (f"<a href='{_e(url)}' target='_blank' rel='noopener'{t} "
            f"style='color:#2563eb;text-decoration:none'>{_e(text)} ↗</a>")


def _ww_link(v, city, dates=None):
    return (DASHBOARD_WW.format(city=quote_plus(city), lineage=quote_plus(v))
            + _date_param(dates))


def _counted_pair(ds):
    """The co-occurrence behind a city's newest counted day: ([positions], date).

    process.cooc.pair_evidence keeps the best-read pair of every stretch of
    each counted day (`per_date`: [pair, share, reads, true]); of those the
    link takes the one without a common mutation first, then the most reads.
    (None, None) when the city counts nothing.
    """
    per_date = ((ds or {}).get("pairs") or {}).get("per_date") or {}
    if not per_date:
        return None, None
    d = max(per_date)
    best = max((x for x in (per_date.get(d) or []) if x and x[0]),
               key=lambda x: (x[3], x[2]), default=None)
    if not best:
        return None, None
    pos = sorted({int(m.group(1)) for m in
                  (_POS_RE.match(p) for p in str(best[0]).split("+")) if m})
    return (pos, d) if len(pos) > 1 else (None, None)


def _cooc_link(ds, city, dates=None):
    """' · co-occurrence ↗' on the dashboard, the positions of that pair."""
    pos, d = _counted_pair(ds)
    if not pos:
        return ""
    url = DASHBOARD_COOC.format(city=quote_plus(city),
                                positions=quote_plus("|".join(str(p) for p in pos)),
                                anchor=pos[0]) + _date_param(dates)
    return " · " + _ext(url, "co-occurrence",
                        f"its {' + '.join(str(p) for p in pos)} on the reads of "
                        f"{city_name(city)}, counted on {_short_date(d)}")


# ── the details' words (2026-10-20): numbers in plain words ──────────────
def _check_cfg_safe():
    try:
        from process.cooc import _check_cfg
        return _check_cfg()
    except Exception:
        from process.cooc import CHECK_DEFAULTS
        return dict(CHECK_DEFAULTS)


def _answer_text(x):
    """seen / not seen / couldn't answer, with the reason in numbers."""
    c = _check_cfg_safe()
    st, why, f = x.get("status"), x.get("why") or "", x.get("freq")
    pf, af = c["present_freq"] * 100, c["absent_freq"] * 100
    cov, ln = x.get("cov", 0) or 0, x.get("link_n", 0) or 0
    if st == "present":
        return (f"seen (≥ {pf:g} %), on its share alone: no neighbour in reach"
                if "share only" in why else f"seen (≥ {pf:g} %)")
    if st == "absent":
        return f"not seen (< {af:g} %)"
    if not cov:
        return "couldn't answer: no reads"
    if cov < c["min_cov"]:
        return f"couldn't answer: {cov:,} counted reads, needs {c['min_cov']}"
    if f is not None and f < c["present_freq"]:
        return f"couldn't answer: between {af:g} and {pf:g} %"
    if ln < c["min_link"]:
        return f"couldn't answer: only {ln} of its reads reach a neighbour, needs {c['min_link']}"
    link = x.get("link")
    return (f"couldn't answer: its reads look like the lineage nearby on "
            f"{100 * (link or 0):.0f} %, needs {c['link_min'] * 100:g} %")


_NB_CACHE: dict = {}


_CLIN_WORLD = "https://cov-spectrum.org/explore/World/AllSamples/Past6M/variants?nucMutations={muts}"
_CLIN_EUROPE = "https://cov-spectrum.org/explore/Europe/AllSamples/Past6M/variants?nucMutations={muts}"


def _clin_links(muts, what="its own mutations together"):
    """'… World ↗ · Europe ↗' on CoV-Spectrum (2026-10-27)"""
    q = quote_plus(",".join(muts))
    return (f"<span class='dim'>{_e(what)}, clinical:</span> "
            + _ext(_CLIN_WORLD.format(muts=q), "World", "clinical sequences carrying all of them, worldwide")
            + " · " + _ext(_CLIN_EUROPE.format(muts=q), "Europe", "the same, Europe only"))


def _sample_kind(d, day):
    """one sample's square, in the cells' words (2026-10-27)"""
    pev = (d or {}).get("pairs") or {}
    pos = {str(x)[:10] for x in pev.get("positive") or []}
    posw = {str(x)[:10] for x in pev.get("positive_well") or []}
    mark = dict((str(a)[:10], b) for a, b in ((d or {}).get("timeline") or [])).get(day)
    if day in pos:
        return "coocs" if day in posw else "co-occurrences, thin sample"
    if day in {str(x)[:10] for x in pev.get("seen") or []}:
        return "co-occurrences on one amplicon"
    if mark == "present":
        return "single mutations only"
    if mark == "absent":
        return "not seen"
    return "undecided" if mark in ("mixed", "thin") else "too few reads"


def _kind_style():
    """sample square styles (a function: _LOWQ is defined further down)"""
    return {"coocs": f"background:{GREEN}",
               "co-occurrences, thin sample": f"background:{GREEN};" + _LOWQ,
               "single mutations only": "background:#c0dd97",
               "co-occurrences on one amplicon": "background:#c0dd97",     # seen, not counted
               "not seen": D_PALE,
               "undecided": "background:#fff;box-shadow:inset 0 0 0 1px #9ca3af;border-radius:2px;"
                            "outline:1px dashed #9ca3af;outline-offset:-1px",
               "too few reads": "background:#fff;box-shadow:inset 0 0 0 1px #e5e7eb"}


def _week_block(v, per_city, cities, clin=None, parent=None):
    """The recap of a row (2026-12-01, reworked): one column per calendar
    week, oldest left, in three blocks that each name their number.

      wastewater  samples counted / samples read, all cities; the total at
                  the end. Counted = the samples the cells count (co-occurrences on 2
                  or more regions), so the cities' cells add up to this line
      clinical    share of sequences that are the lineage or below it, Europe
                  and World, as a percentage; a week under 20 sequences shows
                  the number of sequences and no share
      cities      one square per sample, and the city's own count at the end

    Until then the wastewater line counted every sample with any cooc
    ("7/11" next to cells that summed to 2), the clinical cells were green
    fractions, and two tables followed with other numbers again."""
    from datetime import date as _d, timedelta as _td
    days = sorted({str(a)[:10] for d in per_city.values() for a, _m in ((d or {}).get("timeline") or [])})
    if not days:
        return ""
    def mon(x):
        y = _d.fromisoformat(x)
        return (y - _td(days=y.weekday())).isoformat()
    weeks, w = [], _d.fromisoformat(mon(days[0]))
    while w.isoformat() <= mon(days[-1]):
        weeks.append(w.isoformat())
        w += _td(days=7)
    ncol = len(weeks) + 2
    head = "".join(f"<th>{_e(_short_date(x))}</th>" for x in weeks)
    sec = lambda t: (f"<tr><td colspan='{ncol}' class='dim' style='text-align:left;font-size:11px;"   # noqa: E731
                     f"padding:7px 0 1px'>{t}</td></tr>")
    rows = [sec("Wastewater · samples counted / samples read")]
    # wastewater, all cities: the same samples the cells count
    counted = {c: {str(x)[:10] for x in (((per_city.get(c) or {}).get("pairs") or {}).get("positive") or [])}
               for c in cities}
    cells, tk, tn = [], 0, 0
    for wk in weeks:
        n = k = 0
        for c in cities:
            for a, _m in ((per_city.get(c) or {}).get("timeline") or []):
                if mon(str(a)[:10]) == wk:
                    n += 1
                    k += str(a)[:10] in counted[c]
        tk, tn = tk + k, tn + n
        cells.append(f"<td style='{'' if k else 'color:#9ca3af'}' data-tip='week of {_short_date(wk)}: "
                     f"{k} of {n} samples counted, all cities'>{k}/{n}</td>" if n else "<td></td>")
    n_c = sum(1 for c in cities if (per_city.get(c) or {}).get("timeline"))
    rows.append(f"<tr><td class='rl'>all {n_c} cities</td>{''.join(cells)}"
                f"<td class='rr' style='color:#111827'><b>{tk}/{tn}</b></td></tr>")
    # clinical
    if clin:
        try:
            from process.clinical import family, lineage_weeks
            fam = family(v, parent or {})
        except Exception:
            fam = {v}
        crow = []
        for reg in ("Europe", "World"):
            lw = lineage_weeks((clin or {}).get(reg), fam, weeks)
            if lw is None:
                continue
            cells = []
            for i, wk in enumerate(weeks):
                k, n = lw[wk]
                late = i >= len(weeks) - 2
                tip = (f"week of {_short_date(wk)}: {k} of {n} clinical sequences ({reg}) are {v} or "
                       "below it" + (" · under 20 sequences: no share given" if n < 20 else "")
                       + (" · still filling in" if late else ""))
                if n < 20:
                    txt = f"<span style='color:#9ca3af'>– ({n} seq.)</span>"
                else:
                    pct = 100.0 * k / n
                    txt = (f"<span style='display:inline-block;height:6px;width:{min(24, round(pct * .8))}px;"
                           "background:#9ca3af;border-radius:2px;vertical-align:middle;margin-right:3px'>"
                           f"</span>{pct:.0f} %" if k else "<span style='color:#9ca3af'>0 %</span>")
                cells.append(f"<td data-tip='{_e(tip)}'>{txt}</td>")
            crow.append(f"<tr><td class='rl'>{reg}</td>{''.join(cells)}<td class='rr'></td></tr>")
        if crow:
            rows.append(sec(f"Clinical · share of sequences, {_e(v)} and below"))
            rows += crow
    # cities
    rows.append(sec("Each city · one square per sample"))
    for c in cities:
        d = per_city.get(c)
        if not d or not d.get("timeline"):
            continue
        cells = []
        for wk in weeks:
            sq = []
            for a, _m in d.get("timeline") or []:
                day = str(a)[:10]
                if mon(day) != wk:
                    continue
                kind = _sample_kind(d, day)
                word = {"coocs": "counted", "co-occurrences, thin sample": "counted, thin sample",
                        "co-occurrences on one amplicon": "co-occurrences on one amplicon, not counted",
                        "single mutations only": "single mutations only, not counted"}.get(kind, kind)
                tip = f"{city_name(c)}, {_short_date(day)}: {word}"
                sq.append(f"<i class='sq' style='{_kind_style().get(kind, '')}' data-tip='{_e(tip)}'></i>")
            cells.append(f"<td>{''.join(sq)}</td>")
        pev = d.get("pairs") or {}
        k, n = len(pev.get("positive") or []), len(pev.get("measured") or d.get("timeline"))
        note = (f" · co-occurrences in {len(pev['seen'])}, none counted" if not k and pev.get("seen") else "")
        rows.append(f"<tr class='sep0'><td class='rl'>{_e(city_name(c))}</td>{''.join(cells)}"
                    f"<td class='rr' data-tip='{d.get('n_well') or 0} of its samples well covered'>"
                    f"<b style='color:#111827'>{k}/{n}</b>{_e(note)}</td></tr>")
    ks = _kind_style()
    legend = ("<div class='dim' style='font-size:11px;margin-top:5px'>"
              f"<i class='sq' style='{ks['coocs']}'></i>counted "
              f"<i class='sq' style='{ks['co-occurrences, thin sample']}'></i>counted, thin sample "
              f"<i class='sq' style='{ks['single mutations only']}'></i>its co-occurrences or mutations seen, not counted "
              f"<i class='sq' style='{ks['not seen']}'></i>not seen "
              f"<i class='sq' style='{ks['undecided']}'></i>undecided · hover a square or a number</div>")
    # its own scroll box (2026-12-08): one column per week, so "All dates"
    # (about 36 weeks) made the table wider than the screen and dragged the
    # whole tree with it (.vtw scrolls). Here the weeks scroll on their own
    # and the tree keeps its width. The newest week is at the right end, so
    # the box opens scrolled to the end (data-wkt, the component's script).
    return (f"<div class='wkbox' data-wkt='1'><table class='wkt'><tr><th></th>{head}"
            f"<th></th></tr>{''.join(rows)}</table></div>" + legend)


def _detail_row(gid, v, per_city, cities, sel, n_cols, found=False, clin=None, parent=None,
                tables=True, dates=None):
    """The row's details: the recap (2026-12-01, _week_block): where and when
    the lineage is counted, next to the clinical sequences, then its absent
    mutations if any, and the way to its evidence (step 4). The two tables
    that followed (co-occurrences by amplicon, mutations by city) are gone from here:
    their numbers were of other kinds than the cells' and had to be guessed;
    step 4 shows them per sample. tables=False: drawn inside step 4, so the
    link to it is left out."""
    ds = per_city.get(sel) or {}
    own = [m for m in (next((d.get("own") for d in per_city.values() if d and d.get("own")), None)
                       or [x.get("marker") for x in ds.get("detail") or []]) if m]
    al = _absent_line(per_city)
    allc = (f"<div class='dim' style='font-size:12px;margin:6px 0;white-space:normal;max-width:900px'>"
            f"{_e(al)}</div>") if al else ""
    links = ("<div style='font-size:12.5px;margin-top:6px'>"
             + ("" if not tables else
                f"<span class='nm' data-assess='{_e(v)}' style='color:#1d4ed8;font-weight:400'>"
                f"Evidence for {_e(v)} ▸</span><span class='dim'> · </span>")
             + (_clin_links(own[:12]) + " · " if own else "")
             + _ext(_ww_link(v, sel, dates), f"wastewater, {city_name(sel)}",
                    "its mutations week by week on the dashboard, in the chosen dates")
             + _cooc_link(ds, sel, dates) + "</div>")
    body = _week_block(v, per_city, cities, clin, parent) + allc + links
    return f"<tr class='dt g-{gid} hid'><td colspan='{n_cols}'>{body}</td></tr>"


def _panel_cells(v, per_city, cities, sel):
    res = [d for d in per_city.values() if d]
    if res and all(_vote_counts(d)[0] == 0 for d in res):
        # no ★ marker: the same in every city, so said once (2026-10-20)
        return (f"<td class='nomk' colspan='{len(cities)}'>no mutation of its own — all are "
                "shared with other lineages in the panel</td>")
    out = []
    for c in cities:
        d = per_city.get(c)
        if not d:
            out.append(_empty(f"{city_name(c)}: no result", c == sel))
            continue
        style, label, _dot, _ink, share = _scale(d)
        out.append(_cell(label, style,
                         _cell_tip(v, city_name(c), d), c == sel))
    return "".join(out)


def _vote_counts(d):
    n_mk, n_meas, n_p = d.get("n_markers", 0), d.get("n_measured", 0), d.get("n_present", 0)
    n_meas = min(n_meas, n_mk)
    n_p = min(n_p, n_meas)
    return n_mk, n_p, n_meas - n_p, n_mk - n_meas


def _thr():
    """The check's marker thresholds, from the config (so the words follow it)."""
    try:
        from process.cooc import _check_cfg
        c = _check_cfg()
    except Exception:
        c = {"min_cov": 100, "present_freq": 0.05, "absent_freq": 0.01}
    return (int(c["min_cov"]), float(c["present_freq"]) * 100, float(c["absent_freq"]) * 100)


def _pct(x):
    return f"{x:g}"


def _num():
    """Every number shown in a text, from the config (2026-10-08): mc reads to
    measure a marker, pf / af present / absent % (check.*); er / es / ed the
    evidence day rule and days to confirm (evidence.*)."""
    mc, pf, af = _thr()
    try:
        from process.scanner import EVIDENCE_MIN_DAYS, EVIDENCE_MIN_READS, EVIDENCE_MIN_SHARE
    except Exception:
        EVIDENCE_MIN_READS, EVIDENCE_MIN_SHARE, EVIDENCE_MIN_DAYS = 20, 0.005, 2
    return {"mc": mc, "pf": _pct(pf), "af": _pct(af), "mp": _min_present(),
            "er": int(EVIDENCE_MIN_READS),
            "es": _pct(float(EVIDENCE_MIN_SHARE) * 100), "ed": int(EVIDENCE_MIN_DAYS)}


def _cov_factor():
    """A sample counts at most this × its median depth (check.cov_factor)."""
    try:
        from process.cooc import _check_cfg
        return float(_check_cfg().get("cov_factor", 10))
    except Exception:
        return 10.0


def _cap_reads():
    """Reads a sample counts at most per marker (check.cap_reads)."""
    try:
        from process.cooc import _check_cfg
        return int(_check_cfg().get("cap_reads", 1000))
    except Exception:
        return 1000


def _min_present():
    """Markers that must be present for "present" (check.min_present)."""
    try:
        from process.cooc import _check_cfg
        return int(_check_cfg().get("min_present", 2))
    except Exception:
        return 2


def _list_max(key, default):
    """lists.* caps from the config."""
    try:
        from utils.config import get_cooc_setting
        return int(get_cooc_setting(f"lists.{key}", default) or default)
    except Exception:
        return default


# ── the Evidence calendar (2026-10-02): one square per sampling day of the
#    chosen city, for every row ─────────────────────────────────────────────
def _day_marks(top, low=None):
    """mark -> (square style, meaning). top = colour of a present day, low =
    of an absent one: the same colours as the cells (orange for a panel
    variant, pale for a found lineage)."""
    n = _num()
    return {
        # lineages: the ★ check's vote on that day's reads
        # (process.variant_explorer.check_in_data)
        "present": (f"background:{top};", f"markers present (≥ {n['mp']} markers at ≥ "
                                          f"{n['pf']} % of ≥ {n['mc']} reads)"),
        "mixed": (f"background:{MIXED_BG};", "markers disagree"),
        "weak": (f"background:{MIXED_BG};", "markers disagree"),
        "thin": ("background:#fff;border:1.5px dotted #6b7280;",
                 "too few reads to tell from this sample alone (the cell adds up the "
                 "reads of all samples in the chosen dates)"),
        "absent": (f"background:{low};" if low else D_PALE, f"markers absent (< {n['af']} % of ≥ {n['mc']} reads)"),
        # novel combinations (scanner timeline)
        "day": (f"background:{top};", f"passes the evidence rule (≥ {n['er']} reads, ≥ {n['es']} % of the sample's reads)"),
        "seen": (f"background:{top}55;", "seen, below the evidence rule"),
        "gone": ("background:#d1d5db;", f"≥ {n['mc']} reads at its positions, not there"),
        "uncovered": ("background:#fff;border:1.5px dotted #6b7280;",
                      f"under {n['mc']} reads at its markers — too few reads to tell"),
        "unknown": ("background:#e5e7eb;", "no coverage data (re-run)"),
    }


def _cal_max():
    """Squares shown at most (check.calendar_samples): the newest ones."""
    try:
        from process.cooc import _check_cfg
        return int(_check_cfg().get("calendar_samples", 12))
    except Exception:
        return 12


# a low-coverage sample (process.sample_qc, 2026-10-13): its square keeps its
# colour, crossed by thin diagonal lines — counted, but it weighs little
_LOWQ = ("background-image:repeating-linear-gradient(135deg,rgba(255,255,255,.85) 0 1.5px,"
         "transparent 1.5px 3.5px);")
# the same stripes on a city cell, lighter so its count stays readable
_LOWQ_CELL = ("background-image:repeating-linear-gradient(135deg,rgba(255,255,255,.3) 0 2px,"
              "transparent 2px 6px);text-shadow:0 0 2px #14532d,0 0 1px #14532d;")
_LOWQ_EMPTY = ("background-image:repeating-linear-gradient(135deg,#9ca3af 0 1px,"
               "transparent 1px 3.5px);")


def _qual_bits(quality, d):
    """(extra square style, hover prefix) for one sample's coverage quality."""
    try:
        from process.sample_qc import quality_text, well_covered
    except Exception:
        return "", ""
    q = (quality or {}).get(d)
    ok = well_covered(q)
    if ok is None:
        return "", ""
    return ("" if ok else None), quality_text(q)


def _day_cal(tl, top, low=None, detail=None, quality=None):
    """One square per sample in the chosen dates, oldest left, newest right;
    the newest check.calendar_samples when there are more (the text after
    the squares counts all of them).
    A sample with too few reads is a dotted square."""
    tl = [(d, m) for d, m in (tl or []) if m != "unknown"]
    if not tl:
        return ""
    n = _cal_max()
    last = tl[-n:]          # the text after the squares counts all samples
    mk = _day_marks(top, low)
    detail = detail or {}
    sq = []
    for d, m in last:
        style, meaning = mk.get(m, mk["unknown"])
        extra, qtxt = _qual_bits(quality, d)
        if extra is None:              # low coverage: stripes over its colour
            extra = _LOWQ_EMPTY if m in ("thin", "uncovered") else _LOWQ
            qtxt += (" — the sample is there, but each part of the genome comes from "
                     "few virus molecules, so its shares are snapshots, not the city's mix")
        tip = (_short_date(d) + ": " + (qtxt + " · " if qtxt else "") + meaning
               + (" — " + detail[d] if detail.get(d) else ""))
        sq.append(f"<i style='{style}{extra}' data-tip='{_e(tip)}'></i>")
    sq = "".join(sq)
    pad = "".join("<i style='background:transparent'></i>" for _ in range(n - len(last)))
    return f"<span class='cal' style='margin-left:0;margin-right:8px'>{pad}{sq}</span>"


def _cal_phrase(tl, word="present"):
    """'present on 4 of 9 covered days · in the latest sample' — what the
    calendar says, in a few words."""
    if not tl:
        return ""
    on = {"present", "day"}
    cov = [(d, m) for d, m in tl if m != "unknown"]
    hits = [d for d, m in cov if m in on]
    if not cov or all(m in ("uncovered", "thin") for _d, m in cov):
        return f"too few reads in all {len(cov)} {_pl(len(cov), 'sample')}"
    if not hits:
        mid = sum(1 for _d, m in cov if m in ("mixed", "weak", "seen"))
        thin = sum(1 for _d, m in cov if m in ("thin", "uncovered"))
        if not mid and not thin:
            return f"absent all {len(cov)} {_pl(len(cov), 'sample')}"
        if word != "present":
            return f"weak {mid} of {len(cov)} {_pl(len(cov), 'sample')}, never {word}"
        ab = len(cov) - mid - thin
        parts = ([f"{ab} absent"] if ab else []) + ([f"{mid} mixed"] if mid else []) \
            + ([f"{thin} too few reads"] if thin else [])
        return f"never present in {len(cov)} {_pl(len(cov), 'sample')}: " + " · ".join(parts)
    after = sum(1 for d, _m in cov if d > hits[-1])
    tail = "in the latest sample" if not after else f"last {_short_date(hits[-1])}"
    return f"{word} {len(hits)} of {len(cov)} {_pl(len(cov), 'sample')} · {tail}"


def _panel_warn(per_city, in_panel):
    """'in your panel · present in none of 6 cities: absent in 4, not called
    in 2 · ' for a lineage of the panel that no city calls present — the same
    whichever city is selected (2026-10-20: the warning the orange cells
    gave, now said once, with the counts)."""
    if not in_panel:
        return ""
    res = [x for x in per_city.values() if x and _vote_counts(x)[0] and not _no_pairs(x)]
    if not res or any(_state(x) == "present" for x in res):
        return ""
    n_abs = sum(1 for x in res if _state(x) == "absent")
    rest = len(res) - n_abs
    parts = ([f"absent in {n_abs}"] if n_abs else []) + ([f"not called in {rest}"] if rest else [])
    return (f"<b style='color:{AMBER_T}'>in your panel</b> · present in none of {len(res)} "
            f"{_pl(len(res), 'city')}: {', '.join(parts)} · ")


# ── the overview column (2026-10-20): the whole lineage over all cities, in
#    plain words, the same whichever city is selected. The per-city words are
#    in the details. Returns (html, tip, dot colour, name colour, dot kind). ──
def _ovb(text, style="color:#4b5563;"):
    return f"<span class='ovb' style='{style}'>{text}</span>"


def _city_seen(d):
    """process.national.city_seen, with the cell's own vote for results that
    carry counts but no state (2026-10-26)."""
    pev = (d or {}).get("pairs") or {}
    if pev.get("measured") or pev.get("positive"):
        return bool(pev.get("positive"))
    if _no_pairs(d):
        return False
    return _state(d or {}) == "present"


def _more_cities(shares, skip, n=2, floor=0.01):
    """' · GE 4 % · BS 2 %': the next cities over `floor`, after the best one
    (2026-11-05: one city hid that a lineage is in several)."""
    rest = sorted(((c, x) for c, x in (shares or {}).items() if c != skip and x >= floor),
                  key=lambda kv: -kv[1])[:n]
    return "".join(f" · {city_code(c)} {_pct_s(x)}" for c, x in rest)


def _share_line(trial, stats):
    """(html, tip) for a lineage's share in the deconvolution, or ("", "")."""
    if not trial:
        return "", ""
    best = max(trial.values())
    bc = max(trial, key=trial.get)
    html = ("<span class='shr'>under 1 % in every city</span>" if best < 0.01
            else f"<span class='shr'>{city_code(bc)} {_pct_s(best)} over 2 weeks"
                 f"{_e(_trend((stats or {}).get(bc)))}{_e(_more_cities(trial, bc))}</span>")
    return html, (_size_tip(trial, stats)
                  + "\na lineage's share = it and its descendants not in the panel; "
                  "it drops when a child is added")


def _panel_overview(per_city, cities, wk=None, trial=None, stats=None):
    res = [per_city[c] for c in cities if per_city.get(c)]
    if not res:
        return (_ovb("<b>In panel</b> · no result"), "", GREY, "#6b7280", "dashed")
    shr, shr_tip = _share_line(trial, stats)
    # these three can't judge the lineage; the share is still shown, so a
    # number and "can't be checked" are read together (2026-11-04: KP.3 held
    # 9 % in Zürich with 0 ★ markers, and the page showed no number at all)
    if all(_vote_counts(x)[0] == 0 for x in res):
        return (_ovb("<b>In panel</b> · can't be checked" + shr, "color:#6b7280;"),
                "no mutation of its own: all its mutations are shared with other lineages in "
                "the panel, so its share in the deconvolution can't be checked here" + shr_tip,
                GREY, "#6b7280", "filled")
    if all(_no_pairs(x) for x in res):
        return (_ovb("<b>In panel</b> · can't be checked" + shr, "color:#6b7280;"),
                "no co-occurrence can be read in any city (no reads at two of its own mutations "
                "within 300 bases, or it has none): its single mutations alone are not counted" + shr_tip,
                GREY, "#6b7280", "filled")
    if _panel_warn(per_city, True):
        return (_ovb("<b>In panel</b> · not seen in any city" + shr,
                     f"background:#fffbeb;color:{AMBER_T};"),
                _panel_warn(per_city, True).replace("<b style='color:" + AMBER_T + "'>", "")
                .replace("</b>", "").rstrip(" ·") + shr_tip,
                AMBER, AMBER_T, "filled")
    meas = [c for c in cities if per_city.get(c) and _vote_counts(per_city[c])[0]
            and not _no_pairs(per_city[c])]
    seen = [c for c in meas if _city_seen(per_city[c])]
    # a city seen only on thin samples says so (2026-10-26)
    def _tag(c):
        pev = per_city[c].get("pairs") or {}
        return city_code(c) + (" thin" if pev.get("positive") and not pev.get("positive_well")
                               else "")
    where = f" ({', '.join(_tag(c) for c in seen)})" if 0 < len(seen) <= 3 else ""
    # not confirmed in the newest weeks (2026-10-27): information only
    note, tip = "", ""
    try:
        from process.national import row_status
        rs = row_status(wk)
    except Exception:
        rs = None
    if rs and wk["weeks"][-1]["status"] == "confirmed":
        note = " · confirmed"
    elif not rs:
        # no weeks (old results): the chosen dates' grade, all cities
        try:
            from process.national import grade
            g = grade({c: per_city[c] for c in meas}) or {}
        except Exception:
            g = {}
        note = " · confirmed" if g.get("confirmed") else " · not confirmed"
    if rs and wk["weeks"][-1]["status"] != "confirmed":
        note = (f" · not confirmed since {_short_date(rs['last_confirmed'])}"
                if rs.get("last_confirmed") else " · not confirmed")
        tip = (f"not confirmed in the 4 weeks to {_short_date(wk['weeks'][-1]['end'])}"
               + (f" (last confirmed {_short_date(rs['last_confirmed'])})" if rs.get("last_confirmed") else "")
               + " · information only")
    where_all = ", ".join(_tag(c) for c in seen)
    tip = (f"In panel: seen in {len(seen)} of {len(meas)} cities"
           + (f" ({where_all})" if where_all else "") + ("\n" + tip if tip else ""))
    # its share in the trial deconvolution (2026-11-03): "under 1 % in every
    # city" for a lineage that is there but tiny; a parent's share is itself
    # and its descendants not in the panel
    tip += shr_tip
    # "seen in k of n (GR thin)" + confirmed or not (2026-10-28): the same
    # kind of answer as a found row's, so "In panel" doesn't read as a verdict.
    # Two lines (2026-11-10): the cities and "not confirmed" on the second, so
    # the column never cuts them off ("seen in 3 of 6 (GR thin, GE, ZH) · not
    # confirmed" did), and a lineage seen but not confirmed gets an open dot
    # and a grey name -- green was reading as a yes for NB.1.8.1.
    confirmed = note.strip(" ·") == "confirmed"
    second = " · ".join(x for x in (where.strip(" ()"), note.strip(" ·")) if x)
    line2 = (f"<span class='ovn{'' if confirmed else ' nc'}'>{second}</span>" if second else "")
    dot, name_col, kind = ((GREEN, "#15803d", "filled") if seen and confirmed else
                           (GREEN, "#374151", "ring") if seen else
                           ("#d1d5db", "#6b7280", "filled"))
    return (_ovw(_ovb(f"<b style='color:#1f2328'>In panel</b> · seen in {len(seen)} of "
                      f"{len(meas)}{line2}{shr}"), _weeks_strip(wk)),
            tip, dot, name_col, kind)


def _absent_line(chk):
    """The same line for every row (2026-10-27): its mutations on the samples
    that counted, all cities together (process.national.grade):
    'its mutations on its 13 counted samples: 2 measured, 0 absent'. A
    lineage carries all its mutations; several absent on its own samples
    means the reads are probably a close relative (PJ.2.1, Sep-Oct: 4 of 19,
    all inherited from PJ.2)."""
    try:
        from process.national import grade
        g = grade({c: d for c, d in (chk or {}).items() if d})
    except Exception:
        g = None
    if not g or not g.get("n_measured"):
        return ""
    n = g.get("n_counted")
    # "counted", not "with co-occurrences" (2026-12-08): a city can have
    # co-occurrences on every sample and count none of them, and the cell
    # above says so ("co-occurrences in 7, none counted")
    where = (f"on its {n} counted {_pl(n, 'sample')}" if n
             else "on all samples (none counted)")
    miss, inh = g.get("missing") or [], g.get("missing_inherited") or []
    par = next(((d or {}).get("parent") for d in (chk or {}).values() if (d or {}).get("parent")), "")
    txt = f"its mutations {where}, all cities together: {g['n_measured']} measured, {len(miss)} absent"
    if miss:
        txt += (": " + ", ".join(miss[:8]) + (" …" if len(miss) > 8 else "")
                + (f" (all inherited from {par})" if inh and len(inh) == len(miss) and par else ""))
    return txt + f" (absent = under {(_check_cfg_safe() or {}).get('absent_freq', 0.01) * 100:g} % of the reads)"


def _cell_word(d):
    """A city's cell in words (2026-10-27), as the legend names the colours."""
    d = d or {}
    pev = d.get("pairs") or {}
    if pev.get("positive"):
        return "co-occurrences" if pev.get("positive_well") else "co-occurrences on thin samples"
    if _no_pairs(d):
        return "no co-occurrences read"
    sm = d.get("state_markers") or d.get("state") or (_state(d) if d else None)
    if d.get("own_missing"):
        return f"only {d.get('parent') or 'its parent'}'s mutations"
    if pev.get("seen"):
        return (f"co-occurrences in {len(pev['seen'])} of {len(pev.get('measured') or pev['seen'])} samples, "
                "none counted")
    if pev.get("measured") and sm == "present":
        return "single mutations only"
    if sm == "absent":
        return "not seen"
    return "undecided" if pev.get("measured") or sm in ("mixed", "present") else "too few reads"


def _finding_status(v, f, cities, has_children=False):
    """'new' / 'covered' / 'named' / 'folded' / 'suggested' for a lineage the
    reads suggested (a lineage search find), and the reason for folded / suggested
    (2026-10-27).

    new        its own co-occurrences in at least one city (the cell's rule,
               process.national.city_seen): Watch, or Add to panel
    folded     no co-occurrences of its own anywhere — or co-occurrences on a single sample with
               half or more of its measured mutations clearly missing pooled
               (BA.3.2 Genève July 32 of 32, XFW.1.1.1 7 of 9): listed in one
               closed line under the tree, with the reason
    suggested  the same, but other rows hang below it in the tree: stays in
               place, grey, so no branch loses its children
    Until 2026-10-27 "new" followed + Add (the marker vote) and the rest was
    "possible" or, when its own mutations were not seen wherever the reads
    suggested it, "folded"."""
    st = f.get("status")
    if st == "family":
        return "covered", ""
    if st == "named":
        return "named", ""
    pc = f.get("per_city") or {}
    chk = {c: (pc.get(c) or {}).get("check") for c in cities if (pc.get(c) or {}).get("check")}
    if chk and all(_no_pairs(x) for x in chk.values()):
        return (("suggested" if has_children else "folded"),
                "can't be checked: no co-occurrence can be read")
    seen = [c for c in cities if _city_seen(chk.get(c) or {})]
    n_pos = sum(len(((chk.get(c) or {}).get("pairs") or {}).get("positive") or []) for c in seen)
    if seen:
        g = None
        try:
            from process.national import grade
            g = grade(chk)
        except Exception:
            g = None
        g = g or {}
        miss, n_meas = len(g.get("missing") or []), int(g.get("n_measured") or 0)
        # half or more (2026-10-27; was "more than half": XFG.6.3.3, 2 of 4, on
        # the same Zürich sample that folded its child SW.2.1, 4 of 5)
        if n_pos == 1 and n_meas and 2 * miss >= n_meas:
            why = (f"co-occurrences on 1 sample in {city_code(seen[0])} · {miss} of {n_meas} "
                   "mutations absent")
            return ("suggested" if has_children else "folded"), why
        return "new", ""
    sugg = {c: int((pc.get(c) or {}).get("days") or 0) for c in cities
            if not (pc.get(c) or {}).get("xcheck") and int((pc.get(c) or {}).get("days") or 0) > 0}
    top = max(sugg, key=sugg.get) if sugg else None
    parts = []
    if top:
        n = sugg[top]
        parts.append((f"found {n}× in {city_code(top)}" if n > 1
                      else f"found on 1 sample in {city_code(top)}")
                     + f" · {_cell_word(chk.get(top))}{' there' if _cell_word(chk.get(top)) == 'not seen' else ''}")
    # one more city that isn't a plain "not seen", if any
    other = [c for c in cities if c != top and c in chk
             and _cell_word(chk[c]) not in ("not seen", "too few reads")]
    if other:
        parts.append(f"{_cell_word(chk[other[0]])} in {city_code(other[0])}")
    if not parts:
        parts.append("its own mutations not seen anywhere" if chk else "no check result")
    return ("suggested" if has_children else "folded"), " · ".join(parts)


def _short_reason(f, cities):
    """What keeps a found lineage from + Add, in a few words (2026-10-27), the
    first that applies: thin samples only, 1 city, 1 week, then the weeks in
    a row (mutations absent / not clear on its samples only when
    check.confirm_use_missing / confirm_use_pooled are on; off since
    2026-10-27)."""
    pc = f.get("per_city") or {}
    chk = {c: (pc.get(c) or {}).get("check") for c in cities if (pc.get(c) or {}).get("check")}
    g = None
    # the newest 4-week window (2026-10-27): the status is about the last
    # weeks, not the whole chosen range
    wks = (f.get("weekly") or {}).get("weeks") or []
    if wks and wks[-1].get("grade"):
        g = wks[-1]["grade"]
    if g is None:
        try:
            from process.national import grade
            g = grade(chk) if chk else None
        except Exception:
            g = None
    g = g or f.get("grade") or {}
    c = _check_cfg_safe() or {}
    if g and c.get("confirm_use_missing", False) and not g.get("ok_missing", True):
        # its mutations on the samples with its co-occurrences, all cities together;
        # absent = under check.absent_freq (1 %) (2026-10-27)
        on = (f" on its {g['n_counted']} {_pl(g['n_counted'], 'sample')}" if g.get("n_counted")
              else " (all samples)")
        return f"{len(g.get('missing') or [])} of {g.get('n_measured', 0)} mutations absent{on}"
    well, thin = g.get("cities") or [], g.get("cities_thin") or []
    if not well and thin:
        return "thin samples only"
    if len(well) < c.get("confirm_min_cities", 2):
        return "1 city" if well else "not seen"
    if g and g.get("weeks", 0) < c.get("confirm_min_weeks", 2):
        return "1 week" if g.get("weeks") else "no well-covered week"
    if g and c.get("confirm_use_pooled", False) and not g.get("pooled_seen", True):
        return ("not clear on its samples" if g.get("n_counted")
                else "not clear with cities pooled")
    wk = f.get("weekly")
    if not wk:
        return "re-run for weeks"
    return f"{wk.get('in_a_row', 0)} of {wk.get('need', 3)} weeks"


def _short_hover(f, cities, rs, wk, why):
    """Three short lines for a found row's hover (2026-10-27): the status and
    its weeks, where it was seen in the chosen dates, and absent mutations
    if any; everything else is in the details."""
    weeks = (wk or {}).get("weeks") or []
    conf = [w["end"] for w in weeks if w["status"] == "confirmed"]
    cal = bool((wk or {}).get("calendar"))
    seen_last = _short_date(rs["last_found"]) if rs and rs.get("last_found") else "–"
    if cal and rs and rs["kind"] == "add":
        l1 = f"Add to panel: confirmed, seen {rs['in_a_row']} weeks in a row"
    elif cal and rs and rs["kind"] == "fading":
        l1 = (f"Fading: last seen {seen_last}, not in the last 2 weeks. Clinical shares: "
              "in the details.")
    elif cal and rs and rs["kind"] == "earlier":
        l1 = f"Earlier only: last seen {seen_last}, not in the last {wk.get('span', 4)} weeks"
    elif cal and rs and weeks and weeks[-1]["status"] == "confirmed":
        l1 = f"Watch: confirmed, seen {rs['in_a_row']} of the {rs['need']} weeks in a row needed"
    elif cal:
        l1 = (f"Watch: not confirmed on the {wk.get('span', 4)} weeks to "
              f"{_short_date(weeks[-1]['end'])} · {_short_reason(f, cities)}"
              if weeks else f"Watch: {_short_reason(f, cities)}")
    elif rs and rs["kind"] == "add":
        last = [_short_date(e) for e in conf[-rs["in_a_row"]:]]
        l1 = f"Add to panel: confirmed {rs['in_a_row']} weeks in a row ({', '.join(last)})"
    elif rs and rs["kind"] == "fading":
        # 2026-11-03: RV.2.1.1 read "Fading" here while it was 16 % of Europe's
        # clinical sequences and rising. "Fading" is about the co-occurrences in these
        # cities, not about the lineage everywhere.
        l1 = (f"Fading: last confirmed {_short_date(rs['last_confirmed'])}; no co-occurrence "
              "of its own on a well-covered sample since. Clinical shares: in the details.")
    elif rs and rs["kind"] == "earlier":
        l1 = (f"Earlier only: last seen {_short_date(rs['last_found'])}, never confirmed"
              if rs.get("last_found") else "Earlier only: never confirmed")
    elif rs and weeks and weeks[-1]["status"] == "confirmed":
        last = [_short_date(e) for e in conf[-rs["in_a_row"]:]]
        l1 = (f"Watch: confirmed {rs['in_a_row']} of the {rs['need']} weeks needed "
              f"({', '.join(last)})")
    else:
        l1 = (f"Watch: not confirmed in the 4 weeks to {_short_date(weeks[-1]['end'])} · "
              f"{_short_reason(f, cities)}" if weeks else f"Watch: {_short_reason(f, cities)}")
    lines = [l1, f"in the chosen dates: {why}" if why else ""]
    pc = f.get("per_city") or {}
    chk = {c: (pc.get(c) or {}).get("check") for c in cities if (pc.get(c) or {}).get("check")}
    try:
        from process.national import grade
        g = grade(chk) if chk else None
    except Exception:
        g = None
    miss = (g or {}).get("missing") or []
    if miss:
        lines.append(f"{len(miss)} of its {g.get('n_measured', 0)} mutations absent on its "
                     f"samples: {', '.join(miss[:4])}{' …' if len(miss) > 4 else ''} → details")
    return "\n".join(x for x in lines if x)


def _ovw(label, strip):
    """status left, weeks squares right-aligned in the overview cell, so the
    squares line up like a column (2026-10-27)"""
    return f"<span class='ovw'>{label}{strip}</span>" if strip else label


def _calendar_strip(wk, keep=12):
    """One small bar per calendar week, all cities, newest right (2026-12-01,
    process.national.weekly): what was seen that week, not a verdict. The
    height is the number of cities that counted a well-covered sample (the
    full height = every city), so an arrival reads as a rising shape and
    scattered single samples as low stubs. The colours are the sample
    squares' own (_kind_style): solid = co-occurrences, striped = co-occurrences on thin
    samples only, light = single mutations only; a low outline = not seen, a
    faint one = a week left out (no sample, or the newest with under half of
    the cities delivered). A line under the weeks the status is computed
    from. More than `keep` weeks: '⋯' first. Numbers are in the hover."""
    weeks = wk.get("weeks") or []
    old, shown = (weeks[:-keep], weeks[-keep:]) if len(weeks) > keep else ([], weeks)
    ks = _kind_style()
    total = max(1, int(wk.get("n_cities") or 0), max((len(w.get("seen") or []) for w in weeks),
                                                     default=1))
    out = []
    if old:
        n_seen = sum(1 for w in old if w.get("seen"))
        out.append(f"<span class='wkm' data-tip='{len(old)} older {_pl(len(old), 'week')}: co-occurrences in "
                   f"{n_seen}'>⋯</span>")
    counted = [i for i, w in enumerate(shown) if not w.get("left_out")]
    used = counted[-int(wk.get("span", 4)):]
    lo, hi = (used[0], used[-1]) if used else (len(shown), -1)
    for i, w in enumerate(shown):
        n = len(w.get("seen") or [])
        codes = lambda cs: ", ".join(city_code(c) for c in cs)          # noqa: E731
        if n:
            kind, what, h = "coocs", f"co-occurrences in {n} of {total} cities ({codes(w['seen'])})", \
                6 + round(16 * n / total)
        elif w.get("thin"):
            kind, what, h = "co-occurrences, thin sample", f"co-occurrences on thin samples only ({codes(w['thin'])})", 6
        elif w.get("single"):
            kind, what, h = "single mutations only", f"single mutations only ({codes(w['single'])})", 6
        else:
            kind, what, h = "not seen", "not seen", 3
        st = ks[kind]
        if w.get("left_out") and not n:
            st, h, what = ks["too few reads"], 3, ("no sample" if not w.get("n_samples") else
                                                   what + " · not all cities delivered, not counted")
        tip = (f"{_short_date(w['start'])} – {_short_date(w['end'])}: {what}"
               + (f" · {w.get('n_pos', 0)} of {w.get('n_samples', 0)} samples counted"
                  if w.get("n_samples") else ""))
        if i == lo:
            out.append("<span style='display:inline-flex;gap:2px;align-items:flex-end;"
                       "padding-bottom:2px;margin-bottom:-3.5px;border-bottom:1.5px solid #6b7280'>")
        out.append(f"<i style='{st};height:{h}px' data-tip='{_e(tip)}'></i>")
        if i == hi:
            out.append("</span>")
    return f"<span class='wks' style='align-items:flex-end;height:22px'>{''.join(out)}</span>"


def _weeks_strip(wk, keep=12):
    """The weekly grades as small squares, newest right (2026-10-27): each =
    the 4 weeks up to that Sunday; solid confirmed, light found, empty not
    found. More than `keep` weeks: '⋯' first, its hover sums up the older."""
    weeks = (wk or {}).get("weeks") or []
    if len(weeks) < 2:
        return ""
    if (wk or {}).get("calendar"):
        return _calendar_strip(wk, keep)
    sty = {"confirmed": f"background:{GREEN}", "watch": "background:#c0dd97",
           "none": "background:#fff;box-shadow:inset 0 0 0 1px #d1d5db"}
    word = {"confirmed": "confirmed", "watch": "found, not confirmed", "none": "not found"}
    days = (_check_cfg_safe() or {}).get("add_days", 28)
    old, shown = weeks[:-keep] if len(weeks) > keep else [], weeks[-keep:]
    out = []
    if old:
        oc = [w for w in old if w["status"] == "confirmed"]
        tip = (f"{len(old)} older {_pl(len(old), 'week')}: {len(oc)} confirmed"
               + (f", last confirmed {_short_date(oc[-1]['end'])}" if oc else ""))
        out.append(f"<span class='wkm' data-tip='{_e(tip)}'>⋯</span>")
    for w in shown:
        g = w.get("grade") or {}
        where = ", ".join(city_code(c) for c in g.get("cities") or [])
        tip = (f"{days} days to {_short_date(w['end'])}: {word.get(w['status'], '')}"
               + (f" · seen in {where}" if where else ""))
        out.append(f"<i style='{sty.get(w['status'], '')}' data-tip='{_e(tip)}'></i>")
    return f"<span class='wks'>{''.join(out)}</span>"


def _frames_note(findings, panel_weekly, dates):
    """'cells: chosen dates … · status: last weeks, up to …' (2026-10-27)"""
    if not dates:
        return ""
    ends = [w["end"] for wk in list((panel_weekly or {}).values())
            + [f.get("weekly") for f in (findings or {}).values()] if wk
            for w in (wk.get("weeks") or [])[-1:]]
    last = max(ends) if ends else None
    return (f"<div class='dim' style='font-size:12.5px;margin:4px 0 2px'>cells: the chosen dates, "
            f"{_e(_short_date(dates[0]))} – {_e(_short_date(dates[1]))} · status: the last weeks"
            + (f", up to {_e(_short_date(last))}" if last else "")
            + (" (each bar: one calendar week, all cities; the line marks the weeks the "
               "status uses)</div>"
               if any((wk or {}).get("calendar") for wk in list((panel_weekly or {}).values())
                      + [f.get("weekly") for f in (findings or {}).values()])
               else " (each square: the 4 weeks up to a Sunday)</div>"))


def _add_note(findings):
    """One line above the table when the dates are too short to judge + Add
    (2026-10-27), instead of the same words on every row."""
    wks = [f.get("weekly") for f in (findings or {}).values()
           if f.get("status") not in ("named", "family") and f.get("weekly")]
    if not wks or not any(w.get("short") for w in wks):
        return ""
    c = _check_cfg_safe() or {}
    need, days = int(c.get("add_weeks", 3)), int(c.get("add_days", 28))
    if any(w.get("calendar") for w in wks):
        span = max(int(w.get("span", 4)) for w in wks)
        fit = max(sum(1 for x in (w.get("weeks") or []) if not x.get("left_out")) for w in wks)
        return (f"<div class='dim' style='font-size:12.5px;margin:4px 0 6px'>Found lineages · the "
                f"status needs {span} weeks with samples: these dates have {fit}</div>")
    fit = max(len(w.get("weeks") or []) for w in wks)
    return (f"<div class='dim' style='font-size:12.5px;margin:4px 0 6px'>Found lineages · + Add needs "
            f"{need} weeks in a row confirmed: these dates allow {fit} "
            f"{_pl(fit, 'week')}, choose {days + 7 * (need - 1)} days or more to judge</div>")


def _new_grade(f, cities):
    """(confirmed, reason, hover) for a "New" row, from all cities pooled
    (process.national.grade). Confirmed: >= 2 well-covered cities AND >= 2
    weeks (2026-10-27; the pooled and absent checks are switches, off);
    otherwise early, with the first condition it misses. Absent mutations
    are always named in the hover."""
    pc = f.get("per_city") or {}
    chk = {c: (pc.get(c) or {}).get("check") for c in cities if (pc.get(c) or {}).get("check")}
    g = None
    if chk:                     # recomputed: a grade saved before 26 Oct used the old rule
        try:
            from process.national import grade
            g = grade(chk)
        except Exception:
            g = None
    if g is None:
        g = f.get("grade")
    seen = [c for c in cities if _city_seen(chk.get(c) or {})]
    if not g:
        codes = ", ".join(city_code(c) for c in seen)
        return False, (f"seen in {codes}" if seen else "seen"), "no pooled answer (no samples)"
    if g and "cities_thin" not in g:                 # a grade saved before 26 Oct
        g = dict(g, cities_thin=[c for c in seen if _thin(chk.get(c) or {})])
        g["cities"] = [c for c in seen if c not in g["cities_thin"]]
    c = _check_cfg_safe()
    well, thin = [x for x in seen if x in g["cities"]], [x for x in seen if x in g["cities_thin"]]
    n_c, wk = len(well), f"{g['weeks']} of {g['n_weeks']} {_pl(g['n_weeks'], 'week')}"
    codes = ", ".join(city_code(x) for x in well)
    thin_txt = (f" (+ {', '.join(city_code(x) for x in thin)} thin)" if thin else "")
    where = (f"seen in {n_c} {_pl(n_c, 'city')}" if n_c > 3 else (f"seen in {codes}" if well else
             ("seen only in thin samples" if thin else ""))) + (thin_txt if well else "")
    use_p, use_m = c.get("confirm_use_pooled", False), c.get("confirm_use_missing", False)
    rule = (f"confirmed needs {c.get('confirm_min_cities', 2)} cities with its co-occurrences on a "
            f"well-covered sample and {c.get('confirm_min_weeks', 2)} weeks"
            + (", its mutations seen together on its samples" if use_p else "")
            + (f", at most {c.get('confirm_max_missing', 0.1) * 100:g} % of its mutations absent "
               f"(at least {c.get('confirm_missing_allow', 1)} allowed)" if use_m else ""))
    # absent mutations: always said, a check only with confirm_use_missing
    k, inh = len(g.get("missing") or []), g.get("missing_inherited") or []
    par = next(((chk.get(x) or {}).get("parent") for x in cities if (chk.get(x) or {}).get("parent")), "")
    inh_txt = ("" if not inh else (f", all inherited from {par}" if len(inh) == k and par else
               f", {len(inh)} inherited{' from ' + par if par else ''}"))
    on = (f"on its {g['n_counted']} counted {_pl(g['n_counted'], 'sample')}"
          if g.get("n_counted") else "on all samples")
    absent = (f" · note: {k} of its {g.get('n_measured', 0)} mutations absent {on}{inh_txt}: "
              f"{', '.join((g.get('missing') or [])[:8])} (under "
              f"{c.get('absent_freq', 0.01) * 100:g} % of the reads)" if k else "")
    if g["confirmed"]:
        return True, f"{where}, {wk}" if where else wk, (
            f"confirmed: in {n_c} well-covered {_pl(n_c, 'city')} and {wk}" + absent)
    early = "found, not confirmed · " + rule + absent
    if use_m and not g["ok_missing"]:
        return False, (f"{where} · " if where else "") + (
            f"{k} of its {g['n_measured']} mutations missing{inh_txt}"), early
    if use_p and not g["pooled_seen"]:
        return False, f"{where} · not clear on its samples", early
    if n_c < c.get("confirm_min_cities", 2):
        return False, (f"{where} only, {wk}" if well else f"{where}, {wk}"), early
    return False, f"{where}, {wk}", early


def _pct_s(x):
    x = 100 * float(x)
    return f"{x:.1f} %" if x < 10 else f"{x:.0f} %"


def _trend(st):
    """' · last sample 1.3 % ↓' when the newest sample differs a lot from the
    2-week mean (under half, or over double), else ' · last sample 12 %'"""
    if not st:
        return ""
    m, l = st.get("mean") or 0, st.get("last") or 0
    arrow = " ↓" if m and l < 0.5 * m else " ↑" if l > 2 * m and l > 0.01 else ""
    return f" · last sample {_pct_s(l)}{arrow}"


def _size_text(shares, stats=None):
    """'ZH 14 % over 2 weeks · last sample 1.3 % ↓' / 'small: 1.7 % over 2
    weeks' / 'negligible: 0.2 %' from a deconvolution (process.track,
    2026-11-03; 2026-11-04 'up to' read as a peak, it is the 2-week mean)"""
    if not shares:
        return "", None
    from process.track import size
    sz = size(shares)
    if not sz:
        return "", None
    word, city, best = sz
    st = (stats or {}).get(city)
    txt = (f"{city_code(city)} {_pct_s(best)} over 2 weeks{_trend(st)}{_more_cities(shares, city)}"
           if word == "track" else
           f"small: {_pct_s(best)} over 2 weeks" if word == "small" else
           f"negligible: {_pct_s(best)}")
    # its own line under the status (2026-11-03: on one line it ran into
    # the first city cell)
    return f"<span class='shr'>{_e(txt)}</span>", word


def _size_tip(shares, stats=None):
    if not shares:
        return ""
    def one(c, x):
        st = (stats or {}).get(c)
        if not st:
            return f"{city_code(c)} {_pct_s(x)}"
        return (f"{city_code(c)} {_pct_s(x)} mean, peak {_pct_s(st['peak'])} on "
                f"{_short_date(st['peak_date'])}, last {_pct_s(st['last'])} on "
                f"{_short_date(st['last_date'])}")
    return ("\ndeconvolution share, the last 2 weeks: "
            + "; ".join(one(c, x) for c, x in sorted(shares.items(), key=lambda kv: -kv[1]))
            + " · well-covered cities only")


def _finding_overview(v, f, cities, current_panel, has_children=False):
    kind, why = _finding_status(v, f, cities, has_children)
    pc = f.get("per_city") or {}
    if f.get("clade") and kind in ("folded", "suggested"):
        # the lineage a new Nextstrain clade starts at, checked in every city
        # because of the clade (2026-12-01): its row stays in the tree, says
        # what was read of it, and names the rows below it (the clade covers
        # them: RF.5 can read "not seen" while RF.5.4 is counted)
        has_chk = any((d or {}).get("check") for d in pc.values())
        txt = ("can't be checked" if not has_chk else
               "not seen in any city" if why == "its own mutations not seen anywhere" else why)
        below = f.get("below") or {}
        line = " · ".join(f"{k}: {', '.join(vs)}" for k, vs in below.items() if vs)
        return ("suggested",
                _ovb(_e(txt) + (f"<span class='shr'>below it · {_e(line)}</span>" if line else ""),
                     "color:#6b7280;"),
                f"checked in every city because Nextstrain clade {f['clade']} starts at {v}; "
                "no lineage search named it" + (f"\nrows below it in this tree · {line}" if line else ""),
                "#d1d5db", "#6b7280", "ring")
    if kind == "covered":
        desc = f.get("descendants") or []
        by = ", ".join(desc[:2]) + (f" +{len(desc) - 2}" if len(desc) > 2 else "")
        return (kind, _ovb(f"<b>Covered</b> by {_e(by)}", "color:#9ca3af;"),
                f"its own mutations are on the reads of the lineages below it ({', '.join(desc[:6])}); "
                "add those instead", "#d1d5db", "#9ca3af", "ring")
    if kind == "named":
        return (kind, _ovb("not confirmed: reads also fit related lineages", "color:#9ca3af;"),
                "", GREY, "#9ca3af", "ring")
    if kind == "new":
        # a badge and the one thing holding it back (2026-10-27); the
        # sentence goes to the hover
        conf, why, tip = _new_grade(f, cities)
        wk = f.get("weekly")
        try:
            from process.national import row_status
            rs = row_status(wk)
        except Exception:
            rs = None
        hover = _short_hover(f, cities, rs, wk, why)
        strip = _weeks_strip(wk)
        # its size, when your own deconvolution already has it (process.track,
        # 2026-11-05: the trial deconvolution was removed, so a row the
        # deconvolution has never seen has no share and + Add follows the weeks
        # alone — the size is then read on its panel row after you add it)
        sz_txt, sz = _size_text(f.get("trial"), f.get("trial_stats"))
        hover += _size_tip(f.get("trial"), f.get("trial_stats"))
        if f.get("add_ready") or (rs and rs["kind"] == "add"):
            n = (wk or {}).get("in_a_row", 0)
            if sz in ("small", "negligible"):
                return (kind, _ovw(_ovb(f"<b>Watch</b> <span style='color:#4b5563'>· confirmed {n} "
                                        f"weeks in a row</span>{sz_txt}",
                                        "background:#eff6ff;color:#1d4ed8;"), strip),
                        hover + "\nconfirmed, but your deconvolution puts it under 2 % in "
                        "every well-covered city, too small to track", RED, RED, "ring")
            # once it is on the left it is Added, not Add (2026-11-05): the
            # row still read "Add" next to "added · re-run needed"
            if v in current_panel:
                return (kind, _ovw(_ovb(f"<b>Added</b> · {n} weeks in a row"
                                        "<span class='added'>re-run needed</span>"
                                        f"{sz_txt}", "background:#f3f4f6;color:#4b5563;"), strip),
                        hover + f"\n{v} is in your panel on the left; re-run to check it as a "
                        "panel lineage", "#9ca3af", "#4b5563", "filled")
            return (kind, _ovw(_ovb(f"<b>Add</b> · {n} weeks in a row"
                                    f"<button class='add' data-add='{_e(v)}'>+ Add</button>"
                                    f"{sz_txt}", "background:#fef2f2;color:#b91c1c;"), strip),
                    hover, RED, RED, "filled")
        if rs and rs["kind"] == "fading":
            _when = (f"last seen {_e(_short_date(rs['last_found']))}"
                     if (wk or {}).get("calendar") and rs.get("last_found")
                     else f"last confirmed {_e(_short_date(rs['last_confirmed']))}")
            return (kind, _ovw(_ovb(f"<b>Fading</b> · {_when}",
                                    "color:#6b7280;box-shadow:inset 0 0 0 1px #e5e7eb;"), strip),
                    hover, "#d1d5db", "#6b7280", "ring")
        if rs and rs["kind"] == "earlier":
            return (kind, _ovw(_ovb(f"<b>Earlier only</b> · last seen "
                                    f"{_e(_short_date(rs['last_found'])) if rs.get('last_found') else '–'}",
                                    "color:#6b7280;box-shadow:inset 0 0 0 1px #e5e7eb;"), strip),
                    hover, "#d1d5db", "#6b7280", "ring")
        # confirmed in the newest weeks, not yet in a row: say how far it got
        reason = ((f"confirmed · {rs['in_a_row']} of {rs['need']} weeks in a row"
                   if (wk or {}).get("calendar") else
                   f"confirmed {rs['in_a_row']} of {rs['need']} weeks")
                  if rs and (wk or {}).get("weeks") and wk["weeks"][-1]["status"] == "confirmed"
                  else _short_reason(f, cities))
        return (kind, _ovw(_ovb(f"<b>Watch</b> <span style='color:#4b5563'>· {_e(reason)}</span>{sz_txt}",
                                "background:#eff6ff;color:#1d4ed8;"), strip), hover, RED, RED, "ring")
    if kind in ("folded", "suggested"):
        # no co-occurrences of its own (2026-10-27): grey, the reason in the cells' words
        return (kind, _ovb(_e(why), "color:#6b7280;"),
                "the lineage search found this name, but no city has co-occurrences of its own mutations "
                "(or only one sample, with half or more of its mutations absent): not counted", "#d1d5db", "#9ca3af", "ring")


# a "family" row (an ancestor found through its descendants): neutral cells,
# so its ★ check doesn't read as a red "found" lineage (2026-10-14)
S_FAMILY = "background:#f3f4f6;color:#4b5563;box-shadow:inset 0 0 0 1px #d1d5db;"


def _finding_cells(v, f, cities, sel):
    pc = f.get("per_city", {}) or {}
    fam = f.get("status") == "family"
    out = []
    for c in cities:
        d = pc.get(c)
        if d is None:
            out.append(_empty(f"{v} · {city_name(c)}: not seen", c == sel))
            continue
        n = int(d.get("days", 0) or 0)
        stars, regs = d.get("stars") or [], d.get("regions") or []
        chk = d.get("check")
        if d.get("xcheck") and chk:
            # phase 3: not named by this city's scan, checked because it was
            # named elsewhere — same colours, dashed border
            style, label, _dot, _ink, _share = _scale(chk, found=True)
            if fam:
                style = S_FAMILY
            fi = ", ".join(city_name(x) for x in d.get("found_in") or [])
            out.append(_cell(label, style, _cell_tip(
                v, city_name(c), chk, f" · checked here because found in {fi}" if fi else ""),
                c == sel))
            continue
        if chk and d.get("investigate"):
            # step 4, "Check in data" (2026-10-27): no lineage search behind it,
            # the check alone, the same colours
            style, label, _dot, _ink, _share = _scale(chk, found=True)
            out.append(_cell(label, style, _cell_tip(v, city_name(c), chk), c == sel))
            continue
        if chk and n > 0:
            # the same measure as the panel: ★ markers present / measurable
            style, label, _dot, _ink, _share = _scale(chk, found=True)
            if fam:
                style = S_FAMILY
            out.append(_cell(label, style, _cell_tip(
                v, city_name(c), chk,
                f" · lineage search: evidence on {n} {_pl(n, 'sample')}{_ev_quality(d)}"),
                c == sel))
            continue
        if n == 0:
            out.append(_cell("0", S_NAMED, f"{v} · {city_name(c)}: not confirmed — reads point to "
                             f"{v}, but they also fit related lineages, so no sample has evidence "
                             f"specific to {v}", c == sel))
            continue
        tip = (f"{v} · {city_name(c)}: evidence on {n} {_pl(n, 'sample')} · "
               + (f"{len(stars)} {_pl(len(stars), 'marker')} ({', '.join(stars[:5])})"
                  if stars else "no marker")
               + (f" · {len(regs)} genome {_pl(len(regs), 'region')}: "
                  + ", ".join(f"{lo:,}–{hi:,}" for lo, hi in regs[:5]) if regs else ""))
        if n == 1 and d.get("after"):
            tip += " · 1 day " + _after_text(d["after"], html=False)
        out.append(_cell(n, S_FOUND if n >= _num()["ed"] else S_ONEDAY, tip, c == sel))
    return "".join(out)


def _after_text(a, html=True):
    """A one-day finding: what happened after its day, in words."""
    if not a:
        return ""
    st, k, cov, seen = a.get("state"), a.get("later", 0), a.get("covered"), a.get("seen", 0)
    day = _short_date(a.get("day", ""))
    if st == "latest":
        t = f"on {day}, the latest sample"
    elif st == "seen_again":
        t = (f"on {day}; back on {seen} of {k} later {_pl(k, 'sample')}, but too weak "
             "to count as a second day")
    elif st == "not_covered":
        t = (f"on {day}; {k} later {_pl(k, 'sample')}, none with ≥ {_num()['mc']} reads at its "
             "positions — could not have shown up")
    elif cov is None:
        t = f"on {day}; not seen in {k} later {_pl(k, 'sample')}"
    else:
        t = (f"on {day}; not seen since — {cov} later {_pl(cov, 'sample')} covered its "
             "positions without it")
    if html and st in ("latest", "seen_again"):
        return f"<b>{t}</b>"
    return t


def _short_date(d):
    """'2026-08-22' -> '22 Aug'."""
    try:
        from datetime import date
        x = date.fromisoformat(str(d)[:10])
        return f"{x.day} {x.strftime('%b')}"
    except Exception:
        return str(d)


def _ev_quality(d):
    """', all low coverage' / ' (1 well covered)' / '' for the lineage search's
    evidence samples in a city (2026-10-13): evidence only from low-coverage
    samples can come from few virus molecules (PQ.16.1.1 in Basel)."""
    dates = d.get("ev_dates") or []
    q = (d.get("check") or {}).get("quality") or {}
    known = [x for x in dates if x in q]
    if not known:
        return ""
    try:
        from process.sample_qc import well_covered
    except Exception:
        return ""
    k = sum(1 for x in known if well_covered(q[x]))
    if k == 0:
        return ", all low coverage" if len(known) == len(dates) else ""
    return f" ({k} well covered)"


def _tree_cell(r, color, dot_kind, name_html, tip):
    X0, IND = 10, 18
    d = r["depth"]
    parts = []
    for k, g in enumerate(r["guides"]):
        if g:
            parts.append(f"<span class='v' style='left:{X0 + k * IND}px'></span>")
    if d >= 1:
        x = X0 + (d - 1) * IND
        parts.append(f"<span class='v{' half' if r['last'] else ''}' style='left:{x}px'></span>")
        parts.append(f"<span class='h' style='left:{x}px;width:{IND - 4}px'></span>")
    if r["has_children"]:
        parts.append(f"<span class='v down' style='left:{X0 + d * IND}px'></span>")
    rad = 3 if dot_kind == "spine" else 6
    dot = {"spine": "background:#d3d1c7;",
           "filled": f"background:{color};",
           "dashed": f"background:#fff;border:1.8px dashed {color};",
           "ring": f"background:#fff;border:2px solid {color};"}[dot_kind]
    parts.append(f"<span class='dot' style='left:{X0 + d * IND - rad + 1}px;width:{2 * rad}px;"
                 f"height:{2 * rad}px;margin-top:-{rad}px;{dot}' data-tip='{_e(tip)}'></span>")
    pad = X0 + d * IND + rad + 8
    return (f"<td class='tr' style='padding-left:{pad}px'>{''.join(parts)}"
            f"<span data-tip='{_e(tip)}'>{name_html}</span></td>")


def _group(gid, label, n_cols, rows, open_=False):
    """A clickable row that shows / hides the rows under it."""
    if not rows:
        return []
    arr = "▾" if open_ else "▸"
    head = (f"<tr class='grp' data-grp='{gid}'><td colspan='{n_cols}'>"
            f"<span class='arr'>{arr}</span>{label}</td></tr>")
    body = [r.replace("<tr", f"<tr class='g-{gid}{'' if open_ else ' hid'}'", 1) for r in rows]
    return [head] + body


def _pattern_row(muts, days, cities, sel, style_full, style_one, color, evidence, tip_word, ov=""):
    nn = _num()
    cells = []
    for c in cities:
        n = days.get(c)
        if n is None:
            cells.append(_empty(f"{city_name(c)}: not seen", sel == c))
        elif n == 0:
            cells.append(_cell("0", S_NOMARK, f"{city_name(c)}: seen, but in no sample above "
                               f"the evidence rule ({nn['er']} reads and {nn['es']} % of the sample's reads)",
                               sel == c))
        else:
            cells.append(_cell(n, style_full if n >= nn["ed"] else style_one,
                               f"{city_name(c)}: {tip_word} on {n} {_pl(n, 'sample')} — "
                               f"{' '.join(muts)}", sel == c))
    m = " ".join(muts[:4]) + (" …" if len(muts) > 4 else "")
    return (f"<tr><td style='padding-left:14px'><span class='mono' style='color:{color}' "
            f"data-tip='{_e(' '.join(muts))}'>{_e(m)}</span></td><td class='ov'>{ov}</td>"
            f"{''.join(cells)}<td class='ev'>{evidence}</td></tr>")


# ── the whole view ─────────────────────────────────────────────────────────

def _clin_ov(words, counts):
    """the clinical words on a recurring pattern's row, the lineages in the hover"""
    tip = ""
    if counts:
        top = sorted(counts.items(), key=lambda kv: -kv[1])[:8]
        tip = ("Clinical sequences in the chosen dates with all of the pattern's mutations "
               "(open LAPIS, the world): " + ", ".join(f"{k or 'no lineage'} {n:,}" for k, n in top)
               + ". Words only, never used for a decision.")
    return f"<span class='shr' data-tip='{_e(tip)}'>{_e(words)}</span>"


def _branch_rows(r, v, items, cities, sel, gid, last_ok=True):
    """"No name yet" rows under lineage v (2026-11-04): a recurring pattern that
    clinical says is v's, with mutations v's signature doesn't have — most
    likely a branch of v that has no name yet. No status, no + Add, no share:
    counted in v through v's other mutations."""
    d = r["depth"] + 1
    guides = (r["guides"] + [not r["last"]]) if r["depth"] >= 1 else []
    out = []
    for i, b in enumerate(items):
        last = last_ok and (i == len(items) - 1) and not r["has_children"]
        pr = {"depth": d, "guides": guides, "last": last, "has_children": False}
        plus = " ".join("+" + x for x in b["extra"])
        name = f"<span class='nl'><i>{_e(v)} <span class='mono'>{_e(plus)}</span></i></span>"
        tip = (f"{v} {plus}: reads with {' '.join(b['muts'])} together. No lineage's signature has "
               f"{', '.join(b['extra'])}; in clinical, {b['n']:,} of {b['total']:,} sequences with "
               f"them are {v} or below. Counted in "
               f"{v} through its other mutations; it gets its own row when Pango names it and "
               "the tree is updated.")
        tc = _tree_cell(pr, BLUE, "dashed", name, tip)
        share = ""
        if b.get("n_x"):
            share = (f"{b['n']:,} of {b['n_x']:,} {v} sequences "
                     f"({100 * b['n'] / b['n_x']:.0f} %)")
        else:
            share = f"{b['n']:,} sequences"
        other = b["total"] - b["n"]
        share += (", no other lineage" if not other else f", {other:,} in other lineages")
        ov = (f"<span class='nny'>No name yet</span>"
              f"<span class='shr'>clinical: {_e(share)}</span>"
              f"<span class='shr'>not in any signature · counted in {_e(v)}</span>")
        cells = []
        for city in cities:
            n = b["days"].get(city)
            if not n:
                cells.append(_empty(f"{city_name(city)}: not seen", city == sel))
                continue
            cells.append(_cell(n, S_NEAR, f"{city_name(city)}: {' '.join(b['muts'])} on "
                               f"{n} {_pl(n, 'sample')}", city == sel))
        out.append(f"<tr class='branch g-{gid} hid'>{tc}<td class='ov'>{ov}</td>{''.join(cells)}"
                   f"<td class='ev'><span class='dim'>a hint, not a finding: no + Add</span></td></tr>")
    return out


def _rows_below(v, rows, verdicts, findings, cities, parent):
    """{"seen": [...], "not counted": [...]}: the panel and found rows of the
    tree that are below lineage v, by whether a city counts them (2026-12-01,
    for the row of a new clade's lineage)."""
    out = {"seen": [], "not counted": []}
    for r in rows:
        n = r.get("node")
        if n == v or r.get("kind") not in ("panel", "panel_ot", "finding"):
            continue
        x, hops = n, 0
        while x in (parent or {}) and x != v and hops < 60:
            x, hops = parent[x], hops + 1
        if x != v:
            continue
        if r["kind"] == "finding":
            if n not in findings or findings[n].get("status") in ("named", "family"):
                continue
            seen = _finding_status(n, findings[n], cities)[0] == "new"
        else:
            seen = any(_city_seen((verdicts.get(c) or {}).get(n) or {}) for c in cities)
        out["seen" if seen else "not counted"].append(n)
    return out


def _near_rows(r, v, changes, cities, sel, gid, n_cols):
    """The folded "± 1 change" rows under panel variant v (hidden until its
    tag is clicked)."""
    d = r["depth"] + 1
    guides = (r["guides"] + [not r["last"]]) if r["depth"] >= 1 else []
    out = []
    for i, c in enumerate(changes):
        last = (i == len(changes) - 1) and not r["has_children"]
        pr = {"depth": d, "guides": guides, "last": last, "has_children": False}
        gain = c["sign"] == "+"
        name = (f"<span class='nl'>{_e(v)} {'+' if gain else '−'} "
                f"<span class='mono'>{_e(c['mut'])}</span></span>")
        what = (f"reads = {v} plus {c['mut']}" if gain
                else f"reads = {v} but the reference base at {c['mut'][:-1]} (no {c['mut']})")
        tc = _tree_cell(pr, LIGHT_GREEN, "dashed" if not gain else "ring", name,
                        f"{c['label']}: {what}. One mutation only: not a finding.")
        cells = []
        for city in cities:
            n = c["per_city"].get(city)
            reads = c.get("reads", {}).get(city, 0)
            if not n:
                cells.append(_empty(f"{city_name(city)}: "
                                    + (f"{reads:,} reads, no sample above the evidence rule" if reads
                                       else "not seen"), city == sel))
                continue
            cells.append(_cell(n, S_NEAR if n >= _num()["ed"] else S_NEAR1,
                               f"{c['label']} · {city_name(city)}: {n} {_pl(n, 'sample')} "
                               f"({reads:,} reads)", city == sel))
        n_sel = c["per_city"].get(sel, 0)
        w = c.get("where")
        if w:
            more = (f" and {w['n_roots'] - len(w['roots'])} more" if w["n_roots"] > len(w["roots"])
                    else "")
            place = (f"{'gained' if gain else 'lost'} in {', '.join(w['roots'])}{more} "
                     f"({w['n_lineages']} {_pl(w['n_lineages'], 'lineage')} with it)")
        else:
            place = (f"no designated sublineage of {v} {'carries' if gain else 'lacks'} it"
                     + (" — not designated yet?" if gain else
                        " — reversion, or reads at a coverage edge"))
        ev = (f"{n_sel} {_pl(n_sel, 'sample')} here · " if n_sel else
              "<span class='dim'>not in this city · </span>") + place
        if not gain:
            ev = f"<span class='dim'>{ev}</span>"
        out.append(f"<tr class='near g-{gid} hid'>{tc}<td class='ov'></td>{''.join(cells)}"
                   f"<td class='ev'>{ev}</td></tr>")
    return out


def build(cities, sel, rows, verdicts, findings, current_panel, ot=(),
          novel=(), broad=(), novel_rest=None, near=None, near_min_days=2,
          novel_hotspot=None, data_until=None, novel_info=None,
          broad_total=None, named_hidden=0, quality=None, panel_weekly=None,
          dates=None, clinical=None, pango_parent=None, sample_well=None,
          trial=None, trial_note=None, trial_stats=None,
          pattern_clinical=None, signature_of=None, new_clades=None, clades=None, clades_since=None) -> str:
    """cities: city names in column order; sel: the chosen city.
    rows: components.abundance_cooc_tree.tree_rows(...).
    verdicts: {city: {variant: {state, reason, n_present, n_measured, n_markers}}}.
    findings: {node: {status: confirmed|1 day|named, per_city: {city: {days,
      stars, regions}}, addable: bool}}.
    current_panel: variants in the panel now (an added finding shows "added").
    novel: [(mutations, {city: days})]; broad: [(mutations, {city: days},
      n_lineages, ancestor)]; novel_rest: reads text of novel patterns not listed.
    novel_hotspot: (patterns, reads text) left out at error-hotspot positions
      (scanner._drop_hotspots), shown as one grey line.
    novel_info: {tuple(mutations): {city: {timeline, clue}}} — the Evidence
      calendar and clues of each novel row (scanner._novel_groups / _novel_clues).
    near: {panel variant: [change, …]} from process.near_changes (each with
      "where"); a variant with some gets a tag "◆ N changes" (gains counting
      on >= near_min_days days) that unfolds them.
    broad_total: patterns too broad to name before the list was cut (broad is
      the cut list); named_hidden: found rows "named only" left out by the cap.
      Both show as "showing N of M" (lists.* caps in the config).
    quality: {city: (samples well covered, samples)} in the chosen dates
      (process.sample_qc), shown under each city code.
    pattern_clinical: mutations -> {lineage: n} of clinical sequences with all
      of them, or None (process.clinical.fetch_carriers), for the recurring
      unassigned patterns; signature_of: lineage -> its signature mutations.
      A pattern whose carrier is a row of the tree gets a branch row under it
      ("No name yet", 2026-11-04).
    clades: {lineage: Nextstrain clade} for the lineages a clade starts at
      (api.pango_loader.clade_lineages): that row gets the clade's code after
      its name, "25C", grey (2026-12-01). new_clades: the same for the clades
      the tree in use has and the checked-in tree does not
      (api.pango_loader.new_clades): "26F new", violet. clades_since: what
      "new" is measured against, as words for the tag's hover ("26B, the last
      clade in the tree this app was set up with"). A tag only: the row's
      cells and status are computed as for every other row. Short on purpose:
      the name cell also holds OT, a recombinant's parents and the ± tags."""
    nn = _num()
    new_clades = new_clades or {}
    clades = dict(clades or {}, **new_clades)
    near_max = _list_max("near_changes_max", 8)
    near = near or {}
    data_until = data_until or {}
    ot = set(ot)
    n_c = len(cities)
    n_cols = n_c + 3          # tree · overview · cities · details (2026-10-20)
    quality = quality or {}

    def _qtip(c):
        if c not in quality:
            return ""
        k, n = quality[c]
        return (f" · {k} of {n} {_pl(n, 'sample')} in the chosen dates well covered "
                "(median depth and share of the genome at ≥ 100 reads); the others have low "
                "coverage, typical when little virus is in the water")

    # (2026-10-20) no "k/n" under the city code any more: it read like a vote;
    # the samples well covered are in the code's hover and the Evidence header
    # (2026-10-20) tree · overview (all cities, never changes) · cities · details;
    # the per-city words moved into the details, opened by clicking a cell
    head = ("<tr><th>Lineage</th><th style='padding-left:8px'>Overview · all cities</th>"
            + "".join(f"<th class='cc{' sel' if c == sel else ''}'><button data-city='{_e(c)}' "
                      f"data-tip='{_e(city_name(c))}"
                      + (f" · data until {_e(data_until[c])}" if c in data_until else "")
                      + _e(_qtip(c))
                      + f" — click to show this city in the details'>"
                      f"{_e(city_code(c))}</button></th>" for c in cities)
            # the last column takes the spare width, so the tree, the overview
            # and the cells stay together on the left (2026-10-20)
            + "<th style='width:100%'></th></tr>")
    # ── unnamed signal: which patterns recur (needed by the tree rows' branches) ──
    ed = nn["ed"]
    # recurring (2026-10-27): evidence days on well-covered samples in >= 2
    # different weeks, any city; days on thin samples are shown, not counted
    _w = {tuple(m): _novel_weight(novel_info, sample_well, m) for m, d in novel}
    if sample_well is not None:
        rec = [(m, d) for m, d in novel if _w[tuple(m)][0] >= 2]
        one = [(m, d) for m, d in novel if _w[tuple(m)][0] < 2 and max(d.values(), default=0) > 0]
        rec.sort(key=lambda x: (-_w[tuple(x[0])][1], -_w[tuple(x[0])][0]))
    else:                     # no per-sample coverage: as before
        rec = [(m, d) for m, d in novel if max(d.values(), default=0) >= ed]
        one = [(m, d) for m, d in novel if 0 < max(d.values(), default=0) < ed]
    low = [(m, d) for m, d in novel if max(d.values(), default=0) == 0]
    # who carries each recurring pattern in clinical (2026-11-04): words on
    # the pattern's row, and a "No name yet" branch row under the carrier when
    # it is a row of the tree and some of the mutations aren't in its signature
    rec_clin, branches = {}, {}
    if pattern_clinical is not None and rec:
        from process.clinical import carrier_words as _cw, family as _fam
        _nodes = {r["node"] for r in rows if r["kind"] in ("panel", "panel_ot", "finding")}
        for m, d in rec:
            try:
                cnt = pattern_clinical(m)
            except Exception:
                cnt = None
            words, x = _cw(cnt, pango_parent or {}, _nodes)
            if words:
                rec_clin[tuple(m)] = (words + (f" → under {x} in the tree" if x else ""), cnt)
            if not x:
                continue
            try:
                sig = set(signature_of(x) or []) if signature_of else set()
            except Exception:
                sig = set()
            extra = [mu for mu in m if mu not in sig]
            if not extra:
                continue
            n_x = None
            w = ((clinical or {}).get("World") or {})
            if w:
                f_x = _fam(x, pango_parent or {})
                n_x = sum(n for wk in w.values() for k, n in wk.items() if k in f_x)
            n_p = sum(n for k, n in cnt.items()
                      if k in _fam(x, pango_parent or {}))
            branches.setdefault(x, []).append(dict(muts=m, days=d, extra=extra, n=n_p,
                                                   total=sum(cnt.values()), n_x=n_x))
    body = []
    folded, folded_rows = [], []
    sname = city_name(sel)
    for r in rows:
        v, kind = r["node"], r["kind"]
        chips = " <span class='chip'>OT</span>" if v in ot and kind not in ("spine", "group") else ""
        if v in clades and kind not in ("spine", "group"):
            _new = v in new_clades
            chips += (f"<span class='ncl{' new' if _new else ''}' data-tip='Nextstrain clade "
                      f"{_e(clades[v])} starts at {_e(v)}: {_e(v)} and the lineages below it."
                      + ((f" New: named after {_e(clades_since)}." if clades_since else
                          " New: not in the tree this app was set up with.") if _new else "")
                      + f"'>{_e(clades[v])}{' new' if _new else ''}</span>")
        if r.get("parents"):
            chips += (f"<span class='par' data-tip='{_e(r.get('parents_tip', ''))}'>"
                      f"{_e(r['parents'])}</span>")
        if kind == "group":
            body.append(f"<tr class='sp'>{_tree_cell(r, GREY, 'spine', f'''<span class='grp-root'>{_e(r['label'])}</span>''', r.get('tip', r['label']))}"
                        f"<td colspan='{n_c + 2}'></td></tr>")
            continue
        if kind == "spine":
            name = f"<span class='spl'>{_e(r['label'])}</span>{chips}"
            body.append(f"<tr class='sp'>{_tree_cell(r, GREY, 'spine', name, r['label'])}"
                        f"<td colspan='{n_c + 2}'></td></tr>")
            continue
        if kind in ("panel", "panel_ot"):
            pc = {c: verdicts[c][v] for c in cities if v in verdicts.get(c, {})}
            # the dot, the name and the overview follow all cities, not the
            # selected one (2026-10-20); amber only for "in panel, not
            # seen in any city"
            ov, ovtip, dcol, ncol, dk = _panel_overview(pc, cities, (panel_weekly or {}).get(v),
                                                        (trial or {}).get(v),
                                                        (trial_stats or {}).get(v))
            tip = (f"{v}: in the panel" + (f" · {ovtip}" if ovtip else "")
                   + " · click the name for its evidence (step 4)")
            name = f"<span class='nm' data-assess='{_e(v)}' style='color:{ncol}'>{_e(v)}</span>{chips}"
            tc = _tree_cell(r, dcol, dk, name, tip)
            tint = None                     # no row tint (2026-10-20)
            dgid = "det-" + re.sub(r"[^A-Za-z0-9]", "_", v)
            cells = _panel_cells(v, pc, cities, sel)
            ov = f"<span data-tip='{_e(ovtip).replace(chr(10), '&#10;')}'>{ov}</span>" if ovtip else ov
            drow = (_detail_row(dgid, v, pc, cities, sel, n_cols, clin=clinical,
                                parent=pango_parent, dates=dates)
                    if any((x or {}).get("timeline") for x in pc.values()) else "")
            ev = _det_link(dgid) if drow else ""
        elif kind == "finding" and v in findings:
            f = findings[v]
            if f.get("clade"):
                f = dict(f, below=_rows_below(v, rows, verdicts, findings, cities, pango_parent))
            # new / covered / suggested, from all cities (2026-10-20); a
            # suggestion its own mutations don't support where the reads
            # suggested it is folded into one line under the tree
            fkind, ov, ovtip, col, ncol, dk = _finding_overview(
                v, f, cities, current_panel, bool(r.get("has_children")))
            if fkind == "folded":
                # kept, but drawn flat at the bottom in a closed group that the
                # line under the tree opens (2026-10-21: PJ.2.1 had a signal
                # in the wastewater and couldn't be opened while hidden)
                folded.append(v)
                r = dict(r, depth=0, guides=[], last=True, has_children=False)
            tip = (f"{v}: found by the lineage search, not in the panel"
                   " · click the name for its evidence (step 4)")
            name = f"<span class='nm' data-assess='{_e(v)}' style='color:{ncol}'>{_e(v)}</span>{chips}"
            tc = _tree_cell(r, col, dk, name, tip)
            tint = None                     # no row tint (2026-10-20)
            dgid = "det-" + re.sub(r"[^A-Za-z0-9]", "_", v)
            _chk = {c: p_["check"] for c, p_ in (f.get("per_city") or {}).items()
                    if (p_ or {}).get("check")}
            cells = _finding_cells(v, f, cities, sel)
            if f.get("clade") and not _chk:
                # no marker to read in any city: said once across the city
                # columns, as for a panel row (KP.2), not six dashes
                cells = (f"<td class='nomk' colspan='{len(cities)}'>no mutation of its own — "
                         "all are shared with other lineages checked</td>")
            ev = ""
            its = (f.get("itself") or {}).get(sel)
            if its:
                # Jaccard with the lineages directly below it (found or in
                # the panel; abundance_cooc._family_by_jaccard, 2026-10-14)
                _parts = " · ".join(
                    f"{d} {'can’t tell' if j is None else f'{j:.2f}'}"
                    + (f" ({k})" if k else "")
                    for d, j, k in its[1][:5])
                _calc = (f"{v} itself = its share × (1 − Σ Jaccard) with the nearest lineages below it that "
                         f"are present and in the panel or offered + Add. Jaccard = their share "
                         f"÷ {v}’s share, each read at the markers that every lineage below "
                         f"with reads here still carries: {_parts}")
                _it = ("can’t tell (fewer than 2 well-covered samples)"
                       if its[0] is None and not its[1]
                       else "can’t tell (too few reads, or no marker kept by all lineages below)"
                       if its[0] is None
                       else f"≈ {100 * its[0]:.1f} % of reads")
            # "itself" (how much of it is left after the lineages below it) goes
            # into the overview's hover; the details get it in part B
            if its and fkind == "covered":
                ovtip = (ovtip + " · " if ovtip else "") + (
                    f"{sname}: itself {_it} after the lineages below it — {_calc}")
            ov = f"<span data-tip='{_e(ovtip).replace(chr(10), '&#10;')}'>{ov}</span>" if ovtip else ov
            drow = (_detail_row(dgid, v, _chk, cities, sel, n_cols, found=True, clin=clinical,
                                parent=pango_parent, dates=dates)
                    if any(x.get("timeline") for x in _chk.values()) else "")
            ev = _det_link(dgid) if drow else ""
        else:  # tracked, not selected
            name = f"<span style='color:{TRACKED}'>{_e(v)}</span>{chips}"
            tc = _tree_cell(r, TRACKED, "ring", name, f"{v}: officially tracked, not in your panel")
            ov = _ovb("officially tracked · not in the panel, not in the run", "color:#8b8f97;")
            tint, cells, ev = None, f"<td colspan='{n_c}'></td>", ""
            drow, dgid = "", ""
        bg = f" style='background:{tint}{'22' if kind in ('panel', 'panel_ot') else '14'}'" if tint else ""
        nch = near.get(v) if kind in ("panel", "panel_ot") else None
        if nch:
            gid = "near-" + re.sub(r"[^A-Za-z0-9]", "_", v)
            # the tag follows the chosen city, like the Evidence column
            nch = sorted(nch, key=lambda c: -c["per_city"].get(sel, 0))
            here = [c for c in nch if c["per_city"].get(sel)]
            n_tag = sum(1 for c in here if c["sign"] == "+"
                        and c["per_city"][sel] >= near_min_days)
            if here:
                tip = (f"{v} ± 1 change in {sname} — reads that are {v} with one mutation "
                       f"more (+) or one less (−), in samples with ≥ {nn['er']} such reads and "
                       f"≥ {nn['es']} % of the sample's reads: "
                       + "; ".join(f"{c['label']} ({c['per_city'][sel]} d)"
                                   for c in here[:near_max])
                       + (f"; +{len(here) - near_max} more" if len(here) > near_max else ""))
            else:
                tip = (f"No ± 1 change in any sample in {sname}; in other cities: "
                       + "; ".join(f"{c['label']}" for c in nch[:near_max])
                       + (f"; +{len(nch) - near_max} more" if len(nch) > near_max else ""))
            label = (f"◆ {n_tag} {_pl(n_tag, 'change')}" if n_tag
                     else (f"◆ {len(here)} {_pl(len(here), 'change')} (1 day)" if nn["ed"] == 2
                           else f"◆ {len(here)} {_pl(len(here), 'change')} (< {nn['ed']} days)")
                     if here
                     else "◆ elsewhere")
            cls = "near-tag" + ("" if here else " off")
            tag = (f"<span class='{cls}' data-grp='{gid}' data-tip='{_e(tip)}'>"
                   f"{label} <span class='arr'>▸</span></span>")
            tc = tc.replace("</span></td>", f"</span>{tag}</td>", 1) if tc.endswith("</span></td>") else tc
        # "No name yet" branches: folded behind a tag, like the ± 1 changes (2026-11-04)
        bgid = "br-" + re.sub(r"[^A-Za-z0-9]", "_", v)
        if v in branches:
            nb = len(branches[v])
            btip = (f"{nb} recurring {_pl(nb, 'pattern')} that clinical says {'is' if nb == 1 else 'are'} "
                    f"{v}'s, with mutations no signature has. Click to show.")
            btag = (f"<span class='near-tag br-tag' data-grp='{bgid}' data-tip='{_e(btip)}'>"
                    f"◇ {nb} {_pl(nb, 'branch')}, no name yet <span class='arr'>▸</span></span>")
            tc = tc.replace("</span></td>", f"</span>{btag}</td>", 1) if tc.endswith("</span></td>") else tc
        # data-gid: clicking a city cell of this row also opens its details
        gid_attr = f" data-gid='{dgid}'" if drow else ""
        if kind == "finding" and v in folded:
            # into the closed "not supported" group at the bottom
            folded_rows.append(f"<tr class='g-fold hid'{gid_attr}>{tc}<td class='ov'>{ov}</td>"
                               f"{cells}<td class='ev'>{ev}</td></tr>")
            if drow:
                folded_rows.append(drow)
            continue
        body.append(f"<tr{bg}{gid_attr}>{tc}<td class='ov'>{ov}</td>{cells}"
                    f"<td class='ev'>{ev}</td></tr>")
        if drow:
            body.append(drow)
        if v in branches:
            body += _branch_rows(r, v, branches[v], cities, sel, bgid, last_ok=not nch)
        if nch:
            body += _near_rows(r, v, nch[:near_max], cities, sel, gid, n_cols)
            if len(nch) > near_max:
                body.append(f"<tr class='near note g-{gid} hid'><td colspan='{n_cols}'>"
                            f"showing {near_max} of {len(nch)} changes of {_e(v)}</td></tr>")

    if folded:
        body.append(
            f"<tr class='grp' data-grp='fold'><td colspan='{n_cols}'><span data-tip='Names the lineage "
            "search found that no city backs with co-occurrences of their own mutations (or only one "
            "sample, with half or more of its mutations absent). Not counted. "
            "Click to show their rows.'>"
            f"<span class='arr'>▸</span>{len(folded)} more {_pl(len(folded), 'name')} the lineage "
            f"search found, without co-occurrences of {'its' if len(folded) == 1 else 'their'} own: "
            f"{_e(', '.join(folded))}</span></td></tr>")
        body += folded_rows

    if named_hidden:
        n_named = sum(1 for f in findings.values() if f.get("status") == "named")
        body.append(f"<tr class='note'><td colspan='{n_cols}'>"
                    + (f"Not confirmed lineages: showing {n_named} of {n_named + named_hidden}"
                       if n_named else
                       f"{named_hidden} not confirmed {_pl(named_hidden, 'lineage')} hidden — the "
                       "lineage search named them, but their reads also fit related lineages "
                       "(lists.named_only_max)")
                    + "</td></tr>")

    # ── unnamed signal ── (recurring / one / low: before the tree rows, 2026-11-04)
    if novel or broad or novel_rest or novel_hotspot:
        body.append(f"<tr class='sec'><td colspan='{n_cols}'>Unassigned patterns</td></tr>")
        novel_info = novel_info or {}

        def nov_ev_for(m, d):
            info = (novel_info.get(tuple(m)) or {}).get(sel)
            nw, nc = _w.get(tuple(m), (0, 0))
            where = (f"<span class='dim'> · well-covered evidence in {nc} {_pl(nc, 'city')}, "
                     f"{nw} {_pl(nw, 'week')}</span>" if sample_well is not None and nw else "")
            if not info:
                n_other = sum(1 for c, x in d.items() if c != sel)
                return ("<span class='dim'>not in this city"
                        + (f" · in {n_other} other {_pl(n_other, 'city')}" if n_other else "")
                        + "</span>" + where)
            return _novel_evidence(m, info) + where
        _rlab = ("· on well-covered samples in ≥ 2 weeks"
                 if sample_well is not None else f"· on ≥ {ed} days in a city")
        body += _group("nrec", f"<b style='color:{BLUE}'>Unassigned, recurring ({len(rec)})</b> "
                       f"<span class='dim'>{_rlab}</span>", n_cols,
                       [_pattern_row(m, d, cities, sel, S_NOVEL, S_NOVEL1, BLUE, nov_ev_for(m, d), "seen",
                                     ov=_clin_ov(*rec_clin[tuple(m)]) if tuple(m) in rec_clin else "")
                        for m, d in rec], open_=False)   # closed like the other groups (2026-12-01)
        one_lab = ("seen, not recurring" if sample_well is not None
                   else "1 day" if ed == 2 else f"1–{ed - 1} days")
        body += _group("none", f"<b style='color:{BLUE}'>Unassigned, {one_lab} ({len(one)})</b> "
                       + ("<span class='dim'>· evidence in 1 week only, or only on thin samples</span>"
                          if sample_well is not None else ""), n_cols,
                       [_pattern_row(m, d, cities, sel, S_NOVEL, S_NOVEL1, BLUE, nov_ev_for(m, d), "seen")
                        for m, d in one])
        body += _group("nlow", f"<b style='color:{BLUE}'>Unassigned, no evidence day ({len(low)})</b> "
                       f"<span class='dim'>· never {nn['er']} reads and {nn['es']} % of a day</span>",
                       n_cols,
                       [_pattern_row(m, d, cities, sel, S_NOVEL, S_NOVEL1, BLUE, nov_ev_for(m, d), "seen")
                        for m, d in low])
        n_broad = (f"showing {len(broad)} of {broad_total}"
                   if broad_total and broad_total > len(broad) else f"{len(broad)}")
        body += _group("broad", f"<b style='color:{SLATE}'>Fits too many lineages ({n_broad})</b> "
                       "<span class='dim'>· the combination fits many unrelated lineages</span>",
                       n_cols,
                       [_pattern_row(m, d, cities, sel, S_BROAD, _dashed(SLATE), SLATE,
                                     f"<span class='dim'>fits {n} lineages"
                                     + (f" · mostly {_e(a)}" if a else "") + "</span>", "seen")
                        for m, d, n, a in broad])
        if novel_hotspot:
            _tip = ("A position where the city's data shows two or more different new bases "
                    f"(each on ≥ {nn['af']} % of ≥ {nn['mc']} reads) is an error hotspot — a virus has one. "
                    "A mutation there that no Pango lineage carries is left out of unassigned "
                    "patterns; a pattern left with one mutation, or one a lineage carries, "
                    "is not unassigned. Lineage mutations are always kept.")
            body.append(f"<tr class='note'><td colspan='{n_cols}'><span data-tip='{_e(_tip)}'>"
                        f"{novel_hotspot[0]:,} patterns ({novel_hotspot[1]} reads) at error-hotspot "
                        "positions — left out ⓘ</span></td></tr>")
        if novel_rest:
            body.append(f"<tr class='note'><td colspan='{n_cols}'>+ more small unassigned patterns "
                        f"({novel_rest} reads, summed over cities and days) — not listed</td></tr>")

    return (CSS + _short_legend((clades_since or '').split(',')[0] or None)
            + _frames_note(findings, panel_weekly, dates) + _add_note(findings)
            + (f"<div class='dim' style='font-size:12.5px;margin:2px 0 6px'>{trial_note}</div>"
               if trial_note else "")
            + f"<div class='vtw'><table class='vt'><thead>{head}</thead>"
              f"<tbody>{''.join(body)}</tbody></table></div>")


def _novel_weight(novel_info, sample_well, muts):
    """(weeks, cities) with an evidence day on a well-covered sample"""
    from datetime import date as _dd, timedelta as _tt
    wk, cs = set(), set()
    for c, inf in ((novel_info or {}).get(tuple(muts)) or {}).items():
        well = (sample_well or {}).get(c) or {}
        for day, mark in (inf or {}).get("timeline") or []:
            day = str(day)[:10]
            if mark == "day" and well.get(day):
                x = _dd.fromisoformat(day)
                wk.add((x - _tt(days=x.weekday())).isoformat())
                cs.add(c)
    return len(wk), len(cs)


def _novel_evidence(muts, info):
    """A novel row in the chosen city: its calendar, then the clues that it may
    be a real mutation + a steady misread rather than a new variant."""
    tl = info.get("timeline") or []
    cl = info.get("clue") or {}
    words = []
    a, lin, n_p, tog = cl.get("anchor"), cl.get("lineage"), cl.get("partners"), cl.get("together")
    n_l = cl.get("n_lineages") or 0
    if a and n_l == 1 and lin:
        words.append(f"{a} is {lin}'s")
    elif a and n_l > 1:
        words.append(f"{a} is in {n_l} lineages" + (f", mostly under {lin}" if lin else ""))
    if a and n_p and n_p >= 2:
        words.append(f"{a} seen with {n_p} partners")
    if tog is not None and len(muts) >= 2:
        words.append(f"together on {tog * 100:.0f} % of covering reads"
                     if tog >= 0.01 else "together on < 1 % of covering reads")
    pf = _thr()[1] / 100
    # the two shares only (2026-12-03): until then an arrow drew a conclusion
    # from them ("likely a real mutation + misread", "the mutations travel
    # together"); the page gives facts
    tip = ("In how many lineages its mutations are, with how many partners they are seen, "
           "and on what share of the reads covering all its positions they are together. "
           f"The check's present share is {_pct(pf * 100)} %.")
    phrase = _cal_phrase(tl, word="passes") if tl else ""
    clue = " · ".join(words)
    return (f"{_day_cal(tl, BLUE)}<span class='dim'>{_e(phrase)}</span>"
            + (f"<br><span data-tip='{_e(tip)}'>{_e(clue)}</span>" if clue else ""))


def _ld(style, text):
    return f"<span class='i'><i class='d' style='{style}'></i>{text}</span>"


def _chip(style, label):
    return f"<i class='c' style='width:auto;padding:0 6px;{style}'>{label}</i>"


def _lrow(title, items):
    """one legend row; each item = a swatch + its text, the text kept in one
    inline span so bold words don't split it into columns (span.i is flex)"""
    def item(x):
        if x.startswith("<span class='i'>"):          # _li / _ld
            x = x[len("<span class='i'>"):-len("</span>")]
        k = x.find("</i>") + 4 if x.startswith("<i ") else 0
        return f"<span class='i'>{x[:k]}<span>{x[k:]}</span></span>"
    return ("<div class='row'><span class='t'>" + title + "</span>"
            + "".join(item(x) for x in items) + "</div>")


# The legend (2026-12-01, rewritten): three short rows above the tree, in the
# page's current words (counted, not "seen"; tags; no entry for results saved
# before pair counts, nor for the rare grey "·" cell, no pairs to read: its
# hover says it). Everything else is in the hovers. new_after: what a new
# clade is measured against ("26B"), from build().
def _short_legend(new_after=None) -> str:
    ring = lambda col: f"border:2px solid {col}"                      # noqa: E731
    tag = lambda cls, txt: f"<span class='{cls}' style='margin-left:0'>{txt}</span>"   # noqa: E731
    return (
        "<div class='lg lgs'>"
        + _lrow("Cells", [
            "<b>k/n</b> samples counted / samples read · counted = its co-occurrences on 2 or more "
            "amplicons · co-occurrence = two of its own mutations on the same read",
            _chip(S_YES, "2/8") + "counted",
            _chip(S_YES + _LOWQ_CELL, "1/8") + "thin samples only",
            _chip(S_SINGLE, "0/8") + "seen, none counted",
            _chip(S_NO, "0/8") + "not seen",
            _chip(S_OPEN, "0/4") + "undecided",
        ])
        + _lrow("Rows", [
            _ld(f"background:{GREEN}", "in panel, confirmed"),
            _ld(ring(GREEN), "in panel, not confirmed"),
            _ld(f"background:{AMBER}", "in panel, not seen"),
            _ld(f"background:{RED}", "Add"),
            _ld(ring(RED), "Watch"),
            _ld(ring("#d1d5db"), "fading, covered or not counted"),
        ])
        + _lrow("Tags", [
            tag("chip", "OT") + " officially tracked",
            tag("ncl", "25C") + " Nextstrain clade that starts here",
            tag("ncl new", "26F new") + (f" named after {_e(new_after)}" if new_after
                                         else " not in the tree this app was set up with"),
            "<span style='color:#166534'>◆</span> panel lineage ± 1 change",
            f"<span style='color:{BLUE}'>◇</span> branch without a name",
            "<span class='dim'>hover anything for its numbers · click a cell for its details, "
            "a name for its evidence</span>",
        ])
        + "</div>")


# ── the structural tree (left column): same rows and look, no evidence ──
_TREE_CSS = """
<style>
body { margin:0; padding:2px 2px 4px; background:transparent;
       font-family:"Source Sans Pro","Source Sans 3",-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;
       color:#31333f; }
.vt { font-size:14px; }
.vt td { height:28px; border-bottom:none; }
.vt tr.sp td { height:21px; }
.vt .spl { font-size:11.5px; max-width:210px; }
.vt .par { font-size:11.5px; }
.vt .grp-root { font-size:11.5px; }
.lg { font-size:12px; margin-top:6px; line-height:1.6; }
#tip { position:fixed; z-index:10; display:none; max-width:300px; padding:5px 8px; border-radius:6px;
       background:#31333f; color:#fff; font-size:12px; pointer-events:none; white-space:pre-line; }
</style>
"""

_TIP_JS = """
<div id="tip"></div>
<script>
var tip = document.getElementById("tip");
document.addEventListener("mousemove", function (e) {
  var t = e.target.closest ? e.target.closest("[data-tip]") : null;
  if (!t) { tip.style.display = "none"; return; }
  tip.textContent = t.getAttribute("data-tip"); tip.style.display = "block";
  var w = tip.offsetWidth, h = tip.offsetHeight, x = e.clientX + 12, y = e.clientY + 14;
  if (x + w > window.innerWidth - 4) x = Math.max(4, e.clientX - w - 12);
  if (y + h > window.innerHeight - 4) y = Math.max(4, e.clientY - h - 12);
  tip.style.left = x + "px"; tip.style.top = y + "px";
});
document.addEventListener("mouseleave", function () { tip.style.display = "none"; });
</script>
"""


def build_tree(rows, ot=()) -> tuple:
    """The panel tree alone (left column): (html, height in px)."""
    ot = set(ot)
    body, h = [], 0
    for r in rows:
        v, kind = r["node"], r["kind"]
        chips = " <span class='chip'>OT</span>" if v in ot and kind not in ("spine", "group") else ""
        if r.get("parents"):
            chips += (f"<span class='par' data-tip='{_e(r.get('parents_tip', ''))}'>"
                      f"{_e(r['parents'])}</span>")
        if kind == "group":
            name = f"<span class='grp-root'>{_e(r['label'])}</span>"
            body.append(f"<tr class='sp'>{_tree_cell(r, GREY, 'spine', name, r.get('tip', ''))}</tr>")
            h += 21
        elif kind == "spine":
            name = f"<span class='spl'>{_e(r['label'])}</span>{chips}"
            body.append(f"<tr class='sp'>{_tree_cell(r, GREY, 'spine', name, r['label'])}</tr>")
            h += 21
        elif kind in ("panel", "panel_ot", "finding"):
            name = f"<span class='nm'>{_e(v)}</span>{chips}"
            body.append(f"<tr>{_tree_cell(r, '#1f2430', 'filled', name, f'{v}: in your panel')}</tr>")
            h += 28
        else:
            name = f"<span style='color:{TRACKED}'>{_e(v)}</span>{chips}"
            body.append(f"<tr>{_tree_cell(r, TRACKED, 'ring', name, f'{v}: OT, not selected')}</tr>")
            h += 28
    legend = ("<div class='lg'><span class='i'><i class='d' style='background:#1f2430'></i>in your panel</span> · "
              f"<span class='i'><i class='d' style='border:2px solid {TRACKED}'></i>OT, not selected</span> · "
              "<span class='chip' style='margin:0'>OT</span> officially tracked</div>")
    html_ = (CSS + _TREE_CSS + f"<table class='vt'><tbody>{''.join(body)}</tbody></table>"
             + legend + _TIP_JS)
    return html_, h + 60


# ── Streamlit component ────────────────────────────────────────────────────
_FRONTEND = Path(__file__).parent / "variants_table_frontend"
_COMPONENT = None


# Click behaviour, sent with every render (index.html runs it once per
# change): "+ Add", a city code, and unfolding a group / "± 1 change" tag.
CLICK_JS = """
window.vtClick = function (e, send, sendHeight) {
  var b = e.target.closest("[data-add]");
  if (b) {
    b.disabled = true; b.textContent = "adding…";
    send("streamlit:setComponentValue",
         {value: {add: b.getAttribute("data-add"), t: Date.now()}, dataType: "json"});
    return;
  }
  // a row's name: open that lineage in step 4, Assess (2026-11-20)
  var a = e.target.closest("[data-assess]");
  if (a) {
    send("streamlit:setComponentValue",
         {value: {assess: a.getAttribute("data-assess"), t: Date.now()}, dataType: "json"});
    return;
  }
  var c = e.target.closest("[data-city]");
  if (c) {
    send("streamlit:setComponentValue",
         {value: {city: c.getAttribute("data-city"), t: Date.now()}, dataType: "json"});
    return;
  }
  // any cell of a city column picks that city, so there's no need to
  // scroll back to the header codes (2026-10-08)
  // a cell also opens its row's details for that city (2026-10-20): the
  // details stay open across the redraw that the city change triggers
  var td = e.target.closest("td.cc");
  if (td && td.parentNode) {
    var tr = td.parentNode, gid = tr.getAttribute("data-gid");
    var own = Array.prototype.slice.call(tr.querySelectorAll("td.cc"));
    var heads = document.querySelectorAll("th.cc [data-city]");
    var i = own.indexOf(td);
    if (gid) {
      window.vtOpen[gid] = true;
      document.querySelectorAll(".g-" + gid).forEach(function (r) { r.classList.remove("hid"); });
      document.querySelectorAll("[data-grp='" + gid + "'] .arr").forEach(function (a) {
        a.textContent = "▾";
      });
      sendHeight();
      if (typeof window.wkEnd === "function") window.wkEnd();
    }
    if (own.length === heads.length && i >= 0 && !td.classList.contains("sel")) {
      send("streamlit:setComponentValue",
           {value: {city: heads[i].getAttribute("data-city"), t: Date.now()}, dataType: "json"});
    }
    return;
  }
  var g = e.target.closest("[data-grp]");
  if (g) {
    var id = g.getAttribute("data-grp"), open = false;
    document.querySelectorAll(".g-" + id).forEach(function (r) {
      open = r.classList.toggle("hid") === false;
    });
    document.querySelectorAll("[data-grp='" + id + "'] .arr").forEach(function (a) {
      a.textContent = open ? "▾" : "▸";
    });
    window.vtOpen[id] = open;
    sendHeight();
    if (open && typeof window.wkEnd === "function") window.wkEnd();
  }
};

// open details / groups stay open when the table is redrawn (a city click
// sends new html, which replaces the whole table) — 2026-10-13
window.vtOpen = window.vtOpen || {};

// the weeks of the details scroll in their own box (.wkbox): put the newest
// week in view, which is its right end (2026-12-08). A hidden box measures 0,
// so this runs after the details are shown.
window.wkEnd = function () {
  document.querySelectorAll(".wkbox[data-wkt]").forEach(function (b) {
    if (b.scrollWidth > b.clientWidth) { b.scrollLeft = b.scrollWidth; }
  });
};
window.vtReopen = function () {
  Object.keys(window.vtOpen).forEach(function (id) {
    var open = window.vtOpen[id];
    document.querySelectorAll(".g-" + id).forEach(function (r) {
      r.classList.toggle("hid", !open);
    });
    document.querySelectorAll("[data-grp='" + id + "'] .arr").forEach(function (a) {
      a.textContent = open ? "▾" : "▸";
    });
  });
  if (typeof window.sendHeight === "function") window.sendHeight();
};
if (!window.vtObs) {
  var root = document.getElementById("root") || document.body;
  window.vtObs = new MutationObserver(function (muts) {
    if (muts.some(function (m) { return m.target === root; })) window.vtReopen();
  });
  window.vtObs.observe(root, {childList: true});
}
window.vtReopen();
// the frame follows the table's height (2026-10-28): a view drawn with its
// details already open (Investigate a variant) was measured before the
// details' layout settled, and the frame cut the weeks calendar
if (!window.vtRO && window.ResizeObserver) {
  window.vtRO = new ResizeObserver(function () {
    if (typeof window.sendHeight === "function") window.sendHeight();
  });
  window.vtRO.observe(document.body);
}
setTimeout(function () {
  if (typeof window.sendHeight === "function") window.sendHeight();
  if (typeof window.wkEnd === "function") window.wkEnd();
}, 300);
"""


def render(view_html: str, key: str):
    """Show the view; returns the last click, {"add": node, "t": ms} or
    {"city": name, "t": ms} (it stays the value on later reruns — compare t)."""
    global _COMPONENT
    if _COMPONENT is None:
        import streamlit.components.v1 as components
        _COMPONENT = components.declare_component("variants_table", path=str(_FRONTEND))
    return _COMPONENT(html=view_html, js=CLICK_JS, key=key, default=None)

def investigate_view(v, judged, cities, sel, in_panel=False, current_panel=(),
                     clinical=None, pango_parent=None, dates=None) -> str:
    """Step 4 (Evidence), "Check in data" (2026-10-27): the lineage as
    one row of the tree — the same overview (status and weeks), cells and
    details, from process.variant_explorer.judge — with its details open."""
    pc = (judged or {}).get("per_city") or {}
    wk = (judged or {}).get("weekly")
    sel = sel if sel in cities else (cities[0] if cities else sel)
    n_cols = len(cities) + 3
    head = ("<tr><th>Lineage</th><th style='padding-left:8px'>Overview · all cities</th>"
            + "".join(f"<th class='cc{' sel' if c == sel else ''}'><button data-city='{_e(c)}' "
                      f"data-tip='{_e(city_name(c))} — click to show this city in the details'>"
                      f"{_e(city_code(c))}</button></th>" for c in cities)
            + "<th style='width:100%'></th></tr>")
    r = {"depth": 0, "guides": [], "last": True, "has_children": False}
    if in_panel:
        ov, ovtip, dcol, ncol, dk = _panel_overview(pc, cities, wk)
        cells = _panel_cells(v, pc, cities, sel)
        tip = f"{v}: in the panel"
    else:
        f = {"status": "new", "weekly": wk, "grade": (judged or {}).get("grade"),
             "per_city": {c: {"days": 0, "check": x, "investigate": True} for c, x in pc.items()}}
        _k, ov, ovtip, dcol, ncol, dk = _finding_overview(v, f, cities, set(current_panel or ()))
        cells = _finding_cells(v, f, cities, sel)
        tip = f"{v}: not in the panel"
    ov = f"<span data-tip='{_e(ovtip).replace(chr(10), '&#10;')}'>{ov}</span>" if ovtip else ov
    name = f"<span class='nm' style='color:{ncol}'>{_e(v)}</span>"
    # the recap stays closed here (2026-12-01): whoever comes from the tree
    # has just read it there; "recap" opens it for a lineage typed in directly
    has_det = any((x or {}).get("timeline") for x in pc.values())
    more = ("<span data-grp='det-inv' style='cursor:pointer;color:#1d4ed8;font-size:12.5px'>recap "
            "<span class='arr'>▸</span></span>" if has_det else "")
    row = (f"<tr data-gid='det-inv'>{_tree_cell(r, dcol, dk, name, tip)}<td class='ov'>{ov}</td>"
           f"{cells}<td>{more}</td></tr>")
    det = ""
    if has_det:
        det = _detail_row("det-inv", v, pc, cities, sel, n_cols, found=not in_panel,
                          clin=clinical, parent=pango_parent, tables=False, dates=dates)
    return (CSS + _frames_note({v: {"weekly": wk}} if wk else {}, {}, dates)
            + f"<div class='vtw'><table class='vt'><thead>{head}</thead>"
              f"<tbody>{row}{det}</tbody></table></div>")
