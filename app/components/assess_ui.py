"""components/assess_ui.py

'Assess one lineage' (2026-11-20): step 4 of the page. One picker, and for the
lineage picked, everything the page knows about it, in the order of the
questions:

  1 · Is it in the data?    "Check in data": the worker reads it in the run's
                            cities; drawn as one row of the tree, with the
                            tree's rules, its details open
  2 · Its signal per week   the co-occurrence and mutation heatmaps, one city
                            (folded: opened when one wants to look closer)
  3 · What the tree says    its ★ markers, where it belongs, near-identical
                            lineages, and how its markers were chosen

Under part 1, a warning when a ★ marker or specific pair of the lineage is never
found and a primer of its amplicon carries another of its mutations: a
possible false negative (process/primer_sites.py), with a sketch behind
"Show where".

Until then these were two tabs with a picker each, "Investigate a variant"
(components/variant_explorer_ui.py: 3 and 1) and "Signal over time"
(components/signal_over_time_ui.py: 2), under "Look-up". Their pieces are used
here unchanged, so every answer is the one those tabs gave.

The picker lists the deep scan's lineages first (most reads first), then the
panel, the run's recurring unassigned patterns, then every Pango lineage. A
click on a lineage's name in the tree (step 3) opens it here: the page puts
the name in st.session_state[f"{key_prefix}_pick"].
"""
from __future__ import annotations

from datetime import date

import streamlit as st

from components.signal_over_time_ui import NOVEL_PREFIX, _scan_index
from components.variant_explorer_ui import _check_section, _funnel, _pill
from process.variant_explorer import investigate_variant, marker_blocks


def _facts(r, pango_loader):
    """The lineage's place in the tree, in one box (as 'Investigate a variant'
    showed it)."""
    lines = [f"<b>Markers:</b> {r['reason']}"]
    if r["parent"]:
        raw = pango_loader.get_raw_data()
        chain, cur = [], r["parent"]
        while cur and cur not in chain and len(chain) < 40:
            chain.append(cur)
            cur = (raw.get(cur) or {}).get("parent") or ""
        lines.append("<span style='color:#6b7280;'>Belongs to:</span> <b>" + chain[0] + "</b>"
                     + "".join(f" <span style='color:#9ca3af'>›</span> {x}" for x in chain[1:]))
    if r["oscillates_with"]:
        lines.append(
            "<span style='color:#6b7280;'>Near-identical to (can't be told apart):</span> "
            f"<span style='background:#fdf4e6;color:#ba7517;padding:0 6px;border-radius:8px;'>"
            f"{', '.join(r['oscillates_with'][:6])}</span>")
    if r["children"]:
        lines.append("<span style='color:#6b7280;'>Descendants:</span> "
                     + ", ".join(r["children"][:6]))
    st.markdown("<div style='border:0.5px solid #e5e7eb;border-radius:8px;padding:8px 12px;"
                "font-size:12.5px;line-height:1.9;margin-top:4px;'>" + "<br>".join(lines)
                + "</div>", unsafe_allow_html=True)


def _pos(m):
    d = ""
    for ch in str(m):
        if not ch.isdigit():
            break
        d += ch
    return int(d) if d else 0


def pairs_from(pv) -> set:
    """The specific pairs of one lineage ("22865T+22883A": two of its mutations
    that only its family has together) from a check result of any kind
    ({markers, pairs, per_date}): its "pairs" list, else the pair cells of its
    counts. Pure."""
    pv = pv or {}
    out = {str(k) for k in (pv.get("pairs") or []) if "+" in str(k)}
    if not out:
        for cells in (pv.get("per_date") or {}).values():
            out |= {str(k) for k in (cells or {}) if "+" in str(k)}
    return out


def split_blocks(blocks, pairs=None, member=""):
    """(regions to show, regions held back) for the heatmaps (2026-11-20).

    The deep scan hands over one block per sublineage it saw, so the same
    region comes many times and most hold no mutation of the lineage's own
    (PJ.2.1, Lugano: 23 regions, 14 of them 22,775-23,075 "shared only").
    Shown: the regions the assessment rests on, which are
      - a region with a mutation of its own (a ★ marker), and
      - a region holding both mutations of one of its specific pairs: neither
        is a ★ alone, but together only its family has them (`pairs`, from
        its check). A pair no block holds gets a region of its own.
    A region whose mutations are all inside another shown region is dropped.
    Held back, behind a switch: the other regions, without repeats. Both in
    genome order. Pure."""
    pairs = [tuple(p.split("+")) for p in (pairs or ())]

    def has_pair(ms):
        return any(all(m in ms for m in p) for p in pairs)

    def uniq(bs):
        keep = []
        for b in sorted(bs, key=lambda b: -len(b.get("discriminating") or [])):
            ms = set(b.get("discriminating") or [])
            if ms and not any(ms <= set(k.get("discriminating") or []) for k in keep):
                keep.append(b)
        return sorted(keep, key=lambda b: min(_pos(m) for m in b["discriminating"]))

    blocks = list(blocks or [])
    used = [b for b in blocks if any((b.get("mut_star") or {}).values())
            or has_pair(set(b.get("discriminating") or []))]
    rest = [b for b in blocks if not any(b is u for u in used)]
    # pairs no block holds (a lineage the scan did not report has ★ regions only)
    loose = sorted({m for p in pairs for m in p
                    if not any(all(x in set(b.get("discriminating") or []) for x in p) for b in used)},
                   key=_pos)
    group = []
    for m in loose + [None]:
        if m is not None and (not group or _pos(m) - _pos(group[0]) <= 400):
            group.append(m)
            continue
        if group and has_pair(set(group)):
            used.append({"member": member or "specific pair", "discriminating": group, "reads": 0,
                         "mut_star": {x: False for x in group}})
        group = [m] if m is not None else []
    return uniq(used), uniq(rest)


def _signal(name, blocks, ev, client, cities, start_date, end_date, default_city, key_prefix,
            pairs=None):
    """The heatmaps of one lineage or pattern in one city."""
    if not (cities and start_date and end_date and client):
        st.caption("Select cities and dates on the left to see its signal.")
        return
    idx = cities.index(default_city) if default_city in cities else 0
    city = st.selectbox("City", cities, index=idx, key=f"{key_prefix}_city")
    b_all = blocks(city)
    if not b_all:
        st.caption(f"{name} has no ★ marker: nothing specific to show.")
        return
    # the regions the assessment rests on; the rest behind a switch
    b, held = split_blocks(b_all, pairs, name)
    n_drop = max(0, len(b_all) - len(b) - len(held))
    st.caption("Shown: the regions the assessment uses, those with a ★ mutation of its own or "
               "with one of its specific pairs (two mutations only its family has together)."
               + ("" if pairs else " Its specific pairs are not known yet: they are once it "
                  "has been checked (part 1), so only ★ regions are listed."))
    if held:
        if st.toggle(f"Also show {len(held)} other region{'s' if len(held) != 1 else ''} "
                     "(shared mutations only, not used in the assessment)", value=not b,
                     key=f"{key_prefix}_shared"):
            b = b + held
    if n_drop > 0:
        st.caption(f"{n_drop} repeated region{'s' if n_drop != 1 else ''} left out "
                   "(the same mutations, seen through another sublineage).")
    if not b:
        st.caption(f"{name} has no region the assessment uses here.")
        return
    from components.scanner_heatmap import render_clade_heatmap
    dr = (date.fromisoformat(str(start_date)[:10]), date.fromisoformat(str(end_date)[:10]))
    st.caption("Per week: which base combinations sit on the same reads (co-occurrence) and how "
               "frequent each mutation is. Each region loads when you switch it on. This shows; "
               "it does not count.")
    render_clade_heatmap(clade_node=name, shared_mutations=[], member_blocks=b,
                         client=client, location=city, date_range=dr, evidence_days=ev(city),
                         pairs=sorted(pairs or ()))


def false_negative_cases(name, pango_loader, markers, pvs, pairs):
    """(cases, why): the possible false negatives of one lineage (process
    .primer_sites.false_negatives) from the checks the page has of it, and one
    line saying what was looked at when there is no warning."""
    if not pvs:
        return [], ""
    from process.primer_sites import false_negatives, load_primers, primer_report
    from process.amplicons import get_inserts
    ins = get_inserts() or None
    prim = load_primers()
    if not ins or not prim:
        return [], "Primer sites: the primer or amplicon file was not found."
    r = primer_report(pango_loader.get_signature(name) or [], prim, ins, markers, pairs)
    try:
        from process.cooc import _check_cfg
        c = _check_cfg()
    except Exception:
        c = {}
    seen = []
    cases = false_negatives(r, prim, ins, pvs, int(c.get("min_cov", 100)),
                            float(c.get("present_freq", 0.05)), int(c.get("pair_min_hit", 50)),
                            seen=seen)
    if cases:
        return cases, ""
    n_site = len(r.get("sites") or [])
    if not seen:
        return [], (f"Primer sites: {n_site} of {name}'s mutations lie under a primer; no ★ marker "
                    "or specific pair depends on those amplicons alone.")
    return [], "Primer sites: " + " · ".join(
        f"{x['label']} (amplicon {', '.join(str(a) for a in x['amplicons'])}) found in "
        f"{x['found']} of {x['samples']} samples" for x in seen[:6]) + "."


def warning_lines(name, case) -> list:
    """The warning of one amplicon, line by line. Pure."""
    amps = case["amplicons"]
    out = [f"**False negative possible · amplicon{'s' if len(amps) > 1 else ''} "
           + ", ".join(str(a) for a in amps) + "**"]
    for it in case["items"]:
        out.append(f"{it['label']}{' together' if it['pair'] else ''}: found in 0 of "
                   f"{it['samples']} samples")
    by = {}
    for x in case["sites"]:
        by.setdefault(x["primer"], []).append(
            f"{x['mutation']} (" + ("on its tip" if x["from_3p"] == 0 else
                                    f"{x['from_3p']} base{'s' if x['from_3p'] != 1 else ''} "
                                    "from its tip") + ")")
    for pr, ms in by.items():
        out.append(f"{pr} carries {', '.join(ms)} of {name}")
    out.append(f"Amplicon{'s' if len(amps) > 1 else ''} {', '.join(str(a) for a in amps)} "
               f"{'have' if len(amps) > 1 else 'has'} reads, but possibly none from {name}")
    return out


def sketch_html(sk) -> str:
    """The amplicon of one warning, to scale: its two primers (red: the one
    carrying a mutation of the lineage, named under it), the marker or pair
    above the bar, and under it each neighbouring amplicon that reads the
    mutation under the primer (dot). Pure."""
    if not sk:
        return ""
    boxes = [sk["main"]] + list(sk["neighbours"])
    lo, hi = min(b["start"] for b in boxes), max(b["end"] for b in boxes)
    span = max(1, hi - lo + 1)
    pc = lambda q: 100.0 * (q - lo) / span                                    # noqa: E731
    lab = ("position:absolute;transform:translateX(-50%);white-space:nowrap;"
           "font:12px ui-monospace,Menlo,monospace;color:#111827;")

    def bar(b, top, hit=()):
        h = [f"<div style='position:absolute;left:{pc(b['start']):.2f}%;"
             f"width:{pc(b['end'] + 1) - pc(b['start']):.2f}%;top:{top}px;height:14px;"
             "background:#e5e7eb;border-radius:4px'></div>"]
        for side in ("LEFT", "RIGHT"):
            s, e = b[side.lower()]
            h.append(f"<div style='position:absolute;left:{pc(s):.2f}%;"
                     f"width:{pc(e + 1) - pc(s):.2f}%;top:{top}px;height:14px;border-radius:4px;"
                     f"background:{'#dc2626' if side in hit else '#6b7280'}'></div>")
        return h

    def row(name, inner, height):
        return ("<div style='display:flex;align-items:flex-start'>"
                f"<div style='flex:none;width:96px;font-size:12px;color:#6b7280;"
                f"padding-top:{height[1]}px'>{name}</div>"
                f"<div style='flex:1;position:relative;height:{height[0]}px;margin-right:48px'>"
                + "".join(inner) + "</div></div>")

    m = sk["main"]
    inner = bar(m, 22, sk["hit"])
    for it in sk["items"]:
        qs = it["positions"]
        for q in qs:
            inner.append(f"<div style='position:absolute;left:{pc(q):.2f}%;top:17px;width:2px;"
                         "height:24px;background:#111827'></div>")
        if it["pair"]:
            inner.append(f"<div style='position:absolute;left:{pc(min(qs)):.2f}%;"
                         f"width:{pc(max(qs)) - pc(min(qs)):.2f}%;top:17px;height:1px;"
                         "background:#111827'></div>")
        inner.append(f"<div style='{lab}left:{pc(sum(qs) / len(qs)):.2f}%;top:0'>{it['label']}</div>")
    names = {}
    for x, q in sk["under"]:
        names.setdefault(q, x)
    side_of = {s: f"{m['amplicon']}_{s}" for s in sk["hit"]}
    for q, x in sorted(names.items()):
        pr = next((side_of[s] for s in sk["hit"] if m[s.lower()][0] <= q <= m[s.lower()][1]), "")
        inner.append(f"<div style='{lab}left:{pc(q):.2f}%;top:40px;color:#b91c1c'>{x}"
                     + (f" · {pr}" if pr else "") + "</div>")
    out = [row(f"amplicon {m['amplicon']}", inner, (62, 20))]
    for b in sk["neighbours"]:
        inner = bar(b, 6)
        for q in sorted(names):
            if b["left"][1] < q < b["right"][0]:
                inner.append(f"<div style='position:absolute;left:{pc(q):.2f}%;top:8px;width:10px;"
                             "height:10px;margin-left:-5px;border-radius:50%;background:#111827;"
                             "border:2px solid #fff;box-sizing:content-box;margin-top:-2px'></div>")
                inner.append(f"<div style='{lab}left:{pc(q):.2f}%;top:24px'>{names[q]}</div>")
        out.append(row(f"amplicon {b['amplicon']}", inner, (44, 4)))
    return "<div style='padding:6px 0 2px'>" + "".join(out) + "</div>"


def render_assess(pango_loader, client=None, panel=None, cities=None, start_date=None,
                  end_date=None, celery_app=None, quality=None, clinical=None,
                  pango_parent=None, scanner_results=None, default_city=None,
                  scanning=False, key_prefix="acooc_assess", checks_of=None):
    """cities, start_date, end_date: the run's (or, before a run, the left
    side's). quality: {city: sample_qc} of the run. scanner_results: the deep
    scan's, {} while it runs. checks_of(lineage) -> its check results as the
    tree has them, one {markers, pairs, per_date} per city, or None."""
    st.markdown("#### Assess one lineage")
    st.caption("One lineage, everything the page knows about it: is it in your cities' data, "
               "how its signal looks week by week, and what the Pango tree says. Works for a "
               "candidate from step 3, a panel lineage, or any lineage you type; no run needed "
               "for parts 3 and 4.")
    cities = list(cities or [])
    panel = list(panel or [])
    if scanning:
        st.caption("⏳ The deep scan is still running: the lineages it finds are listed first "
                   "when it is done.")
        scanner_results = {}
    blocks_by, days_by, found, novel = _scan_index(scanner_results)
    every = sorted(pango_loader.get_raw_data().keys())
    first = found + [p for p in panel if p not in found]
    options = first + [NOVEL_PREFIX + k for k in novel] + [x for x in every if x not in set(first)]

    k_pick = f"{key_prefix}_pick"
    if st.session_state.get(k_pick) not in options:      # a name from an older run or tree
        st.session_state.pop(k_pick, None)
    pick = st.selectbox("Lineage or pattern", options, index=None,
                        placeholder="Pick or type a lineage…", key=k_pick,
                        label_visibility="collapsed")
    if found:
        st.caption(f"Found by the deep scan: {', '.join(found[:8])}"
                   + (" …" if len(found) > 8 else "") + " — listed first.")
    if cities and start_date and end_date:
        st.caption(f"Uses {len(cities)} {'city' if len(cities) == 1 else 'cities'} · "
                   f"{str(start_date)[:10]} – {str(end_date)[:10]}")
    if not pick:
        return

    # an unassigned pattern: no lineage, so only its signal
    if pick.startswith(NOVEL_PREFIX):
        lab = pick[len(NOVEL_PREFIX):]
        muts = novel[lab]
        blocks = [{"member": "novel pattern", "discriminating": muts, "reads": 0,
                   "mut_star": {m: True for m in muts}}]
        st.markdown(f"**{lab}** · an unassigned pattern: no lineage carries it, so there is "
                    "nothing to check or look up, only its signal.")
        _signal(lab, lambda _c: blocks, lambda _c: None, client, cities, start_date, end_date,
                default_city, key_prefix)
        return

    r = investigate_variant(pick, pango_loader, panel=panel)
    if not r.get("found"):
        st.info(r.get("reason", "Not found."))
        return
    badge = (_pill("#e6f4ef", "#0f6e56", f"★ {len(r['markers'])} markers") if r["detectable"]
             else _pill("#f3f4f6", "#6b7280", "no ★ marker"))
    recomb = (" " + _pill("#f3e8f1", "#8a4e82", "recombinant")) if r["is_recombinant"] else ""
    panel_b = (" " + _pill("#e6f0f9", "#185fa5", "in panel")) if r["in_panel"] else ""
    st.markdown(f"<div style='font-size:16px;font-weight:600;margin-top:4px;'>{r['name']} "
                f"{badge}{recomb}{panel_b}</div>", unsafe_allow_html=True)

    # every check the page has of this lineage: the tree's and this tab's own
    try:
        pvs = list(checks_of(pick) or []) if checks_of else []
    except Exception:
        pvs = []
    pvs += [x for x in ((st.session_state.get(f"{key_prefix}_check") or {}).get("raw")
                        or {}).values() if x]
    pairs = set()
    for _pv in pvs:
        pairs |= pairs_from(_pv)
    try:
        cases, why = false_negative_cases(pick, pango_loader, r.get("markers") or [], pvs, pairs)
    except Exception as e:                          # never break the view
        cases, why = [], f"Primer sites: could not be checked ({e})."

    st.markdown("##### 1 · Is it in the data?")
    if not r["detectable"]:
        st.caption(f"{pick} has no ★ marker: every mutation it has is shared with another panel "
                   "lineage or common outside its family, so reads cannot tell it apart. It "
                   "cannot be checked.")
    elif not (cities and start_date and end_date and celery_app):
        st.warning("To check it in the data, select **cities** and **dates** on the left "
                   "(after ▶ Run: wait for the panel check to finish).")
    else:
        st.caption("The worker reads it in each city (and 7 weeks back, for the weeks squares); "
                   "the page judges it with the tree's rules and draws it as a tree row. For a "
                   "lineage already in the tree this is the same answer.")
        _check_section(pick, panel, cities, start_date, end_date, celery_app, key_prefix,
                       pango_loader=pango_loader, quality=quality, clinical=clinical,
                       pango_parent=pango_parent)

    # next to the check's answer (2026-11-20): a marker or pair that is never
    # found, on an amplicon whose primer carries another mutation of the lineage
    if why:
        st.caption(why)
    for case in cases:
        st.warning("  \n".join(warning_lines(pick, case)))
        pic = sketch_html(case.get("sketch"))
        if pic:
            with st.expander("Show where · amplicon "
                             + ", ".join(str(a) for a in case["amplicons"]), expanded=False):
                st.markdown(pic, unsafe_allow_html=True)

    # folded (2026-11-20): the heatmaps are for looking closer, the answer is
    # part 1. Each region inside still loads only when switched on.
    st.markdown("##### 2 · Its signal per week")
    with st.expander("Show the heatmaps", expanded=False):
        _signal(pick,
                lambda c: (blocks_by.get(c) or {}).get(pick) or marker_blocks(pick, pango_loader, panel),
                lambda c: (days_by.get(c) or {}).get(pick),
                client, cities, start_date, end_date, default_city, key_prefix, pairs=pairs)

    st.markdown("##### 3 · What the tree says")
    _facts(r, pango_loader)
    try:
        _funnel(pick, pango_loader, panel)
    except Exception as e:                          # never break the view
        st.caption(f"(marker steps unavailable: {e})")
