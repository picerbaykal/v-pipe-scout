"""components/assess_ui.py

'Assess one lineage' (2026-11-20): step 4 of the page. One picker, and for the
lineage picked, everything the page knows about it, in the order of the
questions:

  1 · Is it in the data?    "Check in data": the worker reads it in the run's
                            cities; drawn as one row of the tree, with the
                            tree's rules, its details open
  2 · Its signal per week   the co-occurrence and mutation heatmaps, one city
  3 · What the tree says    its ★ markers, where it belongs, near-identical
                            lineages, and how its markers were chosen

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


def split_blocks(blocks):
    """(regions to show, regions held back) for the heatmaps (2026-11-20).

    The deep scan hands over one block per sublineage it saw, so the same
    region comes many times and most hold no mutation of the lineage's own
    (PJ.2.1, Lugano: 23 regions, 14 of them 22,775-23,075 "shared only").
    Shown: the regions with a mutation of its own (★), the ones the assessment
    rests on; a region whose mutations are all inside another shown region is
    dropped. Held back, behind a switch: the regions with shared mutations
    only, without repeats. Both in genome order. Pure."""
    def uniq(bs):
        keep = []
        for b in sorted(bs, key=lambda b: -len(b.get("discriminating") or [])):
            ms = set(b.get("discriminating") or [])
            if ms and not any(ms <= set(k.get("discriminating") or []) for k in keep):
                keep.append(b)
        return sorted(keep, key=lambda b: min(_pos(m) for m in b["discriminating"]))
    star = [b for b in (blocks or []) if any((b.get("mut_star") or {}).values())]
    rest = [b for b in (blocks or []) if not any((b.get("mut_star") or {}).values())]
    return uniq(star), uniq(rest)


def _signal(name, blocks, ev, client, cities, start_date, end_date, default_city, key_prefix):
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
    # the regions with a mutation of its own; the rest behind a switch
    b, held = split_blocks(b_all)
    n_drop = len(b_all) - len(b) - len(held)
    if held:
        if st.toggle(f"Also show {len(held)} region{'s' if len(held) != 1 else ''} with shared "
                     "mutations only (none of its own)", value=not b,
                     key=f"{key_prefix}_shared"):
            b = b + held
    if n_drop > 0:
        st.caption(f"{n_drop} repeated region{'s' if n_drop != 1 else ''} left out "
                   "(the same mutations, seen through another sublineage).")
    if not b:
        st.caption(f"{name} has no region with a mutation of its own here.")
        return
    from components.scanner_heatmap import render_clade_heatmap
    dr = (date.fromisoformat(str(start_date)[:10]), date.fromisoformat(str(end_date)[:10]))
    st.caption("Per week: which base combinations sit on the same reads (co-occurrence) and how "
               "frequent each mutation is. Each region loads when you switch it on. This shows; "
               "it does not count.")
    render_clade_heatmap(clade_node=name, shared_mutations=[], member_blocks=b,
                         client=client, location=city, date_range=dr, evidence_days=ev(city))


def render_assess(pango_loader, client=None, panel=None, cities=None, start_date=None,
                  end_date=None, celery_app=None, quality=None, clinical=None,
                  pango_parent=None, scanner_results=None, default_city=None,
                  scanning=False, key_prefix="acooc_assess"):
    """cities, start_date, end_date: the run's (or, before a run, the left
    side's). quality: {city: sample_qc} of the run. scanner_results: the deep
    scan's, {} while it runs."""
    st.markdown("#### Assess one lineage")
    st.caption("One lineage, everything the page knows about it: is it in your cities' data, "
               "how its signal looks week by week, and what the Pango tree says. Works for a "
               "candidate from step 3, a panel lineage, or any lineage you type; no run needed "
               "for part 3.")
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

    st.markdown("##### 2 · Its signal per week")
    _signal(pick,
            lambda c: (blocks_by.get(c) or {}).get(pick) or marker_blocks(pick, pango_loader, panel),
            lambda c: (days_by.get(c) or {}).get(pick),
            client, cities, start_date, end_date, default_city, key_prefix)

    st.markdown("##### 3 · What the tree says")
    _facts(r, pango_loader)
    try:
        _funnel(pick, pango_loader, panel)
    except Exception as e:                          # never break the view
        st.caption(f"(marker steps unavailable: {e})")
