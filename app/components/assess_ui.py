"""components/assess_ui.py

'Assess one lineage' (2026-11-20): step 4 of the page. One picker, and for the
lineage picked, what the page knows about it, in the order of an assessment
(2026-11-24):

  1 · What we look for   its ★ markers, where it belongs, near-identical
                         lineages; how its markers were chosen, folded
  2 · Is it there?       "Check in data": the worker reads it in the run's
                         cities; drawn as one row of the tree, with the tree's
                         rules. Under it, a marker or specific pair that is
                         never found on an amplicon whose primer carries
                         another mutation of the lineage (process/
                         primer_sites.py), with a sketch
  3 · The evidence       per week, the share of reads of its markers and
                         co-occurrences, by amplicon, with the primers that
                         carry one of its mutations marked (process/
                         assess_evidence.py); the reads of one region, folded
  4 · Decide             add it to the panel, offered as in the tree: confirmed
                         on the last 4 weeks and seen 3 weeks in a row

Until then these were two tabs with a picker each, "Investigate a variant"
(components/variant_explorer_ui.py: 1 and 2) and "Signal over time"
(components/signal_over_time_ui.py: 3), under "Look-up". Their pieces are used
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


def by_amplicon(blocks, inserts):
    """Each region cut where its mutations leave an amplicon (2026-11-24).

    A region groups mutations that lie close together, but a read comes from
    one amplicon, so a co-occurrence table over two amplicons has no read to
    show (PJ.2.1: 17156T on amplicon 55 with 17334T and 17410T on amplicon 56:
    "no read covers all of these positions"). The mutations go to the amplicon
    that holds most of them, then the rest likewise; one outside every insert
    stays alone. inserts: [(name, start, end)]; without them, unchanged. Pure."""
    if not inserts:
        return list(blocks or [])
    out = []
    for b in blocks or []:
        left = sorted(b.get("discriminating") or [], key=_pos)
        groups = []
        while left:
            best = max(([m for m in left if a <= _pos(m) <= e] for _n, a, e in inserts),
                       key=len, default=[])
            best = best or [left[0]]
            groups.append(best)
            left = [m for m in left if m not in best]
        if len(groups) <= 1:
            out.append(b)
            continue
        star = b.get("mut_star") or {}
        for g in sorted(groups, key=lambda g: _pos(g[0])):
            out.append({**b, "discriminating": g, "mut_star": {m: star.get(m, False) for m in g}})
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
    try:                                            # one amplicon per region
        from process.amplicons import get_inserts
        b_all = by_amplicon(b_all, get_inserts())
    except Exception:
        pass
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


MIN_WITNESS = 3      # samples that must carry the mutation under the primer


def under_records(client, cities, d0, d1, mutations) -> list:
    """[{mutation, dateFrom, count, coverage}], one per sample: the mutations
    under a primer, counted wherever a read covers them, in the cities and
    dates given. [] when nothing can be fetched. Kept for the session."""
    if not (client and cities and d0 and d1 and mutations):
        return []
    from components.scanner_heatmap import _fetch_frequencies
    dr = (date.fromisoformat(str(d0)[:10]), date.fromisoformat(str(d1)[:10]))
    out = []
    for city in cities:
        df = _fetch_frequencies(client, city, dr, sorted(mutations))
        out += df.to_dict("records") if df is not None and len(df) else []
    return out


def under_weekly(records) -> dict:
    """{mutation: {week: [reads covering, reads carrying]}}. Pure."""
    from process.assess_evidence import week_of
    out = {}
    for x in records or []:
        c = out.setdefault(x.get("mutation"), {}).setdefault(week_of(x.get("dateFrom")), [0, 0])
        c[0] += int(x.get("coverage") or 0)
        c[1] += int(x.get("count") or 0)
    return out


def under_found(records, min_cov=100, present=0.05, min_hit=50) -> dict:
    """{mutation: (samples found, samples read, median reads)}, with the
    check's own rule for "found". Pure."""
    acc = {}
    for x in records or []:
        cov, hit = int(x.get("coverage") or 0), int(x.get("count") or 0)
        if cov < min_cov:
            continue
        a = acc.setdefault(x.get("mutation"), [0, []])
        a[1].append(cov)
        a[0] += int(hit >= min_hit and hit >= present * cov)
    return {m: (k, len(cv), sorted(cv)[len(cv) // 2]) for m, (k, cv) in acc.items()}


def keep_supported(cases, found, min_witness=MIN_WITNESS) -> list:
    """The cases the samples support (2026-11-24). Where a neighbouring
    amplicon reads the mutation under the primer, that mutation has to be
    found on min_witness samples or more: if it is not there, the primer has
    nothing to fail on, and the marker is missing for another reason (PJ.2.1
    in Basel: 17156T and 17334T both under 1 %). Where no neighbour reads it,
    the case stays: it cannot be checked. Pure."""
    out = []
    for c in cases or []:
        w = read_elsewhere(c)
        if w and not any((found or {}).get(m, (0, 0, 0))[0] >= min_witness for m, _a in w):
            continue
        out.append(c)
    return out


def primer_scope(name, pango_loader, markers, pairs, client, cities, pvs, d1) -> dict:
    """Everything the tab says about primers for one scope: one city, or all
    of them (cities and pvs are that scope's). {"cases": the amplicons to
    report, "found": {mutation under a primer: (samples found, read, median
    reads)}, "weekly": the same per week, "sites": its mutations under a
    primer, "inserts"}. Empty without a check."""
    out = {"cases": [], "found": {}, "weekly": {}, "sites": [], "inserts": []}
    if not pvs:
        return out
    from process.amplicons import get_inserts
    from process.primer_sites import false_negatives, load_primers, primer_report
    ins, prim = get_inserts() or [], load_primers()
    if not ins or not prim:
        return out
    r = primer_report(pango_loader.get_signature(name) or [], prim, ins, markers, pairs)
    try:
        from process.cooc import _check_cfg
        c = _check_cfg()
    except Exception:
        c = {}
    cfg = (int(c.get("min_cov", 100)), float(c.get("present_freq", 0.05)),
           int(c.get("pair_min_hit", 50)))
    sites = [x for x in r.get("sites") or [] if x["reading"] != "unknown"]
    # the mutations under a primer that another amplicon reads inside its insert
    read_too = sorted({x["mutation"] for x in sites
                       if any(a <= _pos(x["mutation"]) <= b and not str(n).endswith(f"_{x['amplicon']}")
                              for n, a, b in ins)})
    days = sorted({d for pv in pvs for d in ((pv or {}).get("per_date") or {})})
    try:
        recs = under_records(client, cities, days[0] if days else None, d1, read_too)
    except Exception:
        recs = []
    found = under_found(recs, *cfg)
    cases = false_negatives(r, prim, ins, pvs, *cfg)
    out.update(cases=keep_supported(cases, found) if recs else cases, found=found,
               weekly=under_weekly(recs), sites=sites, inserts=ins)
    return out


def evidence_html(grid, open_amps=()) -> str:
    """The weekly grid (process.assess_evidence.evidence_grid): a list of the
    lineage's amplicons, each opening to its heatmap (2026-11-24: all open
    made the page crowded). Folded, an amplicon is its name, what it holds,
    and the mutation under its primer if there is one. Open, one row per
    marker, co-occurrence or mutation under its primer; the cell holds the
    share of reads in %. Blue: markers and co-occurrences; violet: a mutation
    under a primer. open_amps: the amplicons where a marker or pair is never
    found; they are shown open and named in red, the others are not. Pure."""
    weeks = grid.get("weeks") or []
    if not weeks or not grid.get("groups"):
        return ""
    width = 300 + 38 * len(weeks)
    cols = (f"display:grid;grid-template-columns:280px repeat({len(weeks)},minmax(34px,1fr));"
            "gap:2px;font-size:11px;align-items:center;")

    def cell(v, n, rgb):
        if v is None:
            return (f"<div title='{n:,} reads' style='height:20px;border-radius:3px;"
                    "border:1px dashed #d1d5db;color:#9ca3af;display:flex;align-items:center;"
                    "justify-content:center'>–</div>")
        a = max(0.04, min(1.0, v / 100.0))
        txt = f"{v:.0f}" if v >= 1 or v == 0 else "<1"
        return (f"<div title='{v} % of {n:,} reads' style='height:20px;border-radius:3px;"
                f"background:rgba({rgb},{a:.2f});color:{'#fff' if v > 60 else '#111827'};"
                f"display:flex;align-items:center;justify-content:center'>{txt}</div>")

    # the row of a mutation under a primer has its own colour, and not red:
    # red is kept for the amplicon that is reported (2026-11-24: 26610G at
    # 100 % on amplicon 87 looked like an alarm, and nothing is wrong there)
    BLUE, RED = "24,95,165", "109,40,217"
    head_w = ["<div></div>"]
    for w in weeks:
        d = date.fromisoformat(w)
        head_w.append(f"<div style='text-align:center;color:#6b7280'>{d.day} {d.strftime('%b')}</div>")
    h = [f"<div style='min-width:{width}px'>"]
    for g in grid["groups"]:
        fires = g["amplicon"] in open_amps
        n_m = sum(1 for r in g["rows"] if r["kind"] == "marker")
        n_p = sum(1 for r in g["rows"] if r["kind"] in ("pair", "specific")) + (g.get("more") or 0)
        what = " · ".join(x for x in (
            f"{n_m} ★ marker{'s' if n_m != 1 else ''}" if n_m else "",
            f"{n_p} co-occurrence{'s' if n_p != 1 else ''}" if n_p else "") if x)
        prim = " · ".join(g.get("short") or g["primer"])
        head = (f"<span style='color:{'#b91c1c' if fires else '#111827'}'>"
                f"{'⚠ ' if fires else ''}amplicon {g['amplicon']}</span>"
                f"<span style='color:#6b7280'> · {what}</span>"
                + (f"<span style='color:{'#b91c1c' if fires else '#6b7280'}'> · {prim}</span>"
                   if prim else ""))
        h.append(f"<details{' open' if fires else ''} style='margin-top:4px'>"
                 f"<summary style='cursor:pointer;font-size:13px' title='{' · '.join(g['primer'])}'>"
                 f"{head}</summary><div style='{cols}padding:4px 0 8px 18px'>" + "".join(head_w))
        for r in g["rows"]:
            pre = "🔗 " if r["kind"] in ("pair", "specific") else ""
            note = (f" <span style='font-family:sans-serif;font-size:11px;color:#6b7280'>{r['note']}"
                    "</span>") if r["note"] else ""
            h.append("<div style='font:12px ui-monospace,Menlo,monospace;padding:3px 6px 3px 10px;"
                     f"white-space:nowrap;overflow:hidden;text-overflow:ellipsis;"
                     f"color:{'#6d28d9' if r['kind'] == 'under' else '#111827'}'>{pre}{r['label']}"
                     f"{note}</div>")
            h += [cell(v, n, RED if r["kind"] == "under" else BLUE)
                  for v, n in zip(r["cells"], r["reads"])]
        if g.get("more"):
            h.append("<div style='grid-column:1/-1;font-size:12px;color:#9ca3af;padding-left:10px'>"
                     f"+ {g['more']} more co-occurrence{'s' if g['more'] != 1 else ''}</div>")
        h.append("</div></details>")
    h.append("</div>")
    bar = ("<span style='display:inline-block;width:90px;height:10px;border-radius:3px;"
           "background:linear-gradient(90deg,rgba({c},0.04),rgba({c},1))'></span>")
    legend = ("<div style='display:flex;align-items:center;gap:8px;margin-top:10px;font-size:12px;"
              "color:#6b7280;flex-wrap:wrap'><span>0 %</span>" + bar.format(c=BLUE)
              + "<span>100 % · markers, co-occurrences</span><span style='margin-left:10px'></span>"
              + bar.format(c=RED) + "<span>mutation under a primer</span>"
              "<span style='margin-left:10px;display:inline-block;width:22px;height:12px;"
              "border-radius:3px;border:1px dashed #d1d5db'></span><span>under 100 reads</span>"
              "<span style='margin-left:10px'>🔗 both on the same reads</span></div>")
    return "<div style='overflow-x:auto'>" + "".join(h) + "</div>" + legend


ALL_CITIES = "All cities together"


def _evidence(name, markers, scope) -> None:
    """Part 3: the weekly grid of one scope (primer_scope's result, with its
    check results under "pvs")."""
    from process.assess_evidence import evidence_grid
    grid = evidence_grid(markers, scope["pvs"], scope["inserts"], scope["sites"], scope["weekly"])
    pic = evidence_html(grid, {a for c in scope["cases"] for a in c["amplicons"]})
    if not pic:
        st.caption("No counts to draw yet.")
        return
    st.caption("Its amplicons, in genome order. Click one for its heatmap: share of reads per "
               "week, in %.")
    st.markdown(pic, unsafe_allow_html=True)


def read_elsewhere(case) -> list:
    """[(mutation, amplicon)]: the mutations under the primer that a
    neighbouring amplicon reads inside its insert. Pure."""
    sk = case.get("sketch") or {}
    out = []
    for m, q in sk.get("under") or []:
        for b in sk.get("neighbours") or []:
            if b["left"][1] < q < b["right"][0] and (m, b["amplicon"]) not in out:
                out.append((m, b["amplicon"]))
    return out


def warning_lines(name, case, elsewhere=None) -> list:
    """The warning of one amplicon, line by line: counts and positions only
    (2026-11-24: no sentence that reads them for the user). Pure."""
    amps = case["amplicons"]
    n_m = sum(1 for it in case["items"] if not it["pair"])
    n_p = len(case["items"]) - n_m
    what = " and ".join(x for x in (
        f"marker{'s' if n_m > 1 else ''}" if n_m else "",
        f"specific pair{'s' if n_p > 1 else ''}" if n_p else "") if x)
    out = [f"**Amplicon{'s' if len(amps) > 1 else ''} " + ", ".join(str(a) for a in amps)
           + f" · {what} not found, primer carries a mutation**"]
    for it in case["items"]:
        out.append(f"{it['label']}{' together' if it['pair'] else ''}: found in 0 of "
                   f"{it['samples']} samples · median {it['reads']:,} reads there")
    by = {}
    for x in case["sites"]:
        by.setdefault(x["primer"], []).append(
            f"{x['mutation']} (" + ("on its tip" if x["from_3p"] == 0 else
                                    f"{x['from_3p']} base{'s' if x['from_3p'] != 1 else ''} "
                                    "from its tip") + ")")
    for pr, ms in by.items():
        out.append(f"{pr} carries {', '.join(ms)} of {name}")
    for m, amp in read_elsewhere(case):
        if m in (elsewhere or {}):
            k, n, med = elsewhere[m]
            out.append(f"{m}, read by amplicon {amp}: found in {k} of {n} samples · "
                       f"median {med:,} reads there")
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
    own_check = st.session_state.get(f"{key_prefix}_check") or {}
    if (own_check.get("sig") or (None, None))[1] != pick:    # a check of another lineage
        own_check = {}
    pvs += [x for x in (own_check.get("raw") or {}).values() if x]
    pairs = set()
    for _pv in pvs:
        pairs |= pairs_from(_pv)
    by_city = {c: x for c, x in (own_check.get("raw") or {}).items() if x and x.get("per_date")}
    _mk = r.get("markers") or []

    def _scope(city):
        """The primer view of one city, or of all of them."""
        whole = city == ALL_CITIES
        sp = (list(by_city.values()) or pvs) if whole else [by_city[city]]
        try:
            sc = primer_scope(pick, pango_loader, _mk, pairs, client,
                              (list(by_city) or cities) if whole else [city], sp, end_date)
        except Exception as e:                      # never break the view
            sc = {"cases": [], "found": {}, "weekly": {}, "sites": [], "inserts": [],
                  "error": str(e)}
        sc["pvs"] = sp
        return sc

    overall = _scope(ALL_CITIES)
    cases = overall["cases"]

    def _head(n, title, question):
        st.markdown(f"<div style='font-size:16px;font-weight:600;margin:18px 0 4px'>{n} · {title}"
                    f"<span style='font-size:13px;font-weight:400;color:#9ca3af;margin-left:8px'>"
                    f"{question}</span></div>", unsafe_allow_html=True)

    # the tab follows the questions of an assessment (2026-11-24): what is
    # looked for, the verdict, what it rests on, what to do with it
    _head(1, "What we look for", "What makes it recognisable?")
    _facts(r, pango_loader)
    try:
        _funnel(pick, pango_loader, panel)
    except Exception as e:                          # never break the view
        st.caption(f"(marker steps unavailable: {e})")

    _head(2, "Is it there?", "The verdict")
    if not r["detectable"]:
        st.caption(f"{pick} has no ★ marker: every mutation it has is shared with another panel "
                   "lineage or common outside its family, so reads cannot tell it apart. It "
                   "cannot be checked.")
        return
    if not (cities and start_date and end_date and celery_app):
        st.warning("To check it in the data, select **cities** and **dates** on the left "
                   "(after ▶ Run: wait for the panel check to finish).")
    else:
        _check_section(pick, panel, cities, start_date, end_date, celery_app, key_prefix,
                       pango_loader=pango_loader, quality=quality, clinical=clinical,
                       pango_parent=pango_parent)

    # under the verdict: a marker or pair that is never found, on an amplicon
    # whose primer carries another mutation of the lineage that is in the
    # samples. All cities together here; part 3 says it per city.
    if overall.get("error"):
        st.caption(f"Primer sites: could not be checked ({overall['error']}).")
    for case in cases:
        lines = warning_lines(pick, case, overall["found"])
        st.warning(lines[0].replace("**", "") + " · all cities together · see part 3")
        with st.expander("Counts and where on the amplicon · amplicon "
                         + ", ".join(str(a) for a in case["amplicons"]), expanded=False):
            st.markdown("  \n".join(lines[1:]))
            pic = sketch_html(case.get("sketch"))
            if pic:
                st.markdown(pic, unsafe_allow_html=True)

    _head(3, "The evidence", "What is the verdict based on?")
    if by_city or pvs:
        opts = [ALL_CITIES] + list(by_city)
        # the key starts with hmc_ so the page keeps it when it restarts mid-run
        city = st.selectbox("City", opts, index=0, key=f"hmc_assess_evidence_city_{pick}")
        scope = overall if city == ALL_CITIES else _scope(city)
        # what is shown, in words (2026-12-01): the list of amplicons is the
        # same for every city, so a change of city was not visible
        _days = sorted({d for pv in scope["pvs"] for d in ((pv or {}).get("per_date") or {})})
        _n = sum(len((pv or {}).get("per_date") or {}) for pv in scope["pvs"])
        st.markdown(
            f"**Showing: {city if city != ALL_CITIES else f'all {len(by_city) or len(cities or [])} cities together'}**"
            + (f" · {_n} samples · {_days[0]} – {_days[-1]}" if _days else " · no samples"))
        try:
            _evidence(pick, _mk, scope)
        except Exception as e:                      # never break the view
            st.caption(f"(weekly view unavailable: {e})")
    else:
        st.caption("Drawn once the lineage has been checked (part 2).")
    # each region inside loads only when switched on
    with st.expander("The reads of one region · heatmaps per week, one city", expanded=False):
        _signal(pick,
                lambda c: (blocks_by.get(c) or {}).get(pick) or marker_blocks(pick, pango_loader, panel),
                lambda c: (days_by.get(c) or {}).get(pick),
                client, cities, start_date, end_date, default_city, key_prefix, pairs=pairs)

    _head(4, "Decide", "What to do with it")
    # the tree's own rule for + Add (process.national.weekly: confirmed on the
    # last 4 weeks, and seen in each of the last 3), so part 2 and part 4 agree
    wk = (own_check.get("judged") or {}).get("weekly")
    if r["in_panel"]:
        st.caption(f"{pick} is in your panel.")
    elif not wk:
        st.caption("No verdict yet: check it in part 2.")
    elif not wk.get("ready"):
        conf = (wk.get("weeks") or [{}])[-1].get("status") == "confirmed"
        st.caption(f"{pick}: {'confirmed' if conf else 'not confirmed'} · seen "
                   f"{wk.get('in_a_row', 0)} of {wk.get('need', 3)} weeks in a row. Adding is "
                   "offered when it is confirmed and seen 3 weeks in a row.")
    else:
        if st.button(f"Add {pick} to the panel", key=f"{key_prefix}_add"):
            st.session_state[f"acooc_add_variant_pending_{pick}"] = pick
            st.rerun()
        st.caption("Then run again to see its share (step 2).")
