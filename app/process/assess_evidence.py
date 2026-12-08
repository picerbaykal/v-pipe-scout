"""What a lineage's count in one city rests on, sample by sample (2026-12-01).

One matrix per city for step 4: a column per sample, a row per amplicon that
holds the lineage's pairs (two of its own mutations read together), the cell
the share of reads carrying the pair. A last row says what the rule made of
the sample: counted, or why not. The same layout for its ★ markers.

Read down a column to see one sample; a sample counts when its pairs are on
2 or more regions. ST.1, 18 Oct - 14 Nov 2026: in Lugano every sample shows
the pairs on one amplicon, a different one each time (0 of 8 counted); in
Zürich four samples show them on two or more (4 of 8). A view per week and
per amplicon (until 2026-12-01) could not show that: the test is per sample
and across amplicons.

Drawn from the check's own counts ({per_date: {date: {key: [reads covering,
reads carrying, link_n, link_ok]}}}, key a mutation or a pair "a+b") and its
verdict (process.variant_explorer.check_in_data): nothing is fetched or
recounted here.

Pure.
"""
import re
from datetime import date, timedelta
from typing import Dict, List, Optional


def _pos(m) -> int:
    mm = re.match(r"^(\d+)", str(m))
    return int(mm.group(1)) if mm else 0


def _amp_no(name) -> Optional[int]:
    mm = re.search(r"(\d+)$", str(name))
    return int(mm.group(1)) if mm else None


def week_of(day) -> str:
    """The Monday of the day's week, ISO."""
    d = date.fromisoformat(str(day)[:10])
    return (d - timedelta(days=d.weekday())).isoformat()


def sample_matrix(markers, raw, chk, inserts, sites=(), under=None, cfg=None,
                  also=()) -> dict:
    """raw: one city's check counts {per_date}. chk: that city's
    check_in_data result ({timeline: [[date, mark]], pairs: {positive, seen,
    seen_two, uncorroborated, measured}}): its dates are the columns, so the
    matrix covers the samples the cell counts. inserts: [(name, start, end)].
    sites: primer_report(...)["sites"]. under: [{mutation, dateFrom, count,
    coverage}] for the mutations under a primer, or None. cfg: the check's
    numbers (min_cov, present_freq, pair_min_hit, min_link, link_min). also:
    amplicons to show although they hold no pair, with their ★ markers in the
    cells (2026-12-01: the page pointed to amplicon 55 of PJ.2.1, which holds
    one marker and no pair, and the matrix had no row for it); such a row has
    "marker_only": True and never counts as a region.

    Returns {"days": [ISO], "counted", "seen", "seen_two": numbers of samples,
    "pairs": [{amplicon, primer: [text], n_pairs, cells}], "under": [{label,
    note, cells}], "markers": [{label, amplicon, cells}], "result": [(kind,
    text)]}. A cell is None (under min_cov reads) or {"share": %, "reads",
    "what": the pair or mutation, "seen": passes the check's rule, "linked":
    False when a marker's reads don't look like the lineage nearby}. For an
    amplicon with several pairs the cell is the pair with the highest share.
    kind: counted / no / none."""
    c = cfg or {}
    min_cov, present = int(c.get("min_cov", 100)), float(c.get("present_freq", 0.05))
    min_hit = int(c.get("pair_min_hit", 50))
    min_link, link_min = int(c.get("min_link", 0) or 0), float(c.get("link_min", 0) or 0)
    mk = [str(m) for m in markers or ()]
    ins = [(_amp_no(n), a, b) for n, a, b in (inserts or []) if _amp_no(n) is not None]
    pev = (chk or {}).get("pairs") or {}
    days = sorted({str(d)[:10] for d, _m in ((chk or {}).get("timeline") or [])}
                  | {str(d)[:10] for d in pev.get("measured") or []})
    per = {str(d)[:10]: x for d, x in ((raw or {}).get("per_date") or {}).items()}

    def amp_of(key):
        qs = [_pos(m) for m in str(key).split("+")]
        hold = [a for a, lo, hi in ins if lo <= min(qs) and max(qs) <= hi]
        return hold[0] if hold else None

    def cell(key, x):
        if not x or len(x) < 2 or int(x[0] or 0) < min_cov:
            return None
        cov, hit = int(x[0]), int(x[1] or 0)
        lk_n, lk_ok = (x[2], x[3]) if len(x) > 3 else (hit, hit)
        return {"share": round(100.0 * hit / cov, 1), "reads": cov, "what": key.replace("+", " + "),
                "seen": hit >= min_hit and hit >= present * cov,
                "linked": lk_n < min_link or lk_ok >= link_min * lk_n}

    keys = sorted({k for d in days for k in (per.get(d) or {})})
    by_amp: Dict[int, List[str]] = {}
    for k in keys:
        if "+" in k and amp_of(k) is not None:
            by_amp.setdefault(amp_of(k), []).append(k)
    prim: Dict[int, List[str]] = {}
    for x in sites or ():
        if x.get("reading") != "unknown":
            prim.setdefault(x["amplicon"], []).append(f"{x['mutation']} on {x['primer']}")
    pairs = []
    for a in sorted(by_amp):
        cells = []
        for d in days:
            got = [v for v in (cell(k, (per.get(d) or {}).get(k)) for k in by_amp[a]) if v]
            cells.append(max(got, key=lambda v: (v["share"], v["reads"])) if got else None)
        pairs.append({"amplicon": a, "primer": prim.get(a, []), "n_pairs": len(by_amp[a]),
                      "cells": cells})
    for a in sorted(set(also or ()) - set(by_amp)):
        ms = [m for m in mk if amp_of(m) == a]
        if not ms:
            continue
        cells = []
        for d in days:
            got = [v for v in (cell(m, (per.get(d) or {}).get(m)) for m in ms) if v]
            cells.append(max(got, key=lambda v: (v["share"], v["reads"])) if got else None)
        pairs.append({"amplicon": a, "primer": prim.get(a, []), "n_pairs": 0, "cells": cells,
                      "marker_only": True, "markers": sorted(ms, key=_pos)})
    pairs.sort(key=lambda r: r["amplicon"])
    shown = {r["amplicon"] for r in pairs}
    rows_u = []
    urec: Dict[str, Dict[str, list]] = {}
    for x in under or ():
        urec.setdefault(x.get("mutation"), {})[str(x.get("dateFrom"))[:10]] = [
            int(x.get("coverage") or 0), int(x.get("count") or 0)]
    for x in sites or ():
        m = x["mutation"]
        if m not in urec or x["amplicon"] not in shown or x.get("reading") == "unknown":
            continue
        nb = [a for a, lo, hi in ins if a != x["amplicon"] and lo <= _pos(m) <= hi]
        rows_u.append({"label": m, "amplicon": x["amplicon"],
                       "note": f"under {x['primer']}" + (f" · via amplicon {nb[0]}" if nb else ""),
                       "cells": [cell(m, urec[m].get(d)) for d in days]})
    rows_m = [{"label": m, "amplicon": amp_of(m),
               "cells": [cell(m, (per.get(d) or {}).get(m)) for d in days]}
              for m in sorted(mk, key=_pos) if any(m in (per.get(d) or {}) for d in days)]
    pos = {str(d)[:10] for d in pev.get("positive") or []}
    unc = {str(d)[:10] for d in pev.get("uncorroborated") or []}
    two = {str(d)[:10] for d in pev.get("seen_two") or []}
    one = {str(d)[:10] for d in pev.get("seen") or []}
    meas = {str(d)[:10] for d in pev.get("measured") or []}
    def mk_count(d):
        """'1 of 3 markers' for a sample the marker guard left out (2026-12-03;
        "markers absent" until then, without a number). Counted with this
        matrix's own cell rule; when that gives 2 or more, the check's rule
        differed on this sample and no number is given."""
        cs = [cell(m, (per.get(d) or {}).get(m)) for m in mk]
        n, k = sum(1 for x in cs if x), sum(1 for x in cs if x and x["seen"])
        return f"{k} of {n} markers" if n and k < 2 else "fewer than 2 markers"

    result = []
    for d in days:
        result.append(("counted", "✔ counted") if d in pos else
                      ("no", "2 amplicons, " + mk_count(d)) if d in unc else
                      ("no", "2 amplicons, each pair with a common mutation") if d in two else
                      ("no", "1 amplicon, 2 needed") if d in one else
                      ("none", "nothing seen") if d in meas else ("none", "too few reads"))
    return {"days": days, "counted": len(pos & set(days)), "seen": len(one & set(days)),
            "seen_two": len(two & set(days)), "pairs": pairs, "under": rows_u,
            "markers": rows_m, "result": result}
