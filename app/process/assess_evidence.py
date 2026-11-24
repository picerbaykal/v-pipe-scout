"""What a lineage's verdict rests on, per week (2026-11-24).

One grid for the Assess tab: the lineage's ★ markers and its co-occurrences
(pairs read together on the same reads), as shares of reads per week, grouped
by the amplicon that reads them. An amplicon whose primer carries another
mutation of the lineage is marked, and that mutation gets a row of its own
where a neighbouring amplicon reads it. So one sees at once what is there,
what is not, and what could be there but cannot be read.

Drawn from the check's own counts ({per_date: {date: {key: [reads covering,
reads carrying, ...]}}}, key a mutation or a pair "a+b"): nothing is fetched
here. Shares are pooled per week, never per sample (within one sample the
amplicons of a lineage read anything from 0 to 100 %).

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


def weekly(pvs, keys=None) -> Dict[str, Dict[str, List[int]]]:
    """{key: {week: [reads covering, reads carrying]}} summed over the samples
    of the check results given."""
    out: Dict[str, Dict[str, List[int]]] = {}
    for pv in pvs or []:
        for day, cells in ((pv or {}).get("per_date") or {}).items():
            try:
                w = week_of(day)
            except ValueError:
                continue
            for k, x in (cells or {}).items():
                if not x or len(x) < 2 or (keys is not None and k not in keys):
                    continue
                c = out.setdefault(str(k), {}).setdefault(w, [0, 0])
                c[0] += int(x[0] or 0)
                c[1] += int(x[1] or 0)
    return out


def evidence_grid(markers, pvs, inserts, sites=(), under=None, min_cov: int = 100,
                  max_weeks: int = 12, max_pairs: int = 3) -> dict:
    """markers: the lineage's ★ markers. pvs: its check results (one city, or
    several to pool). inserts: [(name, start, end)]. sites: primer_report(...)
    ["sites"], its mutations under a primer. under: {mutation: {week: [reads
    covering, reads carrying]}} for those mutations, read through a
    neighbouring amplicon, or None.

    Returns {"weeks": [ISO Mondays], "groups": [{"amplicon", "primer": [text]
    or [], "short": the same in a few words, "rows": [{"label", "kind": marker / pair / specific / under,
    "note", "cells": [share in % or None (under min_cov reads)], "reads":
    [reads covering]}], "more": pairs not shown}]}; groups in genome order.
    Per amplicon: its markers, then its max_pairs best-read pairs, then the
    mutations under its primer that a neighbour reads."""
    mk = {str(m) for m in markers or ()}
    ins = [(_amp_no(n), a, b) for n, a, b in (inserts or []) if _amp_no(n) is not None]
    acc = weekly(pvs)
    under = under or {}
    weeks = sorted({w for d in list(acc.values()) + list(under.values()) for w in d})[-max_weeks:]

    def amp_of(key):
        qs = [_pos(m) for m in str(key).split("+")]
        hold = [c for c, a, b in ins if a <= min(qs) and max(qs) <= b]
        return hold[0] if hold else None

    def row(label, kind, note, data):
        cells, reads = [], []
        for w in weeks:
            cov, hit = data.get(w, [0, 0])
            reads.append(cov)
            cells.append(round(100.0 * hit / cov, 1) if cov >= min_cov else None)
        return {"label": label, "kind": kind, "note": note, "cells": cells, "reads": reads}

    groups: Dict[int, dict] = {}
    for k in acc:
        a = amp_of(k)
        if a is None:
            continue
        g = groups.setdefault(a, {"amplicon": a, "primer": [], "short": [], "m": [], "p": [], "u": []})
        if "+" in k:
            g["p"].append(k)
        elif k in mk:
            g["m"].append(k)
    for x in sites or ():
        g = groups.get(x.get("amplicon"))
        if g is None or x.get("reading") == "unknown":
            continue
        d3 = x.get("from_3p", 0)
        g["short"].append(f"{x['mutation']} on {x['primer']}")
        g["primer"].append(f"primer {x['primer']} carries {x['mutation']}, "
                           + ("on its tip" if d3 == 0 else
                              f"{d3} base{'s' if d3 != 1 else ''} from its tip"))
        if x["mutation"] in under:
            q = _pos(x["mutation"])
            nb = [c for c, a, b in ins if c != x["amplicon"] and a <= q <= b]
            g["u"].append((x["mutation"], nb[0] if nb else None))
    out = []
    for a in sorted(groups):
        g = groups[a]
        rows = [row(f"{m} ★", "marker", "", acc[m]) for m in sorted(g["m"], key=_pos)]
        prs = sorted(g["p"], key=lambda k: -sum(v[1] for v in acc[k].values()))
        for k in prs[:max_pairs]:
            ms = k.split("+")
            rows.append(row(" + ".join(ms), "pair" if any(m in mk for m in ms) else "specific",
                            "" if any(m in mk for m in ms) else "specific pair", acc[k]))
        for m, nb in g["u"]:
            rows.append(row(m, "under", f"via amplicon {nb}" if nb else "", under[m]))
        if rows:
            out.append({"amplicon": a, "primer": g["primer"], "short": g["short"], "rows": rows,
                        "more": max(0, len(prs) - max_pairs)})
    return {"weeks": weeks, "groups": out}
