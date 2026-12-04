"""components/signal_over_time_ui.py

What step 4 (Evidence, components/assess_ui.py) needs from the lineage search's
results: the prefix that marks an unassigned pattern in the picker, and the
index of the results per city (_scan_index).

Until 2026-11-20 this file drew its own tab, "Signal over time" (the heatmaps
of one lineage per week); the tab became part of step 4 and its render function
was removed on 2026-12-03.
"""
from __future__ import annotations


NOVEL_PREFIX = "novel · "


def _scan_index(scanner_results):
    """From the lineage search, per city: {node: blocks}, {node: counted days};
    the found nodes by reads; the recurring novel patterns."""
    try:
        from process.scanner import EVIDENCE_MIN_DAYS as min_days
    except Exception:
        min_days = 2
    blocks, days, reads, novel = {}, {}, {}, {}
    for city, r in (scanner_results or {}).items():
        for k in ("resolved_clade", "one_day"):
            for f in r.get(k) or []:
                n = f.get("node")
                if not n:
                    continue
                blocks.setdefault(city, {})[n] = f.get("member_blocks") or []
                days.setdefault(city, {})[n] = list(f.get("counted_days") or [])
                reads[n] = reads.get(n, 0) + int(f.get("total_reads", 0) or 0)
        for g in (r.get("novel") or {}).get("groups") or []:
            if len(g.get("days") or []) >= min_days and not g.get("likely_error"):
                novel[" ".join(g["mutations"])] = list(g["mutations"])
    found = [n for n, _r in sorted(reads.items(), key=lambda kv: -kv[1])]
    return blocks, days, found, novel

