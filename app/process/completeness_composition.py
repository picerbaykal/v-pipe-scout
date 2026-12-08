"""Completeness composition — per-date, normalized to 0-100%, split into
categories, with empty/low-read dates dropped.

  explained  : reads the panel accounts for exactly (matched)       → green
  near-panel : "panel variant + 1 change" — a single panel variant
               explains the read except at exactly one position
               (process.cooc.near_panel_label, decided per read in
               the worker)                                          → teal
               Shown as its OWN band, not added to explained: a thin flat
               band is noise; a growing one is a sublineage of a panel
               variant spreading (e.g. "XFG + 22896C").
  addable    : gap reads the scanner resolved to a clade            → red (add these)
  noise      : the rest of the gap — too broad to name, novel
               combinations, errors ("unexplained, not attributed")  → grey

2026-10-06: no "novel" band any more. Since the lineage search (2026-10-02) novel
patterns sit almost always at positions found in the data, which this graph's
reads (phase 1, listed positions) never cover, so the band stayed empty while
the legend promised it. Novel patterns are listed in the Variants table.

`panel_union` is {variant: signature} for the panel ("{pos}{alt}" substitutions);
a read's beyond-panel mutations are those its BEST-MATCHING panel variant lacks
(process.scanner.beyond_panel — the same definition the scanner uses, so an
extinct control in the panel can't hide a real variant). A plain set is still
accepted and treated as the old pooled union. A pattern with fewer than 2
beyond-panel mutations is not seen by the scanner; if its one outside mutation is a scanner-finding marker it is a
partial read of that finding (addable), otherwise its near-panel reads
(near_count) are teal and the rest is noise.

Legacy results without `near_count` (scans from before 2026-09-25) keep the old
rule: every such read counts as near-panel.
"""

from collections import defaultdict
from typing import Dict, List, Set, Optional, Union

try:
    from process.scanner import beyond_panel
except Exception:                                   # pragma: no cover
    def beyond_panel(present, panel_sigs):
        present = set(present)
        if isinstance(panel_sigs, dict):
            if not panel_sigs:
                return present
            return present - max(panel_sigs.values(), key=lambda s: len(present & s))
        return present - set(panel_sigs or ())

def _graph_cfg(key: str, default):
    """graph.* from app/config/cooc_config.yaml, else the default."""
    try:
        from utils.config import get_cooc_setting
        val = get_cooc_setting(f"graph.{key}", default)
        return default if val is None else val
    except Exception:
        return default


# share of a finding's mutation group a read must carry to count for it (red)
_MATCH_FRACTION = float(_graph_cfg("match_fraction", 0.8))
_NEAR_TOP = 3


def _resolved_groups(scanner_result: dict) -> List[Set[str]]:
    """Discriminating mutation groups of each resolved finding (from its member
    blocks) — the same matching the scanner uses."""
    groups: List[Set[str]] = []
    for c in scanner_result.get("resolved_clade", []):
        for b in c.get("member_blocks", []):
            g = set(b.get("discriminating", []))
            if len(g) >= 2:
                groups.append(g)
    return groups


def _star_markers(scanner_result: dict) -> Set[str]:
    """★ markers of the confirmed findings (block["mut_star"] from the scanner;
    older results without it fall back to every block mutation)."""
    out: Set[str] = set()
    for c in scanner_result.get("resolved_clade", []):
        for b in c.get("member_blocks", []):
            flags = b.get("mut_star")
            if flags is None:
                out |= set(b.get("discriminating", []))
            else:
                out |= {m for m, f in flags.items() if f}
    return out


def compute_completeness_composition(cooc_result: dict,
                                     scanner_result: dict = None,
                                     min_reads: Optional[int] = None,
                                     panel_union: Optional[Union[Set[str], Dict[str, Set[str]]]] = None
                                     ) -> List[Dict]:
    """Per-date normalized composition rows.

    Returns list of dicts (empty/low-read dates dropped):
      {date, explained, near, addable, noise, total,
       explained_pct, near_pct, addable_pct, noise_pct,
       near_top: [(label, reads), ...]  — largest "variant + 1 change" groups}
    Percentages are of that date's total and sum to 1.0.
    min_reads: dates with fewer informative reads are dropped (default:
    graph.min_reads in the config, 1000).
    """
    if min_reads is None:
        min_reads = int(_graph_cfg("min_reads", 1000))
    dates = cooc_result.get("dates", [])
    matched = cooc_result.get("matched_counts", [])
    unexpl = cooc_result.get("unexplained_counts", [])
    ups = cooc_result.get("unexplained_patterns", [])
    scanner_result = scanner_result or {}

    # The scanner may have read more positions than this graph (the lineage search
    # adds positions where the data shows a mutation). Compare only on positions
    # this graph's reads could show: a finding's group restricted to them.
    seen = set()
    for p in ups:
        seen.update(p.get("confirmed_present", []) or [])
        seen.update(p.get("confirmed_absent", []) or [])

    def _here(groups):
        out = []
        for g in groups:
            h = g & seen if seen else g
            if len(h) >= 2:
                out.append(h)
        return out

    resolved_groups = _here(_resolved_groups(scanner_result))

    def gap_category(pat: Set[str]) -> str:
        for g in resolved_groups:
            if len(pat & g) / len(g) >= _MATCH_FRACTION:
                return "addable"
        return "noise"

    # A lone beyond-panel mutation counts for a finding only if it is one of that
    # finding's ★ markers (a partial read of a real variant). A SHARED mutation
    # that merely appears in a finding's group would otherwise repaint every
    # read of the variant that carries it.
    addable_muts: Set[str] = _star_markers(scanner_result)

    add_d = {d: 0 for d in dates}
    near_d = {d: 0 for d in dates}
    near_lab = {d: defaultdict(int) for d in dates}
    for p in ups:
        d = p.get("date")
        if d not in add_d:
            continue
        pat = set(p.get("confirmed_present", []))
        if len(pat) < 2:
            continue
        cnt = int(p.get("count", 0))
        if panel_union is not None:
            fp = beyond_panel(pat, panel_union)
            if len(fp) < 2:
                if fp & addable_muts:
                    add_d[d] += cnt
                elif "near_count" in p:
                    ncnt = int(p.get("near_count", 0) or 0)
                    lab = p.get("near_label") or ""
                    # the ONE change vs the best-matching panel variant; if it is
                    # a scanner-finding marker the read is a partial read of that
                    # finding -> red, independent of who else is in the panel
                    chg = lab.split(" + ", 1)[1] if " + " in lab else ""
                    if ncnt and chg and chg in addable_muts:
                        add_d[d] += ncnt
                    else:
                        near_d[d] += ncnt
                        if ncnt and lab:
                            near_lab[d][lab] += ncnt
                    # the pattern's other reads fall through to noise below
                else:
                    near_d[d] += cnt          # legacy result: old rule
                continue
        if gap_category(pat) == "addable":
            add_d[d] += cnt

    rows: List[Dict] = []
    for i, d in enumerate(dates):
        m = int(matched[i]) if i < len(matched) else 0
        u = int(unexpl[i]) if i < len(unexpl) else 0
        total = m + u
        if total < min_reads:
            continue  # drop empty / low-read dates
        near = near_d[d]
        add = add_d[d]
        noi = max(0, u - near - add)
        top = sorted(near_lab[d].items(), key=lambda kv: -kv[1])[:_NEAR_TOP]
        rows.append({
            "date": d,
            "explained": m, "near": near, "addable": add,
            "noise": noi, "total": total,
            "explained_pct": m / total,
            "near_pct": near / total,
            "addable_pct": add / total,
            "noise_pct": noi / total,
            "near_top": top,
        })
    return rows