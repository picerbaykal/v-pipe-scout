"""Candidates: the lineages outside the panel that need a decision (2026-11-20).

A short list above the tree, built from the tree's own found rows (the page's
`_findings`): one line per lineage the lineage search found with evidence of its
own, with the pooled grade the tree shows (process.national.grade), worded
with the tree's status words (Add, Watch), and where and when it was seen. The tree stays the full picture; this
answers "what do I need to look at?" first.

Pure: no Streamlit, no LAPIS, nothing recomputed.
"""
from typing import Dict

# found rows that carry no evidence of their own: listed in the tree only
_NAME_ONLY = ("named", "family")


def candidate_rows(findings: Dict[str, dict]) -> dict:
    """findings: {lineage: {status, per_city, grade, weekly, add_ready}} as the
    page builds them for the tree.

    Returns {"rows": [...], "name_only": n}; each row
      lineage
      status     "confirmed" (grade: enough cities and weeks) / "early" (found,
                 not confirmed) / "not checked" (no check data yet)
      cities     cities where it is seen on well-covered samples
      thin       cities where it is seen on thin samples only (not counted)
      weeks, n_weeks   weeks with a sample that counted, of the weeks read
      in_a_row, need   confirmed weeks in a row up to the newest, of the weeks
                 + Add asks for (None when the dates are too short to say)
      add_ready  the tree offers + Add
    confirmed first, then more cities, more weeks, name."""
    rows, name_only = [], 0
    for lin, f in (findings or {}).items():
        f = f or {}
        if f.get("status") in _NAME_ONLY:
            name_only += 1
            continue
        g = f.get("grade")
        wk = f.get("weekly") or {}
        rows.append({
            "lineage": lin,
            # confirmed now (2026-12-01): the verdict on the last weeks
            # (process.national.weekly), not "2 cities and 2 weeks anywhere in
            # the dates", which kept a lineage confirmed after it was gone
            "status": ("not checked" if not g else "confirmed" if (
                (wk.get("weeks") or [{}])[-1].get("status") == "confirmed" if wk.get("calendar")
                else g.get("confirmed")) else "early"),
            "cities": list((g or {}).get("cities") or []),
            "thin": list((g or {}).get("cities_thin") or []),
            "weeks": (g or {}).get("weeks"), "n_weeks": (g or {}).get("n_weeks"),
            "in_a_row": None if (not wk or wk.get("short")) else wk.get("in_a_row"),
            "need": wk.get("need") if wk else None,
            "add_ready": bool(f.get("add_ready")),
        })
    order = {"confirmed": 0, "early": 1, "not checked": 2}
    rows.sort(key=lambda r: (order[r["status"]], -len(r["cities"]), -(r["weeks"] or 0),
                             r["lineage"]))
    return {"rows": rows, "name_only": name_only}


def candidates_line(c: dict, limit: int = 8) -> str:
    """The found rows in one sentence (markdown; '' without rows). A table of
    them stood here for an hour (2026-11-20) and repeated the tree row by row,
    most rows "early, 0 cities"; what the tree does not say at a glance is
    which lineages are ready and how many are not. Worded with the tree's
    status words since 2026-12-03 (Add, Watch): "ready to add" and "early"
    were a second set of names for the same rows."""
    rows = (c or {}).get("rows") or []
    if not rows and not (c or {}).get("name_only"):
        return ""

    def names(rs):
        ns = [r["lineage"] for r in rs]
        return ", ".join(ns[:limit]) + (f" and {len(ns) - limit} more" if len(ns) > limit else "")

    ready = [r for r in rows if r["status"] == "confirmed" and r["add_ready"]]
    conf = [r for r in rows if r["status"] == "confirmed" and not r["add_ready"]]
    early = [r for r in rows if r["status"] == "early"]
    wait = [r for r in rows if r["status"] == "not checked"]
    parts = []
    if ready:
        parts.append(f"**Add, {len(ready)}:** {names(ready)}")
    if conf:
        parts.append(f"**Watch (confirmed), {len(conf)}:** {names(conf)}")
    if early:
        parts.append(f"not confirmed: {len(early)}")
    if wait:
        parts.append(f"check running: {len(wait)}")
    if (c or {}).get("name_only"):
        parts.append(f"named without co-occurrences of their own: {c['name_only']}")
    if not ready and not conf:
        parts.insert(0, "**nothing confirmed**")
    return "**Outside your panel** · " + " · ".join(parts)
