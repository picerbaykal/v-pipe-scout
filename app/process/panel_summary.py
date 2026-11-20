"""Your panel in the data, in words (2026-11-20).

The panel rows of the Lineages tree, counted: which panel lineages are seen,
which are not, which cannot be judged, and which cities have too few usable
samples to say anything. Shown above the abundance plots, because LolliPop
gives every panel lineage a share whether it is in the data or not.

Replaces the stacked "explained by the panel" graph of the Panel check
(removed 2026-11-20): its green band was the expected baseline (the reads were
chosen because they carry panel mutations), its height on one sample followed
single amplicons, and it stayed green with TA.1 and PJ.2.1 in the data and not
in the panel.

Pure: no Streamlit, no LAPIS. The verdicts are process.family.panel_verdicts',
"seen" is process.national.city_seen (the tree's rule), a usable sample is
process.sample_qc.well_covered.
"""
from typing import Dict, List, Optional

SEEN, SINGLE, NOT_SEEN, NO_VERDICT, NO_SAMPLE = (
    "seen", "single", "not_seen", "no_verdict", "no_sample")

# why a lineage has no verdict in a city, in the page's words
_WHY = {"no_marker": "no mutation specific enough to test",
        "no_data": "too few reads on its markers",
        "mixed": "its markers disagree"}


def lineage_state(v: Optional[dict]) -> str:
    """One panel lineage in one city, from its panel_verdicts entry:
    seen        its own co-occurrences on 2 or more stretches of a sample
                (process.national.city_seen; the marker vote when it has no
                pair to count)
    single      its markers are present, but never together
    not_seen    its markers have reads and are absent
    no_verdict  nothing specific to test, too few reads, or markers disagree"""
    from process.national import city_seen
    v = v or {}
    if v.get("state") in ("no_marker", "no_data"):
        return NO_VERDICT
    if city_seen(v):
        return SEEN
    if v.get("state") == "present" or v.get("state_markers") == "present":
        return SINGLE
    if v.get("state") == "absent":
        return NOT_SEEN
    return NO_VERDICT


def usable_samples(cooc_res: Optional[dict]) -> (int, int):
    """(well-covered samples, samples) of one city's panel check result."""
    from process.sample_qc import well_covered
    r = cooc_res or {}
    dates = {str(d)[:10] for d in (r.get("dates") or [])}
    q = {str(d)[:10]: x for d, x in (r.get("sample_qc") or {}).items()}
    dates |= set(q)
    return sum(1 for d in dates if well_covered(q.get(d))), len(dates)


def panel_summary(verdicts_by_city: Dict[str, Dict[str, dict]],
                  samples_by_city: Dict[str, tuple], panel: List[str],
                  min_usable: int = 2) -> dict:
    """verdicts_by_city: {city: panel_verdicts(...)}; samples_by_city: {city:
    (usable, all)}; min_usable: a city with fewer usable samples is not judged
    (check.thin_well_min, the tree's rule for counting a city).

    Returns
      cities     {city: (usable, all)} in the given order
      unjudged   cities with fewer than min_usable usable samples
      states     {lineage: {city: state}}, NO_SAMPLE in the unjudged cities
      why        {lineage: reason} for the lineages with no verdict anywhere
      seen       [(lineage, [cities seen])], most cities first
      not_seen   lineages not seen in any judged city, not seen in at least one,
                 and never seen or single
      untestable lineages with no verdict in every judged city
      partial    [(lineage, {state: [cities]})]: everything else
      n_judged   number of judged cities"""
    cities = {c: samples_by_city.get(c, (0, 0)) for c in verdicts_by_city}
    unjudged = [c for c, (u, _n) in cities.items() if u < max(1, min_usable)]
    judged = [c for c in cities if c not in unjudged]
    states, why = {}, {}
    seen, not_seen, untestable, partial = [], [], [], []
    for v in panel:
        st = {c: (NO_SAMPLE if c in unjudged else lineage_state((verdicts_by_city[c] or {}).get(v)))
              for c in cities}
        states[v] = st
        got = {s: [c for c in judged if st[c] == s] for s in (SEEN, SINGLE, NOT_SEEN, NO_VERDICT)}
        if not judged:
            continue
        if got[SEEN]:
            seen.append((v, got[SEEN]))
        elif len(got[NO_VERDICT]) == len(judged):
            untestable.append(v)
            raw = {((verdicts_by_city[c] or {}).get(v) or {}).get("state") for c in judged}
            why[v] = next((_WHY[k] for k in ("no_marker", "no_data", "mixed") if k in raw),
                          "no verdict")
        elif got[NOT_SEEN] and not got[SINGLE]:
            not_seen.append(v)
        else:
            partial.append((v, {s: cs for s, cs in got.items() if cs}))
    seen.sort(key=lambda t: (-len(t[1]), panel.index(t[0])))
    return {"cities": cities, "unjudged": unjudged, "states": states, "why": why,
            "seen": seen, "not_seen": not_seen, "untestable": untestable,
            "partial": partial, "n_judged": len(judged), "n_panel": len(panel)}


def _short(city: str) -> str:
    return city.split("(")[0].strip()


def _join(xs: List[str]) -> str:
    xs = list(xs)
    return xs[0] if len(xs) == 1 else ", ".join(xs[:-1]) + " and " + xs[-1]


def summary_lines(s: dict) -> dict:
    """The summary in sentences: {"headline", "bullets": [...], "warnings":
    [...], "samples"}. Markdown, no HTML."""
    out = {"headline": "", "bullets": [], "warnings": [], "samples": ""}
    cities = s.get("cities") or {}
    out["samples"] = "Usable samples: " + " · ".join(
        f"{_short(c)} {u} of {n}" for c, (u, n) in cities.items())
    if s.get("unjudged"):
        un = [_short(c) for c in s["unjudged"]]
        out["warnings"].append(
            f"{_join(un)} {'has' if len(un) == 1 else 'have'} too few usable samples in "
            f"this window: {'its' if len(un) == 1 else 'their'} curves below and "
            f"{'its' if len(un) == 1 else 'their'} tree cells cannot be trusted.")
    nj = s.get("n_judged", 0)
    if not nj:
        out["headline"] = "Your panel cannot be judged: no city has enough usable samples."
        return out
    n_seen, n_panel = len(s["seen"]), s.get("n_panel", 0)
    out["headline"] = (f"Your panel in the data: {n_seen} of {n_panel} "
                       f"lineage{'s' if n_panel != 1 else ''} seen")
    if s["seen"]:
        out["bullets"].append("**Seen:** " + " · ".join(
            f"{v} ({len(cs)} of {nj} cit{'ies' if nj != 1 else 'y'})" for v, cs in s["seen"]))
    if s["not_seen"]:
        vs = s["not_seen"]
        out["bullets"].append(
            f"**Not seen in any city:** {_join(vs)}. "
            f"{'It still receives' if len(vs) == 1 else 'They still receive'} a share in the "
            "plots below; consider removing "
            f"{'it' if len(vs) == 1 else 'them'} from the panel.")
    for v, got in s["partial"]:
        parts = []
        for st, lab in ((SINGLE, "single mutations only in"), (NOT_SEEN, "not seen in"),
                        (NO_VERDICT, "no verdict in")):
            if got.get(st):
                parts.append(f"{lab} {_join([_short(c) for c in got[st]])}")
        out["bullets"].append(f"**{v}:** " + "; ".join(parts) + ".")
    if s["untestable"]:
        by = {}
        for v in s["untestable"]:
            by.setdefault(s["why"].get(v, "no verdict"), []).append(v)
        out["bullets"].append("**Cannot be judged:** " + "; ".join(
            f"{_join(vs)} ({w})" for w, vs in by.items()) + ".")
    return out
