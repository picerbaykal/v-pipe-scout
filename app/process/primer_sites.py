"""Primer sites of a lineage (2026-11-20).

Which of a lineage's mutations fall under a primer of the amplicon scheme
(ARTIC v5.4.2), and the one case where that matters for the assessment: a
possible false negative.

A mutation in a primer's binding site can keep the primer from binding to
that lineage, so its amplicon is not copied for it. The other lineages in the
sample still fill the amplicon, so its depth looks normal: only this
lineage's reads are missing.

  primer_report    from two fixed lists, the lineage's signature (Pango tree)
                   and the primer positions (BED): its mutations under a
                   primer, and the ★ markers and specific pairs that only
                   amplicons with such a primer can show (`blind`)
  false_negatives  the warning, when three things hold together:
                     1. a ★ marker or specific pair of the lineage is read by
                        such an amplicon only
                     2. the samples never find it, though the amplicon has
                        reads there
                     3. a primer of that amplicon carries another mutation of
                        the lineage
                   Anything less is not reported.

A primer site with several primer versions at the same coordinates (v5.4.2:
11_RIGHT, 69_RIGHT, 70_RIGHT, 74_LEFT) is not judged: the versions differ in
sequence, and the BED holds positions only.

Pure, except for reading the BED file.
"""
import os
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

NEAR_3P = 5          # bases from the 3' end counted as "at the 3' end"
_PRIMERS_DEFAULT = "/app_shared/data/ArticV542primers.bed"
_CACHE: dict = {}


def load_primers(bed_path=None) -> List[dict]:
    """[{name, amplicon, side, start, end, strand}] (1-based, inclusive), or []
    when no primer BED is readable. Resolution: the path given, then
    $PRIMER_BED, the container default, then app/data next to this package."""
    here = Path(__file__).resolve().parent.parent / "data" / "ArticV542primers.bed"
    for p in (bed_path, os.environ.get("PRIMER_BED"), _PRIMERS_DEFAULT, here):
        if not p or not Path(p).is_file():
            continue
        key = str(p)
        if key not in _CACHE:
            out = []
            with open(p) as fh:
                for line in fh:
                    x = line.split()
                    if len(x) < 4 or line.startswith(("#", "track", "browser")):
                        continue
                    m = re.search(r"_(\d+)_(LEFT|RIGHT)(?:_\w+)?$", x[3])
                    if not m:
                        continue
                    out.append({"name": re.sub(r"^.*?_(?=\d+_(LEFT|RIGHT))", "", x[3]),
                                "amplicon": int(m.group(1)), "side": m.group(2),
                                "start": int(x[1]) + 1, "end": int(x[2]),
                                "strand": x[5] if len(x) > 5 else ("+" if m.group(2) == "LEFT" else "-")})
            _CACHE[key] = out
        return _CACHE[key]
    return []


def _pos(m: str) -> int:
    mm = re.match(r"^(\d+)", str(m))
    return int(mm.group(1)) if mm else 0


def _amp_no(name) -> Optional[int]:
    mm = re.search(r"(\d+)$", str(name))
    return int(mm.group(1)) if mm else None


def primer_report(signature, primers: List[dict],
                  inserts: Optional[List[Tuple[str, int, int]]] = None,
                  markers=(), pairs=()) -> dict:
    """signature: the lineage's mutations ("23157G", deletions as "21765-").
    inserts: [(name, start, end)] of the amplicon inserts (process.amplicons
    .get_inserts), for `blind`; markers: its ★ markers; pairs: its specific
    pairs ("a+b"), which a read can only show off an amplicon holding both.

    Returns
      sites      [{mutation, marker, primer, amplicon, side, from_3p, versions,
                   reading: likely / possible / unknown}], genome order, one
                   row per site
      amplicons  [{amplicon, reading}] that may drop out (likely / possible)
      unknown    [{amplicon, side, versions, mutations}] hit, several versions
      blind      [{mutation, marker, amplicons, primer_site, reading}], or None
                 without the inserts; a specific pair is an entry too, with
                 "pair": True and mutation "a+b" (every amplicon holding both
                 of its mutations may be lost)
      n_primers  primers read (0 = no primer BED)"""
    muts = sorted({str(m) for m in (signature or []) if _pos(m)}, key=_pos)
    mk = set(markers or ())
    by_side: Dict[tuple, List[dict]] = {}
    for p in primers or []:
        by_side.setdefault((p["amplicon"], p["side"]), []).append(p)
    hit_names, sites, seen_site = set(), [], set()
    for m in muts:
        q = _pos(m)
        for p in primers or []:
            if p["start"] <= q <= p["end"]:
                hit_names.add(p["name"])
    for m in muts:
        q = _pos(m)
        for p in primers or []:
            if not (p["start"] <= q <= p["end"]):
                continue
            sibs = by_side[(p["amplicon"], p["side"])]
            key = (m, p["amplicon"], p["side"])
            if key in seen_site:                      # one row per site, not per version
                continue
            seen_site.add(key)
            if not all(x["name"] in hit_names for x in sibs):
                continue                              # another primer of this side lies clear
            # the 3' end faces the insert: the right end of a LEFT primer, the
            # left end of a RIGHT one
            d3 = (p["end"] - q) if p["strand"] == "+" else (q - p["start"])
            sites.append({"mutation": m, "marker": m in mk,
                          "primer": f"{p['amplicon']}_{p['side']}", "amplicon": p["amplicon"],
                          "side": p["side"], "from_3p": d3, "versions": len(sibs),
                          "reading": ("unknown" if len(sibs) > 1 else
                                      "likely" if d3 <= NEAR_3P else "possible")})
    amps, unknown = {}, {}
    for x in sites:
        if x["reading"] == "unknown":
            u = unknown.setdefault((x["amplicon"], x["side"]),
                                   {"amplicon": x["amplicon"], "side": x["side"],
                                    "versions": x["versions"], "mutations": []})
            u["mutations"].append(x["mutation"])
        else:
            a = amps.setdefault(x["amplicon"], {"amplicon": x["amplicon"], "reading": "possible"})
            if x["reading"] == "likely":
                a["reading"] = "likely"
    out = {"sites": sites, "amplicons": [amps[k] for k in sorted(amps)],
           "unknown": [unknown[k] for k in sorted(unknown)],
           "blind": None, "n_primers": len(primers or [])}
    if inserts:
        site_m = {x["mutation"] for x in sites}
        blind = []
        for m in muts:
            q = _pos(m)
            cover = [c for c in (_amp_no(n) for n, a, b in inserts if a <= q <= b) if c is not None]
            if cover and all(c in amps for c in cover):
                blind.append({"mutation": m, "marker": m in mk, "amplicons": sorted(cover),
                              "primer_site": m in site_m,
                              "reading": ("likely" if all(amps[c]["reading"] == "likely" for c in cover)
                                          else "possible")})
        for pr in sorted({str(x) for x in (pairs or ()) if "+" in str(x)},
                         key=lambda x: _pos(x.split("+")[0])):
            qs = [_pos(m) for m in pr.split("+")]
            hold = [c for c in (_amp_no(n) for n, a, b in inserts
                                if a <= min(qs) and max(qs) <= b) if c is not None]
            if hold and all(c in amps for c in hold):
                blind.append({"mutation": pr, "marker": False, "pair": True,
                              "amplicons": sorted(hold), "primer_site": False,
                              "reading": ("likely" if all(amps[c]["reading"] == "likely" for c in hold)
                                          else "possible")})
        out["blind"] = blind
    return out


def _box(amp: int, primers: List[dict]) -> Optional[dict]:
    """One amplicon for the sketch: its extent and its two primer sites."""
    ps = [p for p in primers if p["amplicon"] == amp]
    out = {"amplicon": amp}
    for side in ("LEFT", "RIGHT"):
        x = [p for p in ps if p["side"] == side]
        if not x:
            return None
        out[side.lower()] = (min(p["start"] for p in x), max(p["end"] for p in x))
    out["start"], out["end"] = out["left"][0], out["right"][1]
    return out


def false_negatives(r: dict, primers: List[dict], inserts, pvs, min_cov: int = 100,
                    present: float = 0.05, min_hit: int = 50, min_samples: int = 3,
                    seen: Optional[list] = None) -> List[dict]:
    """The possible false negatives of one lineage, one entry per amplicon.

    r: primer_report(...) of the lineage. pvs: its check results, one per city
    ({per_date: {date: {key: [reads covering, reads carrying, ...]}}}, key a
    mutation or a pair "a+b").

    An entry needs all three:
      1. a ★ marker or specific pair that only this amplicon can show (r["blind"])
      2. found in 0 samples, of min_samples or more where it has >= min_cov
         covering reads. Found: >= min_hit carrying reads and >= present of
         the covering ones, the rule the check itself uses
      3. a primer of the amplicon carries another mutation of the lineage
         (r["sites"]; primer sites with several versions are not judged)
    and nothing else of the lineage is found on that amplicon: one marker or
    pair found there shows the primer works, so a pair that is missing next
    to it is not reported (2026-11-24, PJ.2.1 amplicon 87: 26985A ★ and three
    pairs found, one pair never, and the amplicon was reported).

    seen: a list to fill with every marker or pair looked at, warned of or
    not ({label, amplicons, found, samples}), for the line that says why
    there is no warning.

    Returns [{amplicons: [int], items: [{label, pair, positions, samples, reads:
    the median reads covering it in those samples}],
    sites: [{primer, mutation, from_3p}], sketch: {main, hit, items, under,
    neighbours} or None}]. Pure."""
    ins = {_amp_no(n): (a, b) for n, a, b in (inserts or [])}

    def count(key):
        k, covs = 0, []
        for pv in pvs or []:
            for cells in ((pv or {}).get("per_date") or {}).values():
                x = (cells or {}).get(key)
                if not x or len(x) < 2:
                    continue
                cov, hit = int(x[0] or 0), int(x[1] or 0)
                if cov < min_cov:
                    continue
                covs.append(cov)
                k += int(hit >= min_hit and hit >= present * cov)
        covs.sort()
        return k, len(covs), (covs[len(covs) // 2] if covs else 0)

    groups: Dict[tuple, List[dict]] = {}
    copied = set()                  # amplicons on which something of the lineage is found
    for b in r.get("blind") or []:
        if not (b["marker"] or b.get("pair")):
            continue
        k, n, med = count(b["mutation"])
        if k:
            copied.add(tuple(b["amplicons"]))
        if seen is not None:
            seen.append({"label": (" + ".join(b["mutation"].split("+")) if b.get("pair")
                                   else f"{b['mutation']} ★"),
                         "amplicons": list(b["amplicons"]), "found": k, "samples": n})
        if k or n < min_samples:
            continue
        ms = b["mutation"].split("+")
        groups.setdefault(tuple(b["amplicons"]), []).append(
            {"label": " + ".join(ms) if b.get("pair") else f"{b['mutation']} ★",
             "pair": bool(b.get("pair")), "positions": [_pos(m) for m in ms], "samples": n,
             "reads": med})
    out = []
    for amps in sorted(groups):
        if amps in copied:          # the primer works: another marker or pair there is found
            continue
        sites = [{"primer": x["primer"], "mutation": x["mutation"], "from_3p": x["from_3p"],
                  "side": x["side"], "amplicon": x["amplicon"]}
                 for x in r.get("sites") or [] if x["amplicon"] in amps and x["reading"] != "unknown"]
        if not sites:
            continue
        main = _box(amps[0], primers)
        sketch = None
        if main:
            under = [(x["mutation"], _pos(x["mutation"])) for x in sites if x["amplicon"] == amps[0]]
            nb = sorted({c for c, (a, b) in ins.items() if c not in amps
                         and any(a <= q <= b for _m, q in under)})
            sketch = {"main": main,
                      "hit": sorted({x["side"] for x in sites if x["amplicon"] == amps[0]}),
                      "items": groups[amps], "under": under,
                      "neighbours": [x for x in (_box(c, primers) for c in nb) if x]}
        out.append({"amplicons": list(amps), "items": groups[amps], "sites": sites,
                    "sketch": sketch})
    return out
