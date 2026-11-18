"""Panel scanner: classify unexplained co-occurrence patterns (Option C).

Given the unexplained patterns from run_cooc_panel_completeness and the full
pango tree, assigns each co-occurrence pattern to the tightest pango node its
fingerprint supports, then categorizes by relationship to the user's panel.

Categories:
  resolved_lineage  — fingerprint matches exactly one pango lineage.
  resolved_clade    — fingerprint matches several lineages forming a tight
                      clade; labelled by their common ancestor.
  unresolved        — fingerprint matches many lineages across unrelated
                      clades (common ancestor too ancient to be meaningful).
  novel             — no pango lineage explains the fingerprint.

Within resolved_* each finding is tagged by panel relationship:
  in_panel     — the assigned node is a panel variant (explained; dropped).
  sublineage   — assigned node descends from a panel variant.
  new_lineage  — assigned node unrelated to the panel.

Co-occurrence requires >= 2 fingerprint mutations by definition (a single
mutation is allele frequency, not a haplotype), so patterns with fewer than
2 mutations beyond the panel are excluded.

Called by the worker Celery task (run_cooc_scanner_lapis) — pure computation.
"""

import logging
import math
import re
from typing import Dict, List, Optional, Set, Tuple

import pandas as pd

logger = logging.getLogger(__name__)


def _cfg(key: str, default):
    """Setting from app/config/cooc_config.yaml, else the built-in default.
    Scanner settings live under `scanner:`; "what makes a mutation a ★ marker"
    is shared with the co-occurrence check under `markers:`."""
    try:
        from utils.config import get_cooc_setting
        val = get_cooc_setting(key, default)
        return default if val is None else val
    except Exception:
        return default

# A clade label is only meaningful if the common ancestor of the candidate
# set is reasonably recent. If the common ancestor is at or above this depth
# threshold from the root it's too broad (e.g. BA.2) -> unresolved.
# Depth is measured as number of parent hops from the node to the tree root.
MIN_CLADE_DEPTH = int(_cfg("scanner.min_clade_depth", 6))

# 2026-09: many candidates can still name a clade when they collapse into ONE
# family (>= this share of candidates inside the dominant clade's subtree),
# whatever its depth — recombinant families (XFG, depth 0) and their hundreds of
# Nextclade sublineages would otherwise always be "unresolved". Backbone
# fingerprints spread over unrelated clades (e.g. 62% under XBB.1) stay
# unresolved. Specificity is enforced later by the ★ rule and the evidence days.
MIN_FAMILY_SHARE = float(_cfg("scanner.min_family_share", 0.9))

# Minimum fingerprint size for co-occurrence (2 = haplotype, 1 = allele freq).
MIN_FINGERPRINT = int(_cfg("scanner.min_fingerprint", 2))

# A fingerprint / mutation group carried by at most this many lineages counts as
# specific (a small, nameable set); above it the scanner needs the one-family
# rules. Was a literal 15 in three places.
SMALL_SET = int(_cfg("scanner.small_candidate_set", 15))

# 2026-09: a block is discriminating when one of its mutations is rare OUTSIDE
# the finding's own family (own sublineages never count against it — the global
# count above breaks on the granular Nextclade tree, e.g. PQ.16.1.1).
# 2026-10-02 (option C): carriers under another recombinant don't count only if
# that recombinant INHERITED the mutation from the finding (XFV for XFG's 8350C);
# unrelated circulating recombinants count like any lineage (SV.4 for B.1.1.7's
# 3267T). See process.recombinants. Same rule as the co-occurrence check.
STAR_OUTSIDE_MAX = int(_cfg("markers.out_other_max", 5))


def _rc(tree, all_sigs):
    from process.recombinants import get_recombinants
    return get_recombinants(tree.parent, all_sigs)

# 2026-09: a finding is confirmed by ★ evidence on several DAYS, not by a read
# total over the window. PCR jackpots put one molecule's copies on one day
# (PJ.2.1: 83,719 reads on 08-12 only), and a window total made the result
# depend on the window length (XFG in Lugano: found over 3 months, not over 1).
# Evidence = reads that only lineages of the finding's family fit (present AND
# reference side; see _evidence_days). A day counts when its evidence reads are
# >= EVIDENCE_MIN_READS and
# >= EVIDENCE_MIN_SHARE of that day's informative reads (matched + unexplained);
# confirmed with >= EVIDENCE_MIN_DAYS such days, "seen on 1 day" with fewer.
EVIDENCE_MIN_READS = int(_cfg("evidence.min_reads", 20))
EVIDENCE_MIN_SHARE = float(_cfg("evidence.min_share", 0.005))
EVIDENCE_MIN_DAYS = int(_cfg("evidence.min_days", 2))

# The fingerprint / finding read threshold scales with how much data the city
# has: min(min_read_count, share x all unexplained reads), never below the
# floor. A small city-window (Chur, 3.4k unexplained reads) can't reach a flat
# 500, so a clearly present variant went unnoticed. The ★-evidence minimum
# above still protects against findings resting on a handful of reads.
READ_THRESHOLD_SHARE = float(_cfg("scanner.read_threshold_share", 0.005))
READ_THRESHOLD_FLOOR = int(_cfg("scanner.read_threshold_floor", 20))

_REC_ROOT_PREFIX = "X"


def _popcount(x: int) -> int:
    return x.bit_count() if hasattr(x, "bit_count") else bin(x).count("1")


_MASK_CACHE: List = []      # [(signatures object, bit per lineage, mask per mutation)]


def _lineage_masks(all_sigs: Dict[str, Set[str]]) -> tuple:
    """(bit per lineage, mask per mutation) — "which lineages carry all of
    these mutations" becomes a few integer ANDs. Built once per signature
    object (the worker keeps one for its lifetime). The object itself is kept
    and compared with `is`: an id() key can be reused after garbage collection."""
    if _MASK_CACHE and _MASK_CACHE[0][0] is all_sigs:
        return _MASK_CACHE[0][1], _MASK_CACHE[0][2]
    bit = {l: 1 << i for i, l in enumerate(sorted(all_sigs))}
    idx: Dict[str, List[int]] = {}
    for l, s in all_sigs.items():
        b = bit[l]
        for m in s:
            idx.setdefault(m, []).append(b)
    mut = {m: sum(bs) for m, bs in idx.items()}   # distinct bits: sum == OR
    _MASK_CACHE[:] = [(all_sigs, bit, mut)]
    return bit, mut


def beyond_panel(present, panel_sigs) -> set:
    """Mutations on a read that its BEST-MATCHING panel variant does not carry.

    `panel_sigs` is {variant: signature}. The read is compared with each panel
    variant separately and the one sharing the most mutations is used, so the
    result does not depend on which OTHER variants are in the panel (an extinct
    control can no longer hide a real variant by contributing mutations to a
    pooled set). A plain set is accepted for backward compatibility and treated
    as the old pooled panel union."""
    present = set(present)
    if not panel_sigs:
        return present
    if isinstance(panel_sigs, (set, frozenset)):
        return present - panel_sigs
    # Ties are common (a read covering only mutations several panel variants
    # share). Resolve them deterministically — never by dict/set order, which
    # changes between worker restarts — by removing the mutations of EVERY
    # variant tied for closest.
    best_n = max(len(present & sig) for sig in panel_sigs.values())
    tied: Set[str] = set()
    for sig in panel_sigs.values():
        if len(present & sig) == best_n:
            tied |= sig
    return present - tied

# Cached position parser: extract the integer position from a mutation string
# like "22599C" -> 22599. Called millions of times, so cache aggressively and
# avoid regex (plain scan of leading digits is far faster).
_POS_CACHE: Dict[str, int] = {}


def _mut_pos(m: str) -> int:
    p = _POS_CACHE.get(m)
    if p is not None:
        return p
    i = 0
    n = len(m)
    while i < n and m[i].isdigit():
        i += 1
    p = int(m[:i]) if i else -1
    _POS_CACHE[m] = p
    return p


def _sig_explains(present: Set[str], sig: Set[str]) -> bool:
    return bool(present) and present.issubset(sig)


class _Tree:
    """Lightweight pango tree helper built from a parent map."""

    def __init__(self, parent_map: Dict[str, str]):
        self.parent = parent_map
        self.children: Dict[str, List[str]] = {}
        for node, par in parent_map.items():
            if par:
                self.children.setdefault(par, []).append(node)
        self._depth: Dict[str, int] = {}

    def depth(self, node: str) -> int:
        if node in self._depth:
            return self._depth[node]
        d, cur = 0, node
        seen = set()
        while True:
            par = self.parent.get(cur, "")
            if not par or par in seen:
                break
            seen.add(par)
            d += 1
            cur = par
        self._depth[node] = d
        return d

    def ancestors(self, node: str) -> Set[str]:
        a, cur, seen = set(), node, set()
        while cur and cur not in seen:
            a.add(cur)
            seen.add(cur)
            cur = self.parent.get(cur, "")
        return a

    def is_descendant(self, node: str, ancestor: str) -> bool:
        cur, seen = node, set()
        while cur and cur not in seen:
            seen.add(cur)
            cur = self.parent.get(cur, "")
            if cur == ancestor:
                return True
        return False

    def lca(self, nodes: List[str]) -> Optional[str]:
        """Deepest common ancestor of all nodes (may be one of the nodes)."""
        if not nodes:
            return None
        common: Optional[Set[str]] = None
        for n in nodes:
            a = self.ancestors(n)
            common = a if common is None else (common & a)
        if not common:
            return None
        return max(common, key=self.depth)

    def rec_root(self, node: str) -> Optional[str]:
        """Topmost recombinant (X..) root above or at node, if any. Memoised:
        called for every candidate/carrier, thousands of times per scan."""
        memo = self.__dict__.setdefault("_rroot", {})
        if node in memo:
            return memo[node]
        cur, found, seen = node, None, set()
        while cur and cur not in seen:
            seen.add(cur)
            if cur.startswith("X") and "." not in cur:
                found = cur
            cur = self.parent.get(cur, "")
        memo[node] = found
        return found

    def family(self, node: str) -> Set[str]:
        """node plus all descendants (memoised)."""
        memo = self.__dict__.setdefault("_fam", {})
        if node in memo:
            return memo[node]
        fam, stack = {node}, [node]
        while stack:
            for ch in self.children.get(stack.pop(), []):
                if ch not in fam:
                    fam.add(ch)
                    stack.append(ch)
        memo[node] = fam
        return fam

    def dominant_clade(
        self, nodes: List[str], min_fraction: float = 0.6
    ) -> Optional[str]:
        """Deepest node that is an ancestor of >= min_fraction of `nodes`.

        Unlike strict LCA, this tolerates outliers — recombinants (which have
        no parent chain) and convergent lineages that share the fingerprint
        but sit outside the main clade don't drag the label up to the root.
        Returns the tightest (deepest) clade covering the bulk of candidates.

        2026-11-18: the count is rounded UP. int() rounded it down, so 2 of 4,
        3 of 6 and 4 of 8 candidates passed "60 %" with 50 %; two unrelated
        clades could then both qualify and the name depended on the order of
        a set (A.1 in four runs of six, B.2 in two). Zürich, 18 Sep - 18 Oct:
        22865T+22883A (30,978 reads), carried by SB.1.1, SB.1.1.1, ST.1 and
        SW.1, was named SB.1.1 on 2 of 4; it is XFG.6, which holds all four.
        Above 50 % two clades of the same depth cannot both qualify; the name
        still breaks any tie, never the order.
        """
        if not nodes:
            return None
        # count how many candidates each ancestor covers
        cover: Dict[str, int] = {}
        for n in nodes:
            for anc in self.ancestors(n):
                cover[anc] = cover.get(anc, 0) + 1
        threshold = max(2, math.ceil(len(nodes) * min_fraction - 1e-9))
        qualifying = [a for a, c in cover.items() if c >= threshold]
        if not qualifying:
            return None
        return max(qualifying, key=lambda a: (self.depth(a), a))


def _assign(
    fingerprint: Set[str],
    all_sigs: Dict[str, Set[str]],
    tree: _Tree,
    candidates_fn=None,
    panel_set: Optional[Set[str]] = None,
) -> Tuple[Optional[str], str, List[str]]:
    """Assign a fingerprint to the tightest clade it supports.

    Returns (label_node, kind, candidates).
      kind: 'clade' | 'unresolved' | 'novel'
      label_node: the clade root (clade), else None.
      candidates: all lineages whose signature contains the fingerprint.

    We deliberately do NOT claim a single "exact" lineage. A fingerprint
    matching exactly one lineage is usually a coincidence of which lineages
    happen to carry those muts (e.g. {1722T,1895A} intersecting at PY.1.1),
    not evidence that lineage specifically is present. Co-occurrence resolves
    to clades; which member drives the signal is shown in the drill-down
    discriminating-mutation heatmap, not claimed as a label.
    """
    if candidates_fn is not None:
        candidates = list(candidates_fn(fingerprint))
    else:
        candidates = [l for l, s in all_sigs.items() if fingerprint.issubset(s)]
    if not candidates:
        return None, "novel", []

    # Few candidates (<= 15) → the fingerprint is specific → resolve to the
    # tightest clade containing them, REGARDLESS of tree depth. (Depth is not a
    # good proxy for specificity: some real lineages like BA.3.2.2 sit on a
    # shallow reconstruction branch but are matched by only 1-2 candidates —
    # they must not be dumped into "unresolved".)
    if len(candidates) <= SMALL_SET:
        if len(candidates) == 1:
            return candidates[0], "clade", candidates
        clade = tree.dominant_clade(candidates)
        if clade is None:
            # no common ancestor (recombinants have no parent in the tree).
            # Named after a candidate only when every other one lies in its
            # family or under a recombinant made from it (XFG with XFV, XHA:
            # relatives, option C); else unresolved. Until 2026-11-18 the
            # shortest name, then the alphabet, decided: XAA for {XAA, XBB,
            # XFG}, and XFG was right for XFG + XFV + XHA only by its spelling.
            rc = _rc(tree, all_sigs)

            def _covers(c):
                fam, root = tree.family(c), tree.rec_root(c)
                # rc.available: without alias_key.json every recombinant
                # would count as made from c, so nothing is named this way
                return all(o in fam or (rc.available and tree.rec_root(o)
                                        and tree.rec_root(o) != root
                                        and rc.made_from(tree.rec_root(o), c))
                           for o in candidates)
            own = sorted(c for c in candidates if _covers(c))
            if len(own) != 1:
                return None, "unresolved", candidates
            clade = own[0]
        return clade, "clade", candidates

    # Many candidates (> 15) → only meaningful if they collapse to a
    # reasonably deep common clade; otherwise it's genuinely too broad.
    clade = tree.dominant_clade(candidates)
    if clade is None:
        return None, "unresolved", candidates
    # recombinants under a DIFFERENT recombinant root made FROM this clade (XFY,
    # XFV from XFG, parentless in the tree) inherited these mutations: relatives,
    # not competitors, so they don't dilute the family share. Unrelated
    # recombinants count (option C).
    root = tree.rec_root(clade)
    rc = _rc(tree, all_sigs)
    counted = [c for c in candidates
               if not (tree.rec_root(c) and tree.rec_root(c) != root
                       and rc.made_from(tree.rec_root(c), clade))]
    fam = tree.family(clade)
    share = (len([c for c in counted if c in fam]) / len(counted)) if counted else 0.0
    def _holds_panel(c):
        fam_c = tree.family(c)
        return any(p in fam_c and p != c for p in (panel_set or ()))

    if tree.depth(clade) < MIN_CLADE_DEPTH and _holds_panel(clade):
        # a shallow clade containing a panel variant (the root, JN.1, …) holds
        # everything by construction — backbone the panel covers, not a finding
        return None, "unresolved", candidates
    if tree.depth(clade) < MIN_CLADE_DEPTH and share < MIN_FAMILY_SHARE:
        # The tightest 60% clade holds too few (e.g. XFG.1 among XFG.1 + XFG.3
        # sublineages): fall back to the tightest clade holding >= 90% of them —
        # unless it contains a panel variant, in which case it is backbone the
        # panel already covers (B, JN.1 would always qualify) -> unresolved.
        wide = tree.dominant_clade(counted, min_fraction=MIN_FAMILY_SHARE) if counted else None
        if wide and not _holds_panel(wide) and wide not in (panel_set or ()):
            return wide, "clade", candidates
        return None, "unresolved", candidates
    return clade, "clade", candidates


def _panel_relationship(
    node: str,
    panel_set: Set[str],
    tree: _Tree,
) -> Tuple[str, Optional[str]]:
    """Return (relationship, panel_ancestor).

    relationship: 'in_panel' | 'sublineage' | 'new_lineage'.
    """
    if node in panel_set:
        return "in_panel", node
    # deepest panel ancestor first; sorted so the result never depends on set order
    for pv in sorted(panel_set, key=lambda v: (-tree.depth(v), v)):
        if tree.is_descendant(node, pv):
            return "sublineage", pv
    return "new_lineage", None


def scan_unexplained_patterns(
    unexplained_patterns: pd.DataFrame,
    panel_variants: List[str],
    all_lineage_signatures: Dict[str, Set[str]],
    panel_parent_map: Dict[str, str],
    min_read_count: int = 2,
    # kept for backwards-compat with the task signature; unused in Option C.
    cowwid_signatures: Optional[Dict[str, Set[str]]] = None,
    truly_private_muts: Optional[Dict[str, Set[str]]] = None,
    day_totals: Optional[Dict[str, int]] = None,
    position_coverage: Optional[Dict[str, Dict[str, int]]] = None,
    hotspots=None,
) -> dict:
    """Classify unexplained co-occurrence patterns (Option C).

    Args:
        unexplained_patterns: DataFrame with columns date, count,
            confirmed_present (list of "{pos}{alt}" per row).
        panel_variants: currently selected panel variant names.
        all_lineage_signatures: {lineage: set of "{pos}{alt}"} for all pango.
        panel_parent_map: {lineage: parent} for the full pango tree.
        min_read_count: minimum reads for a pattern to count.
        day_totals: {date: informative reads that day (matched + unexplained)}
            from the completeness result; without it the day's unexplained
            reads are used (stricter share test, never looser).
        position_coverage: {date: {position: reads covering it}} (all reads)
            from the completeness result; lets a one-day finding say whether
            later samples covered its positions (one_day_after).
        hotspots: positions where this city's data shows >= 2 different new
            bases (the deep scan, from nucleotideMutations). None: taken from
            the novel reads themselves (_multi_alt_positions). See
            _drop_hotspots.

    Returns dict with keys:
        resolved_lineage:  [{node, relationship, panel_ancestor, total_reads,
                             pattern_count, observed_mutations, designation}]
        resolved_clade:    [{node, relationship, panel_ancestor, member_count,
                             members, total_reads, pattern_count,
                             observed_mutations, designation}]
        (every clade finding also carries evidence_days {date: ★ reads} and
         counted_days [dates passing the day test])
        one_day:           clade findings with ★ evidence on fewer than
                           EVIDENCE_MIN_DAYS days (possible jackpot, watch);
                           each has one_day_after (see _one_day_after)
        unresolved:        [{fingerprint, candidate_count, common_ancestor,
                             total_reads, pattern_count}]
        novel:             {total_reads, pattern_count, top_patterns}
        total_unexplained_reads: int
        summary: str
    """
    panel_set = set(panel_variants)
    tree = _Tree(panel_parent_map)

    panel_sigs: Dict[str, Set[str]] = {
        pv: all_lineage_signatures.get(pv, set()) for pv in panel_set}
    _missing = sorted(pv for pv, sg in panel_sigs.items() if not sg)
    logger.info(
        f"[scanner] panel={sorted(panel_set)} lineages={len(all_lineage_signatures)} "
        f"patterns={0 if unexplained_patterns is None else len(unexplained_patterns)} "
        f"min_read_count={min_read_count}"
        + (f" PANEL VARIANTS WITHOUT SIGNATURE: {_missing}" if _missing else ""))

    patterns = unexplained_patterns
    if patterns is None or patterns.empty:
        return _empty_result()

    # ── performance: build a mutation -> set(lineages) index ONCE, and a
    # mutation -> carrier-count map. All candidate/carrier lookups then use
    # fast set intersection instead of scanning all ~5000 signatures each time
    # (the pattern loop alone is ~26k patterns, so per-pattern full scans were
    # the bottleneck). ─────────────────────────────────────────────────────
    _mut_index: Dict[str, Set[str]] = {}
    for _lin, _s in all_lineage_signatures.items():
        for _m in _s:
            _mut_index.setdefault(_m, set()).add(_lin)
    _carrier_count = {m: len(ls) for m, ls in _mut_index.items()}

    def _candidates_for(muts):
        """Lineages whose signature contains ALL of muts — via index."""
        muts = list(muts)
        if not muts:
            return []
        acc = set(_mut_index.get(muts[0], ()))
        for m in muts[1:]:
            acc &= _mut_index.get(m, set())
            if not acc:
                break
        return acc

    # aggregate per assigned clade
    clade_hits: Dict[str, dict] = {}
    unresolved_hits: Dict[frozenset, dict] = {}
    novel_reads = 0
    novel_patterns: List[dict] = []
    total_unexplained = 0

    # collect all observed co-occurrence patterns (mut-sets) for member
    # filtering — a member is only plotted if its specific amplicon combo
    # actually appears co-occurring in the data. Stored WITH read counts so we
    # can report per-region co-occurrence strength for the UI threshold slider.
    observed_patterns: List = []   # list of (frozenset(muts), count)
    observed_dated: List = []      # list of (frozenset(muts), count, date)
    # with the reference side: (present, absent, count, date) — absent =
    # positions where the read shows the reference base (worker, 2026-09-30)
    observed_full: List = []

    # min_read_count applies to the TOTAL reads carrying a fingerprint, not to
    # each raw pattern: the same signal is split into many small patterns by
    # read coverage (which panel positions a read happens to span), so a
    # per-pattern threshold drops real variants piece by piece (XFG's ~50k spike
    # reads vanished at min_read_count=500). Single raw patterns below
    # _NOISE_FLOOR reads are still ignored as noise.
    _NOISE_FLOOR = 2
    _rows = []
    fp_total: Dict[frozenset, int] = {}
    # the floor applies to all reads with the same present mutations on a
    # day: rows are also split by confirmed_absent (2026-09-30), which must
    # not turn a 5-read pattern into ignored 1-read rows
    _pat_total: Dict[tuple, int] = {}
    # plain dicts (2026-11-02): iterrows built a pandas Series per row, ~1 s
    # for 35k patterns; every use below is row[...] / row.get(...)
    for row in patterns.to_dict("records"):
        present = set(row["confirmed_present"])
        count = int(row["count"])
        fp = frozenset(beyond_panel(present, panel_sigs))
        _rows.append((row, present, count, fp))
        _k = (row.get("date", ""), frozenset(present))
        _pat_total[_k] = _pat_total.get(_k, 0) + count

    def _above_floor(row, present) -> bool:
        return _pat_total.get((row.get("date", ""), frozenset(present)), 0) >= _NOISE_FLOOR

    for row, present, count, fp in _rows:
        if _above_floor(row, present):
            fp_total[fp] = fp_total.get(fp, 0) + count

    min_read_count = int(_cfg("scanner.read_threshold_max", min_read_count))
    _all_reads = sum(c for _r, _p, c, _f in _rows if _above_floor(_r, _p))
    eff_min_reads = min(min_read_count,
                        max(READ_THRESHOLD_FLOOR,
                            int(round(READ_THRESHOLD_SHARE * _all_reads))))

    for row, present, count, fingerprint in _rows:
        if not _above_floor(row, present):
            continue
        total_unexplained += count
        if len(present) >= 2:
            observed_patterns.append((frozenset(present), count))
            observed_dated.append((frozenset(present), count, row.get("date", "")))
            _ab = row.get("confirmed_absent", None)
            observed_full.append((frozenset(present),
                                  frozenset(_ab) if isinstance(_ab, (list, tuple, set)) else frozenset(),
                                  count, row.get("date", "")))

        if len(fingerprint) < MIN_FINGERPRINT:
            continue  # not co-occurrence beyond panel
        if fp_total.get(fingerprint, 0) < eff_min_reads:
            continue  # too little evidence for this fingerprint overall
        fingerprint = set(fingerprint)

        node, kind, candidates = _assign(
            fingerprint, all_lineage_signatures, tree, _candidates_for, panel_set
        )

        if kind == "novel":
            novel_reads += count
            novel_patterns.append(
                {"count": count, "date": row.get("date", ""),
                 "mutations": sorted(fingerprint)[:12]}
            )
            continue

        if kind == "unresolved":
            lca = tree.dominant_clade(candidates, min_fraction=0.9) or ""
            key = frozenset(fingerprint)
            slot = unresolved_hits.get(key)
            if slot is None:
                slot = unresolved_hits[key] = {
                    "fingerprint": sorted(fingerprint),
                    "candidate_count": len(candidates),
                    "common_ancestor": lca or "",
                    "total_reads": 0, "pattern_count": 0,
                }
            slot["total_reads"] += count
            slot["pattern_count"] += 1
            continue

        # clade (may still be in_panel -> explained, drop those)
        rel, panel_anc = _panel_relationship(node, panel_set, tree)
        if rel == "in_panel":
            continue

        slot = clade_hits.get(node)
        if slot is None:
            slot = clade_hits[node] = {
                "node": node,
                "relationship": rel,
                "panel_ancestor": panel_anc,
                "total_reads": 0, "pattern_count": 0,
                "observed_mutations": set(),
                "designation": "",
                "candidates": set(),
            }
        slot["total_reads"] += count
        slot["pattern_count"] += 1
        slot["observed_mutations"].update(fingerprint)
        slot["candidates"].update(candidates)

    # ── build output lists ────────────────────────────────────────────────
    # one cache shared by all findings of this scan (same patterns, same tree):
    # identical groups / member signatures recur across hundreds of members on
    # the granular Nextclade tree, so each is evaluated once. Speed only.
    _scan_cache: dict = {}
    _all_clades = [
        _finalize_clade(s, tree, all_lineage_signatures, observed_patterns,
                        observed_dated, _carrier_count, _candidates_for,
                        cache=_scan_cache)
        for s in clade_hits.values()
    ]

    # de-duplicate co-occurrence blocks across findings. A recombinant like XFG
    # (no parent chain) gets pulled in as an "associated" member of its backbone
    # clade (LF.7), so the SAME discriminating group is emitted both under LF.7
    # and under XFG's own finding. Assign each group to exactly one owner — the
    # finding whose node IS the group's driver (family_root), else the most
    # specific (deepest) finding — and strip it from the rest. Runs AFTER the ★
    # annotation below, so a block goes to the finding where it is ★ (XFG's
    # 8350C block must stay with XFG, not with its descendant XFG.1, under which
    # 8350C is shared with the rest of XFG and would be ★ nowhere).

    # ── classify each finding on its OWN merits (flattened, no nesting) ─────
    # The pango tree nests findings (JN.1 ⊃ LF.7 ⊃ LF.7.9). Nesting let a tiny
    # backbone parent (JN.1, ~2.5k reads) decide the fate of a huge descendant
    # (LF.7, ~715k) — with the ★ rule that either hid LF.7 or dropped its reads.
    # So classify EVERY finding node independently:
    #   has a discriminating (★) block   -> confirmed (co-occurrence-confirmed)
    #   no ★ block (backbone / no block) -> matched-no-haplotype (violet)
    # A ★ block is an observed amplicon group carrying a mutation rare outside
    # the finding's family (STAR_OUTSIDE_MAX); an all-backbone block (e.g. LF.7's
    # "@ 7842 [101 lineages]") can't confirm a specific variant.
    for c in _all_clades:
        c["member_resolved"] = bool(c.get("member_blocks"))
        c["sub_findings"] = []      # flattened: each node stands on its own
        c["parent_clade"] = None

    _fam_cache: Dict[str, Set[str]] = {}
    _rroot_cache: Dict[str, Optional[str]] = {}

    def _family(root):
        if root not in _fam_cache:
            fam, stack = {root}, [root]
            while stack:
                for ch in tree.children.get(stack.pop(), []):
                    if ch not in fam:
                        fam.add(ch)
                        stack.append(ch)
            _fam_cache[root] = fam
        return _fam_cache[root]

    def _rroot(lin):
        if lin not in _rroot_cache:
            x, found, seen = lin, None, set()
            while x and x not in seen:
                seen.add(x)
                head = x.split(".")[0]
                if head.startswith(_REC_ROOT_PREFIX) and head == x:
                    found = x
                x = tree.parent.get(x, "")
            _rroot_cache[lin] = found
        return _rroot_cache[lin]

    _rcs = _rc(tree, all_lineage_signatures)
    # lineages under a recombinant root, and that root (2026-11-02): only they
    # can have inherited a mutation from the finding, so the counts below look
    # at them alone instead of calling _inh for every carrier (8 M calls, 3 s
    # of Lugano's naming). Same counts as before.
    _rec_of = {l: r for l in all_lineage_signatures if (r := _rroot(l))}
    _rec_set = set(_rec_of)

    def _annotate_outside(c):
        """Per block and mutation: carriers outside the finding's family."""
        for b in c.get("member_blocks", []) or []:
            fr = b.get("family_root") or c["node"]
            fam = _family(c["node"]) | _family(fr)
            roots = {_rroot(c["node"]), _rroot(fr)}

            def _n_inh(lins, ms):
                """how many of lins sit under another recombinant that got
                every one of ms from the finding (one answer per root)"""
                n, memo = 0, {}
                for l in lins & _rec_set:
                    r = _rec_of[l]
                    if r in roots:
                        continue
                    k = memo.get(r)
                    if k is None:
                        k = all(_rcs.made_from(r, c["node"], m) or _rcs.made_from(r, fr, m)
                                for m in ms)
                        memo[r] = k
                    n += k
                return n
            out = {}
            for m in b.get("discriminating", []):
                outside = _mut_index.get(m, set()) - fam
                n_inh = _n_inh(outside, (m,))
                out[m] = (len(outside) - n_inh, n_inh)
            b["mut_outside"] = {m: v[0] for m, v in out.items()}
            # ★ per mutation, by the same rule the scanner confirms with — the
            # UI reads this instead of re-deriving it from global carrier counts
            b["mut_star"] = {m: v[0] <= STAR_OUTSIDE_MAX for m, v in out.items()}
            b["_outside_pairs"] = out
            # the block's mutations TOGETHER: lineages outside the family that
            # carry the whole combination, split the same way as for ★. A
            # combination can be specific when none of its mutations is alone
            # (22792T+22865T+22893G+23021G: only XFG-family lineages).
            g = b.get("discriminating", [])
            outside_g = set(_candidates_for(g)) - fam if len(g) >= 2 else set()
            n_inh_g = _n_inh(outside_g, tuple(g))
            b["combo_specific"] = bool(
                len(g) >= 2 and len(outside_g) - n_inh_g <= STAR_OUTSIDE_MAX)

    def _block_is_star(b):
        return any(o <= STAR_OUTSIDE_MAX
                   for o, _inh_n in (b.get("_outside_pairs") or {}).values())

    # informative reads per day: from the completeness result, else this
    # city's unexplained reads (a smaller total -> a stricter share test)
    _day_tot: Dict[str, int] = {}
    if day_totals:
        _day_tot = {str(d)[:10]: int(n) for d, n in day_totals.items()}
    else:
        for _r, _p, _c, _f in _rows:
            if _above_floor(_r, _p):
                _d = str(_r.get("date", ""))[:10]
                _day_tot[_d] = _day_tot.get(_d, 0) + _c

    # ── evidence per read (2026-09-30) ────────────────────────────────────
    # A read is evidence for a finding when the lineages that FIT it — carry
    # every mutation it shows and none of those where it shows the reference
    # — are inside the finding's family, with the ★ outsider limits
    # (<= STAR_OUTSIDE_MAX lineages that didn't inherit them from the finding;
    # recombinants made from the finding are tolerated — option C) — under other
    # recombinant roots, which mostly inherited the mutations). Reads that
    # also fit an unrelated circulating lineage are not evidence: an XFG read
    # that looks like PY.1.1.1 on its present mutations shows the reference
    # where PY.1.1.1 has a mutation; the July "BA.3.2.2" reads show the
    # reference at BA.3.2's own positions.
    _bit, _mmask = _lineage_masks(all_lineage_signatures)
    _all_mask = (1 << len(_bit)) - 1
    _rec_mask: Dict[str, int] = {}
    for _l, _b in _bit.items():
        _r = _rroot(_l)
        if _r:
            _rec_mask[_r] = _rec_mask.get(_r, 0) | _b
    _fit_cache: Dict[tuple, int] = {}

    def _fit_mask(present: frozenset, absent: frozenset) -> int:
        key = (present, absent)
        m = _fit_cache.get(key)
        if m is None:
            m = _all_mask
            for x in present:
                m &= _mmask.get(x, 0)
                if not m:
                    break
            if m:
                for x in absent:
                    m &= ~_mmask.get(x, 0)
            _fit_cache[key] = m
        return m

    def _evidence_days(c):
        """{date: evidence reads} for a finding (see above), and the dates
        that pass the day test."""
        node = c["node"]
        fam_mask = 0
        for l in _family(node):
            fam_mask |= _bit.get(l, 0)
        own = _rroot(node)
        # lineages under recombinants made from this finding: tolerated
        inh_mask = 0
        for _r, _rm in _rec_mask.items():
            if _r != own and _rcs.made_from(_r, node):
                inh_mask |= _rm
        by_day: Dict[str, int] = {}
        by_pat: Dict[tuple, int] = {}
        if fam_mask:
            for present, absent, cnt, date in observed_full:
                fit = _fit_mask(present, absent)
                if not fit & fam_mask:
                    continue                  # no family lineage fits the read
                out = fit & ~fam_mask & ~inh_mask
                if out and _popcount(out) > STAR_OUTSIDE_MAX:
                    continue                  # fits outsiders too: not specific
                _d = str(date)[:10]
                by_day[_d] = by_day.get(_d, 0) + cnt
                by_pat[(present, absent)] = by_pat.get((present, absent), 0) + cnt
        c["_evidence_patterns"] = by_pat
        counted = sorted(d for d, n in by_day.items()
                         if n >= EVIDENCE_MIN_READS
                         and n >= EVIDENCE_MIN_SHARE * _day_tot.get(d, n))
        return dict(sorted(by_day.items())), counted

    for c in _all_clades:
        _annotate_outside(c)
    _dedupe_member_blocks(_all_clades, tree, _block_is_star)
    # too few reads to name anything: dropped (their reads stay in the grey gap)
    _all_clades = [c for c in _all_clades if c["total_reads"] >= eff_min_reads]
    for c in _all_clades:
        c["evidence_days"], c["counted_days"] = _evidence_days(c)
    confirmed = [c for c in _all_clades if len(c["counted_days"]) >= EVIDENCE_MIN_DAYS]
    one_day = [c for c in _all_clades if 0 < len(c["counted_days"]) < EVIDENCE_MIN_DAYS]
    _add_notes(confirmed, one_day, panel_set, all_lineage_signatures, tree)
    _sampling = sorted(set(_day_tot) | set(str(d)[:10] for d in (position_coverage or {})))
    for c in one_day:
        c["one_day_after"] = _one_day_after(c, _sampling, position_coverage)
    for c in _all_clades:
        c.pop("_evidence_patterns", None)       # sets: not JSON, never shipped
    _backbone = [c for c in _all_clades if not c["counted_days"]]
    for c in _all_clades:
        for b in c.get("member_blocks", []) or []:
            b.pop("_outside_pairs", None)

    # collapse a backbone lineage chain to its single most-informative node:
    # among backbone findings in an ancestor/descendant relationship keep only
    # the highest-read one (LF.7 715k over its parent JN.1 2.5k and its child
    # LF.7.9 81k), so the violet list isn't flooded with the same branch.
    def _related(a, b):
        return a == b or tree.is_descendant(a, b) or tree.is_descendant(b, a)

    _backbone.sort(key=lambda c: -c["total_reads"])
    _kept_backbone = []
    for c in _backbone:
        if any(_related(c["node"], k["node"]) for k in _kept_backbone):
            continue
        _kept_backbone.append(c)

    matched_no_haplotype = [{
        "node": c["node"],
        "relationship": c.get("relationship", ""),
        "member_count": c.get("member_count", 1),
        "total_reads": c["total_reads"],
        "observed_mutations": c["observed_mutations"][:8],
    } for c in _kept_backbone]

    resolved_clade = sorted(confirmed, key=lambda x: -x["total_reads"])
    one_day = sorted(one_day, key=lambda x: -x["total_reads"])
    matched_no_haplotype.sort(key=lambda x: -x["total_reads"])
    unresolved = sorted(
        unresolved_hits.values(), key=lambda x: -x["total_reads"]
    )

    novel_patterns, _hot = _drop_hotspots(
        novel_patterns, hotspots, _day_tot, _mut_index, _candidates_for)
    novel_reads = sum(int(p["count"]) for p in novel_patterns)
    novel = {
        "hotspot": _hot,
        "total_reads": novel_reads,
        "top_patterns": sorted(
            novel_patterns, key=lambda x: -x["count"]
        )[:10],
    }
    # same rule as the main loop (fingerprint totals), so counts always agree
    novel["pattern_count"] = len(novel_patterns)
    novel["groups"] = _novel_groups(novel_patterns, _day_tot, _sampling, position_coverage)
    _novel_clues(novel["groups"], novel_patterns, observed_full, _mut_index, tree)

    summary = _summary(resolved_clade, unresolved, novel)
    logger.info(
        f"[scanner] reads={total_unexplained:,} fingerprints>=2={sum(1 for f in fp_total if len(f) >= 2)} "
        f"threshold={eff_min_reads} "
        f"passing={sum(1 for f, n in fp_total.items() if len(f) >= 2 and n >= eff_min_reads)} | "
        f"confirmed={[(c['node'], len(c['counted_days'])) for c in resolved_clade]} "
        f"one_day={[c['node'] for c in one_day]} "
        f"named_not_specific={[c['node'] for c in matched_no_haplotype]} "
        f"unresolved={len(unresolved)} novel={novel['pattern_count']}")

    result = {
        "resolved_clade": resolved_clade,
        "one_day": one_day,
        "matched_no_haplotype": matched_no_haplotype,
        "unresolved": unresolved,
        "novel": novel,
        "total_unexplained_reads": total_unexplained,
        "summary": summary,
    }
    # ── backward-compat shim ──────────────────────────────────────────────
    # Map the new clade-only shape onto the legacy keys the current UI reads,
    # so nothing crashes during the UI transition. Legacy consumers see:
    #   missing_from_panel  <- new-lineage clades (not descended from panel)
    #   emerging_sublineage <- sublineage clades (descend from panel)
    #   possibly_new        <- novel
    result["missing_from_panel"] = [
        {"variant": c["node"], "total_reads": c["total_reads"],
         "pattern_count": c["pattern_count"],
         "observed_mutations": c["observed_mutations"],
         "cluster_key": c["node"]}
        for c in resolved_clade if c["relationship"] == "new_lineage"
    ]
    result["emerging_sublineage"] = [
        {"lineage": c["node"], "parent": c["panel_ancestor"] or "",
         "total_reads": c["total_reads"], "pattern_count": c["pattern_count"],
         "observed_mutations": c["observed_mutations"]}
        for c in resolved_clade if c["relationship"] == "sublineage"
    ]
    result["possibly_new"] = novel
    return result


def _day_passes(n: int, day_total: int) -> bool:
    """The per-day evidence rule (>= EVIDENCE_MIN_READS reads and
    >= EVIDENCE_MIN_SHARE of the day's informative reads)."""
    return n >= EVIDENCE_MIN_READS and n >= EVIDENCE_MIN_SHARE * day_total


def _drop_hotspots(patterns: List[dict], hotspots, day_tot: Dict[str, int],
                   mut_index: Dict[str, Set[str]], candidates_for) -> tuple:
    """Error hotspots out of novel patterns (2026-10-02).

    A position where the city's data shows >= 2 different new bases is an
    error hotspot: a virus has one new base at a position. A mutation there
    that NO pango lineage carries is left out of the pattern; a lineage's own
    mutation is always kept (22896G, 11851T…: hotspot positions include real
    lineage sites, whose noise reaches 1 % at deep coverage).
    A pattern left with < 2 mutations (a real mutation + noise, e.g.
    11851T + 11878T) or one a pango lineage carries is no longer novel.

    hotspots: positions from the data (deep scan); None -> positions where the
    novel reads themselves show >= 2 bases on days passing the day rule.
    Returns (kept patterns, {reads, patterns, positions}). No threshold of its
    own: the data side uses the check's absent_freq and min_cov."""
    hot = ({int(p) for p in hotspots} if hotspots is not None
           else set(_multi_alt_positions(patterns, day_tot)))
    kept, n_reads, n_pats = [], 0, 0
    for p in patterns:
        clean = [m for m in p["mutations"] if _mut_pos(m) not in hot or m in mut_index]
        if len(clean) == len(p["mutations"]):
            kept.append(p)
            continue
        if len(clean) < MIN_FINGERPRINT or candidates_for(clean):
            n_reads += int(p["count"])
            n_pats += 1
            continue
        kept.append({**p, "mutations": clean})
    return kept, {"reads": n_reads, "patterns": n_pats, "positions": len(hot)}


def _multi_alt_positions(patterns: List[dict], day_tot: Dict[str, int]) -> Dict[int, List[str]]:
    """Positions where novel reads show SEVERAL different new bases, each on
    some day passing the evidence rule — {position: [bases]}.

    A virus has one base at a position; a sequencing-error hotspot shows every
    base (Zürich 17857A / 17857C / 17857G, each next to the real 17859C). Such
    patterns repeat over days and cities because the error is steady, so the
    day rule cannot remove them; this can. No new threshold: every base must
    pass the same rule as findings."""
    per: Dict[tuple, Dict[str, int]] = {}          # (pos, base) -> {date: reads}
    for p in patterns:
        d = str(p.get("date", ""))[:10]
        for m in p["mutations"]:
            pos = _mut_pos(m)
            if pos < 0 or not m[-1:].isalpha():
                continue
            slot = per.setdefault((pos, m[-1]), {})
            slot[d] = slot.get(d, 0) + int(p["count"])
    bases: Dict[int, List[str]] = {}
    for (pos, base), by_day in per.items():
        if any(_day_passes(n, day_tot.get(d, 0)) for d, n in by_day.items()):
            bases.setdefault(pos, []).append(base)
    return {pos: sorted(b) for pos, b in bases.items() if len(b) >= 2}


def _novel_groups(patterns: List[dict], day_tot: Dict[str, int],
                  sampling: Optional[List[str]] = None,
                  coverage: Optional[Dict[str, Dict[str, int]]] = None,
                  top: int = 20) -> List[dict]:
    """Novel patterns grouped by mutation set: {mutations, reads, days, timeline}.
    days = dates passing the same per-day evidence rule as findings
    (>= EVIDENCE_MIN_READS reads and >= EVIDENCE_MIN_SHARE of the day).
    timeline = [[date, mark]] for every sampling date: day (passes the rule) ·
    seen (reads, below the rule) · gone (>= MIN_COVERAGE reads at its positions,
    none with it) · uncovered (fewer) · unknown (no coverage data).
    Error hotspots are already out (_drop_hotspots)."""
    by: Dict[tuple, Dict[str, int]] = {}
    for p in patterns:
        k = tuple(p["mutations"])
        d = str(p.get("date", ""))[:10]
        by.setdefault(k, {})
        by[k][d] = by[k].get(d, 0) + int(p["count"])
    out = []
    for k, per_day in by.items():
        days = sorted(d for d, n in per_day.items() if _day_passes(n, day_tot.get(d, 0)))
        tl = []
        for d in (sampling or sorted(day_tot)):
            n = per_day.get(d, 0)
            if d in days:
                mark = "day"
            elif n:
                mark = "seen"
            elif coverage is None or d not in coverage:
                mark = "unknown"
            else:
                cov = min((int(coverage[d].get(str(_mut_pos(m)), 0)) for m in k), default=0)
                mark = "gone" if cov >= MIN_COVERAGE else "uncovered"
            tl.append([d, mark])
        out.append({"mutations": list(k), "reads": sum(per_day.values()), "days": days,
                    "timeline": tl})
    out.sort(key=lambda g: (-len(g["days"]), -g["reads"]))
    return out[:top]


def _novel_clues(groups: List[dict], patterns: List[dict], observed_full: List,
                 mut_index: Dict[str, Set[str]], tree) -> None:
    """Clues that a novel group is a real mutation + a steady misread rather
    than a new variant (2026-10-02). Nothing is hidden on them; the table shows
    them. Adds g["clue"] = {anchor, lineage, partners, together}:
      anchor    the group's mutation on the most reads (the common background
                the others ride on)
      lineage   who carries the anchor: the one carrier, or the clade most
                carriers sit in; None when no lineage does or none dominates
      n_lineages how many pango lineages carry the anchor
      partners  different other mutations the anchor has across novel patterns
      together  of the reads carrying the anchor that also cover the group's
                other positions, the share carrying all of the group — a real
                new combination is on most of them, a misread on ~1 %"""
    partners: Dict[str, Set[str]] = {}
    for p in patterns:
        for m in p["mutations"]:
            partners.setdefault(m, set()).update(x for x in p["mutations"] if x != m)
    reads: Dict[str, int] = {}
    want = {m for g in groups for m in g["mutations"]}
    for present, _absent, cnt, _d in observed_full:
        for m in want & present:
            reads[m] = reads.get(m, 0) + cnt
    for g in groups:
        muts = g["mutations"]
        anchor = max(muts, key=lambda m: (reads.get(m, 0), m))
        cs = sorted(mut_index.get(anchor, ()))
        lin = cs[0] if len(cs) == 1 else (tree.dominant_clade(cs, 0.6) if cs else None)
        rest = [m for m in muts if m != anchor]
        num = den = 0
        for present, absent, cnt, _d in observed_full:
            if anchor in present and all(m in present or m in absent for m in rest):
                den += cnt
                if all(m in present for m in rest):
                    num += cnt
        g["clue"] = {"anchor": anchor, "lineage": lin, "n_lineages": len(cs),
                     "partners": len(partners.get(anchor, ())),
                     "together": round(num / den, 4) if den else None}


# a later sample "covered" a finding when this many reads spanned one of its
# ★ positions — the same minimum the co-occurrence check uses to measure a marker
MIN_COVERAGE = int(_cfg("check.min_cov", 100))


def _one_day_after(c: dict, sampling: List[str],
                   coverage: Optional[Dict[str, Dict[str, int]]]) -> dict:
    """What happened after a one-day finding's day, in this city:

      latest       its day is the last sample — too early to tell, watch it
      seen_again   later samples had some evidence reads, but on no day enough
                   to count (day rule) — weak recurrence
      not_covered  later samples exist but none had >= MIN_COVERAGE reads at
                   its ★ positions — it could not have shown up
      not_seen     later samples covered its positions and it was gone —
                   likely a one-sample artefact

    Returns {state, day, later, covered, seen, last, timeline}; `covered` is
    None when the result has no per-position coverage (older completeness
    results). timeline: [[date, mark], …] from its day to the last sample,
    mark = day | seen | gone | uncovered | unknown — drawn as a tiny calendar."""
    days = sorted(str(d)[:10] for d in c.get("counted_days", []) or [])
    day = days[-1] if days else ""
    later = [d for d in sampling if d > day]
    ev = {str(d)[:10]: n for d, n in (c.get("evidence_days") or {}).items()}
    seen = [d for d in later if ev.get(d, 0) > 0]
    out = {"day": day, "later": len(later), "seen": len(seen),
           "last": sampling[-1] if sampling else "", "covered": None}
    pos = sorted({_mut_pos(m) for b in c.get("member_blocks", []) or []
                  for m, s in (b.get("mut_star") or {}).items() if s})
    if not pos:             # combinations only: their mutations' positions
        pos = sorted({_mut_pos(m) for b in c.get("member_blocks", []) or []
                      for m in b.get("discriminating", [])})
    def _cov_ok(d):
        return max((int((coverage.get(d) or {}).get(str(p), 0)) for p in pos),
                   default=0) >= MIN_COVERAGE
    if coverage is not None:
        out["covered"] = sum(1 for d in later if _cov_ok(d))
    tl = [[day, "day"]] if day else []
    for d in later:
        if ev.get(d, 0) > 0:
            tl.append([d, "seen"])
        elif coverage is None:
            tl.append([d, "unknown"])
        else:
            tl.append([d, "gone" if _cov_ok(d) else "uncovered"])
    out["timeline"] = tl
    if not later:
        out["state"] = "latest"
    elif seen:
        out["state"] = "seen_again"
    elif out["covered"] == 0:
        out["state"] = "not_covered"
    else:
        out["state"] = "not_seen"
    return out


def _evidence_regions(pats: Dict[tuple, int], min_reads: int) -> List[List[int]]:
    """Genome regions the evidence comes from: position ranges of evidence
    read patterns (with >= min_reads reads), overlapping ranges merged.
    Regions are sequenced separately, so evidence in several regions is
    independent; one region can be one molecule type or a convergent
    combination."""
    spans = []
    for (present, absent), n in pats.items():
        if n < min_reads:
            continue
        pos = [_mut_pos(m) for m in list(present) + list(absent)]
        pos = [p for p in pos if p >= 0]
        if pos:
            spans.append([min(pos), max(pos)])
    spans.sort()
    out: List[List[int]] = []
    for lo, hi in spans:
        if out and lo <= out[-1][1]:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return out


def _add_notes(confirmed: List[dict], one_day: List[dict], panel_set: Set[str],
               all_sigs: Dict[str, Set[str]], tree: "_Tree") -> None:
    """Facts shown next to a finding so the user can judge it (no rule uses
    them): evidence_regions, has_star (any ★ marker, or combinations only),
    confirmed_descendants (other confirmed findings below it in the tree — an
    ancestor like JN.1 is shown folded)."""
    nodes = [c["node"] for c in confirmed]
    for c in confirmed + one_day:
        pats = c.get("_evidence_patterns", {}) or {}
        c["evidence_regions"] = _evidence_regions(pats, EVIDENCE_MIN_READS)
        c["has_star"] = any(any((b.get("mut_star") or {}).values())
                            for b in (c.get("member_blocks") or []))
        c["confirmed_descendants"] = [n for n in nodes
                                      if n != c["node"] and tree.is_descendant(n, c["node"])]


def _clade_root_of(members: List[str], tree: "_Tree") -> str:
    """Tightest single label for a set of members: the deepest node that is an
    ancestor of (or equal to) all of them. Falls back to the shortest name
    when they don't share a common ancestor (e.g. recombinants)."""
    if len(members) == 1:
        return members[0]
    common = None
    for m in members:
        anc = tree.ancestors(m) | {m}
        common = anc if common is None else (common & anc)
    if not common:
        return sorted(members, key=lambda x: (len(x), x))[0]
    return max(common, key=tree.depth)


def _finalize_clade(s: dict, tree: "_Tree", all_sigs: Dict[str, Set[str]],
                    observed_patterns: List = None,
                    observed_dated: List = None,
                    carrier_count: Dict[str, int] = None,
                    candidates_fn=None,
                    cache: Optional[dict] = None) -> dict:
    """Build the clade finding with per-member co-occurrence blocks.

    Selection rule for which members to plot:
      1. specific  — the member has an amplicon-local mutation combination
         carried by few other lineages (discriminating).
      2. observed  — that specific combination actually appears co-occurring
         in the data (is a subset of some observed co-occurrence pattern).
      3. collapse  — members sharing the same observed combination can't be
         told apart, so they're grouped into one "family" block.

    This reduces a clade of 100+ candidates to the handful of distinguishable
    groups the co-occurrence data can actually confirm.
    """
    observed_patterns = observed_patterns or []
    observed_dated = observed_dated or []
    carrier_count = carrier_count or {}
    cache = {} if cache is None else cache
    _c_groups = cache.setdefault("groups", {})      # restricted sig -> groups
    _c_obs = cache.setdefault("observed", {})       # group -> bool
    _c_reads = cache.setdefault("reads", {})        # group -> int
    _c_carr = cache.setdefault("carriers", {})      # group -> carriers
    if "universe" not in cache:
        # every mutation that appears in some observed pattern; a member's
        # groups depend only on its signature restricted to this set
        cache["universe"] = set().union(*(op for op, _c in observed_patterns)) \
            if observed_patterns else set()
    if "pos_index" not in cache:
        # position -> mutations carried by any lineage (for absent markers)
        _pi: Dict[int, Set[str]] = {}
        for _sl in all_sigs.values():
            for _mm in _sl:
                _pi.setdefault(_mut_pos(_mm), set()).add(_mm)
        cache["pos_index"] = _pi
    if "rec_lin" not in cache:
        # lineage -> its recombinant root, for those under one (2026-11-02)
        cache["rec_lin"] = {l: r for l in all_sigs if (r := tree.rec_root(l))}
    _rec_lin = cache["rec_lin"]
    _rec_lin_set = set(_rec_lin)
    _universe = cache["universe"]
    _pos_index = cache["pos_index"]
    node = s["node"]
    candidates = sorted(s["candidates"])
    phylo = [c for c in candidates
             if c == node or tree.is_descendant(c, node)]
    associated = [c for c in candidates
                  if c not in phylo and not tree.parent.get(c, "")]
    members = phylo + associated
    if not members:
        members = candidates

    member_sigs = {m: all_sigs.get(m, set()) for m in members}
    shared = set.intersection(*member_sigs.values()) if member_sigs else set()

    def _pos(m):
        return _mut_pos(m)

    def _amplicon_groups(member_sig):
        """Discriminating co-occurrence groups for a variant, defined by the
        DATA: each group is the intersection of the variant's signature with an
        observed co-occurrence pattern. Because LAPIS returns a pattern only when
        those mutations were seen together on reads, a pattern IS a set of
        same-amplicon, co-occurring mutations — so we don't guess amplicon
        boundaries by base-pair distance. We take each observed pattern, intersect
        it with the variant's signature, and keep the intersections of >=2
        mutations (the part of that amplicon's co-occurrence that belongs to this
        variant). Deletions/insertions are dropped (LAPIS returns them as N).

        This replaces distance-based clustering, which merged mutations that never
        actually co-occur (e.g. BA.3.2.2's 25699..27259 chained into one group no
        read could cover), hiding real tight combos like {26645T,26718T,26771T}."""
        sig_no_indel = frozenset(m for m in member_sig
                                 if "-" not in m and "+" not in m and m in _universe)
        hit = _c_groups.get(sig_no_indel)
        if hit is not None:
            return hit
        seen = set()
        out = []
        for op, _cnt in observed_patterns:
            inter = frozenset(m for m in op if m in sig_no_indel)
            if len(inter) >= 2 and inter not in seen:
                seen.add(inter)
                out.append(inter)
        _c_groups[sig_no_indel] = out
        return out

    def _is_observed(group):
        # fractional: the group is "observed" if a single read/pattern shows
        # most of it (>= 80%), not necessarily all. Dense discriminating groups
        # (e.g. NB.1.8.1's 24-mut spike) rarely appear in full on one pattern
        # due to coverage/variation, but a strong partial match is real signal.
        key = frozenset(group)
        if key in _c_obs:
            return _c_obs[key]
        g = set(group)
        best = 0.0
        for op, _cnt in observed_patterns:
            inter = len(g & op)
            if inter >= 2:
                best = max(best, inter / len(g))
        _c_obs[key] = best >= 0.8
        return _c_obs[key]

    def _group_reads(group):
        # total co-occurrence reads where this group appears (fractional >=80%)
        # — the region's signal strength, used for the UI threshold slider.
        key = frozenset(group)
        if key in _c_reads:
            return _c_reads[key]
        g = set(group)
        total = 0
        for op, cnt in observed_patterns:
            inter = len(g & op)
            if inter >= 2 and inter / len(g) >= 0.8:
                total += cnt
        _c_reads[key] = total
        return total

    # for each member, find its best specific+observed amplicon group(s)
    # keyed by the observed combination so identical combos collapse.
    # Specificity counts carriers OUTSIDE the clade family — sibling
    # descendants (PQ.* for NB.1.8.1) sharing the group are the same family,
    # not "other" variants, so they don't count against specificity.
    # the finding's family = its candidate members PLUS every descendant of its
    # node in the tree: a group carried by the node's own sublineages (XFG's
    # 8350C, carried by all ~380 XFG lineages) must not count as "outside" just
    # because this finding's reads matched only some of them (e.g. the 22899A
    # subset) — otherwise the variant's ★ block is never built.
    family = set(members) | tree.family(node)
    _node_root = tree.rec_root(node)
    _rcf = _rc(tree, all_sigs)
    _nout: dict = {}
    combo_to_members = {}   # frozenset(group) -> {members, n_other, n_total}
    for m in members:
        for g in _amplicon_groups(member_sigs[m]):
            carriers = _c_carr.get(g)
            if carriers is None:
                if candidates_fn is not None:
                    carriers = candidates_fn(g)
                else:
                    carriers = [l for l, sg in all_sigs.items() if g.issubset(sg)]
                _c_carr[g] = carriers
            # recombinants under a different root made from this node (XFY, XFV …
            # from XFG) inherited the group: relatives, not competitors — same
            # rule as the ★ markers (option C)
            n_outside = _nout.get(g)
            if n_outside is None:
                # outside the family, minus those under another recombinant
                # made from this node (2026-11-02: only recombinant-descended
                # carriers are tested, one answer per root; same count)
                _cs = set(carriers) - family
                _n_in, _memo = 0, {}
                for l in _cs & _rec_lin_set:
                    r = _rec_lin[l]
                    if r == _node_root:
                        continue
                    k = _memo.get(r)
                    if k is None:
                        k = all(_rcf.made_from(r, node, x) for x in g)
                        _memo[r] = k
                    _n_in += k
                n_outside = len(_cs) - _n_in
                _nout[g] = n_outside
            if n_outside > SMALL_SET:
                continue          # not specific (many non-family carriers)
            if not _is_observed(g):
                continue          # not seen co-occurring
            slot = combo_to_members.setdefault(
                g, {"members": [], "n_other": n_outside,
                    "n_total": len(carriers)})
            slot["members"].append(m)

    # build blocks: one per distinguishable observed amplicon group. Each is a
    # piece of discriminating co-occurrence evidence for this clade — no region
    # is privileged, all observed discriminating groups are shown. Groups are
    # labelled by the clade family + a region index (the amplicon they're in).
    # For each block we also compute ABSENT markers: mutations from competing
    # variants in the SAME amplicon window that the family lacks (present +
    # absent gives sharper discrimination than present-only).
    _raw_blocks = []
    for g, info in sorted(combo_to_members.items(),
                          key=lambda kv: (min(_pos(m) for m in kv[0]))):
        fam = sorted(info["members"], key=lambda x: (len(x), x))
        gpos = sorted(_pos(m) for m in g)
        lo, hi = gpos[0] - 20, gpos[-1] + 20
        fam_sig = set().union(*(all_sigs.get(m, set()) for m in fam))
        absent = set()
        for p in range(lo, hi + 1):
            for mm in _pos_index.get(p, ()):
                if mm not in fam_sig and carrier_count.get(mm, 999) <= 60:
                    absent.add(mm)
        _raw_blocks.append({
            "members": fam,
            "n_outside": info["n_other"],
            "n_total": info["n_total"],
            "discriminating": sorted(g, key=_pos)[:25],
            "absent_markers": sorted(absent, key=_pos)[:6],
            "region_start": gpos[0],
            "reads": _group_reads(g),
        })

    # label: name each region by the tightest family its discriminating group
    # points to (the lineages carrying that exact group), not a generic index.
    # This surfaces the actual driver — XFG, XFP, PY.1.1 etc. — per region.
    blocks = []
    for b in _raw_blocks:
        fam = b["members"]
        ntot = b["n_total"]   # total lineages carrying this group (specificity)
        # label each region by the tightest family it points to, with the
        # lineage count so the user can judge specificity directly:
        #   1 carrier          -> "XFG @ 4184"              (specific variant)
        #   small (<=15)       -> "XFG family @ 4184 [9 lineages]"
        #   broad (>15)        -> "NB.1.8.1 clade @ 8299 [68 lineages]"
        root = fam[0] if len(fam) == 1 else _clade_root_of(fam, tree)
        # recombinants have no parent, so a group carried by the node's family
        # AND by recombinants that inherited it has no common ancestor and the
        # label fell back to the shortest name (e.g. "XHA" for XFG's 8350C
        # block). If the label lies outside the node's family while some of the
        # carriers are inside it, label it by the finding's node instead.
        _nfam = tree.family(node)
        if root not in _nfam and any(m in _nfam for m in fam):
            root = node
        if ntot == 1:
            label = f"{root} @ {b['region_start']}"
        elif ntot <= SMALL_SET:
            label = f"{root} family @ {b['region_start']} [{ntot} lineages]"
        else:
            label = f"{root} clade @ {b['region_start']} [{ntot} lineages]"
        blocks.append({
            "member": label,
            "family_root": root,
            "members": fam[:10],
            "member_count": len(fam),
            "discriminating": b["discriminating"],
            "absent_markers": b["absent_markers"],
            "reads": b["reads"],
            # per-mutation carrier count so the UI can show which rows are
            # discriminating (few carriers) vs backbone (many carriers)
            "mut_carriers": {m: carrier_count.get(m, 0)
                             for m in b["discriminating"]},
        })
    # strongest regions first (by co-occurrence reads) for the UI slider
    blocks.sort(key=lambda x: -x["reads"])

    # plottable members = union of all collapsed families
    plottable = sorted({m for info in combo_to_members.values()
                        for m in info["members"]})

    # no separate "shared/backbone" block — the discriminating groups ARE the
    # evidence. Keep shared_mutations empty so the UI doesn't show backbone.
    clade_block_muts = []

    # ── trend: co-occurrence signal of this clade's discriminating groups
    # over time, as a sparkline + direction. Uses the dated observed patterns
    # that match any of the clade's discriminating groups. ─────────────────
    _group_sets = [set(b["discriminating"]) for b in blocks]
    trend_series = []
    if _group_sets and observed_dated:
        from collections import defaultdict
        by_date = defaultdict(int)
        for muts, cnt, date in observed_dated:
            if not date:
                continue
            # does this pattern match any discriminating group (>=80%)?
            for g in _group_sets:
                inter = len(g & muts)
                if inter >= 2 and inter / len(g) >= 0.8:
                    by_date[date] += cnt
                    break
        if by_date:
            dates_sorted = sorted(by_date)
            # bucket into up to 8 points for a compact sparkline
            vals = [by_date[d] for d in dates_sorted]
            n = len(vals)
            if n > 8:
                # aggregate into 8 buckets
                import math
                bucket = math.ceil(n / 8)
                vals = [sum(vals[i:i+bucket]) for i in range(0, n, bucket)]
            trend_series = vals

    # peak date: the single date carrying the most discriminating reads — used
    # for the "seen mainly <date>" annotation in the UI.
    peak_date = ""
    if _group_sets and observed_dated:
        from collections import defaultdict as _dd
        _bd = _dd(int)
        for muts, cnt, date in observed_dated:
            if not date:
                continue
            for g in _group_sets:
                inter = len(g & muts)
                if inter >= 2 and inter / len(g) >= 0.8:
                    _bd[date] += cnt
                    break
        if _bd:
            peak_date = max(_bd, key=_bd.get)

    # direction: compare first third vs last third of the series
    trend = "flat"
    if len(trend_series) >= 3:
        third = max(1, len(trend_series) // 3)
        early = sum(trend_series[:third]) / third
        late = sum(trend_series[-third:]) / third
        if late > early * 1.5:
            trend = "rising"
        elif late < early * 0.5:
            trend = "declining"
        else:
            trend = "stable"

    # ── confidence + one-line verdict for a readable summary ──────────────
    # confidence combines: strongest region's reads, how many independent
    # regions have real signal, and whether the discriminating combos are tight.
    strong_regions = [b for b in blocks if b.get("reads", 0) >= 5000]
    top_reads = max((b.get("reads", 0) for b in blocks), default=0)
    n_strong = len(strong_regions)
    tightest = min((b.get("member_count", 999) for b in blocks), default=999)

    if top_reads >= 50000 and n_strong >= 1:
        confidence = "strong"
    elif top_reads >= 5000:
        confidence = "medium"
    else:
        confidence = "weak"

    # human verdict
    if not blocks:
        verdict = "no discriminating co-occurrence signal"
    elif confidence == "strong":
        verdict = (f"{n_strong} discriminating region(s) co-occur strongly "
                   f"({top_reads:,} reads)")
    elif confidence == "medium":
        verdict = f"discriminating signal present ({top_reads:,} reads)"
    else:
        verdict = f"weak signal ({top_reads:,} reads)"

    return {
        "node": node,
        "relationship": s["relationship"],
        "panel_ancestor": s["panel_ancestor"],
        "member_count": len(members),
        "members": (associated + phylo)[:30],
        "associated_members": associated[:10],
        "plottable_members": plottable,
        "total_reads": s["total_reads"],
        "signal_reads": top_reads,
        "pattern_count": s["pattern_count"],
        "observed_mutations": sorted(s["observed_mutations"]),
        "shared_mutations": clade_block_muts,
        "member_blocks": blocks,
        "designation": s["designation"],
        "confidence": confidence,
        "verdict": verdict,
        "strong_region_count": n_strong,
        "top_region_reads": top_reads,
        "trend": trend,
        "trend_series": trend_series,
        "peak_date": peak_date,
    }


def _dedupe_member_blocks(all_clades: List[dict], tree: "_Tree",
                          is_star_block=None) -> None:
    """Ensure each discriminating co-occurrence group appears under ONE finding.

    The same amplicon group can be built under several findings (a recombinant
    is an associated member of its backbone clade AND its own finding). We key
    blocks by their exact mutation set and, when a group occurs more than once,
    keep it only under the owner finding:

      1. the finding whose node equals the block's family_root (the true driver);
      2. else the finding with the deepest (most specific) node;
      3. ties broken by more co-occurrence reads.

    Blocks are removed in place from every non-owner finding. Findings left with
    no blocks fall out of the confident set downstream (matched_no_haplotype).
    """
    from collections import defaultdict as _dd
    occ = _dd(list)                       # group-key -> [(clade, block), ...]
    for c in all_clades:
        for b in c.get("member_blocks", []) or []:
            key = frozenset(b.get("discriminating", []))
            if len(key) >= 2:
                occ[key].append((c, b))

    for key, lst in occ.items():
        if len(lst) <= 1:
            continue
        # owner preference:
        #   0. a finding under which this block is ★ (rare outside ITS family);
        #      deepest such finding, then most reads
        #   1. node == family_root
        #   2. deepest node, then most reads
        owner = None
        if is_star_block is not None:
            starred = [cb for cb in lst if is_star_block(cb[1])]
            if starred:
                owner = max(starred, key=lambda cb: (tree.depth(cb[0]["node"]),
                                                     cb[1].get("reads", 0),
                                                     cb[0]["node"]))
        if owner is None:
            owner = next((cb for cb in lst
                          if cb[0]["node"] == cb[1].get("family_root")), None)
        if owner is None:
            # deepest node, then most reads
            owner = max(lst, key=lambda cb: (tree.depth(cb[0]["node"]),
                                             cb[1].get("reads", 0)))
        owner_clade = owner[0]
        for c, b in lst:
            if c is owner_clade:
                continue
            c["member_blocks"] = [x for x in c.get("member_blocks", [])
                                  if frozenset(x.get("discriminating", [])) != key]
    # member_resolved / has_block are recomputed downstream from the surviving
    # member_blocks, so nothing else needs updating here.


def _count_novel(patterns, panel_sigs, all_sigs, tree, min_read_count,
                 candidates_fn=None) -> int:
    n = 0
    all_sig_list = list(all_sigs.values()) if candidates_fn is None else None
    for _, row in patterns.iterrows():
        count = int(row["count"])
        if count < min_read_count:
            continue
        fp = beyond_panel(row["confirmed_present"], panel_sigs)
        if len(fp) < MIN_FINGERPRINT:
            continue
        if candidates_fn is not None:
            if not candidates_fn(fp):
                n += 1
        elif not any(fp.issubset(s) for s in all_sig_list):
            n += 1
    return n


def _summary(clade, unresolved, novel) -> str:
    parts = []
    if clade:
        top = clade[0]
        label = f"{top['node']} clade" if top["member_count"] > 1 else top["node"]
        extra = len(clade) - 1
        parts.append(label + (f" + {extra} more" if extra else ""))
    if novel["total_reads"] > 0:
        parts.append(f"{novel['pattern_count']} novel pattern(s)")
    if unresolved:
        parts.append(f"{len(unresolved)} unresolved")
    if not parts:
        return "No co-occurrence signal beyond the panel."
    return "; ".join(parts) + " not explained by panel."


def _empty_result() -> dict:
    return {
        "resolved_clade": [], "one_day": [], "matched_no_haplotype": [], "unresolved": [],
        "novel": {"total_reads": 0, "pattern_count": 0, "top_patterns": []},
        "total_unexplained_reads": 0,
        "summary": "No unexplained patterns.",
    }