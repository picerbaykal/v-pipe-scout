from __future__ import annotations

import json
import re
import logging
import shutil
import urllib.request
from pathlib import Path
from typing import cast
import logging

PANGO_DATA_DIR = Path(__file__).parent.parent / "data"
PANGO_SUMMARY_DEFAULT = PANGO_DATA_DIR / "pango_summary.json"
PANGO_SUMMARY_CACHE = Path("/app/.cache/pango/pango_summary.json")  # Docker runtime path

_VALID_MEMO: dict = {}


def _cache_is_valid(path: Path) -> bool:
    """A cache is valid only if it has no ORPHANED lineages — lineages with an
    empty parent whose naming-parent exists in the file. Orphans (introduced by
    an old merge step) break clade traversal and corrupt scanner resolution, so
    a cache containing them must be rejected in favour of the clean checked-in
    file. The answer is remembered until the file changes (2026-10-09: it read
    the whole 12.9 MB file on every tree load, in both containers)."""
    try:
        key = (str(path), path.stat().st_mtime)
    except OSError:
        return False
    if key not in _VALID_MEMO:
        _VALID_MEMO[key] = _cache_is_valid_uncached(path)
    return _VALID_MEMO[key]


def _cache_is_valid_uncached(path: Path) -> bool:
    try:
        with path.open("r", encoding="utf-8") as f:
            d = json.load(f)
        for lin, entry in d.items():
            if entry.get("parent"):
                continue
            if "." in lin and ".".join(lin.split(".")[:-1]) in d:
                return False  # orphaned lineage → corrupted cache
        return True
    except Exception:
        return False


def meta_path(summary_path: str | Path) -> Path:
    """The side file of a tree: pango_summary.json -> pango_summary.meta.json
    (2026-10-09). The summary itself can't hold a date: every key is a
    lineage."""
    p = Path(summary_path)
    return p.with_name(p.name.replace(".json", "") + ".meta.json")


def read_tree_meta(summary_path: str | Path) -> dict:
    """{source, tree_updated, etag, downloaded} of a tree, {} without side file."""
    try:
        with meta_path(summary_path).open("r", encoding="utf-8") as f:
            m = json.load(f)
        return m if isinstance(m, dict) else {}
    except Exception:
        return {}


def get_pango_summary_path() -> Path:
    """
    Return the path to the best available pango_summary.json.

    The runtime cache (written by "Update tree") is used when it passes
    validation (no orphaned lineages) AND is newer than the checked-in file:
    2026-10-09, newest wins. A tree with a side file (pango_summary.meta.json:
    the Nextclade tree's own date) beats one without; between two with side
    files, the later tree date. A cache without a side file is from before the
    side files and counts as older than the checked-in tree. A corrupted cache
    (orphans from an old merge) is never used.
    """
    cache_ok = PANGO_SUMMARY_CACHE.exists() and _cache_is_valid(PANGO_SUMMARY_CACHE)
    if not cache_ok:
        return PANGO_SUMMARY_DEFAULT
    cm, dm = read_tree_meta(PANGO_SUMMARY_CACHE), read_tree_meta(PANGO_SUMMARY_DEFAULT)
    if not cm.get("tree_updated"):
        return PANGO_SUMMARY_DEFAULT
    if not dm.get("tree_updated"):
        return PANGO_SUMMARY_CACHE
    return (PANGO_SUMMARY_CACHE if str(cm["tree_updated"]) >= str(dm["tree_updated"])
            else PANGO_SUMMARY_DEFAULT)


def tree_info(summary_path: str | Path | None = None) -> dict:
    """What the page shows and the worker records (2026-10-09): {id, file,
    where, source, tree_updated, etag, mtime}. id changes whenever the tree
    file changes (name + modification time), so app and worker can compare."""
    p = Path(summary_path) if summary_path else get_pango_summary_path()
    try:
        mtime = p.stat().st_mtime
    except OSError:
        mtime = 0.0
    m = read_tree_meta(p)
    return {"id": f"{p.name}@{int(mtime)}", "file": str(p),
            "where": "update" if p == PANGO_SUMMARY_CACHE else "checked in",
            "source": m.get("source", "nextclade"), "tree_updated": m.get("tree_updated"),
            "etag": m.get("etag"), "mtime": mtime}

def clade_lineages(summary: dict) -> dict:
    """{Nextstrain clade: the lineage it starts at} from a tree file
    (2026-12-01). build_summary_from_tree stores each lineage's clade in
    "nextstrainClade"; a clade starts at the lineage whose parent carries
    another clade (26F -> PJ.2.1, 25C -> XFG). "recombinant" is a label, not
    a clade, and is left out. Should a clade start at several lineages, the
    one highest in the tree (fewest levels in its unaliased name) is taken."""
    tops: dict[str, list] = {}
    for lin, e in (summary or {}).items():
        if not isinstance(e, dict):
            continue
        c = e.get("nextstrainClade") or ""
        if not c or c == "recombinant":
            continue
        par = e.get("parent") or ""
        pc = (summary.get(par) or {}).get("nextstrainClade") if par else None
        if pc != c:
            tops.setdefault(c, []).append(lin)

    def depth(lin: str):
        return (str((summary.get(lin) or {}).get("unaliased") or lin).count("."), lin)
    return {c: min(ls, key=depth) for c, ls in tops.items()}


_CLADE_MEMO: dict = {}


def clades_known_date() -> str | None:
    """The date the list of known clades is from: when Nextclade built the
    checked-in tree (its side file), or None without one. "New" on the page
    means named after this date (2026-12-01)."""
    d = read_tree_meta(PANGO_SUMMARY_DEFAULT).get("tree_updated")
    return str(d)[:10] if d else None


def new_clades(use_path: str | Path | None = None,
               base_path: str | Path | None = None) -> dict:
    """Nextstrain clades the tree in use has and the checked-in tree does not:
    {clade: lineage it starts at} (2026-12-01). The checked-in tree
    (app/data/pango_summary.json) is the list of clades already known; a
    clade stops being new when that file is updated and committed. {} when
    the tree in use IS the checked-in one, when either file can't be read, or
    when the checked-in tree carries no clades at all (built before the
    field: every clade would look new). Remembered until a file changes."""
    use = Path(use_path) if use_path else get_pango_summary_path()
    base = Path(base_path) if base_path else PANGO_SUMMARY_DEFAULT
    if use == base:
        return {}
    try:
        key = (str(use), use.stat().st_mtime, str(base), base.stat().st_mtime)
    except OSError:
        return {}
    if key not in _CLADE_MEMO:
        try:
            with base.open("r", encoding="utf-8") as f:
                known = set(clade_lineages(json.load(f)))
            with use.open("r", encoding="utf-8") as f:
                now = clade_lineages(json.load(f))
            out = {c: v for c, v in now.items() if c not in known} if known else {}
            # the last clade known: codes are a year and a letter, so they sort
            coded = sorted(c for c in known if re.match(r"^\d\d[A-Z]$", c))
            _CLADE_MEMO["last"] = coded[-1] if coded else None
        except Exception:
            out = {}
        last = _CLADE_MEMO.get("last")
        _CLADE_MEMO.clear()
        _CLADE_MEMO[key], _CLADE_MEMO["last"] = dict(sorted(out.items())), last
    return dict(_CLADE_MEMO[key])


def clades_known_last() -> str | None:
    """The last clade of the checked-in tree ("26B"), or None. What "new" is
    measured against when that tree has no build date (2026-12-01: the
    repository's tree has no side file, so clades_known_date() is None)."""
    new_clades()
    return _CLADE_MEMO.get("last")


class PangoLoader:
    """
       Load and process lineage mutation signatures from pango_summary.json.

       Provides access to:
       - full mutation signatures
       - private mutations
       - designation dates
    """

    path: Path
    raw_data: dict[str, dict[str, object]]
    _signatures: dict[str, set[str]]
    _private_mutations: dict[str, set[str]]
    _designation_dates: dict[str, str | None]

    def __init__(self, pango_summary_path: str | Path) -> None:
        # convert input to Path
        self.path = Path(pango_summary_path)

        # check file exists
        if not self.path.exists():
            raise FileNotFoundError(f"Pango summary not found: {self.path}")

        # load JSON
        with self.path.open("r", encoding="utf-8") as handle:
            self.raw_data = cast(
                dict[str, dict[str, object]],
                json.load(handle),
            )

        # initialize processed containers — signatures built lazily on first access
        self._signatures = {}
        self._private_mutations = {}
        self._designation_dates = {}
        self._reconstructed_signatures: set[str] = set()
        # pre-process only designation dates (lightweight, needed for sorting/display)
        # signatures are built lazily in get_signature() to avoid loading all 6,007
        # lineages into memory when only 2-29 are needed for a given panel
        self._process_dates()


    @staticmethod
    def _normalize_substitution(mutation: str) -> str:
        """
        Convert a pango_summary substitution to scan-compatible format.

        Parameters
        ----------
        mutation : str
            Mutation in pango_summary format, for example "C241T".

        Returns
        -------
        str
            Mutation in scan-compatible format, for example "241T".
        """
        return mutation[1:]


    def _process_dates(self) -> None:
        """Lightweight pass — only extract designation dates (needed for display/sorting)."""
        for lineage, entry in self.raw_data.items():
            designation_date = entry.get("designationDate")
            self._designation_dates[lineage] = (
                designation_date if isinstance(designation_date, str) else None
            )

    def _process_lineage(self, lineage: str) -> None:
        """Process one lineage on demand — called lazily from get_signature()."""
        if lineage in self._signatures:
            return  # already processed
        entry = self.raw_data.get(lineage, {})
        substitutions = entry.get("nucSubstitutions", [])
        if not isinstance(substitutions, list):
            substitutions = []
        private_substitutions = entry.get("nucSubstitutionsNew", [])
        if not isinstance(private_substitutions, list):
            private_substitutions = []
        signature: set[str] = set()
        for mutation in substitutions:
            if isinstance(mutation, str) and len(mutation) > 1:
                signature.add(self._normalize_substitution(mutation))
        private_mutations: set[str] = set()
        for mutation in private_substitutions:
            if isinstance(mutation, str) and len(mutation) > 1:
                private_mutations.add(self._normalize_substitution(mutation))
        # handle deletions
        nuc_deletions = entry.get("nucDeletions", [])
        if not isinstance(nuc_deletions, list):
            nuc_deletions = []
        for deletion in nuc_deletions:
            if isinstance(deletion, str) and "-" in deletion:
                try:
                    start, end = deletion.split("-")
                    for pos in range(int(start), int(end) + 1):
                        signature.add(f"{pos}-")
                except (ValueError, IndexError):
                    pass
        nuc_deletions_new = entry.get("nucDeletionsNew", [])
        if not isinstance(nuc_deletions_new, list):
            nuc_deletions_new = []
        for deletion in nuc_deletions_new:
            if isinstance(deletion, str) and "-" in deletion:
                try:
                    start, end = deletion.split("-")
                    for pos in range(int(start), int(end) + 1):
                        private_mutations.add(f"{pos}-")
                except (ValueError, IndexError):
                    pass
        self._signatures[lineage] = signature
        self._private_mutations[lineage] = private_mutations

    def _process(self) -> None:
        """
        Process raw lineage data into cleaned internal lookup tables.
        """
        for lineage, entry in self.raw_data.items():
            substitutions = entry.get("nucSubstitutions", [])
            if not isinstance(substitutions, list):
                substitutions = []

            private_substitutions = entry.get("nucSubstitutionsNew", [])
            if not isinstance(private_substitutions, list):
                private_substitutions = []

            designation_date = entry.get("designationDate")

            signature: set[str] = set()
            for mutation in substitutions:
                if isinstance(mutation, str) and len(mutation) > 1:
                    signature.add(self._normalize_substitution(mutation))

            private_mutations: set[str] = set()
            for mutation in private_substitutions:
                if isinstance(mutation, str) and len(mutation) > 1:
                    private_mutations.add(self._normalize_substitution(mutation))

            # Add nucleotide deletions — pango_summary stores as ranges
            # e.g. "11288-11296" → expand to "11288-", "11289-", ..., "11296-"
            # matching the tallymut pos format used by LolliPop
            nuc_deletions = entry.get("nucDeletions", [])
            if not isinstance(nuc_deletions, list):
                nuc_deletions = []

            for deletion in nuc_deletions:
                if isinstance(deletion, str) and '-' in deletion:
                    try:
                        start, end = deletion.split('-')
                        for pos in range(int(start), int(end) + 1):
                            signature.add(f"{pos}-")
                    except (ValueError, IndexError):
                        pass

            nuc_deletions_new = entry.get("nucDeletionsNew", [])
            if not isinstance(nuc_deletions_new, list):
                nuc_deletions_new = []

            for deletion in nuc_deletions_new:
                if isinstance(deletion, str) and '-' in deletion:
                    try:
                        start, end = deletion.split('-')
                        for pos in range(int(start), int(end) + 1):
                            private_mutations.add(f"{pos}-")
                    except (ValueError, IndexError):
                        pass


            self._signatures[lineage] = signature
            self._private_mutations[lineage] = private_mutations
            self._designation_dates[lineage] = (
                designation_date if isinstance(designation_date, str) else None
            )


    def _fill_empty_node_signatures(self) -> None:
        """
        Reconstruct signatures for lineage nodes that have zero mutations
        because no sequences are directly labeled with that name.

        This happens for intermediate nodes like BA.3.2, whose sequences are
        all labeled BA.3.2.1, BA.3.2.2, etc. The pango_summary centroid method
        produces an empty signature for such nodes because it averages over zero
        sequences. The same pattern occurred historically with Omicron (before
        BA.1/BA.2 split) and Delta (B.1.617.1 vs B.1.617.2).

        Fix: for any variant with an empty signature that has children in the
        tree, set its signature to the intersection of its children's signatures.
        This is equivalent to what CovSpectrum computes for "BA.3.2*" — the
        mutations common to all descendants. We process children before parents
        (topological order) so nested empty nodes are handled correctly.
        """
        # Build children map from raw_data's "parent" field
        children: dict[str, list[str]] = {v: [] for v in self.raw_data}
        for lineage, entry in self.raw_data.items():
            parent = entry.get("parent")
            if parent and isinstance(parent, str) and parent.strip():
                parent = parent.strip()
                if parent in children:
                    children[parent].append(lineage)

        # Topological sort: process leaves first so nested empty parents resolve
        # correctly. Use post-order DFS from all roots.
        visited: set[str] = set()
        topo_order: list[str] = []

        def _dfs(node: str) -> None:
            if node in visited:
                return
            visited.add(node)
            for child in children.get(node, []):
                _dfs(child)
            topo_order.append(node)

        for lineage in self.raw_data:
            _dfs(lineage)

        # Now process in topo order (children before parents)
        filled: list[str] = []
        for lineage in topo_order:
            if self._signatures.get(lineage):  # non-empty → nothing to do
                continue
            child_list = children.get(lineage, [])
            if not child_list:
                continue  # genuine leaf with zero mutations — leave as-is

            # Collect the (possibly already-filled) signatures of children
            child_sigs = [
                self._signatures[c]
                for c in child_list
                if self._signatures.get(c)  # skip children that also have zero sig
            ]
            if not child_sigs:
                continue  # all children are also empty — can't reconstruct

            # Intersection = mutations shared by ALL children (common core)
            intersection = child_sigs[0].intersection(*child_sigs[1:])
            if intersection:
                self._signatures[lineage] = intersection
                filled.append(lineage)
                self._reconstructed_signatures.add(lineage)

        if filled:
            logging.getLogger(__name__).info(
                "Reconstructed signatures for %d empty-node lineage(s) from "
                "children intersection: %s",
                len(filled),
                filled,
            )

    def get_signature(self, lineage: str) -> set[str]:
        # lazy: process this lineage if not yet done
        if lineage not in self._signatures:
            if lineage in self.raw_data:
                self._process_lineage(lineage)
            else:
                # lineage absent from file — reconstruct from children via prefix match
                prefix = lineage + "."
                # ensure all candidate children are processed
                for name in self.raw_data:
                    if name.startswith(prefix) and name not in self._signatures:
                        self._process_lineage(name)
                child_sigs = [
                    self._signatures[name]
                    for name in self._signatures
                    if name.startswith(prefix) and self._signatures[name]
                ]
                if not child_sigs:
                    self._signatures[lineage] = set()
                    return set()
                intersection = child_sigs[0].intersection(*child_sigs[1:])
                self._signatures[lineage] = intersection
                if intersection:
                    self._reconstructed_signatures.add(lineage)
                return intersection
        return self._signatures[lineage]

    def get_private_mutations(self, lineage: str) -> set[str]:
        return self._private_mutations.get(lineage, set())

    def is_reconstructed(self, lineage: str) -> bool:
        """
        Return True if this lineage had zero mutations in pango_summary and its
        signature was reconstructed from children's intersection (e.g. BA.3.2).
        """
        return lineage in self._reconstructed_signatures

    def is_known(self, lineage: str) -> bool:
        """Return True if we can compute a non-empty signature for this lineage,
        either directly from pango_summary or reconstructed from sub-lineages."""
        return bool(self.get_signature(lineage))

    def get_raw_data(self) -> dict:
        """Return the raw pango_summary dict for parent graph construction."""
        return self.raw_data

PANGO_SUMMARY_URL = (
    "https://raw.githubusercontent.com/corneliusroemer/pango-sequences"
    "/refs/heads/main/data/pango-consensus-sequences_summary.json"
)
FREYJA_BARCODES_URL = (
    "https://raw.githubusercontent.com/andersen-lab/Freyja"
    "/main/freyja/data/usher_barcodes.feather"
)

def _get_pango_source() -> str:
    """Read pango.source from config.yaml, default to cornelius."""
    try:
        import yaml
        config_path = Path(__file__).parent.parent / "config.yaml"
        with open(config_path) as f:
            cfg = yaml.safe_load(f)
        return cfg.get("pango", {}).get("source", "cornelius")
    except Exception:
        return "cornelius"


NEXTCLADE_TREE_URL = (
    "https://raw.githubusercontent.com/nextstrain/nextclade_data"
    "/refs/heads/master/data/nextstrain/sars-cov-2/wuhan-hu-1/orfs/tree.json"
)

_TREE_MUT = re.compile(r"^([ACGTN-])(\d+)([ACGTN-])$")
_RECOMB = re.compile(r"^X[A-Z]+$")


def _nuc_ranges(positions) -> list:
    out: list[list[int]] = []
    for pos in sorted(positions):
        if out and pos == out[-1][1] + 1:
            out[-1][1] = pos
        else:
            out.append([pos, pos])
    return [f"{a}-{b}" for a, b in out]


def build_summary_from_tree(tree: dict, existing_dates: dict | None = None) -> dict:
    """Convert a Nextclade Auspice v2 tree.json into a pango_summary-compatible
    dict. Each node carries only BRANCH mutations, so a lineage's full signature
    is the accumulation root -> clade-root (shallowest node with that
    Nextclade_pango) with reversions/deletions applied in order. designationDate
    is absent from the tree and is carried over from `existing_dates`. Recombinant
    roots (X[A-Z]+) get an empty parent, matching the corneliusroemer schema."""
    from collections import defaultdict
    ref = tree["root_sequence"]["nuc"]

    def ref_base(pos: int) -> str:
        return ref[pos - 1]

    clade: dict[str, dict] = {}

    def walk(node, subs, dels, parent_lin):
        subs = dict(subs); dels = set(dels)
        branch_subs = []; branch_dels = set()
        for m in node.get("branch_attrs", {}).get("mutations", {}).get("nuc", []):
            mm = _TREE_MUT.match(m)
            if not mm:
                continue
            _, pos, alt = mm.group(1), int(mm.group(2)), mm.group(3)
            if alt == "N":
                continue
            if alt == "-":
                dels.add(pos); subs.pop(pos, None); branch_dels.add(pos)
            elif alt == ref_base(pos):
                subs.pop(pos, None); dels.discard(pos)
            else:
                subs[pos] = alt; dels.discard(pos); branch_subs.append((pos, alt))
        pango = node.get("node_attrs", {}).get("Nextclade_pango", {}).get("value")
        if pango and pango not in clade:
            clade[pango] = {
                "subs": dict(subs), "dels": set(dels),
                "new_subs": list(branch_subs), "new_dels": set(branch_dels),
                "parent": parent_lin,
                "nsClade": node.get("node_attrs", {}).get("clade_nextstrain", {}).get("value", ""),
                "alias": node.get("node_attrs", {}).get("partiallyAliased", {}).get("value", ""),
            }
        for child in node.get("children", []):
            walk(child, subs, dels, pango if pango else parent_lin)

    walk(tree["tree"], {}, set(), "")
    lineages = set(clade)
    existing_dates = existing_dates or {}

    def parent_of(lin: str, tree_parent: str) -> str:
        if _RECOMB.match(lin):
            return ""
        return tree_parent if (tree_parent in lineages and tree_parent) else ""

    def _pos(mstr: str) -> int:
        return int(re.match(r"^[ACGTN-](\d+)", mstr).group(1))

    children: dict[str, list] = defaultdict(list)
    out: dict[str, dict] = {}
    for lin, c in clade.items():
        parent = parent_of(lin, c["parent"])
        if parent:
            children[parent].append(lin)
        out[lin] = {
            "lineage": lin,
            "unaliased": c.get("alias") or lin,
            "parent": parent,
            "children": [],
            "nextstrainClade": c.get("nsClade", ""),
            "nucSubstitutions": sorted(
                (f"{ref_base(p)}{p}{a}" for p, a in c["subs"].items()), key=_pos),
            "nucSubstitutionsNew": sorted(
                (f"{ref_base(p)}{p}{a}" for p, a in c["new_subs"]), key=_pos),
            "nucDeletions": _nuc_ranges(c["dels"]),
            "nucDeletionsNew": _nuc_ranges(c["new_dels"]),
            "designationDate": existing_dates.get(lin),
        }
    for parent, kids in children.items():
        if parent in out:
            out[parent]["children"] = sorted(kids)
    return out


def check_tree_update(current: dict | None = None, timeout: int = 20) -> dict:
    """Is there a newer Nextclade tree online? (2026-10-09)

    Asks GitHub for the tree file's ETag (a fingerprint of its content; a HEAD
    request, nothing downloaded). Same ETag as the tree in use -> up to date.
    Otherwise the file is fetched (6 MB) to read its own date (meta.updated).
    Returns {checked, newer, online_updated, online_etag, error}; never raises.
    current = tree_info() of the tree in use."""
    current = current or tree_info()
    out = {"checked": False, "newer": False, "online_updated": None,
           "online_etag": None, "error": None}
    try:
        req = urllib.request.Request(NEXTCLADE_TREE_URL, method="HEAD")
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            etag = (resp.headers.get("ETag") or "").strip('"')
        out["online_etag"] = etag
        if etag and etag == (current.get("etag") or ""):
            out["checked"] = True
            out["online_updated"] = current.get("tree_updated")
            return out
        with urllib.request.urlopen(NEXTCLADE_TREE_URL, timeout=max(timeout, 60)) as resp:
            tree = json.loads(resp.read())
        upd = str((tree.get("meta") or {}).get("updated") or "") or None
        out["online_updated"] = upd
        mine = current.get("tree_updated")
        out["newer"] = bool(upd) and (not mine or str(upd) > str(mine))
        out["checked"] = True
    except Exception as exc:
        out["error"] = str(exc)
    return out


def download_pango_summary(local_path: str | Path) -> dict:
    """
    Fetch the Nextclade reference tree and write it to local_path as a
    pango_summary-compatible file. Replaces the corneliusroemer download
    (upstream frozen since 2025-06, no PJ.2+) and the old UShER/Freyja merge
    (which introduced orphaned lineages that quarantined the cache).
    designationDate is carried over from the file already at local_path, or
    from the tree in use. 2026-10-09: also writes the side file
    (pango_summary.meta.json) with the tree's own date and its ETag.

    Returns:
        {success, new_variants, old_variants, added, tree_updated, error}
    """
    local = Path(local_path)

    old_variants: set[str] = set()
    existing_dates: dict[str, str] = {}
    # designation dates (the tree has none): from the file being replaced and
    # from the checked-in tree, the replaced file's first; even a rejected
    # cache still has good dates (2026-10-09)
    for i, src in enumerate([local, PANGO_SUMMARY_DEFAULT]):
        if not src.exists():
            continue
        try:
            with src.open("r", encoding="utf-8") as f:
                cur = json.load(f)
            if i == 0:
                old_variants = set(cur)
            for lin, entry in cur.items():
                d = entry.get("designationDate") if isinstance(entry, dict) else None
                if isinstance(d, str) and lin not in existing_dates:
                    existing_dates[lin] = d
        except Exception:
            pass

    logging.info("pango_loader: fetching Nextclade reference tree -> pango_summary")
    try:
        with urllib.request.urlopen(NEXTCLADE_TREE_URL, timeout=60) as resp:
            etag = (resp.headers.get("ETag") or "").strip('"')
            tree = json.loads(resp.read())
        tree_updated = str((tree.get("meta") or {}).get("updated") or "") or None

        new_data = build_summary_from_tree(tree, existing_dates)
        new_variants = set(new_data)

        local.parent.mkdir(parents=True, exist_ok=True)
        tmp = local.with_suffix(".tmp")
        with tmp.open("w", encoding="utf-8") as f:
            json.dump(new_data, f)
        # side file first, then the tree: a reader that sees the new tree
        # also sees its date
        from datetime import datetime, timezone
        mtmp = meta_path(local).with_suffix(".tmp")
        with mtmp.open("w", encoding="utf-8") as f:
            json.dump({"source": "nextclade", "tree_updated": tree_updated, "etag": etag,
                       "downloaded": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                       "url": NEXTCLADE_TREE_URL}, f)
        shutil.move(str(mtmp), str(meta_path(local)))
        shutil.move(str(tmp), str(local))

        return {
            "success": True,
            "new_variants": len(new_variants),
            "old_variants": len(old_variants),
            "added": sorted(new_variants - old_variants),
            "tree_updated": tree_updated,
            "error": None,
        }

    except Exception as exc:
        return {
            "success": False,
            "new_variants": 0,
            "old_variants": len(old_variants),
            "added": [],
            "tree_updated": None,
            "error": str(exc),
        }