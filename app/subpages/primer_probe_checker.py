"""
Primer & Probe Checker
======================
Checks whether SARS-CoV-2 primer/probe binding sites have mutations
in Swiss wastewater data.

Uses two LAPIS endpoints:
1. /sample/nucleotideMutations — find which mutations exist at primer positions
2. /component/nucleotideMutationsOverTime — fetch monthly time series
"""

import asyncio
import io
import itertools
import logging
import re
from datetime import date, datetime, timedelta

import aiohttp
import pandas as pd
import streamlit as st
from Bio import SeqIO
from Bio.Seq import Seq
from dateutil.relativedelta import relativedelta

from utils.config import get_wiseloculus_url
import streamlit.components.v1 as components
import os

logger = logging.getLogger(__name__)

# ── Helper functions ───────────────────────────────────────────────────────────

@st.cache_data
def load_reference():
    ref_path = os.path.join(os.path.dirname(__file__), "..", "data", "NC_045512.2.fasta")
    if not os.path.exists(ref_path):
        return None, f"Reference not found at {ref_path}"
    record = next(SeqIO.parse(ref_path, "fasta"))
    return str(record.seq).upper(), None

def get_piece_type(name):
    clean = name.split("::")[0].upper()
    if "-P-" in clean or "-P_" in clean or clean.endswith("-P") or clean.endswith("_P"):
        return "probe"
    elif clean.endswith("-F") or clean.endswith("_F") or "_LEFT" in clean:
        return "forward"
    elif clean.endswith("-R") or clean.endswith("_R") or "_RIGHT" in clean:
        return "reverse"
    return "unknown"

def get_assay_name(name):
    """
    Group pieces into assays (ddPCR) or amplicons (ARTIC) by dropping the role suffix:
    N1-F / N1-P / N1-R -> N1;  SARS-CoV-2_5_LEFT / _RIGHT -> SARS-CoV-2_5.
    Names that don't follow a known pattern form their own group.
    """
    clean = name.split("::")[0]
    clean = re.sub(r"[_-]alt\d*$", "", clean, flags=re.IGNORECASE)
    m = re.match(
        r"^(.*?)[_-](F|R|P|FW|FWD|REV|LEFT|RIGHT|PROBE)$", clean, flags=re.IGNORECASE
    )
    return m.group(1) if m else clean


def assign_roles(results, max_assay_length=300):
    """
    Say for each placed piece whether it is a forward primer, a probe or a
    reverse primer, from where it sits and not from what it is called.

    A probe has to stick inside the stretch its two primers copy. So a piece is
    a probe when it lies between a piece on the + strand and a piece on the
    - strand that are at most max_assay_length bases apart, end to end.
    300 separates dPCR assays (under 200 bases) from ARTIC amplicons (about 400),
    where a neighbouring amplicon's primer lies between each pair.
    A piece that is not between two others is a probe if its name says so
    (get_piece_type); otherwise its strand decides: + forward, - reverse.

    Returns {name: "forward" | "probe" | "reverse"} for the placed pieces.
    """
    placed = [r for r in results if r.get("Start") is not None]
    plus = [r for r in placed if r["Strand"] == "+"]
    minus = [r for r in placed if r["Strand"] == "-"]
    roles = {}
    for piece in placed:
        lefts = [
            left for left in plus
            if left["End"] < piece["Start"]
            and piece["End"] - left["Start"] < max_assay_length
        ]
        between = any(
            piece["End"] < right["Start"]
            and right["End"] - left["Start"] + 1 <= max_assay_length
            for left in lefts for right in minus
        )
        if between or get_piece_type(piece["Name"]) == "probe":
            roles[piece["Name"]] = "probe"
        else:
            roles[piece["Name"]] = "forward" if piece["Strand"] == "+" else "reverse"
    return roles

def describe_upload(roles):
    """
    One line saying what the uploaded file holds and how the page reads it.
    A file with at least one probe is read as dPCR assays, one without as a
    sequencing primer set. Returns (kind, text), kind "dpcr" or "primer_set".
    """
    def count(role, word):
        n = sum(1 for r in roles.values() if r == role)
        return n, f"{n} {word}{'' if n == 1 else 's'}"

    n_forward, forward = count("forward", "forward primer")
    n_probe, probe = count("probe", "probe")
    n_reverse, reverse = count("reverse", "reverse primer")
    total = len(roles)
    pieces = f"{total} piece{'' if total == 1 else 's'} placed"
    if n_probe:
        return "dpcr", f"{pieces}: {forward}, {probe}, {reverse} · read as dPCR assays"
    return "primer_set", f"{pieces}: {forward}, {reverse}, no probes · read as a sequencing primer set"



# What each letter of an oligo stands for (IUPAC). "Y" is an oligo ordered as a
# mix of C and T at that base, so it matches a virus carrying either.
IUPAC_BASES = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

def oligo_letter_matches(oligo_letter, base):
    """True when the base is one of those the oligo's letter stands for."""
    return base in IUPAC_BASES.get(oligo_letter, oligo_letter)


def group_assays(results, roles, max_assay_length=300):
    """
    Put the placed pieces together into dPCR assays, by where they sit.

    An assay is a forward primer, the nearest reverse primer that starts after
    it and ends at most max_assay_length bases from its start, and the probes
    lying between the two. A pair with no probe between is not an assay here
    (two neighbouring sequencing primers would otherwise count as one).

    Returns a list, in genome order, of
    {"name", "start", "end", "pieces": [forward, probe..., reverse]}.
    """
    placed = [r for r in results if r.get("Start") is not None]
    by_role = {"forward": [], "probe": [], "reverse": []}
    for piece in placed:
        by_role[roles[piece["Name"]]].append(piece)
    assays = []
    for forward in sorted(by_role["forward"], key=lambda r: r["Start"]):
        partners = [
            r for r in by_role["reverse"]
            if forward["End"] < r["Start"]
            and r["End"] - forward["Start"] + 1 <= max_assay_length
        ]
        if not partners:
            continue
        reverse = min(partners, key=lambda r: r["Start"])
        probes = sorted(
            (p for p in by_role["probe"]
             if forward["End"] < p["Start"] and p["End"] < reverse["Start"]),
            key=lambda r: r["Start"],
        )
        if not probes:
            continue
        assays.append({
            "name": get_assay_name(forward["Name"]),
            "start": forward["Start"],
            "end": reverse["End"],
            "pieces": [forward] + probes + [reverse],
        })
    return assays

def months_with_enough_reads(time_series, min_coverage):
    """The months in which a listed position has at least min_coverage reads, oldest first."""
    return sorted({
        month
        for per_month in time_series.values()
        for month, cell in per_month.items()
        if cell.get("coverage", 0) >= min_coverage
    })

def latest_month_with_data(time_series, min_coverage):
    """The latest month in which a listed position has at least min_coverage reads, or None."""
    months = months_with_enough_reads(time_series, min_coverage)
    return months[-1] if months else None

def month_option_label(month, first_day=None, last_day=None):
    """
    The name of a month ("2026-11") for the month picker: "Nov 2026". When the
    data covers only a part of it, the covered days are added: "Nov 2026, to 15 Nov",
    "Mar 2026, from 20 Mar". first_day and last_day are the first and the last day
    with data (dates), or None when not known.
    """
    start = datetime.strptime(month, "%Y-%m").date()
    end = (start + relativedelta(months=1)) - timedelta(days=1)
    label = f"{start:%b %Y}"
    begins_late = first_day is not None and start < first_day <= end
    ends_early = last_day is not None and start <= last_day < end
    if begins_late and ends_early:
        return f"{label}, {first_day.day} to {last_day.day} {last_day:%b}"
    if begins_late:
        return f"{label}, from {first_day.day} {first_day:%b}"
    if ends_early:
        return f"{label}, to {last_day.day} {last_day:%b}"
    return label

def pin_colour(differ, reads, flag_threshold, min_coverage):
    """
    The colour of a pin, from the share of reads the piece does not match and
    from nothing else: where on the piece the base lies is shown, not judged.
      "hollow" fewer reads than min_coverage
      "red"    more than flag_threshold of the reads differ
      "grey"   flag_threshold or less
    """
    if reads < min_coverage:
        return "hollow"
    return "red" if differ > flag_threshold else "grey"


def assay_mutations(assay, roles, time_series, month, flag_threshold,
                    three_prime_n, min_coverage):
    """
    The facts about every listed mutation that lies on a piece of this assay,
    for one month. One dict per mutation, in genome order:

      mutation, position, piece, role, base (1-based, counted from the piece's
      5' end), length, in_3prime_zone, share, reads,
      matched:           the piece's own letter stands for the mutated letter,
      reference_matched: the piece's own letter stands for the reference letter,
      differ:            share of reads whose letter the piece does not stand for,
      colour:            see pin_colour.

    When the piece carries the mutated letter and not the reference letter
    (an updated primer), differ is taken as 1 - share: other letters at that
    position are not counted here (merge_by_position counts them).
    """
    facts = []
    for mutation, per_month in time_series.items():
        parts = re.match(r"^([A-Z-])(\d+)([A-Z-])$", mutation)
        if not parts:
            continue
        ref_letter, position, alt_letter = parts.group(1), int(parts.group(2)), parts.group(3)
        for piece in assay["pieces"]:
            if not piece["Start"] <= position <= piece["End"]:
                continue
            cell = per_month.get(month, {})
            share = cell.get("proportion", 0.0)
            reads = cell.get("coverage", 0)
            role = roles[piece["Name"]]
            base, length = get_mismatch_position_index(
                position, piece["Start"], piece["End"], piece["Strand"]
            )
            in_zone = role != "probe" and position in get_3prime_positions(
                piece["Start"], piece["End"], piece["Strand"], n_bases=three_prime_n
            )
            piece_letter = piece.get("PrimerLetters", {}).get(position, ref_letter)
            matched = oligo_letter_matches(piece_letter, alt_letter)
            reference_matched = oligo_letter_matches(piece_letter, ref_letter)
            if reads == 0:
                differ = 0.0  # no reads that month: nothing can be said
            elif not matched:
                differ = share
            elif reference_matched:
                differ = 0.0
            else:
                differ = 1.0 - share
            facts.append({
                "mutation": mutation, "position": position, "piece": piece["Name"],
                "role": role, "base": base, "length": length,
                "in_3prime_zone": in_zone, "share": share, "reads": reads,
                "matched": matched, "reference_matched": reference_matched, "differ": differ,
                "colour": pin_colour(differ, reads, flag_threshold, min_coverage),
            })
    return sorted(facts, key=lambda f: f["position"])


def merge_by_position(facts, flag_threshold, min_coverage):
    """
    One entry per position, from the per-mutation facts of assay_mutations.

    Several mutations can sit at one position (G29229C, G29229A, G29229T). What
    matters to the piece is the share of reads that do not have a letter it
    stands for, so their shares are added. Returns, in genome order, dicts with
    position, label ("G29229C" or "G29229C/A/T"), mutations, piece, role, base,
    length, in_3prime_zone, share (all listed mutations), differ, reads, colour.
    """
    by_position = {}
    for fact in facts:
        by_position.setdefault(fact["position"], []).append(fact)
    merged = []
    for position, group in sorted(by_position.items()):
        group = sorted(group, key=lambda f: -f["share"])
        first = group[0]
        listed = sum(f["share"] for f in group)
        reads = max(f["reads"] for f in group)
        differ = sum(f["share"] for f in group if not f["matched"])
        if not first["reference_matched"] and reads > 0:
            differ += max(0.0, 1.0 - listed)
        differ = min(1.0, differ)
        if len(group) == 1:
            label = first["mutation"]
        else:
            label = f"{first['mutation'][0]}{position}" + "/".join(f["mutation"][-1] for f in group)
        merged.append({
            "position": position, "label": label,
            "mutations": [f["mutation"] for f in group],
            "piece": first["piece"], "role": first["role"], "base": first["base"],
            "length": first["length"], "in_3prime_zone": first["in_3prime_zone"],
            "share": listed, "differ": differ, "reads": reads,
            "colour": pin_colour(differ, reads, flag_threshold, min_coverage),
        })
    return merged


def assay_history(assay, roles, time_series, months, flag_threshold,
                  three_prime_n, min_coverage):
    """
    The assay's positions month by month, newest first:
    [(month, {position: entry of merge_by_position})].
    """
    history = []
    for month in sorted(months, reverse=True):
        facts = assay_mutations(assay, roles, time_series, month, flag_threshold,
                                three_prime_n, min_coverage)
        merged = merge_by_position(facts, flag_threshold, min_coverage)
        history.append((month, {entry["position"]: entry for entry in merged}))
    return history


# Clinical sequences: the open CoV-Spectrum server, the same one the tree's World and
# Europe links use. Its dates are dateFrom / dateTo and its place is a region.
CLINICAL_LAPIS = "https://lapis.cov-spectrum.org/open/v2"
CLINICAL_OFF = "Off"
CLINICAL_REGIONS = ["Europe", "World"]
CLINICAL_MIN_SEQUENCES = 30   # a month with fewer says so; no pins are drawn for it
CLINICAL_BLUE = "#1d4ed8"


def clinical_time_series(entries, month):
    """
    The clinical server's mutation list in the shape the page keeps wastewater in:
    {mutation: {month: {"proportion", "coverage", "count"}}}. The "coverage" is the
    number of sequences with a call at that position.
    """
    series = {}
    for entry in entries:
        coverage = entry.get("coverage") or 0
        count = entry.get("count") or 0
        if not entry.get("mutation") or coverage <= 0:
            continue
        series[entry["mutation"]] = {
            month: {"proportion": count / coverage, "coverage": coverage, "count": count}
        }
    return series


def clinical_caption(region, month, sequences, places):
    """
    The line above the clinical pins: the source, the region, the month, how many
    sequences, and where most of them come from (every place with at least 5%).
    places: [(name, sequences)], largest first.
    """
    month_label = datetime.strptime(month, "%Y-%m").strftime("%B %Y")
    text = f"Clinical sequences · {region} · {month_label} · {sequences:,} sequences"
    main = [f"{name} {count / sequences:.0%}" for name, count in places
            if sequences and count / sequences >= 0.05]
    if main:
        text += " (" + ", ".join(main) + ")"
    return text + " · share of sequences that differ"


def clinical_for_assay(assay, roles, month, clinical, detect_threshold, flag_threshold, three_prime_n):
    """
    What build_assay_block_html draws under one assay from clinical sequences.
    clinical: {"region", "sequences", "places", "mutations"} for the month, or
    None when the server could not be asked.
    """
    if clinical is None:
        return {"caption": "Clinical sequences", "note": "the clinical server could not be asked"}
    caption = clinical_caption(clinical["region"], month, clinical["sequences"], clinical["places"])
    if clinical["sequences"] < CLINICAL_MIN_SEQUENCES:
        return {"caption": caption,
                "note": f"fewer than {CLINICAL_MIN_SEQUENCES} sequences, so no pins are drawn"}
    series = clinical_time_series(clinical["mutations"], month)
    facts = assay_mutations(assay, roles, series, month, flag_threshold, three_prime_n,
                            CLINICAL_MIN_SEQUENCES)
    positions = merge_by_position(facts, flag_threshold, CLINICAL_MIN_SEQUENCES)
    return {"caption": caption,
            "pins": [pin for pin in positions if pin["differ"] >= detect_threshold]}


TOGETHER_MOST_PINS = 4   # 4 positions = 16 combinations = 17 questions to the data server
TOGETHER_ROWS = 3        # the combinations with the most reads that are drawn


def pins_to_compare(pins, most=TOGETHER_MOST_PINS):
    """
    The pins whose positions are compared on single reads, and the ones left out.
    A pin with too few reads is never compared. When more than `most` remain, the
    ones with the highest shares are taken. Both lists are ordered by position.
    """
    usable = [pin for pin in pins if pin["colour"] != "hollow"]
    taken = sorted(usable, key=lambda pin: -pin["differ"])[:most]
    left_out = [pin for pin in usable if pin not in taken]
    by_position = lambda pin: pin["position"]
    return sorted(taken, key=by_position), sorted(left_out, key=by_position)


def read_clauses(position, piece_letter):
    """
    How to ask the data server about one base of a read, as two clauses of an
    advanced query: (the read matches the piece there, the read differs from it there).
    "Differs" also requires that the read covers the position (it is not N).
      read_clauses(28297, "T") -> ("28297T", "!28297T & !28297N")
      read_clauses(100, "Y")   -> ("(100C | 100T)", "!100C & !100T & !100N")
    """
    bases = sorted(IUPAC_BASES.get(piece_letter, piece_letter))
    if len(bases) == 1:
        matches = f"{position}{bases[0]}"
    else:
        matches = "(" + " | ".join(f"{position}{base}" for base in bases) + ")"
    differs = " & ".join([f"!{position}{base}" for base in bases] + [f"!{position}N"])
    return matches, differs


def combination_queries(piece_letters):
    """
    The questions for one assay. piece_letters: [(position, the piece's letter there)].
    Returns (cover, combinations): `cover` asks for the reads that cover every
    position; `combinations` is {frozenset of the positions where the read
    differs: query}, one entry for each of the 2**n combinations.
    """
    cover = " & ".join(f"!{position}N" for position, _ in piece_letters)
    clauses = [read_clauses(position, letter) for position, letter in piece_letters]
    combinations = {}
    for differs_here in itertools.product((False, True), repeat=len(piece_letters)):
        differ_at = frozenset(
            position for (position, _), differs in zip(piece_letters, differs_here) if differs
        )
        combinations[differ_at] = " & ".join(
            clause[1] if differs else clause[0] for clause, differs in zip(clauses, differs_here)
        )
    return cover, combinations


def top_combinations(reads_by_combination, covering, rows=TOGETHER_ROWS):
    """
    The combinations with the most reads. reads_by_combination: {frozenset of
    positions: reads}; covering: the reads that cover every position.
    Returns {"rows": [{"differ_at", "reads", "share"}], "others": (how many more
    combinations have reads, their share together)}. A combination without reads
    is never listed. The share is of `covering`.
    """
    found = sorted(
        ((reads, sorted(differ_at)) for differ_at, reads in reads_by_combination.items() if reads > 0),
        key=lambda item: (-item[0], item[1]),
    )
    share = lambda reads: reads / covering if covering else 0.0
    return {
        "rows": [{"differ_at": set(differ_at), "reads": reads, "share": share(reads)}
                 for reads, differ_at in found[:rows]],
        "others": (len(found[rows:]), share(sum(reads for reads, _ in found[rows:]))),
    }


def month_date_range(month, last_day=None):
    """The first and the last day of a month ("2026-10") as "YYYY-MM-DD"; the last is cut at last_day."""
    first = datetime.strptime(month, "%Y-%m").date()
    last = (first + relativedelta(months=1)) - timedelta(days=1)
    if last_day is not None and last_day < last:
        last = last_day
    return first.strftime("%Y-%m-%d"), last.strftime("%Y-%m-%d")


def format_share(share):
    """48% · 3.0% · <0.1% · 0%: one decimal under 10 %, so small shares stay apart."""
    if share >= 0.0995:
        return f"{share:.0%}"
    if share >= 0.001:
        return f"{share:.1%}"
    return "<0.1%" if share > 0 else "0%"


def clade_year(clade):
    """The year in a clade name: "25C" -> 25. None for "recombinant", "" or None."""
    if clade and len(clade) >= 3 and clade[:2].isdigit() and clade[2:].isalpha():
        return int(clade[:2])
    return None


def clade_rank(clade):
    """Clade names in order of naming: "26A" comes after "25I". (-1, "") for anything else."""
    year = clade_year(clade)
    return (year, clade[2:]) if year is not None else (-1, "")


def lineage_ancestors(name, lineages):
    """The parent, the parent's parent, and so on, as far as the lineage file knows them."""
    chain, seen = [], {name}
    parent = lineages.get(name, {}).get("parent")
    while parent and parent in lineages and parent not in seen:
        chain.append(parent)
        seen.add(parent)
        parent = lineages[parent].get("parent")
    return chain


def clades_newer_than_tracked(lineages, tracked):
    """
    The very new clades: those named after every clade of a tracked variant.
    With the tracked variants up to 25I, these are 26A and 26B.
    """
    newest = max((clade_rank(lineages[name].get("nextstrainClade"))
                  for name in tracked if name in lineages), default=(-1, ""))
    return {info.get("nextstrainClade") for info in lineages.values()
            if clade_rank(info.get("nextstrainClade")) > newest}


def clade_first_lineages(lineages, clades):
    """
    For each of `clades`, its first lineages: those whose parent is in another
    clade or not in the file. Normally one per clade.
    Returns {clade: [lineage, ...]}.
    """
    firsts = {}
    for name, info in lineages.items():
        clade = info.get("nextstrainClade")
        if clade not in clades:
            continue
        parent = info.get("parent")
        if not parent or parent not in lineages or lineages[parent].get("nextstrainClade") != clade:
            firsts.setdefault(clade, []).append(name)
    return {clade: sorted(names) for clade, names in firsts.items()}


def lineage_rows(lineages, tracked, new_clades):
    """
    The rows of the summary tree: every tracked variant, and the first lineage of
    every clade in `new_clades`. A row that descends from another row sits under it.

    Each row is a dict: name, clade, new (its clade is one of new_clades), depth
    (0 = no row above it), last (it is the last row under its parent), in_file.
    Order: the branch with the newest clade on top, each row followed by the rows under it.
    A tracked name missing from the lineage file comes last, with in_file False.
    """
    names = [name for name in tracked if name in lineages]
    for firsts in clade_first_lineages(lineages, new_clades).values():
        names.extend(name for name in firsts if name not in names)
    row_names = set(names)
    above = {
        name: next((a for a in lineage_ancestors(name, lineages) if a in row_names), None)
        for name in names
    }
    below = {}
    for name, parent in above.items():
        below.setdefault(parent, []).append(name)

    def newest_in_branch(name):
        own = clade_rank(lineages[name].get("nextstrainClade"))
        return max([own] + [newest_in_branch(child) for child in below.get(name, [])])

    rows = []

    def add(parent, depth):
        children = sorted(sorted(below.get(parent, [])), key=newest_in_branch, reverse=True)
        for i, name in enumerate(children):
            clade = lineages[name].get("nextstrainClade")
            rows.append({"name": name, "clade": clade, "new": clade in new_clades, "depth": depth,
                         "last": depth > 0 and i == len(children) - 1, "in_file": True})
            add(name, depth + 1)

    add(None, 0)
    for name in tracked:
        if name not in lineages:
            rows.append({"name": name, "clade": None, "new": False, "depth": 0,
                         "last": False, "in_file": False})
    return rows


def lineage_differences(substitutions, pins, piece_letters):
    """
    Where one lineage differs from an assay, at the assay's pinned positions.
    substitutions: the lineage's own list ("T28297C", ...). pins: the pinned
    positions (merge_by_position entries). piece_letters: {position: the letter
    the primer or probe has there, on the genome's strand}.
    Returns [(position, what the lineage has there)], in genome order: the
    lineage's mutation, or "T at 28,297" when it keeps the reference letter and
    the piece expects another.
    """
    own = {}
    for mutation in substitutions or ():
        parts = re.match(r"^[A-Z](\d+)[A-Z]$", mutation)
        if parts:
            own[int(parts.group(1))] = mutation
    differences = []
    for pin in sorted(pins, key=lambda pin: pin["position"]):
        position = pin["position"]
        reference_letter = pin["mutations"][0][0]
        letter = own[position][-1] if position in own else reference_letter
        if not oligo_letter_matches(piece_letters.get(position, reference_letter), letter):
            differences.append(
                (position, own.get(position, f"{reference_letter} at {position:,}"))
            )
    return differences


def reads_with_pattern(differ_at, pins, together):
    """
    How many wastewater reads show what a lineage has at an assay's pinned
    positions, in words; "" when the lineage does not differ from the assay.
    differ_at: the positions where the lineage differs. together: seen_together's
    result for the assay.
    When the positions can be compared on single reads: the share of the reads
    that differ at exactly these positions, "48% of reads". Otherwise each
    position alone, from its pin: "2.9% of reads", or for several
    "C28291A 2.8% · T28297C 48% of reads, each counted alone".
    """
    if not differ_at:
        return ""
    if "reads_by" in together:
        compared = set(together["positions"])
        pattern = frozenset(position for position in differ_at if position in compared)
        return f'{format_share(together["reads_by"].get(pattern, 0) / together["covering"])} of reads'
    by_position = {pin["position"]: pin for pin in pins}
    found = [by_position[position] for position in sorted(differ_at) if position in by_position]
    if len(found) == 1:
        return f'{format_share(found[0]["differ"])} of reads'
    return (" · ".join(f'{pin["label"]} {format_share(pin["differ"])}' for pin in found)
            + " of reads, each counted alone")


def read_lineage_files():
    """
    The two local files: (lineage definitions from pango_summary.json, the
    officially tracked list). (None, None) when one cannot be read.
    """
    import json
    import yaml
    try:
        from api.pango_loader import get_pango_summary_path
        with open(get_pango_summary_path()) as handle:
            lineages = json.load(handle)
        config = os.path.join(os.path.dirname(__file__), "..", "config", "officially_tracked.yaml")
        with open(config) as handle:
            tracked = list((yaml.safe_load(handle) or {}).get("officially_tracked") or [])
    except Exception as error:
        logger.warning(f"lineage files not read: {error}")
        return None, None
    return lineages, tracked


@st.cache_data(ttl=3600)
def load_lineage_tree(assay_pins):
    """
    The summary tree's rows from the two local files, with what each row's
    lineage has at every assay's pinned positions.
    assay_pins: one tuple per assay of (position, reference letter, piece letter).
    Returns the lineage_rows dicts, each with "differences": one list per assay
    (see lineage_differences) and "family": the row's lineage and every lineage
    under it, for counting clinical sequences. None when a file cannot be read.
    """
    lineages, tracked = read_lineage_files()
    if lineages is None:
        return None
    rows = lineage_rows(lineages, tracked, clades_newer_than_tracked(lineages, tracked))
    names = {row["name"] for row in rows}
    families = {name: {name} for name in names}
    for lineage in lineages:
        for ancestor in lineage_ancestors(lineage, lineages):
            if ancestor in names:
                families[ancestor].add(lineage)
    for row in rows:
        substitutions = lineages.get(row["name"], {}).get("nucSubstitutions")
        row["differences"] = [
            lineage_differences(
                substitutions,
                [{"position": position, "mutations": [f"{reference}{position}?"]}
                 for position, reference, _ in pins],
                {position: letter for position, _, letter in pins},
            )
            for pins in assay_pins
        ]
        row["family"] = sorted(families[row["name"]])
    return rows


def clinical_family_text(family, lineage_counts):
    """
    How common a lineage is among clinical sequences, in words:
    "58% · 162 of 280 sequences". family: the lineage and every lineage under
    it. lineage_counts: [(lineage name, sequences)] for the month and region.
    """
    total = sum(n for _, n in lineage_counts)
    if total == 0:
        return "no sequences"
    members = set(family)
    own = sum(n for name, n in lineage_counts if name in members)
    return f"{format_share(own / total)} · {own:,} of {total:,} sequences"


def clade_tag_html(clade, new):
    """A clade name as a tag: filled for a very new clade, plain grey otherwise."""
    if not clade:
        return ""
    if new:
        return (f'<span style="display:inline-block;padding:1px 8px;border-radius:10px;background:#e6f4f1;'
                f'color:#0f5f57;font-size:12px;font-weight:700;">{clade}</span>')
    return f'<span style="display:inline-block;padding:1px 8px;font-size:12px;color:#666;">{clade}</span>'


DIFFER_BOXES = {   # bases that differ -> (background, text colour, border)
    0: ("#ffffff", "#666", "1px solid #d9dee5"),
    1: ("#f3c9a3", "#5a2a00", "1px solid #e0a878"),
    2: ("#c2410c", "#ffffff", "1px solid #c2410c"),
}


def build_lineage_tree_html(rows, assay_names, month, clinical_title=None):
    """
    Draw the summary: the lineages as a tree, and for each assay at how many
    pinned bases the lineage differs from it, which mutations those are, and how
    many wastewater reads show them.

    rows: load_lineage_tree rows, each with "cells": one dict per assay with
    "mutations" (the differences as text) and "reads" (reads_with_pattern), and
    "clinical": a text for the last column, or None.
    clinical_title: the heading of that column; None leaves the column out.
    Returns (html, height in px for the frame).
    """
    month_label = datetime.strptime(month, "%Y-%m").strftime("%B %Y")

    def box(n):
        background, colour, border = DIFFER_BOXES[min(n, 2)]
        return (f'<div style="width:40px;height:22px;box-sizing:border-box;border-radius:5px;'
                f'background:{background};border:{border};color:{colour};display:flex;align-items:center;'
                f'justify-content:center;font-size:13px;font-weight:700;">{n}</div>')

    body = []
    for row in rows:
        branch = ""
        if row["depth"]:
            branch = (f'<span style="display:inline-block;width:{22 * row["depth"]}px;text-align:right;'
                      f'color:#9aa3ae;padding-right:6px;box-sizing:border-box;font-family:monospace;">'
                      f'{"└" if row["last"] else "├"}</span>')
        cells = f'<td style="white-space:nowrap;">{branch}<span style="font-weight:600;">{row["name"]}</span></td>'
        cells += f'<td>{clade_tag_html(row["clade"], row["new"])}</td>'
        if row["in_file"]:
            for cell in row["cells"]:
                said = cell["mutations"]
                if cell["reads"]:
                    said += f' <span style="color:#666;">· {cell["reads"]}</span>'
                cells += (f'<td><div style="display:flex;align-items:center;gap:10px;">'
                          f'{box(len(cell["differences"]))}<span>{said}</span></div></td>')
        else:
            cells += f'<td colspan="{len(assay_names)}" style="color:#666;">not in the lineage file</td>'
        if clinical_title:
            cells += f'<td style="color:{CLINICAL_BLUE};">{row["clinical"] or ""}</td>'
        body.append(f"<tr>{cells}</tr>")

    def said(mark, text):
        return f'<span style="display:inline-flex;align-items:center;gap:6px;">{mark}{text}</span>'

    def swatch(n):
        background, _, border = DIFFER_BOXES[n]
        return (f'<span style="display:inline-block;width:22px;height:16px;box-sizing:border-box;'
                f'border-radius:4px;background:{background};border:{border};"></span>')

    legend = [said(swatch(0), "0 bases differ"), said(swatch(1), "1 base"), said(swatch(2), "2 or more")]
    new_example = next((row["clade"] for row in rows if row["new"]), None)
    if new_example:
        legend.append(said(clade_tag_html(new_example, True), "clade named after all of the followed variants"))
    if any(row["depth"] for row in rows):
        legend.append(said('<span style="color:#9aa3ae;font-family:monospace;">├ └</span>',
                           "descends from the lineage above it"))
    width = f"{(68 if clinical_title else 80) / max(len(assay_names), 1):.2f}%"
    heads = "".join(
        f'<th style="font-size:13px;font-weight:700;color:#1c2024;">{name} · bases that differ, '
        f'and the reads that show them</th>' for name in assay_names
    )
    clinical_head = f'<th style="color:{CLINICAL_BLUE};">{clinical_title}</th>' if clinical_title else ""
    clinical_col = '<col style="width:16%">' if clinical_title else ""
    html = f"""
<style>
.lt{{font-family:sans-serif;color:#1c2024;}}
.lt table{{border-collapse:collapse;width:100%;table-layout:fixed;font-size:13px;margin-top:12px;}}
.lt th{{padding:6px 12px;color:#666;font-weight:400;font-size:12px;text-align:left;vertical-align:bottom;border-bottom:1px solid #1c2024;}}
.lt td{{padding:0 12px;height:33px;border-bottom:1px solid #e5e5e5;}}
</style>
<div class="lt">
  <div style="font-size:13px;color:#666;">The variants followed in Swiss wastewater, and the first lineage of each clade named after them · the branch with the newest clade on top · pinned positions and reads of {month_label} · lineages from the lineage file</div>
  <div style="display:flex;gap:20px;flex-wrap:wrap;align-items:center;font-size:12px;margin-top:10px;">{"".join(legend)}</div>
  <table>
    <colgroup><col style="width:{16 if clinical_title else 20}%"><col style="width:8%">{f'<col style="width:{width}">' * len(assay_names)}{clinical_col}</colgroup>
    <thead><tr><th>Lineage</th><th>Clade</th>{heads}{clinical_head}</tr></thead>
    <tbody>{"".join(body)}</tbody>
  </table>
</div>
"""
    return html, 120 + 34 * len(rows)


PIN_COLOURS = {"red": "#b42318", "grey": "#6b7480", "hollow": "#6b7480"}
ROLE_WORDS = {"forward": "forward primer", "probe": "probe", "reverse": "reverse primer"}

def assay_block_legend_html(detect_threshold, flag_threshold, three_prime_n, min_coverage,
                            rows="month", clinical=False):
    """
    The legend above the assay blocks, with the numbers of the settings in use
    written out, so the colour rule can be read (and criticised) on the page.
    rows: what is drawn under the letters, "month" or "read".
    clinical: the pins of clinical sequences are drawn too.
    """
    detect, flag = f"{detect_threshold:.0%}", f"{flag_threshold:.0%}"
    if rows == "read":
        below = ("rows below = the kinds of read found: ● the read differs from the primer or probe "
                 "at that base, ○ it matches, a line joins what sits on the same read")
    else:
        below = (f"rows below = % of reads differing at that base, month by month, "
                 f"a dot = under {detect}")
    zone = "the last base" if three_prime_n == 1 else f"the last {three_prime_n} bases"

    def item(mark_style, text):
        return (f'<span><span style="display:inline-block;width:10px;height:10px;box-sizing:border-box;'
                f'border-radius:50%;{mark_style}margin-right:6px;"></span>{text}</span>')

    items = [item("background:#b42318;", f"more than {flag} of reads differ at that base")]
    if detect_threshold <= flag_threshold:
        items.append(item("background:#6b7480;", f"{detect} to {flag}"))
    items.append(item("border:2px solid #6b7480;", f"fewer than {min_coverage:,} reads"))
    if clinical:
        items.insert(0, "<span><b>Pins pointing up: wastewater</b></span>")
        items.append(f'<span><b style="color:{CLINICAL_BLUE};">Pins pointing down: clinical sequences</b></span>')
        items.append(item(f"background:{CLINICAL_BLUE};",
                          f"share of sequences that differ at that base, from {detect}"))
    return (
        '<div style="display:flex;gap:20px;flex-wrap:wrap;font-family:sans-serif;font-size:13px;color:#333;">'
        + "".join(items)
        + f'<span style="color:#666;">pin = the month shown · underline = {zone} at a primer\'s 3′ end · '
          f"top row = reference · {below}</span></div>"
    )


def pin_height(pin):
    """The length of a pin's stem in px: 16 for a share of 0, 88 for 100%."""
    return 16 + round(pin["differ"] * 72)


def pin_label_places(pins, start, n):
    """
    Where each pin's label goes, so that labels stay inside the picture and
    apart from each other. pins: ordered by position; start, n: the first
    position of the assay and its length. Returns one dict per pin:
      left: the label is written to the left of the pin (else to the right),
      lift: px to move the label away from the letters.
    A label goes left near the right edge, or to make room for a close pin that
    follows, but never within the first 12 bases, where it would be cut off.
    When two pins at most 5 bases apart both have their label on the right, the
    first label would run into the second pin's head: it is lifted past that head.
    """
    places = []
    for i, pin in enumerate(pins):
        offset = pin["position"] - start
        followed_closely = i + 1 < len(pins) and pins[i + 1]["position"] - pin["position"] <= 12
        places.append({"left": offset > n * 0.8 or (followed_closely and offset >= 12), "lift": 0})
    for i in range(len(pins) - 1):
        here, after = pins[i], pins[i + 1]
        taller_by = pin_height(here) - pin_height(after)
        if (after["position"] - here["position"] <= 5
                and not places[i]["left"] and not places[i + 1]["left"]
                and taller_by < 18):
            places[i]["lift"] = 18 + max(0, -taller_by)
    return places


def draw_pins(pins, start, n, colour_of, down=False, unit="reads"):
    """
    The pins of one source as html: a stem, a head and a label per pin.
    Up (wastewater): they stand on the bottom edge of their box. Down
    (clinical): they hang from its top edge. colour_of(pin) gives the colour.
    """
    edge = "top" if down else "bottom"
    drawn = []
    for pin, place in zip(pins, pin_label_places(pins, start, n)):
        colour = colour_of(pin)
        height = pin_height(pin)
        hollow = pin["colour"] == "hollow"
        centre = f"{(pin['position'] - start + 0.5) / n * 100:.3f}%"
        side = f"right:calc(100% - {centre} + 12px);text-align:right" if place["left"] else f"left:calc({centre} + 12px)"
        carrying = round(pin["differ"] * pin["reads"])
        drawn.append(
            f'<div style="position:absolute;left:{centre};{edge}:0;width:0;height:{height}px;'
            f'border-left:2px {"dashed" if hollow else "solid"} {colour};margin-left:-1px;"></div>'
            f'<div style="position:absolute;left:{centre};{edge}:{height - 2}px;width:12px;height:12px;'
            f'margin-left:-6px;box-sizing:border-box;border-radius:50%;'
            f'{"background:#fff;border:2px solid " + colour if hollow else "background:" + colour};"></div>'
            f'<div title="{carrying:,} of {pin["reads"]:,} {unit}" style="position:absolute;{side};'
            f'{edge}:{height - 4 + place["lift"]}px;'
            f'font-size:12px;line-height:16px;font-weight:600;color:{colour};white-space:nowrap;">'
            f'{pin["label"]} · {format_share(pin["differ"])}</div>'
        )
    return "".join(drawn)


def describe_assay(assay, pins, roles):
    """
    The assay's heading: the colour of its mark and one plain statement per piece,
    always with the share, so "differs" is never said without saying in how many reads.
    pins: the positions that got a pin (entries of merge_by_position). A position
    with fewer reads than the minimum is not counted. Returns (colour or None, text).
    """
    counted = [p for p in pins if p["colour"] != "hollow"]
    colour = next((c for c in ("red", "grey") if any(p["colour"] == c for p in counted)), None)
    parts = []
    for piece in assay["pieces"]:
        mine = [p for p in counted if p["piece"] == piece["Name"]]
        word = ROLE_WORDS[roles[piece["Name"]]]
        if not mine:
            parts.append(f"{word}: none")
        elif len(mine) == 1:
            parts.append(f"{word}: 1 base differs in {format_share(mine[0]['differ'])} of reads")
        else:
            most = format_share(max(p["differ"] for p in mine))
            parts.append(f"{word}: {len(mine)} bases differ, in up to {most} of reads")
    return colour, " · ".join(parts)


def build_assay_block_html(assay, positions, history, roles, reference, month,
                           three_prime_n, detect_threshold, together=None, clinical=None):
    """
    Draw one dPCR assay letter by letter.

    Top to bottom: the heading; a pin above every position where at least
    detect_threshold of the reads differ from the piece in `month`; the
    reference; the pieces as boxes on the genome's strand; one row per month of
    `history` with the share at each position that reached detect_threshold in
    any month. The table of the mutations is drawn by build_assay_table_html.
    positions: merge_by_position for `month`.
    together: None draws the month rows. Otherwise the month rows are replaced by
    what is seen on the same read: a dict with "note" (one line, when nothing can
    be compared) or with "positions", "covering", "rows", "others" and "left_out"
    (see top_combinations and pins_to_compare).
    clinical: None, or what clinical sequences show for the same month, drawn as
    pins pointing down under the pieces: a dict with "caption" and either "pins"
    (merge_by_position entries, already filtered) or "note" (one line).
    Returns (html, height in px for the frame).
    """
    start, end = assay["start"], assay["end"]
    n = end - start + 1
    month_label = datetime.strptime(month, "%Y-%m").strftime("%B %Y")
    gutter = 72

    def centre(position):
        return f"{(position - start + 0.5) / n * 100:.3f}%"

    pins_shown = [p for p in positions if p["differ"] >= detect_threshold]

    pins = draw_pins(pins_shown, start, n, lambda pin: PIN_COLOURS[pin["colour"]])

    # ruler: the first and last position, and every tenth
    ticks = []
    for position in range(start, end + 1):
        if position in (start, end) or (position % 10 == 0 and position - start > 3 and end - position > 3):
            ticks.append(
                f'<div style="position:absolute;left:{centre(position)};top:0;transform:translateX(-50%);'
                f'font-size:11px;color:#666;">{position:,}</div>'
                f'<div style="position:absolute;left:{centre(position)};top:16px;width:1px;height:6px;background:#888;"></div>'
            )

    grid = f"display:grid;grid-template-columns:repeat({n},minmax(0,1fr));"
    letter = "text-align:center;font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:13px;"
    reference_row = "".join(
        f'<span style="{letter}line-height:22px;color:#777;">{reference[position - 1]}</span>'
        for position in range(start, end + 1)
    )

    by_position = {p["position"]: p for p in pins_shown}
    boxes, labels = [], []
    for piece in assay["pieces"]:
        role = roles[piece["Name"]]
        zone = set() if role == "probe" else get_3prime_positions(
            piece["Start"], piece["End"], piece["Strand"], n_bases=three_prime_n
        )
        cells = []
        for position in range(piece["Start"], piece["End"] + 1):
            style = f"{letter}line-height:24px;color:#1c2024;"
            pin = by_position.get(position)
            if pin and pin["colour"] == "hollow":
                style += "box-shadow:inset 0 0 0 2px #6b7480;border-radius:3px;font-weight:700;"
            elif pin:
                style += f"background:{PIN_COLOURS[pin['colour']]};color:#fff;border-radius:3px;font-weight:700;"
            if position in zone:
                style += "border-bottom:2px solid #1c2024;"
            cells.append(f'<span style="{style}">{piece.get("PrimerLetters", {}).get(position, "?")}</span>')
        span = f"grid-column:{piece['Start'] - start + 1} / {piece['End'] - start + 2};"
        boxes.append(
            f'<div style="{span}display:grid;grid-template-columns:repeat({piece["End"] - piece["Start"] + 1},minmax(0,1fr));'
            f'background:#e8edf5;border-radius:4px;">{"".join(cells)}</div>'
        )
        arrow = "5′ → 3′" if piece["Strand"] == "+" else "3′ ← 5′"
        gc = calculate_gc_content("".join(piece.get("PrimerLetters", {}).values()))
        labels.append(
            f'<div style="{span}font-size:12px;color:#1c2024;white-space:nowrap;overflow:visible;">'
            f'<b>{piece["Name"]}</b> <span style="color:#666;">· {ROLE_WORDS[role]} · '
            f'{piece["Start"]:,}–{piece["End"]:,} · {arrow} · GC {gc:.0%}</span></div>'
        )

    # month rows: a column for every position that reached the detect setting in any month
    def tint(share):
        for limit, background, text in ((0.10, "#eef1f5", "#1c2024"), (0.25, "#d5dbe4", "#1c2024"),
                                        (0.50, "#aab4c3", "#1c2024"), (0.75, "#6b7a90", "#fff")):
            if share < limit:
                return background, text
        return "#3b4759", "#fff"

    columns = sorted({
        position for _, entries in history for position, entry in entries.items()
        if entry["differ"] >= detect_threshold
    })
    month_rows = []
    for row_month, entries in history:
        row_label = datetime.strptime(row_month, "%Y-%m").strftime("%b %Y")
        weight = "700" if row_month == month else "400"
        label_html = (
            f'<div style="position:absolute;left:-{gutter}px;top:0;width:{gutter - 12}px;line-height:20px;'
            f'font-size:12px;color:#1c2024;font-weight:{weight};white-space:nowrap;">{row_label}</div>'
        )
        most_reads = max((entry["reads"] for entry in entries.values()), default=0)
        if most_reads == 0:
            body = ('<div style="position:absolute;left:0;right:0;top:2px;height:16px;background:#eceef1;'
                    'border-radius:3px;font-size:11px;line-height:16px;text-align:center;color:#666;'
                    'font-style:italic;">no reads</div>')
        else:
            cells = []
            for position in columns:
                entry = entries.get(position)
                place = f"position:absolute;left:{centre(position)};top:2px;width:30px;margin-left:-15px;height:16px;line-height:16px;text-align:center;font-size:11px;"
                if entry is None or entry["differ"] < detect_threshold:
                    cells.append(f'<div style="{place}color:#888;">·</div>')
                    continue
                background, text = tint(entry["differ"])
                number = format_share(entry["differ"]).rstrip("%")
                few = entry["reads"] < most_reads and entry["colour"] == "hollow"
                cells.append(
                    f'<div title="{entry["label"]} · {row_label} · {format_share(entry["differ"])} of {entry["reads"]:,} reads" '
                    f'style="{place}font-weight:700;border-radius:3px;background:{background};color:{text};'
                    f'{"outline:1px dashed #6b7480;" if few else ""}">{number}</div>'
                )
            body = "".join(cells)
        month_rows.append(f'<div style="position:relative;height:20px;">{label_html}{body}</div>')
    guides = "".join(
        f'<div style="position:absolute;left:{centre(position)};top:0;bottom:0;width:1px;background:#e3e7ee;"></div>'
        for position in columns
    )

    def caption(text, colour="#666"):
        return (f'<div style="position:relative;height:18px;margin-top:10px;">'
                f'<div style="position:absolute;left:-{gutter}px;top:0;line-height:18px;font-size:11px;'
                f'color:{colour};white-space:nowrap;">{text}</div></div>')

    clinical_strip, clinical_height = "", 0
    if clinical is not None:
        said_clinical = clinical["caption"]
        if "note" in clinical:
            said_clinical += " · " + clinical["note"]
        elif not clinical["pins"]:
            said_clinical += f" · no position where {format_share(detect_threshold)} of the sequences differ"
        clinical_strip, clinical_height = caption(said_clinical, CLINICAL_BLUE), 28
        if clinical.get("pins"):
            room = max(pin_height(pin) for pin in clinical["pins"]) + 30
            clinical_strip += (
                f'<div style="position:relative;height:{room}px;border-top:1px solid #d9dee5;">'
                + draw_pins(clinical["pins"], start, n, lambda pin: CLINICAL_BLUE, down=True, unit="sequences")
                + "</div>"
            )
            clinical_height += room + 1

    if together is None:
        under_letters = (caption("% of reads that differ at that base, by month")
                         + f'<div style="position:relative;">{guides}{"".join(month_rows)}</div>')
        n_rows = len(month_rows)
    elif "note" in together:
        under_letters = caption(f'On the same read · {month_label} · {together["note"]}')
        n_rows = 0
    else:
        compared = together["positions"]
        said_first = (f'On the same read · {month_label} · {together["covering"]:,} reads cover the '
                      f'{len(compared)} pinned positions')
        if together["left_out"]:
            said_first += " · not compared: " + ", ".join(together["left_out"])
        read_rows = []
        for row in together["rows"]:
            marks = []
            for position in compared:
                place = f"position:absolute;left:{centre(position)};top:5px;width:10px;height:10px;margin-left:-5px;border-radius:50%;"
                if position in row["differ_at"]:
                    marks.append(f'<div style="{place}background:#1c2024;"></div>')
                else:
                    marks.append(f'<div style="{place}box-sizing:border-box;background:#fff;border:1.5px solid #aab1bb;"></div>')
            line = ""
            if len(row["differ_at"]) > 1:
                first, last = centre(min(row["differ_at"])), centre(max(row["differ_at"]))
                line = (f'<div style="position:absolute;left:{first};width:calc({last} - {first});'
                        f'top:9px;height:2px;background:#1c2024;"></div>')
            read_rows.append(
                f'<div title="{row["reads"]:,} reads" style="position:relative;height:20px;">'
                f'<div style="position:absolute;left:-{gutter}px;top:0;width:{gutter - 12}px;line-height:20px;'
                f'font-size:12px;font-weight:700;color:#1c2024;white-space:nowrap;">{format_share(row["share"])}</div>'
                f'{line}{"".join(marks)}</div>'
            )
        read_guides = "".join(
            f'<div style="position:absolute;left:{centre(position)};top:0;bottom:0;width:1px;background:#e3e7ee;"></div>'
            for position in compared
        )
        under_letters = caption(said_first) + f'<div style="position:relative;">{read_guides}{"".join(read_rows)}</div>'
        n_rows = len(read_rows)
        more, more_share = together["others"]
        if more:
            word = "combination" if more == 1 else "combinations"
            under_letters += caption(f"{more} other {word}: {format_share(more_share)} of these reads")
            n_rows += 1

    colour, said = describe_assay(assay, pins_shown, roles)
    if colour:
        mark = f'<span style="display:inline-block;width:14px;height:14px;border-radius:4px;background:{PIN_COLOURS[colour]};"></span>'
    else:
        mark = '<span style="display:inline-block;width:14px;height:14px;box-sizing:border-box;border-radius:4px;border:2px solid #b5bcc6;"></span>'

    html = f"""
<style>
.ab{{font-family:sans-serif;color:#1c2024;}}
</style>
<div class="ab">
  <div style="display:flex;align-items:center;gap:12px;flex-wrap:wrap;margin-bottom:6px;">
    <span style="font-size:18px;font-weight:600;">{assay["name"]}</span>{mark}
    <span style="font-size:13px;">{said}</span>
    <span style="margin-left:auto;font-size:13px;color:#666;">{start:,}–{end:,} · {n} bases</span>
  </div>
  <div style="overflow-x:auto;">
    <div style="min-width:{n * 13}px;padding:0 20px 0 {gutter}px;">
      <div style="position:relative;height:116px;">{pins}</div>
      <div style="position:relative;height:24px;border-top:1px solid #d9dee5;">{"".join(ticks)}</div>
      <div style="{grid}margin-top:2px;">{reference_row}</div>
      <div style="{grid}margin-top:4px;">{"".join(boxes)}</div>
      <div style="{grid}margin-top:6px;">{"".join(labels)}</div>
      {clinical_strip}
      {under_letters}
    </div>
  </div>
</div>
"""
    return html, 296 + 20 * n_rows + clinical_height


def build_assay_table_html(positions, facts, month, detect_threshold):
    """
    The table that goes with one assay's picture: one row per mutation behind a
    pin, and under it the listed mutations that got no pin, named in one line.
    positions: merge_by_position for `month`. facts: assay_mutations for `month`.
    Returns (html, height in px for the frame).
    """
    month_label = datetime.strptime(month, "%Y-%m").strftime("%B %Y")
    pins_shown = [p for p in positions if p["differ"] >= detect_threshold]
    pinned = {p["position"] for p in pins_shown}

    # table: the mutations behind the pins
    rows = []
    for fact in sorted((f for f in facts if f["position"] in pinned), key=lambda f: -f["share"]):
        colour = PIN_COLOURS[next(p["colour"] for p in pins_shown if p["position"] == fact["position"])]
        on = f'{fact["piece"]} · {ROLE_WORDS[fact["role"]]}'
        if fact["matched"]:
            on += " · carries this letter"
        base = f'{fact["base"]} of {fact["length"]}' + (" · 3′ zone" if fact["in_3prime_zone"] else "")
        rows.append(
            f'<tr><td style="font-weight:600;color:{colour};">{fact["mutation"]}</td><td>{on}</td><td>{base}</td>'
            f'<td style="text-align:right;font-weight:600;">{format_share(fact["share"])}</td>'
            f'<td style="text-align:right;">{fact["reads"]:,}</td></tr>'
        )
    if rows:
        table = (
            '<table class="ab-table"><thead><tr><th>Mutation</th><th>On</th><th>Base</th>'
            f'<th style="text-align:right;">Share, {month_label}</th><th style="text-align:right;">Reads</th>'
            f'</tr></thead><tbody>{"".join(rows)}</tbody></table>'
        )
    else:
        table = (f'<p style="margin:0;font-size:13px;color:#666;">No position where '
                 f'{format_share(detect_threshold)} of the reads differ from a piece in {month_label}.</p>')

    # the listed mutations that got no pin, named in one line each kind
    quiet = [f for f in facts if f["position"] not in pinned]
    carried = [f'{f["mutation"]} ({format_share(f["share"])})' for f in quiet
               if f["matched"] and f["share"] >= detect_threshold]
    under = [f["mutation"] for f in quiet if not (f["matched"] and f["share"] >= detect_threshold)]
    notes = []
    if carried:
        notes.append("Carried by the piece itself, no pin: " + ", ".join(carried))
    if under:
        notes.append(f"Under {format_share(detect_threshold)} in {month_label}, no pin: " + ", ".join(under))
    notes_html = "".join(f'<p style="margin:8px 0 0;font-size:12px;color:#666;">{note}</p>' for note in notes)

    html = f"""
<style>
.ab{{font-family:sans-serif;color:#1c2024;}}
.ab-table{{border-collapse:collapse;width:100%;font-size:13px;}}
.ab-table th{{text-align:left;padding:7px 12px;color:#666;font-weight:500;font-size:12px;border-bottom:1px solid #1c2024;}}
.ab-table td{{padding:7px 12px;border-bottom:1px solid #e5e5e5;}}
</style>
<div class="ab">
  {table}
  {notes_html}
</div>
"""
    return html, (40 + 34 * len(rows) if rows else 30) + 26 * len(notes) + 10


STATUS_RANK = {"OK": 0, "Watch": 1, "Compromised": 2}
STATUS_STYLE = {
    "OK": ("#e9f5e1", "#3b6d11"),
    "Watch": ("#fdf0dc", "#854f0b"),
    "Compromised": ("#fbe4e4", "#a32d2d"),
}


def classify_piece(summary, mismatch_threshold, watch_threshold, min_coverage, three_prime_n):
    """
    Turn one primer/probe summary into a status + plain-language reason.

    Compromised: probe differs from the circulating virus; or a primer mismatch in the
                 3'-end zone; or 2+ primer mismatches.
    Watch:       1 primer mismatch outside the 3'-end zone; or a minority mutation
                 between the watch and flag thresholds.
    OK:          matches the circulating virus.
    """
    mism = summary["mismatch_positions"]
    is_probe = summary["piece_type"] == "probe"

    if mism:
        listed = ", ".join(mism)
        if is_probe:
            status, reason = "Compromised", f"Probe differs from circulating virus at {listed}"
        elif summary["three_prime_mismatch"]:
            status, reason = "Compromised", f"Mismatch in last {three_prime_n} bases (3′ end): {listed}"
        elif len(mism) >= 2:
            status, reason = "Compromised", f"{len(mism)} mismatches: {listed}"
        else:
            status, reason = "Watch", f"1 mismatch, not at 3′ end: {listed}"
    else:
        frac = summary["worst_proportion"]
        if summary["worst_mutation"] and watch_threshold <= frac < mismatch_threshold:
            status = "Watch"
            reason = (
                f"{summary['worst_mutation']} at {frac:.0%} "
                f"(below the {mismatch_threshold:.0%} flag threshold)"
            )
        elif summary["worst_mutation"]:
            status, reason = "OK", "Matches circulating virus"
        else:
            status, reason = "OK", "No mutations detected"

    cov = summary["worst_coverage"]
    if summary["worst_mutation"] and 0 < cov < min_coverage:
        reason += f" — low coverage ({cov:,} reads), uncertain"
    return status, reason


def get_3prime_positions(start, end, strand, n_bases=5):
    """
    Return genome positions corresponding to the 3' end of a primer.
    For forward primers (+): 3' end = last n_bases (highest positions)
    For reverse primers (-): 3' end = first n_bases (lowest positions)
    """
    if strand == "+":
        return set(range(end - n_bases + 1, end + 1))
    else:
        return set(range(start, start + n_bases))

def get_mismatch_position_index(genome_pos, start, end, strand):
    """
    Calculate 1-based position index of a mismatch within the primer sequence.
    For forward primers: index from 5' end (left to right)
    For reverse primers: index from 5' end (right to left on genome)
    Returns (index, length) e.g. (11, 20)
    """
    length = end - start + 1
    if strand == "+":
        index = genome_pos - start + 1
    else:
        index = end - genome_pos + 1
    return index, length

def calculate_gc_content(primer_seq):
    """GC content as a fraction (0-1)."""
    seq = primer_seq.upper()
    if not seq:
        return 0.0
    gc = sum(1 for base in seq if base in "GC")
    return gc / len(seq)

def extract_positions_from_header(header, primer_seq, reference, min_identity=0.80):
    """
    Read an oligo's place from a FASTA header such as "name::NC_045512.2:47-78".

    The oligo's own length says how the two numbers count:
      end - start     == length  ->  the start counts from 0 (bedtools getfasta), so +1
      end - start + 1 == length  ->  the start counts from 1
    The strand is the one on which the oligo fits the reference better there.
    Returns (start, end, strand), 1-based and inclusive, or None when the header
    has no coordinates, the length fits neither reading, or the oligo does not
    sit there (below min_identity) - the caller then searches the reference.
    """
    match = re.search(r":(\d+)-(\d+)(?:\([+-]\))?$", header.strip())
    if not match:
        return None
    first, end = int(match.group(1)), int(match.group(2))
    length = len(primer_seq)
    if end - first == length:
        start = first + 1
    elif end - first + 1 == length:
        start = first
    else:
        return None
    window = reference[start - 1:end]
    if length == 0 or len(window) != length:
        return None
    rev_comp = str(Seq(primer_seq).reverse_complement())
    same_plus = sum(oligo_letter_matches(o, b) for o, b in zip(primer_seq, window))
    same_minus = sum(oligo_letter_matches(o, b) for o, b in zip(rev_comp, window))
    if max(same_plus, same_minus) / length < min_identity:
        return None
    return start, end, "+" if same_plus >= same_minus else "-"

def search_reference(primer_seq, ref_seq):
    seq_len = len(primer_seq)
    pos = ref_seq.find(primer_seq)
    if pos != -1:
        return pos + 1, pos + seq_len, "+"
    rev_comp = str(Seq(primer_seq).reverse_complement())
    pos = ref_seq.find(rev_comp)
    if pos != -1:
        return pos + 1, pos + seq_len, "-"
    return None

def get_primer_letters(primer_seq, start, strand):
    """
    Map each genome position to the letter the primer expects there.
    For reverse strand primers, reverse complement first.
    Returns dict: {genome_position: letter}
    """
    if strand == "-":
        primer_seq = str(Seq(primer_seq).reverse_complement())
    return {
        start + i: primer_seq[i]
        for i in range(len(primer_seq))
    }

def align_primer_to_reference(primer_seq, reference, min_identity=0.80):
    """
    Place an oligo that is not an exact copy of the reference.

    The oligo is laid at every position of the reference, on both strands, and
    the differing bases are counted; no base is dropped and no gap is opened.
    The place with the fewest differences wins, if it reaches min_identity.

    Returns (start, end, strand, identity, n_places), 1-based and inclusive,
    or None when no place reaches min_identity. n_places is how many places
    share the fewest differences: above 1, the oligo's place is not certain.
    An oligo with a base inserted or deleted against the reference is not found.
    """
    length = len(primer_seq)
    if length == 0 or length > len(reference):
        return None
    allowed = int(length * (1 - min_identity) + 1e-9)  # e.g. 4 differences in 20 bases
    fewest = allowed
    places = []
    rev_comp = str(Seq(primer_seq).reverse_complement())
    for strand, query in (("+", primer_seq), ("-", rev_comp)):
        for i in range(len(reference) - length + 1):
            differences = 0
            for a, b in zip(query, reference[i:i + length]):
                if a != b and not oligo_letter_matches(a, b):
                    differences += 1
                    if differences > fewest:
                        break
            else:
                if differences < fewest:
                    fewest = differences
                    places = []
                places.append((i + 1, i + length, strand))
    if not places:
        return None
    start, end, strand = places[0]
    return start, end, strand, (length - fewest) / length, len(places)

# Outside links: the W-ASAP dashboard, as the Abundance & Co-occurrence page links to it.
# Both views take the site in `locations` (empty = all sites) and `date` as
# "2026-10-01--2026-11-30"; without a date the dashboard opens its own last 90 days.
# The manual view takes the mutations as position and new letter, separated by commas,
# and refuses more than 200 daily points. The co-occurrence view takes the positions
# separated by "|"; its own `locationName` stays empty, as the dashboard writes it.
WASAP_DASHBOARD = "https://dashboard.wasap.genspectrum.org/covid"
WASAP_MOST_DAYS = 199


def dashboard_dates(date_from, date_to, most_days=WASAP_MOST_DAYS):
    """
    The dates for the mutations view as two "YYYY-MM-DD" strings: the chosen
    range, cut at the front to its latest `most_days` days when it is longer.
    """
    first = max(date_from, date_to - timedelta(days=most_days - 1))
    return first.strftime("%Y-%m-%d"), date_to.strftime("%Y-%m-%d")


def mutations_on_pieces(mutations, pieces):
    """The mutations (as "T28297C") that lie on one of the pieces, ordered by position."""
    found = []
    for mutation in mutations:
        parts = re.match(r"^[A-Z-](\d+)[A-Z-]$", mutation)
        if parts and any(piece["Start"] <= int(parts.group(1)) <= piece["End"] for piece in pieces):
            found.append((int(parts.group(1)), mutation))
    return [mutation for _, mutation in sorted(found)]


def wasap_mutations_url(mutations, location, date_from_str, date_to_str):
    """The dashboard's view of a list of mutations over time. mutations: as "T28297C"."""
    from urllib.parse import quote_plus
    listed = ",".join(mutation[1:] for mutation in mutations)
    return (f"{WASAP_DASHBOARD}/manual?locations={quote_plus(location or '')}"
            f"&date={date_from_str}--{date_to_str}&mutations={quote_plus(listed)}")


def wasap_cooccurrence_url(positions, location, date_from_str, date_to_str):
    """The dashboard's co-occurrence view for a list of positions, the first as the anchor."""
    from urllib.parse import quote_plus
    listed = "|".join(str(position) for position in positions)
    return (f"{WASAP_DASHBOARD}/cooccurrence?locations={quote_plus(location or '')}"
            f"&date={date_from_str}--{date_to_str}&locationName=&positionSource=manual"
            f"&positions={quote_plus(listed)}&anchorPosition={positions[0]}")


def build_monthly_ranges(date_from, date_to):
    ranges = []
    current = date_from.replace(day=1)
    while current <= date_to:
        last = (current + relativedelta(months=1)) - timedelta(days=1)
        ranges.append({
            "dateFrom": current.strftime("%Y-%m-%d"),
            "dateTo": min(last, date_to).strftime("%Y-%m-%d")
        })
        current = current + relativedelta(months=1)
    return ranges

# ── LAPIS fetch functions ──────────────────────────────────────────────────────

@st.cache_data(ttl=3600)
def fetch_locations_list():
    async def _fetch():
        async with aiohttp.ClientSession() as session:
            async with session.get(
                f"{get_wiseloculus_url()}/sample/aggregated",
                params={"fields": "locationName"},
                headers={"accept": "application/json"}
            ) as response:
                if response.status != 200:
                    return []
                data = await response.json()
                return [
                    d["locationName"]
                    for d in data.get("data", [])
                    if d.get("locationName")
                ]
    try:
        locations = asyncio.run(_fetch())
        return sorted(locations), None
    except Exception as e:
        return [], str(e)

@st.cache_data(ttl=3600)
def fetch_sampling_date_range(location=None):
    """
    The first and the last sampling date on the data server, as two dates;
    location=None means all sites.
    (None, None) when the server cannot be asked; the page then falls back to today.
    """
    params = {"fields": "samplingDate"}
    if location:
        params["locationName"] = location

    async def _fetch():
        async with aiohttp.ClientSession() as session:
            async with session.get(
                f"{get_wiseloculus_url()}/sample/aggregated",
                params=params,
                headers={"accept": "application/json"}
            ) as response:
                if response.status != 200:
                    return None, None
                data = await response.json()
                return sampling_date_range(
                    d.get("samplingDate") for d in data.get("data", [])
                )
    try:
        return asyncio.run(_fetch())
    except Exception as e:
        logger.warning(f"fetch_sampling_date_range error: {e}")
        return None, None


def sampling_date_range(days):
    """(first, last) of the given "YYYY-MM-DD" strings as dates; empty or unreadable ones are skipped."""
    dates = []
    for day in days:
        try:
            dates.append(datetime.strptime(day, "%Y-%m-%d").date())
        except (TypeError, ValueError):
            continue
    return (min(dates), max(dates)) if dates else (None, None)


def months_with_reads_until_last(time_series):
    """
    The months to show in the history: every listed month up to the last one
    that has reads. Months without reads after it are left out; a month
    without reads before it is a gap and stays.
    """
    months = sorted({month for per_month in time_series.values() for month in per_month})
    with_reads = [
        month for month in months
        if any(per_month.get(month, {}).get("coverage", 0) > 0 for per_month in time_series.values())
    ]
    return [month for month in months if month <= with_reads[-1]] if with_reads else []


# The share at which the data server is asked for mutations. It is fixed, so that
# the "Show a pin from" setting never needs a new query: the page filters instead.
LOOKUP_FLOOR = 0.01
ROWS_BY_MONTH, ROWS_SAME_READ = "By month", "Co-occurrence on the same read"
SETTING_DEFAULTS = {
    "ppc_show_from": 1,
    "ppc_red_above": 50,
    "ppc_min_coverage": 1000,
    "ppc_rows_under": ROWS_BY_MONTH,
    "ppc_clinical": CLINICAL_OFF,
}
# Not settings: the bases underlined at a primer's 3' end, and the share from
# which the summary of a primer set (which has no assay blocks) says "Watch".
THREE_PRIME_ZONE = 5
PRIMER_SET_WATCH = 0.20


def pooled_shares(entries, positions):
    """
    {mutation: share} from the data server's mutation list, for the mutations
    at `positions`. The share is pooled over the selected site and dates.
    An entry without a share counts as 1.0, so it is never filtered away unseen.
    """
    shares = {}
    for entry in entries:
        if entry.get("position") not in positions:
            continue
        name = f"{entry['mutationFrom']}{entry['position']}{entry['mutationTo']}"
        share = entry.get("proportion")
        if share is None and entry.get("coverage"):
            share = entry.get("count", 0) / entry["coverage"]
        shares[name] = 1.0 if share is None else share
    return shares


def mutations_reaching(shares, threshold):
    """The mutations of pooled_shares whose pooled share is at least `threshold`, sorted."""
    return sorted(name for name, share in shares.items() if share >= threshold)


@st.cache_data(ttl=3600)
def fetch_primer_mutations(location, positions_tuple, min_proportion=0.01,
                           date_from_str=None, date_to_str=None):
    """
    Step 1: fetch which mutations exist at primer/probe positions.
    location=None means all sites. Only mutations whose share, pooled over the
    selected site and dates, is at least `min_proportion` are returned
    (LAPIS would otherwise apply its own default of 5%).
    Returns {mutation: pooled share}, or None if LAPIS could not be queried.
    """
    import logging
    logger = logging.getLogger(__name__)
    async def _fetch():
        params = {"limit": 100000, "minProportion": min_proportion}
        if location:
            params["locationName"] = location
        if date_from_str:
            params["samplingDateFrom"] = date_from_str
        if date_to_str:
            params["samplingDateTo"] = date_to_str
        async with aiohttp.ClientSession() as session:
            async with session.get(
                f"{get_wiseloculus_url()}/sample/nucleotideMutations",
                params=params,
                headers={"accept": "application/json"}
            ) as response:
                if response.status != 200:
                    logger.error(f"fetch_primer_mutations HTTP {response.status}: {await response.text()}")
                    return None
                data = await response.json()
                return pooled_shares(data.get("data", []), set(positions_tuple))
    try:
        return asyncio.run(_fetch())
    except Exception as e:
        logger.error(f"fetch_primer_mutations error: {e}")
        return None

@st.cache_data(ttl=3600)
def fetch_read_counts(location, date_from_str, date_to_str, queries):
    """
    The number of reads that answer each advanced query, for one site (None = all
    sites) and one stretch of dates. queries: a tuple of query strings.
    Returns the counts in the same order, or None when a question failed.
    """
    async def _one(session, query):
        params = {
            "samplingDateFrom": date_from_str,
            "samplingDateTo": date_to_str,
            "advancedQuery": query,
        }
        if location:
            params["locationName"] = location
        async with session.get(
            f"{get_wiseloculus_url()}/sample/aggregated",
            params=params,
            headers={"accept": "application/json"},
        ) as response:
            if response.status != 200:
                return None
            rows = (await response.json()).get("data", [])
            return rows[0].get("count", 0) if rows else 0

    async def _all():
        async with aiohttp.ClientSession(timeout=aiohttp.ClientTimeout(total=60)) as session:
            return await asyncio.gather(*[_one(session, query) for query in queries])

    try:
        counts = asyncio.run(_all())
    except Exception as e:
        logger.warning(f"fetch_read_counts error: {e}")
        return None
    return None if any(count is None for count in counts) else list(counts)


def together_from_counts(compared, left_out, combinations, counts, min_coverage):
    """
    Turn the data server's counts into what build_assay_block_html draws.
    compared, left_out: from pins_to_compare. combinations: {frozenset of
    positions: query} from combination_queries. counts: the reads covering every
    position, then one count per combination in the same order; None when the
    server failed.
    No share is given on fewer than min_coverage reads: a note says how many there are.
    Besides the rows that are drawn, the result holds "reads_by": the reads of
    every combination, {frozenset of positions: reads}.
    """
    if counts is None:
        return {"note": "the data server could not be asked"}
    covering = counts[0]
    if covering == 0:
        return {"note": "no read covers all the pinned positions, so they cannot be compared"}
    if covering < min_coverage:
        word = "read covers" if covering == 1 else "reads cover"
        return {"note": f"{covering:,} {word} all the pinned positions, fewer than the minimum "
                        f"of {min_coverage:,}, so they cannot be compared"}
    reads = dict(zip(combinations, counts[1:]))
    return {
        "positions": [pin["position"] for pin in compared],
        "covering": covering,
        "left_out": [pin["label"] for pin in left_out],
        "reads_by": reads,
        **top_combinations(reads, covering),
    }


@st.cache_data(ttl=3600)
def fetch_clinical_month(region, date_from_str, date_to_str, min_proportion=0.01):
    """
    Clinical sequences for one stretch of dates: how many there are, where they
    come from, and the mutations found in at least min_proportion of them.
    region "World" means no region filter.
    Returns {"region", "sequences", "places": [(name, n)], "mutations": [...]},
    or None when the server could not be asked.
    """
    base = {"dateFrom": date_from_str, "dateTo": date_to_str}
    if region != "World":
        base["region"] = region
    place_field = "region" if region == "World" else "country"

    async def _get(session, path, params):
        async with session.get(
            f"{CLINICAL_LAPIS}{path}", params=params, headers={"accept": "application/json"}
        ) as response:
            if response.status != 200:
                return None
            return (await response.json()).get("data", [])

    async def _all():
        async with aiohttp.ClientSession(timeout=aiohttp.ClientTimeout(total=60)) as session:
            return await asyncio.gather(
                _get(session, "/sample/aggregated", {**base, "fields": place_field}),
                _get(session, "/sample/nucleotideMutations", {**base, "minProportion": min_proportion}),
            )

    try:
        by_place, mutations = asyncio.run(_all())
    except Exception as e:
        logger.warning(f"fetch_clinical_month error: {e}")
        return None
    if by_place is None or mutations is None:
        return None
    places = sorted(
        ((row.get(place_field) or "unknown", row.get("count", 0)) for row in by_place),
        key=lambda place: -place[1],
    )
    return {"region": region, "sequences": sum(count for _, count in places),
            "places": places, "mutations": mutations}


@st.cache_data(ttl=3600)
def fetch_clinical_lineage_counts(region, date_from_str, date_to_str):
    """
    The lineage name of every clinical sequence of one stretch of dates, counted:
    [(lineage name, sequences)]. The names are the ones Nextclade gave the
    sequences. region "World" means no region filter. None when the server could
    not be asked.
    """
    params = {"dateFrom": date_from_str, "dateTo": date_to_str, "fields": "nextcladePangoLineage"}
    if region != "World":
        params["region"] = region

    async def _fetch():
        async with aiohttp.ClientSession(timeout=aiohttp.ClientTimeout(total=60)) as session:
            async with session.get(
                f"{CLINICAL_LAPIS}/sample/aggregated", params=params,
                headers={"accept": "application/json"},
            ) as response:
                if response.status != 200:
                    return None
                rows = (await response.json()).get("data", [])
                return [(row.get("nextcladePangoLineage"), row.get("count", 0)) for row in rows]

    try:
        return asyncio.run(_fetch())
    except Exception as e:
        logger.warning(f"fetch_clinical_lineage_counts error: {e}")
        return None


def seen_together(assay, pins, location, month, last_day, min_coverage):
    """
    What build_assay_block_html draws as "on the same read" for one assay: asks
    the data server how many reads show each combination at the pinned positions.
    pins: the positions that got a pin in `month`.
    """
    compared, left_out = pins_to_compare(pins)
    if len(compared) < 2:
        return {"note": "fewer than two pins, nothing to compare"}
    letters = {
        position: letter
        for piece in assay["pieces"]
        for position, letter in piece.get("PrimerLetters", {}).items()
    }
    piece_letters = [(pin["position"], letters[pin["position"]]) for pin in compared]
    cover, combinations = combination_queries(piece_letters)
    date_from_str, date_to_str = month_date_range(month, last_day)
    counts = fetch_read_counts(
        location, date_from_str, date_to_str, (cover, *combinations.values())
    )
    return together_from_counts(compared, left_out, combinations, counts, min_coverage)


@st.cache_data(ttl=3600)
def fetch_time_series(mutations_tuple, location, date_from_str, date_to_str):
    """
    Step 2: fetch monthly time series for specific mutations.
    location=None means all sites.
    """
    mutations_list = list(mutations_tuple)
    if not mutations_list:
        return {}

    date_from = datetime.strptime(date_from_str, "%Y-%m-%d")
    date_to = datetime.strptime(date_to_str, "%Y-%m-%d")
    date_ranges = build_monthly_ranges(date_from, date_to)

    filters = {}
    if location:
        filters["locationName"] = location

    # add main: prefix to mutations
    mutations_with_prefix = [f"main:{m}" for m in mutations_list]
    async def _fetch():
        async with aiohttp.ClientSession(
            timeout=aiohttp.ClientTimeout(total=120)
        ) as session:
            async with session.post(
                f"{get_wiseloculus_url()}/component/nucleotideMutationsOverTime",
                json={
                    "filters": filters,
                    "dateRanges": date_ranges,
                    "includeMutations": mutations_with_prefix,
                    "dateField": "samplingDate"
                },
                headers={"content-type": "application/json"}
            ) as response:
                if response.status != 200:
                    return {}
                data = (await response.json())["data"]
                mutations = data["mutations"]
                date_labels = [r["dateFrom"][:7] for r in data["dateRanges"]]
                result = {}
                for i, mut in enumerate(mutations):
                    # strip main: prefix from mutation key
                    clean_mut = mut.replace("main:", "")
                    result[clean_mut] = {}
                    for j, label in enumerate(date_labels):
                        cell = data["data"][i][j]
                        if cell["coverage"] > 0:
                            result[clean_mut][label] = {
                                "proportion": cell["count"] / cell["coverage"],
                                "coverage": cell["coverage"],
                                "count": cell["count"],
                            }
                        else:
                            result[clean_mut][label] = {
                                "proportion": 0.0,
                                "coverage": 0,
                                "count": 0,
                            }
                return result

    try:
        return asyncio.run(_fetch())
    except Exception as e:
        st.error(f"fetch_time_series exception: {e}")
        import traceback
        st.code(traceback.format_exc())
        return {}

# ── Data processing ────────────────────────────────────────────────────────────

def process_time_series(time_series, results):
    """Process time series dict into position_data for heatmap."""
    position_data = {}

    for r in results:
        if r["Start"] is None:
            continue
        name = r["Name"]
        start = r["Start"]
        end = r["End"]
        piece_type = get_piece_type(name)

        for mut, proportions in time_series.items():
            try:
                pos_num = int(re.search(r'\d+', mut).group())
            except Exception:
                continue

            if start <= pos_num <= end:
                if pos_num not in position_data:
                    position_data[pos_num] = {
                        "name": name,
                        "piece_type": piece_type,
                        "monthly": {}
                    }
                for month, data in proportions.items():
                    frac = data["proportion"]
                    coverage = data["coverage"]
                    if frac > 0:
                        if month not in position_data[pos_num]["monthly"]:
                            position_data[pos_num]["monthly"][month] = {}
                        position_data[pos_num]["monthly"][month][mut] = {
                            "proportion": frac,
                            "coverage": coverage,
                        }

    return position_data


def get_dominant_letters(time_series, reference, results, threshold=0.5):
    """
    For each position with a mutation, determine the dominant letter
    in the most recent month.
    Returns dict: {genome_position: dominant_letter}
    """
    dominant = {}

    for mut, proportions in time_series.items():
        # extract position and letters from mutation string e.g. C28311T
        try:
            pos = int(re.search(r'\d+', mut).group())
            ref_letter = mut[0]  # C in C28311T
            alt_letter = mut[-1]  # T in C28311T
        except Exception:
            continue

        # get most recent non-zero proportion
        recent_frac = 0.0
        for month in sorted(proportions.keys(), reverse=True):
            val = proportions[month]
            if isinstance(val, dict):
                frac = val.get("proportion", 0.0)
            else:
                frac = val
            if frac > 0:
                recent_frac = frac
                break

        # dominant letter = whichever is more common
        if recent_frac > threshold:
            dominant[pos] = alt_letter  # mutation is dominant
        else:
            dominant[pos] = ref_letter  # reference is dominant

    return dominant


def build_primer_heatmap_data(time_series, results, dominant_letters, threshold=0.5,
                              min_coverage=1000):
    """
    Build heatmap data grouped by primer/probe piece, judging EACH MONTH on its own.

    For every position in the primer and every month, the circulating letter is the
    mutation if its share that month is above `threshold`, otherwise the reference letter.
    A primer letter that differs from the circulating letter is a mismatch.

    Returns dict: {primer_name: {"piece_type", "months": {month: cell}}}
    cell status: 'clean' | 'match' | 'mismatch'
    cell text:   '—' | 'T ✓ · C 69%' (mutation below threshold) | 'C=C ✓' | 'T≠C 88%'
    proportion:  share of the virus that does NOT match the primer (mismatch colour)
    """
    heatmap_data = {}

    # mutations per genome position, parsed once
    muts_by_pos = {}
    for mut in time_series:
        try:
            mut_pos = int(re.search(r"\d+", mut).group())
        except Exception:
            continue
        muts_by_pos.setdefault(mut_pos, []).append(mut)

    all_months = sorted({m for proportions in time_series.values() for m in proportions})

    for r in results:
        if r["Start"] is None:
            continue
        name = r["Name"]
        primer_letters = r.get("PrimerLetters", {})
        heatmap_data[name] = {"piece_type": get_piece_type(name), "months": {}}

        for month in all_months:
            mismatch_count = 0
            worst_share = 0.0
            worst = None        # (text, pos, circulating letter)
            best_match = None   # (share of mutation, text, note)
            any_listed = False  # a detected mutation sits in this primer/probe
            any_reads = False   # ...and at least one of its positions had reads this month

            for pos, primer_letter in primer_letters.items():
                # shares of each mutated letter at this position this month
                shares = {}
                counts = {}
                coverage = 0
                ref_letter = None
                for mut in muts_by_pos.get(pos, []):
                    val = time_series[mut].get(month, {})
                    frac = val.get("proportion", 0.0) if isinstance(val, dict) else val
                    any_listed = True
                    if (isinstance(val, dict) and val.get("coverage", 0) > 0) or frac > 0:
                        any_reads = True
                    if frac > 0:
                        shares[mut[-1]] = shares.get(mut[-1], 0.0) + frac
                        if isinstance(val, dict):
                            counts[mut[-1]] = counts.get(mut[-1], 0) + val.get("count", 0)
                            coverage = max(coverage, val.get("coverage", 0))
                        ref_letter = mut[0]
                if not shares:
                    continue

                ref_share = max(0.0, 1.0 - sum(shares.values()))
                top_alt = max(shares, key=shares.get)
                top_frac = shares[top_alt]
                reads = (top_alt, counts.get(top_alt, 0), coverage, top_frac)
                circulating = top_alt if top_frac > threshold else ref_letter
                # share of the virus carrying a base the oligo's letter stands for
                primer_share = sum(
                    frac for base, frac in shares.items()
                    if oligo_letter_matches(primer_letter, base)
                )
                if oligo_letter_matches(primer_letter, ref_letter):
                    primer_share += ref_share

                if not oligo_letter_matches(primer_letter, circulating):
                    mismatch_count += 1
                    share = 1.0 - primer_share
                    if share > worst_share or worst is None:
                        worst_share = share
                        worst = (f"{primer_letter}≠{circulating} {share:.0%}", pos, circulating, reads)
                else:
                    if circulating != ref_letter:
                        # primer already carries the mutation (e.g. redesigned primer)
                        text, note = f"{primer_letter}={circulating} ✓", ""
                    else:
                        # mutation present, but below the threshold
                        # (under 1% it is noise in the cell label; the hover still shows it)
                        pct = f"{top_frac:.0%}" if top_frac >= 0.01 else f"{top_frac:.1%}"
                        text = (
                            f"{primer_letter} ✓ · {top_alt} {pct}"
                            if top_frac >= 0.01 else f"{primer_letter} ✓"
                        )
                        note = f"{pos}: {top_alt} at {pct}, below the {threshold:.0%} threshold"
                    if best_match is None or top_frac > best_match[0]:
                        best_match = (top_frac, text, note, reads)

            if worst is not None:
                heatmap_data[name]["months"][month] = {
                    "status": "mismatch",
                    "text": worst[0],
                    "proportion": worst_share,
                    "pos": worst[1],
                    "alt": worst[2],
                    "mismatch_count": mismatch_count,
                    "reads": worst[3],
                    "low_cov": 0 < worst[3][2] < min_coverage,
                }
            elif best_match is not None:
                heatmap_data[name]["months"][month] = {
                    "status": "match",
                    "text": best_match[1],
                    "proportion": 0.0,
                    "note": best_match[2],
                    "reads": best_match[3],
                    "low_cov": 0 < best_match[3][2] < min_coverage,
                }
            elif any_listed and not any_reads:
                heatmap_data[name]["months"][month] = {
                    "status": "nodata",
                    "text": "no reads",
                    "proportion": 0.0,
                }
            else:
                heatmap_data[name]["months"][month] = {
                    "status": "clean",
                    "text": "—",
                    "proportion": 0.0,
                }

    return heatmap_data

# ── Heatmap ────────────────────────────────────────────────────────────────────
def build_html_heatmap(heatmap_data):
    """
    Build HTML heatmap — rows = primer/probe pieces, columns = months.
    Color encodes mismatch severity. Green = primer matches virus. White = no mutation.
    """
    if not heatmap_data:
        return "<p>No data available.</p>"

    # collect all months that have any data
    all_months = set()
    for name, info in heatmap_data.items():
        for month, cell in info["months"].items():
            if cell["status"] != "clean":
                all_months.add(month)
    all_months = sorted(all_months)

    if not all_months:
        return "<p>No mutations found in primer-probe regions.</p>"

    def mismatch_color(proportion):
        if proportion < 0.1:
            return "background:#fff8f0;color:#bf6000;"
        elif proportion < 0.5:
            return "background:#fac775;color:#412402;"
        elif proportion < 0.8:
            return "background:#d85a30;color:#ffffff;"
        else:
            return "background:#a32d2d;color:#ffffff;"

    def piece_badge(piece_type):
        if piece_type == "probe":
            return '<span style="background:#faeeda;color:#854f0b;font-size:11px;padding:2px 7px;border-radius:4px;font-weight:500;">probe</span>'
        elif piece_type == "forward":
            return '<span style="background:#e6f1fb;color:#185fa5;font-size:11px;padding:2px 7px;border-radius:4px;font-weight:500;">forward</span>'
        elif piece_type == "reverse":
            return '<span style="background:#e1f5ee;color:#0f6e56;font-size:11px;padding:2px 7px;border-radius:4px;font-weight:500;">reverse</span>'
        return ""

    html = """
<style>
.pp-table{border-collapse:collapse;font-size:15px;font-family:sans-serif;width:100%;}
.pp-table th{text-align:center;padding:10px 14px;color:#666;font-weight:400;border-bottom:1px solid #e5e5e5;white-space:nowrap;font-size:14px;}
.pp-table th.name-col{text-align:left;width:auto;}
.pp-table td{padding:3px 5px;border-bottom:1px solid #f0f0f0;}
.pp-table td.name-col{padding:4px 16px 4px 0;white-space:nowrap;}
.pp-cell{border-radius:4px;height:40px;display:flex;align-items:center;justify-content:center;font-size:13px;font-weight:500;min-width:80px;cursor:default;position:relative;}
.pp-cell .tooltip{display:none;position:absolute;top:calc(100% + 8px);left:50%;transform:translateX(-50%);background:#fff;border:1px solid #ddd;border-radius:6px;padding:10px 14px;min-width:180px;z-index:100;box-shadow:0 4px 12px rgba(0,0,0,0.1);text-align:left;pointer-events:none;}
.pp-cell .tooltip.tip-up{top:auto;bottom:calc(100% + 8px);}
.pp-table td:nth-last-child(-n+2) .pp-cell .tooltip{left:auto;right:0;transform:none;}
.pp-cell:hover .tooltip{display:block;}
.pp-cell .tooltip{font-style:normal;}
.pp-cell .tt-title{font-size:12px;font-weight:500;color:#333;margin-bottom:4px;}
.pp-cell .tt-row{font-size:12px;color:#555;margin-bottom:2px;}
.pp-legend{display:flex;gap:16px;margin-bottom:12px;flex-wrap:wrap;align-items:center;}
.pp-legend-item{display:flex;align-items:center;gap:6px;font-size:12px;color:#666;}
</style>

<div class="pp-legend">
  <div class="pp-legend-item"><span style="background:#fff;border:0.5px solid #ddd;width:16px;height:16px;display:inline-block;border-radius:3px;"></span> No mutation (reads present)</div>
  <div class="pp-legend-item"><span style="background:#ececec;width:16px;height:16px;display:inline-block;border-radius:3px;"></span> No reads</div>
  <div class="pp-legend-item"><span style="background:#d4edda;width:16px;height:16px;display:inline-block;border-radius:3px;"></span> Primer matches virus &nbsp;<span style="color:#999;">(“T ✓ · C 69%” = mutation present but below the threshold)</span></div>
  <div class="pp-legend-item"><span style="width:48px;height:16px;display:inline-block;border-radius:3px;background:linear-gradient(to right,#fff8f0,#a32d2d);"></span> Mismatch (low → high %)</div>
  <div class="pp-legend-item"><span style="width:16px;height:16px;display:inline-block;border-radius:3px;outline:2px dashed #8a8a8a;outline-offset:-3px;"></span> Few reads (below minimum coverage)</div>
</div>

<div style="display:flex;gap:16px;align-items:flex-start;">
<div style="flex:1;overflow-x:auto;">
<table class="pp-table">
<thead><tr><th class="name-col">Primer/Probe</th>
"""

    for m in all_months:
        html += f"<th>{m}</th>"
    html += "</tr></thead><tbody>"

    # count visible rows to decide tooltip direction
    visible_names = [
        nm for nm, inf in heatmap_data.items()
        if not all(c["status"] == "clean" for c in inf["months"].values())
    ]
    total_visible = len(visible_names)

    row_idx = -1
    for name, info in heatmap_data.items():
        piece_type = info["piece_type"]
        months = info["months"]

        # skip rows where all cells are clean
        if all(cell["status"] == "clean" for cell in months.values()):
            continue

        row_idx += 1
        # bottom half rows: tooltip appears ABOVE to stay in view
        flip_up = row_idx >= total_visible / 2
        tip_class = "tooltip tip-up" if flip_up else "tooltip tip-down"

        html += f'<tr><td class="name-col">{piece_badge(piece_type)} <span style="color:#333;margin-left:6px;">{name}</span></td>'

        for month in all_months:
            cell = months.get(month, {"status": "clean", "text": "—", "proportion": 0.0})
            status = cell["status"]
            text = cell["text"]
            proportion = cell["proportion"]
            reads_line = ""
            if cell.get("reads") and cell["reads"][2]:
                r_alt, r_count, r_cov, r_frac = cell["reads"]
                reads_line = (
                    f'<div class="tt-row" style="color:#333;">{r_alt} in {r_count:,} of '
                    f'{r_cov:,} reads ({r_frac:.1%})</div>'
                )
                if cell.get("low_cov"):
                    reads_line += (
                        '<div class="tt-row" style="color:#854f0b;font-size:11px;">'
                        '⚠ fewer reads than the minimum coverage setting</div>'
                    )

            if status == "clean":
                style = "background:#ffffff;color:#999;border:0.5px solid #eee;"
                tooltip_html = f'<div class="{tip_class}"><div class="tt-title">{name}</div><div class="tt-row">{month}: reads present, no mutation found</div></div>'
            elif status == "nodata":
                style = "background:#ececec;color:#888;font-style:italic;"
                tooltip_html = f'<div class="{tip_class}"><div class="tt-title">{name}</div><div class="tt-row">{month}: no reads at these positions</div><div class="tt-row" style="color:#888;font-size:11px;">No sample that month, or the sequencing amplicon dropped out. Nothing can be said.</div></div>'
            elif status == "match":
                style = "background:#d4edda;color:#155724;"
                note_line = (
                    f'<div class="tt-row" style="color:#333;">{cell["note"]}</div>'
                    if cell.get("note") else ""
                )
                tooltip_html = f'<div class="{tip_class}"><div class="tt-title">{name}</div><div class="tt-row">{month}: {text}</div>{note_line}{reads_line}<div class="tt-row" style="color:#888;font-size:11px;">Primer matches circulating virus</div></div>'
            else:
                style = mismatch_color(proportion)
                pos_line = ""
                if cell.get("pos") and cell.get("alt"):
                    ref_at_pos = text.split("≠")[0] if "≠" in text else ""
                    pos_line = f'<div class="tt-row" style="color:#333;font-weight:500;">{cell["pos"]}: {ref_at_pos}→{cell["alt"]}</div>'
                extra = ""
                mc = cell.get("mismatch_count", 0)
                if mc > 1:
                    extra = f'<div class="tt-row" style="color:#a32d2d;font-size:11px;">+{mc - 1} more mismatch(es) in this primer</div>'
                tooltip_html = f'<div class="{tip_class}"><div class="tt-title">{name}</div><div class="tt-row">{month}: {text}</div>{pos_line}{reads_line}{extra}<div class="tt-row" style="color:#888;font-size:11px;">Primer mismatches circulating virus</div></div>'

            if cell.get("low_cov"):
                style += "outline:2px dashed #8a8a8a;outline-offset:-3px;"
            html += f'<td><div class="pp-cell" style="{style}">{text}{tooltip_html}</div></td>'

        html += "</tr>"

    html += "</tbody></table></div>"

    # color scale bar
    html += """
<div style="display:flex;flex-direction:column;align-items:center;gap:4px;padding-top:44px;">
  <span style="font-size:11px;color:#888;">100%</span>
  <div style="width:14px;height:160px;border-radius:8px;background:linear-gradient(to bottom,#a32d2d,#d85a30,#fac775,#fff8f0,#ffffff);border:0.5px solid #ddd;"></div>
  <span style="font-size:11px;color:#888;">0%</span>
  <span style="font-size:10px;color:#aaa;text-align:center;margin-top:4px;max-width:44px;">mismatch %</span>
</div>
</div>"""

    return html

def build_summary_html(
    position_data,
    found,
    time_series,
    dominant_letters,
    three_prime_n=5,
    min_coverage=1000,
    mismatch_threshold=0.5,
    watch_threshold=0.2,
):
    """
    Build custom HTML summary table with sparkline trend charts on hover.
    One row per primer/probe piece.
    """

    # ── build primer summary data ─────────────────────────────────────────────
    primer_summary = {}
    for r in found:
        if r["Start"] is None:
            continue
        name = r["Name"]
        piece_type = get_piece_type(name)
        primer_letters = r.get("PrimerLetters", {})
        strand = r["Strand"]
        start = r["Start"]
        end = r["End"]

        gc_content = calculate_gc_content("".join(primer_letters.values()))

        primer_summary[name] = {
            "piece_type": piece_type,
            "worst_mutation": None,
            "worst_proportion": 0.0,
            "worst_coverage": 0,
            "primer_match": True,
            "mismatch_positions": [],
            "mismatch_index": None,
            "primer_length": end - start + 1,
            "monthly_proportions": {},
            "three_prime_positions": get_3prime_positions(start, end, strand, n_bases=three_prime_n),
            "three_prime_mismatch": False,
            "gc_content": gc_content,
        }

        # check primer vs dominant circulating letter
        for pos, primer_letter in primer_letters.items():
            dominant = dominant_letters.get(pos)
            if dominant and not oligo_letter_matches(primer_letter, dominant):
                primer_summary[name]["primer_match"] = False
                primer_summary[name]["mismatch_positions"].append(
                    f"{pos}({primer_letter}→{dominant})"
                )
                if primer_summary[name]["mismatch_index"] is None:
                    idx, length = get_mismatch_position_index(pos, start, end, strand)
                    primer_summary[name]["mismatch_index"] = idx
                if pos in primer_summary[name]["three_prime_positions"]:
                    primer_summary[name]["three_prime_mismatch"] = True


    # update with mutation data — scan time_series for mutations in each primer region
    for r in found:
        if r["Start"] is None:
            continue
        name = r["Name"]
        piece_type = get_piece_type(name)
        primer_letters = r.get("PrimerLetters", {})
        strand = r["Strand"]
        start = r["Start"]
        end = r["End"]
        primer_summary[name]["three_prime_positions"] = get_3prime_positions(
            start, end, strand, n_bases=three_prime_n
        )

        for mut, proportions in time_series.items():
            try:
                pos = int(re.search(r'\d+', mut).group())
            except Exception:
                continue

            if not (start <= pos <= end):
                continue

            # find most recent non-zero proportion
            for month in sorted(proportions.keys(), reverse=True):
                val = proportions[month]
                frac = val.get("proportion", 0.0) if isinstance(val, dict) else val
                if frac > 0:
                    if frac > primer_summary[name]["worst_proportion"]:
                        primer_summary[name]["worst_proportion"] = frac
                        primer_summary[name]["worst_mutation"] = mut
                        cov = val.get("coverage", 0) if isinstance(val, dict) else 0
                        primer_summary[name]["worst_coverage"] = cov
                    break

    # build monthly proportions for sparkline — use worst mutation time series
    for name, summary in primer_summary.items():
        worst_mut = summary["worst_mutation"]
        if worst_mut and worst_mut in time_series:
            for month, data in time_series[worst_mut].items():
                frac = data["proportion"] if isinstance(data, dict) else data
                if frac > 0:
                    primer_summary[name]["monthly_proportions"][month] = frac

    # ── status per piece + verdict per assay ──────────────────────────────────
    assay_verdicts = {}
    for name, summary in primer_summary.items():
        status, reason = classify_piece(
            summary, mismatch_threshold, watch_threshold, min_coverage, three_prime_n
        )
        summary["status"] = status
        summary["reason"] = reason
        assay = get_assay_name(name)
        summary["assay"] = assay
        v = assay_verdicts.setdefault(assay, {"status": "OK", "reason": "", "pieces": []})
        v["pieces"].append(name)
        # keep the first piece with the worst status as the assay's reason
        if not v["reason"] or STATUS_RANK[status] > STATUS_RANK[v["status"]]:
            v["status"] = status
            v["reason"] = f"{name}: {reason}"
    for v in assay_verdicts.values():
        if v["status"] == "OK":
            v["reason"] = "All pieces match the circulating virus"

    # show assay header rows only when grouping actually groups something
    grouped = any(len(v["pieces"]) > 1 for v in assay_verdicts.values())

    def status_pill(status):
        bg, fg = STATUS_STYLE[status]
        return (
            f'<span style="background:{bg};color:{fg};font-size:12px;padding:2px 8px;'
            f'border-radius:10px;font-weight:500;white-space:nowrap;">{status}</span>'
        )

    # ── helper functions ───────────────────────────────────────────────────────

    def piece_badge(piece_type):
        if piece_type == "probe":
            return '<span style="background:#faeeda;color:#854f0b;font-size:11px;padding:2px 7px;border-radius:4px;font-weight:500;">probe</span>'
        elif piece_type == "forward":
            return '<span style="background:#e6f1fb;color:#185fa5;font-size:11px;padding:2px 7px;border-radius:4px;font-weight:500;">forward</span>'
        elif piece_type == "reverse":
            return '<span style="background:#e1f5ee;color:#0f6e56;font-size:11px;padding:2px 7px;border-radius:4px;font-weight:500;">reverse</span>'
        return ""

    def build_sparkline(monthly_proportions, width=60, height=24):
        """Build a small inline SVG sparkline."""
        if not monthly_proportions:
            return '<svg width="60" height="24" viewBox="0 0 60 24"><line x1="5" y1="12" x2="55" y2="12" stroke="#ddd" stroke-width="1" stroke-dasharray="3,3"/></svg>'

        months = sorted(monthly_proportions.keys())
        values = [monthly_proportions[m] for m in months]
        n = len(values)

        if n == 1:
            y = height - values[0] * height
            return f'<svg width="{width}" height="{height}" viewBox="0 0 {width} {height}"><circle cx="{width//2}" cy="{y:.1f}" r="3" fill="#a32d2d"/></svg>'

        # scale x and y
        xs = [5 + (i / (n - 1)) * (width - 10) for i in range(n)]
        ys = [height - 4 - v * (height - 8) for v in values]

        points = " ".join(f"{x:.1f},{y:.1f}" for x, y in zip(xs, ys))
        last_x, last_y = xs[-1], ys[-1]

        # color based on last value
        color = "#a32d2d" if values[-1] > mismatch_threshold else "#d85a30" if values[-1] > watch_threshold else "#639922"

        return f'''<svg width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<polyline points="{points}" fill="none" stroke="{color}" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/>
<circle cx="{last_x:.1f}" cy="{last_y:.1f}" r="2.5" fill="{color}"/>
</svg>'''

    def build_popover(name, monthly_proportions):
        """Build hover popover with full trend chart."""
        if not monthly_proportions:
            return ""

        months = sorted(monthly_proportions.keys())
        values = [monthly_proportions[m] for m in months]
        n = len(values)

        w = 200
        pad_top = 16
        pad_bottom = 12
        pad_x = 12
        chart_h = 80

        if n == 1:
            xs = [pad_x, w - pad_x]
            y = pad_top + (1 - values[0]) * (chart_h - pad_top - pad_bottom)
            ys = [y, y]
        else:
            xs = [pad_x + (i / (n - 1)) * (w - 2 * pad_x) for i in range(n)]
            ys = [pad_top + (1 - v) * (chart_h - pad_top - pad_bottom) for v in values]

        points = " ".join(f"{x:.1f},{y:.1f}" for x, y in zip(xs, ys))
        color = "#a32d2d" if values[-1] > mismatch_threshold else "#d85a30" if values[-1] > watch_threshold else "#639922"

        dots = "".join(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{color}"/>'
            for x, y in zip(xs, ys)
        )

        mid_y = (pad_top + chart_h - pad_bottom) / 2

        labels = "".join(
            f'<text x="{x:.1f}" y="{chart_h + 12}" text-anchor="middle" font-size="9" fill="#999">{m[5:]}</text>'
            f'<text x="{x:.1f}" y="{chart_h + 22}" text-anchor="middle" font-size="9" fill="#666">{v:.0%}</text>'
            for x, m, v in zip(xs, months, values)
        )

        total_h = chart_h + 28

        return f'''<div class="sparkpop">
    <p style="font-size:11px;font-weight:500;color:#333;margin:0 0 6px;">{name} — trend</p>
    <svg width="{w}" height="{total_h}" viewBox="0 0 {w} {total_h}">
      <line x1="0" y1="{pad_top}" x2="{w}" y2="{pad_top}" stroke="#eee" stroke-width="0.5"/>
      <line x1="0" y1="{mid_y:.1f}" x2="{w}" y2="{mid_y:.1f}" stroke="#eee" stroke-width="0.5" stroke-dasharray="3,3"/>
      <line x1="0" y1="{chart_h - pad_bottom}" x2="{w}" y2="{chart_h - pad_bottom}" stroke="#eee" stroke-width="0.5"/>
      <text x="2" y="{pad_top + 3}" font-size="8" fill="#bbb">100%</text>
      <text x="2" y="{mid_y + 3:.1f}" font-size="8" fill="#bbb">50%</text>
      <text x="2" y="{chart_h - pad_bottom + 3}" font-size="8" fill="#bbb">0%</text>
      <polyline points="{points}" fill="none" stroke="{color}" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/>
      {dots}
      {labels}
    </svg>
    </div>'''


    def build_position_bar(summary, name):
        """Build mini position bar showing mismatch location within primer.
        Uses hardcoded colors (not CSS vars) because this renders inside a
        components.html iframe where Streamlit theme vars are unavailable."""
        length = summary.get("primer_length", 20)
        index = summary.get("mismatch_index")
        mismatch_positions = summary.get("mismatch_positions", [])
        # 3' zone = last `three_prime_n` bases, drawn as a share of the bar
        three_prime_end_pct = min(100, round(100 * three_prime_n / max(length, 1)))

        if index is None:
            dot_color = "#3b6d11"
            dot_left = 50
            zone_html = ""
            label = "\u2713"  # checkmark
            label_color = "#3b6d11"
            tooltip_text = "No mutations detected"
            tooltip_detail = ""
        else:
            dot_left = int((index / length) * 100)
            pct = index / length
            if summary.get("piece_type") == "probe":
                # for a probe, any mismatch weakens the signal regardless of position
                dot_color = "#a32d2d"
                pos_desc = "probe \u2014 any mismatch affects the signal"
                zone_html = ""
            elif summary.get("three_prime_mismatch"):
                dot_color = "#a32d2d"
                pos_desc = (
                    "in last " + str(three_prime_n)
                    + " bases (3\u2032 end) \u2014 severe impact \u26a0\ufe0f"
                )
                zone_html = (
                        '<div style="position:absolute;right:0;top:0;width:'
                        + str(three_prime_end_pct)
                        + '%;height:100%;background:#f7c1c1;border-radius:0 5px 5px 0;"></div>'
                )
            elif pct < 0.25:
                dot_color = "#ba7517"
                pos_desc = "near 5\u2032 end \u2014 minor impact"
                zone_html = ""
            else:
                dot_color = "#d85a30"
                pos_desc = "middle of primer \u2014 moderate impact"
                zone_html = ""
            label = str(index) + "/" + str(length)
            label_color = "#555"
            tooltip_text = ", ".join(mismatch_positions)
            tooltip_detail = "Position " + str(index) + "/" + str(length) + " \u2014 " + pos_desc

        uid = "pb_" + str(abs(hash(name + str(index))))

        dot = (
            '<div style="position:absolute;left:' + str(dot_left)
            + '%;top:50%;transform:translate(-50%,-50%);width:11px;height:11px;background:'
            + dot_color + ';border-radius:50%;border:2px solid #fff;box-shadow:0 0 0 1px '
            + dot_color + ';"></div>'
        )

        parts = [
            '<div style="position:relative;display:inline-block;"',
            ' onmouseenter="document.getElementById(\'', uid, '\').style.display=\'block\'"',
            ' onmouseleave="document.getElementById(\'', uid, '\').style.display=\'none\'">',
            '<div style="display:flex;align-items:center;gap:6px;cursor:default;">',
            '<div style="position:relative;width:72px;height:10px;background:#eeeeee;border-radius:5px;border:0.5px solid #ccc;">',
            zone_html, dot,
            '</div>',
            '<span style="font-size:11px;color:', label_color, ';">', label, '</span>',
            '</div>',
            '<div id="', uid, '" style="display:none;position:absolute;top:calc(100% + 6px);left:0;background:#ffffff;border:1px solid #ccc;border-radius:8px;padding:12px 14px;min-width:200px;z-index:9999;box-shadow:0 6px 20px rgba(0,0,0,0.15);white-space:nowrap;">',
            '<p style="font-size:11px;font-weight:500;color:#333;margin:0 0 8px;">', tooltip_text, '</p>',
            '<div style="position:relative;width:100%;height:10px;background:#eeeeee;border-radius:5px;border:0.5px solid #ccc;margin-bottom:4px;">',
            zone_html, dot,
            '</div>',
            '<div style="display:flex;justify-content:space-between;font-size:10px;color:#999;margin-bottom:8px;"><span>5\u2032</span><span>3\u2032</span></div>',
            '<p style="font-size:11px;color:#666;margin:0;">', tooltip_detail, '</p>',
            '</div>',
            '</div>',
        ]
        return "".join(parts)

    # ── build HTML ─────────────────────────────────────────────────────────────

    html = """
<style>
.sum-table{border-collapse:collapse;font-size:15px;font-family:sans-serif;width:100%;}
.sum-table th{text-align:left;padding:12px 14px 12px 0;color:#666;font-weight:400;border-bottom:1px solid #e5e5e5;white-space:nowrap;font-size:14px;}
.sum-table td{padding:12px 14px 12px 0;border-bottom:1px solid #f0f0f0;vertical-align:middle;}
.sum-table td.name-cell{white-space:nowrap;}
.sum-table tr.grp td{background:#fafafa;padding:10px 12px;border-bottom:1px solid #e5e5e5;}
.reason{font-size:11px;color:#777;margin-top:4px;min-width:140px;max-width:220px;white-space:normal;}
.sum-table .sparkpop{left:auto;right:0;transform:none;}
.sum-table tbody tr:nth-last-child(-n+3) .sparkpop{top:auto;bottom:calc(100% + 8px);}
.sum-table tbody tr:nth-last-child(-n+3) div[id^="pb_"]{top:auto !important;bottom:calc(100% + 6px) !important;}
.spark-wrap{position:relative;display:inline-block;cursor:default;}
.sparkpop{display:none;position:absolute;top:calc(100% + 8px);left:50%;transform:translateX(-50%);background:#fff;border:1px solid #ddd;border-radius:8px;padding:10px 12px;z-index:100;box-shadow:0 4px 12px rgba(0,0,0,0.1);pointer-events:none;white-space:nowrap;}
.spark-wrap:hover .sparkpop{display:block;}
</style>
<table class="sum-table">
<thead>
<tr>
  <th>Primer/Probe</th>
  <th>Status</th>
  <th>Worst mutation</th>
  <th>Recent %</th>
  <th>Coverage</th>
  <th>GC%</th>
  <th>Position</th>
  <th>Trend</th>
</tr>
</thead>
<tbody>
"""

    current_assay = None
    for name, summary in primer_summary.items():
        if grouped and summary["assay"] != current_assay:
            current_assay = summary["assay"]
            v = assay_verdicts[current_assay]
            html += (
                "<tr class='grp'><td colspan='8'>"
                f"<span style='font-weight:600;color:#333;margin-right:10px;'>{current_assay}</span>"
                f"{status_pill(v['status'])}"
                f"<span style='font-size:12px;color:#666;margin-left:10px;'>{v['reason']}</span>"
                "</td></tr>"
            )

        worst_proportion = summary["worst_proportion"]
        worst_mutation = summary["worst_mutation"]
        monthly = summary["monthly_proportions"]

        # coverage
        cov = summary["worst_coverage"]
        if cov == 0:
            cov_display = '<span style="color:#999;">N/A</span>'
        elif cov < min_coverage:
            cov_display = f'<span style="color:#854f0b;">⚠️ {cov:,}</span>'
        else:
            cov_display = f'{cov:,}'

        # sparkline + popover
        sparkline = build_sparkline(monthly)
        popover = build_popover(name, monthly)

        if monthly:
            trend_cell = f'<div class="spark-wrap">{sparkline}{popover}</div>'
        else:
            trend_cell = '<span style="color:#ccc;">—</span>'

        proportion_display = "—" if worst_proportion == 0 else f"{worst_proportion:.1%}"

        gc = summary.get("gc_content", 0)
        gc_pct = f"{gc:.0%}"
        # color hint: 40-60% ideal (green), 30-40/60-70 acceptable (amber), else red
        if 0.40 <= gc <= 0.60:
            gc_color = "#3b6d11"
        elif 0.30 <= gc < 0.40 or 0.60 < gc <= 0.70:
            gc_color = "#ba7517"
        else:
            gc_color = "#a32d2d"
        gc_display = f'<span style="color:{gc_color};">{gc_pct}</span>'

        html += (
            "<tr>"
            f"<td class='name-cell'>{piece_badge(summary['piece_type'])} <span style='margin-left:6px;color:#333;'>{name}</span></td>"
            f"<td>{status_pill(summary['status'])}<div class='reason'>{summary['reason']}</div></td>"
            f"<td style='color:#333;'>{worst_mutation or 'none'}</td>"
            f"<td style='color:#333;'>{proportion_display}</td>"
            f"<td style='color:#333;'>{cov_display}</td>"
            f"<td>{gc_display}</td>"
            f"<td>{build_position_bar(summary, name)}</td>"
            f"<td>{trend_cell}</td>"
            "</tr>"
        )

    html += "</tbody></table>"
    return html, assay_verdicts



# ── Main app function ──────────────────────────────────────────────────────────

def app():

    st.title("🧬 Primer & Probe Checker")
    st.markdown(
        """
        Upload primer/probe sequences.
        The app checks whether binding sites have mutations in Swiss wastewater data.
        """
    )
    st.divider()

    # ── Fetch locations ────────────────────────────────────────────────────────
    locations, loc_error = fetch_locations_list()
    if loc_error or not locations:
        st.error(f"Could not load locations from LAPIS: {loc_error}")
        locations = []

    # ── Filters — inline on page ───────────────────────────────────────────────
    col1, col2, col3 = st.columns([2, 1, 1])

    with col1:
        selected_location = st.selectbox(
            "Wastewater site",
            options=["All sites"] + locations,
            index=0,
            key="ppc_location",
            help="Select a wastewater treatment plant or all sites combined"
        )

    # the default range ends at the latest sample on the server, not at today
    first_sample, last_sample = fetch_sampling_date_range()
    range_end = last_sample or date.today()

    with col2:
        date_from = st.date_input(
            "From",
            value=range_end - timedelta(days=210),
            key="ppc_date_from",
        )

    with col3:
        date_to = st.date_input(
            "To",
            value=range_end,
            key="ppc_date_to",
        )

    if first_sample and last_sample:
        st.caption(
            f"Data available from {first_sample.day} {first_sample:%b %Y} "
            f"to {last_sample.day} {last_sample:%b %Y}"
        )

    # location filter — None means all sites
    location_filter = None if selected_location == "All sites" else selected_location

    st.divider()

    # ── Load reference ─────────────────────────────────────────────────────────
    reference, ref_error = load_reference()
    if ref_error:
        st.error(ref_error)
        return
    st.caption("Reference: NC_045512.2 (Wuhan, 29,903 bp) — loaded automatically")

    # ── Primer/probe FASTA ─────────────────────────────────────────────
    st.subheader("Upload primer/probe FASTA")

    # Check URL query params for demo auto-load
    # ?demo=cdc  → load bundled CDC N1/N2 example
    # ?fasta=... → load FASTA content passed directly in the URL
    query_params = st.query_params
    demo_content = None

    if query_params.get("fasta"):
        demo_content = query_params["fasta"]
    elif query_params.get("demo") == "cdc":
        demo_path = os.path.join(
            os.path.dirname(__file__), "..", "data", "cdc_n1_n2.fasta"
        )
        if os.path.exists(demo_path):
            with open(demo_path) as f:
                demo_content = f.read()

    # --- FASTA source state (survives reruns, e.g. when the city filter changes) ---
    if "ppc_source" not in st.session_state:
        st.session_state.ppc_source = None  # "example" | "upload" | None
    if "ppc_uploader_counter" not in st.session_state:
        st.session_state.ppc_uploader_counter = 0

    def _read_cdc_example():
        p = os.path.join(os.path.dirname(__file__), "..", "data", "cdc_n1_n2.fasta")
        if os.path.exists(p):
            with open(p) as f:
                return f.read()
        return None

    primer_file = st.file_uploader(
        "Primer/probe FASTA",
        type=["fasta", "fa"],
        help="e.g. CDC N1/N2 diagnostic primers, or ARTIC amplicon primers",
        key=f"ppc_fasta_upload_{st.session_state.ppc_uploader_counter}",
    )

    # A fresh upload takes over from any active example.
    if primer_file is not None:
        st.session_state.ppc_source = "upload"

    # "Try an example" — load bundled CDC N1/N2 and clear any stale upload.
    load_example = st.button("Try an example (CDC N1/N2)")
    if load_example:
        st.session_state.ppc_source = "example"
        st.session_state.ppc_uploader_counter += 1  # recreate the uploader empty
        st.rerun()

    # Decide the source of the FASTA content.
    if demo_content is not None:  # ?demo=cdc / ?fasta=... (URL)
        raw_content = demo_content
    elif st.session_state.ppc_source == "example":
        raw_content = _read_cdc_example()
    elif st.session_state.ppc_source == "upload" and primer_file is not None:
        raw_content = primer_file.read().decode("utf-8")
    else:
        st.info("👆 Upload a primer/probe FASTA file, or click **Try an example** above.")
        return

    if raw_content is None:
        st.error("Could not load the CDC N1/N2 example file.")
        return

    # ── Parse primers ──────────────────────────────────────────────────────────
    sequences = {}
    for record in SeqIO.parse(io.StringIO(raw_content), "fasta"):
        sequences[record.id] = str(record.seq).upper()

    if not sequences:
        st.error("No sequences found in the primer FASTA file. Please check the format.")
        return

    with st.expander(f"Show parsed sequences ({len(sequences)} found)"):
        for name, seq in sequences.items():
            clean = name.split("::")[0]
            st.text(f"{clean} — {len(seq)} bp — {get_piece_type(name)}")

    # ── Find positions on reference ────────────────────────────────────────────
    results = []
    for name, seq in sequences.items():
        clean_name = name.split("::")[0]
        positions = extract_positions_from_header(name, seq, reference)
        if positions:
            start, end, strand = positions
            method = "from header"
        else:
            found_pos = search_reference(seq, reference)
            if found_pos:
                start, end, strand = found_pos
                method = "string search"
            else:
                # not an exact copy: the place with the fewest differing bases
                aligned = align_primer_to_reference(seq, reference)
                if aligned and aligned[4] == 1:
                    start, end, strand, identity, _ = aligned
                    method = f"closest fit ({identity:.0%} identity)"
                else:
                    if aligned:
                        not_placed = f"fits {aligned[4]} places equally well, not placed"
                    else:
                        not_placed = "not found: no place where at least 80% of the bases match"
                    results.append({
                        "Name": clean_name, "Start": None, "End": None,
                        "Strand": None, "Method": not_placed,
                        "PrimerLetters": {},  # ← empty dict, no position found
                    })
                    continue

        results.append({
            "Name": clean_name, "Start": start, "End": end,
            "Strand": strand, "Method": method,
            "PrimerLetters": get_primer_letters(seq, start, strand),
        })

    not_found = [r for r in results if r["Start"] is None]
    found = [r for r in results if r["Start"] is not None]

    if found:
        with st.expander(f"Positions found ({len(found)} sequences)"):
            for r in found:
                st.text(f"{r['Name']} — {r['Start']}–{r['End']} ({r['Strand']}) — {r['Method']}")

    if not_found:
        with st.expander(f"⚠️ Not placed on the reference ({len(not_found)} sequences)"):
            for r in not_found:
                st.text(f"{r['Name']} — {r['Method']}")

    if not found:
        st.error("No sequences could be mapped to the reference genome.")
        return

    roles = assign_roles(found)
    upload_kind, upload_text = describe_upload(roles)
    st.markdown(upload_text)

    # ── Collect positions ──────────────────────────────────────────────────────
    all_positions = set()
    for r in found:
        all_positions.update(range(r["Start"], r["End"] + 1))

    positions_tuple = tuple(sorted(all_positions))
    date_from_str = date_from.strftime("%Y-%m-%d")
    date_to_str = date_to.strftime("%Y-%m-%d")

    # ── Assessment settings (on the page, pinned while scrolling) ─────────────
    st.markdown(
        """<style>
        /* pin the settings bar: sticky goes on Streamlit's wrapper around the container */
        div[data-testid="stLayoutWrapper"]:has(> .st-key-ppc_settings) {
            position: sticky; top: 3.75rem; z-index: 990;
        }
        .st-key-ppc_settings {
            background: #ffffff; padding: 0.5rem 0.75rem 0.25rem;
            border: 1px solid #e6e6e6; border-radius: 0.5rem;
            box-shadow: 0 2px 6px rgba(0,0,0,0.08);
        }
        /* the choice of what is drawn under the letters: set apart on the left */
        .st-key-ppc_view {
            border-right: 1px solid #e6e6e6; padding-right: 0.75rem; height: 100%;
        }
        .st-key-ppc_view label p { font-size: 0.95rem; }
        </style>""",
        unsafe_allow_html=True,
    )
    def reset_settings():
        for key, value in SETTING_DEFAULTS.items():
            st.session_state[key] = value

    # the starting values live in the session state alone, so the reset button can set them
    for key, value in SETTING_DEFAULTS.items():
        st.session_state.setdefault(key, value)

    # the panel stays in view while scrolling; the month picker is added to it further
    # down, once the months with enough reads are known
    settings_panel = st.container(key="ppc_settings")
    with settings_panel:
        head, reset = st.columns([5, 1])
        with head:
            st.markdown(
                "**Settings** "
                "<span style='color:#888;font-size:0.85em;'>· changing one redraws the page "
                "from the data already loaded</span>",
                unsafe_allow_html=True,
            )
        with reset:
            st.button("Reset to defaults", on_click=reset_settings, key="ppc_reset_settings")
        # for a dPCR file, the choice of what is drawn under the letters stands on the
        # left under its own, larger title; the other settings fill the rest of the panel
        rows_under = ROWS_BY_MONTH
        settings_main = settings_panel
        if upload_kind == "dpcr":
            view_column, settings_main = st.columns([1.3, 4.5])
            with view_column, st.container(key="ppc_view"):
                st.markdown(
                    "<div style='font-size:1.1rem;font-weight:700;line-height:1.3;"
                    "margin-bottom:0.25rem;'>Under the letters, show</div>",
                    unsafe_allow_html=True,
                )
                rows_under = st.radio(
                    "Under the letters, show",
                    [ROWS_BY_MONTH, ROWS_SAME_READ],
                    key="ppc_rows_under",
                    label_visibility="collapsed",
                    captions=[
                        "the share of reads that differ at each base, month by month",
                        f"the {TOGETHER_ROWS} combinations found most often on single reads, in the month shown",
                    ],
                )
        with settings_main:
            s0, s1, s2, s3 = st.columns(4)
        with s0:
            detect_threshold = st.radio(
                "Show a pin from (% of reads)", [1, 2, 5, 10],
                horizontal=True, key="ppc_show_from",
                help="A position gets a pin when at least this share of the reads differs from "
                     "the primer or probe in the month shown. For a primer set: a mutation is "
                     "listed when its share over the chosen dates reaches this level.",
            ) / 100
        with s1:
            mismatch_threshold = st.number_input(
                "Red above (% of reads)", min_value=1, max_value=99, step=5,
                key="ppc_red_above",
                help="A pin is red when more than this share of the reads differs from the primer "
                     "or probe at that base, wherever on the piece the base lies. The heading "
                     "counts such a base as differing.",
            ) / 100
        with s2:
            min_coverage = st.number_input(
                "Minimum reads", min_value=1, step=100,
                key="ppc_min_coverage",
                help="A month with fewer reads cannot be picked as the month shown, "
                     "and a position with fewer reads gets a hollow pin.",
            )
        with s3:
            clinical_choice = st.radio(
                "Clinical sequences", [CLINICAL_OFF] + CLINICAL_REGIONS,
                horizontal=True, key="ppc_clinical",
                help="Adds a second row of pins, pointing down, for a dPCR file: what sequences "
                     "from patients show at the same bases in the month shown. They come from "
                     "the open CoV-Spectrum database, not from Swiss wastewater, and Switzerland "
                     "contributes almost none of them.",
            )
    three_prime_n = THREE_PRIME_ZONE
    watch_threshold = PRIMER_SET_WATCH

    # ── Step 1: find mutations at primer positions ─────────────────────────────
    with st.spinner("Finding mutations at primer-probe positions..."):
        # always asked at LOOKUP_FLOOR; the "Show a pin from" setting filters on the page
        pooled = fetch_primer_mutations(
            location_filter, positions_tuple, LOOKUP_FLOOR, date_from_str, date_to_str
        )

    if pooled is None:
        st.error("Could not query mutations from LAPIS. Please try again later.")
        return
    mutations_list = mutations_reaching(pooled, LOOKUP_FLOOR)
    if not mutations_list:
        st.success(
            f"✅ No mutations at primer-probe positions reach {LOOKUP_FLOOR:.1%} "
            "for the selected site and dates."
        )
        return

    # a primer set has no month to pick: there the setting filters on the pooled share,
    # as the lookup itself did before. A dPCR file keeps every listed mutation, and the
    # assay blocks filter on the share in the month shown.
    listed_from = LOOKUP_FLOOR if upload_kind == "dpcr" else max(detect_threshold, LOOKUP_FLOOR)
    kept = set(mutations_reaching(pooled, listed_from))
    if not kept:
        st.success(
            f"✅ No mutations at primer-probe positions reach {listed_from:.1%} "
            "for the selected site and dates."
        )
        return

    st.caption(
        f"Found {len(kept)} mutations at primer-probe positions "
        f"(share ≥ {listed_from:.1%}, pooled over the selected site and dates)"
    )

    # ── Step 2: fetch time series ──────────────────────────────────────────────
    with st.spinner("Fetching time series data..."):
        time_series = fetch_time_series(
            tuple(sorted(mutations_list)),
            location_filter,
            date_from_str,
            date_to_str
        )

    if not time_series:
        st.warning("No time series data available for the selected period.")
        return

    time_series = {name: series for name, series in time_series.items() if name in kept}
    if not time_series:
        st.warning("No time series data available for the selected period.")
        return

    # ── Process data ───────────────────────────────────────────────────────────
    position_data = process_time_series(time_series, found)
    dominant_letters = get_dominant_letters(
        time_series, reference, found, threshold=mismatch_threshold
    )

    if not position_data:
        st.success("✅ No mutations found in primer-probe regions for the selected period.")
        return

    # ── Heatmap ────────────────────────────────────────────────────────────────
    heatmap_data = build_primer_heatmap_data(
        time_series, found, dominant_letters, threshold=mismatch_threshold,
        min_coverage=min_coverage,
    )

    # ── dPCR assays, letter by letter ───────────────────────────────────────────
    assay_blocks_shown = False
    assay_links = []   # (assay, its listed mutations, its pinned positions), for the links below
    if upload_kind == "dpcr":
        assays = group_assays(found, roles)
        months_to_pick = months_with_enough_reads(time_series, min_coverage)
        if assays and months_to_pick:
            assay_blocks_shown = True
            st.subheader("Each assay, letter by letter")
            # the pins show one month; the user picks it, the latest is the default
            site_first, site_last = fetch_sampling_date_range(location_filter)
            last_day = min(site_last, date_to) if site_last else date_to
            if st.session_state.get("ppc_month_shown") not in months_to_pick:
                st.session_state.pop("ppc_month_shown", None)
            with settings_main:
                shown_month = st.radio(
                    "Month shown",
                    months_to_pick,
                    index=len(months_to_pick) - 1,
                    format_func=lambda m: month_option_label(m, site_first, last_day),
                    horizontal=True,
                    key="ppc_month_shown",
                    help=f"Months in the chosen dates with at least {min_coverage:,} reads. "
                         "The pins, the headings and the tables show this month.",
                )
            same_read = rows_under == ROWS_SAME_READ
            st.caption(
                f"{month_option_label(shown_month, site_first, last_day)} · {selected_location} · "
                f"one pin per position where at least {detect_threshold:.1%} of the reads differ "
                f"from the primer or probe"
            )
            st.markdown(
                assay_block_legend_html(detect_threshold, mismatch_threshold,
                                        three_prime_n, min_coverage,
                                        rows="read" if same_read else "month",
                                        clinical=clinical_choice != CLINICAL_OFF),
                unsafe_allow_html=True,
            )
            all_months = months_with_reads_until_last(time_series)
            clinical_month = None
            if clinical_choice != CLINICAL_OFF:
                clinical_month = fetch_clinical_month(
                    clinical_choice, *month_date_range(shown_month, date_to), LOOKUP_FLOOR
                )
            tree_assays = []
            for assay in assays:
                facts = assay_mutations(
                    assay, roles, time_series, shown_month, mismatch_threshold,
                    three_prime_n, min_coverage,
                )
                positions = merge_by_position(facts, mismatch_threshold, min_coverage)
                history = assay_history(
                    assay, roles, time_series, all_months, mismatch_threshold,
                    three_prime_n, min_coverage,
                )
                # asked for every assay: the picture draws it when chosen, the tree always uses it
                combinations = seen_together(
                    assay, [pin for pin in positions if pin["differ"] >= detect_threshold],
                    location_filter, shown_month, last_day, min_coverage,
                )
                together = combinations if same_read else None
                clinical = None
                if clinical_choice != CLINICAL_OFF:
                    clinical = clinical_for_assay(
                        assay, roles, shown_month, clinical_month,
                        detect_threshold, mismatch_threshold, three_prime_n,
                    )
                block_html, block_height = build_assay_block_html(
                    assay, positions, history, roles, reference, shown_month,
                    three_prime_n, detect_threshold, together, clinical,
                )
                components.html(block_html, height=block_height, scrolling=True)
                # the picture stays in view; the table behind it is folded away
                with st.expander(f"{assay['name']} · the mutations behind the pins"):
                    mutations_html, mutations_height = build_assay_table_html(
                        positions, facts, shown_month, detect_threshold
                    )
                    components.html(mutations_html, height=mutations_height, scrolling=True)
                pins_shown = [pin for pin in positions if pin["differ"] >= detect_threshold]
                piece_letters = {
                    position: letter for piece in assay["pieces"]
                    for position, letter in piece.get("PrimerLetters", {}).items()
                }
                tree_assays.append({
                    "name": assay["name"], "pins": pins_shown, "together": combinations,
                    "spec": tuple((pin["position"], pin["mutations"][0][0],
                                   piece_letters.get(pin["position"], pin["mutations"][0][0]))
                                  for pin in pins_shown),
                })
                assay_links.append((
                    assay["name"],
                    mutations_on_pieces(time_series, assay["pieces"]),
                    [pin["position"] for pin in positions if pin["differ"] >= detect_threshold],
                ))

            # the summary: the lineages as a tree, against every assay
            tree_rows = load_lineage_tree(tuple(entry["spec"] for entry in tree_assays))
            if tree_rows:
                clinical_title, lineage_counts = None, None
                if clinical_choice != CLINICAL_OFF:
                    lineage_counts = fetch_clinical_lineage_counts(
                        clinical_choice, *month_date_range(shown_month, date_to)
                    )
                    clinical_title = (f"Clinical sequences · {clinical_choice} · "
                                      f"{datetime.strptime(shown_month, '%Y-%m').strftime('%B %Y')}")
                for row in tree_rows:
                    row["cells"] = [
                        {"differences": differences,
                         "mutations": ", ".join(text for _, text in differences),
                         "reads": reads_with_pattern(
                             {position for position, _ in differences}, entry["pins"], entry["together"])}
                        for differences, entry in zip(row["differences"], tree_assays)
                    ]
                    row["clinical"] = None
                    if clinical_title:
                        row["clinical"] = (clinical_family_text(row["family"], lineage_counts)
                                           if lineage_counts is not None
                                           else "the clinical server could not be asked")
                st.subheader("Lineages against the assays")
                tree_html, tree_height = build_lineage_tree_html(
                    tree_rows, [entry["name"] for entry in tree_assays], shown_month, clinical_title
                )
                components.html(tree_html, height=tree_height, scrolling=True)

    # the heatmap and the summary repeat what the assay blocks show (shares per month,
    # status, reads, position); they stay for primer sets, which have no assay blocks
    if not assay_blocks_shown:
        st.subheader("Mutation prevalence over time")

        # Which requested months actually have data? (zero-coverage months are dropped)
        requested_months = [
            r["dateFrom"][:7]
            for r in build_monthly_ranges(
                datetime.strptime(date_from_str, "%Y-%m-%d"),
                datetime.strptime(date_to_str, "%Y-%m-%d"),
            )
        ]
        months_with_data = sorted({
            m
            for per_month in time_series.values()
            for m, v in per_month.items()
            if v.get("coverage", 0) >= min_coverage
        })
        missing_months = [m for m in requested_months if m not in months_with_data]

        if months_with_data:
            st.caption(
                f"Site: {selected_location} | requested {date_from_str} to {date_to_str} | "
                f"data available: {months_with_data[0]} to {months_with_data[-1]}"
            )
        if missing_months:
            shown = ", ".join(missing_months[:6])
            if len(missing_months) > 6:
                shown += f" … (+{len(missing_months) - 6} more)"
            st.info(
                f"No usable sequencing data (≥{min_coverage:,} reads) for {len(missing_months)} of {len(requested_months)} "
                f"requested month(s): {shown}. Results for these months are missing or unreliable."
            )
        html = build_html_heatmap(heatmap_data)
        n_heatmap_rows = sum(
            1 for info in heatmap_data.values()
            if not all(cell["status"] == "clean" for cell in info["months"].values())
        )
        # legend + header + rows; the colour bar needs ~270px; lower rows' tooltips open
        # upward, so only small tables need extra room below for the top row's tooltip
        heatmap_height = max(110 + n_heatmap_rows * 46, 270) + (30 if n_heatmap_rows >= 4 else 120)
        components.html(html, height=heatmap_height, scrolling=True)
        hidden = [
            name for name, info in heatmap_data.items()
            if all(cell["status"] == "clean" for cell in info["months"].values())
        ]
        if hidden:
            st.caption(
                f"Not shown (no mutation ≥ {detect_threshold:.1%} at any of their positions): "
                + ", ".join(hidden)
            )

        # ── Summary table ──────────────────────────────────────────────────────────
        st.subheader("Summary")

        summary_html, assay_verdicts = build_summary_html(
            position_data, found, time_series, dominant_letters,
            three_prime_n=three_prime_n,
            min_coverage=min_coverage,
            mismatch_threshold=mismatch_threshold,
            watch_threshold=watch_threshold,
        )

        # verdict per assay (ddPCR) / amplicon (ARTIC)
        icons = {"OK": "🟢", "Watch": "🟠", "Compromised": "🔴"}
        if len(assay_verdicts) <= 6:
            cols = st.columns(len(assay_verdicts))
            for col, (assay, v) in zip(cols, assay_verdicts.items()):
                with col:
                    with st.container(border=True):
                        st.markdown(f"**{assay}** — {icons[v['status']]} {v['status']}")
                        st.caption(v["reason"])
        else:
            counts = {k: sum(1 for v in assay_verdicts.values() if v["status"] == k) for k in icons}
            st.markdown(
                f"**{len(assay_verdicts)} assays/amplicons:** "
                f"🔴 {counts['Compromised']} compromised · 🟠 {counts['Watch']} watch · 🟢 {counts['OK']} OK"
            )
        st.caption(
            f"Based on the most recent month. **Compromised** = probe differs from the circulating "
            f"virus, or a primer mismatch in the last {three_prime_n} bases (3′ end), or 2+ primer "
            f"mismatches. **Watch** = 1 primer mismatch elsewhere, or a minority mutation "
            f"≥{watch_threshold:.0%}. A mutation counts once it is above {mismatch_threshold:.0%}."
        )

        with st.expander("Details per primer/probe", expanded=True):
            # height follows the table (+ assay header rows); popovers on the last rows open
            # upward, so only short tables need extra room below
            n_rows = len([r for r in found if r["Start"] is not None])
            n_groups = len(assay_verdicts) if any(len(v["pieces"]) > 1 for v in assay_verdicts.values()) else 0
            table_height = 50 + n_rows * 62 + n_groups * 42 + (30 if n_rows >= 5 else 170)
            components.html(summary_html, height=table_height, scrolling=True)

    # ── Links to the W-ASAP dashboard ──────────────────────────────────────────
    st.subheader("W-ASAP dashboard links")
    link_from, link_to = dashboard_dates(date_from, date_to)
    cut = (f" (the latest {WASAP_MOST_DAYS} days of the chosen dates, the most the dashboard draws day by day)"
           if link_from != date_from_str else "")
    st.caption(
        f"Each link opens the Swiss wastewater dashboard for {selected_location}. "
        f"Mutations over time: {link_from} to {link_to}{cut}."
    )
    if assay_blocks_shown:
        month_from, month_to = month_date_range(shown_month, last_day)
        month_name = datetime.strptime(shown_month, "%Y-%m").strftime("%B %Y")
        for name, listed, pinned in assay_links:
            if not listed:
                st.markdown(f"**{name}** · no listed mutation, so nothing to open")
                continue
            line = (f"**{name}** · [mutations over time ↗]"
                    f"({wasap_mutations_url(listed, location_filter, link_from, link_to)})")
            if len(pinned) > 1:
                line += (f" · [co-occurrence, {month_name} ↗]"
                         f"({wasap_cooccurrence_url(pinned, location_filter, month_from, month_to)})")
            st.markdown(line)
            st.caption(", ".join(listed))
    else:
        per_piece = [(r, mutations_on_pieces(time_series, [r])) for r in found]
        per_piece = [(r, listed) for r, listed in per_piece if listed]
        with st.expander(f"Mutations over time, per primer or probe ({len(per_piece)} with a listed mutation)"):
            for r, listed in per_piece:
                st.markdown(
                    f"**{r['Name']}** · {', '.join(listed)} · [open ↗]"
                    f"({wasap_mutations_url(listed, location_filter, link_from, link_to)})"
                )
