# Abundance & Co-occurrence

Internal documentation for maintainers and developers: how the page works, the rules behind what it shows, how it was tested, and its known limits. Users work in the browser; what they need to read the page is on the page itself (the legend, the hovers, the line under ▶ Run).

## What the page is for

The page answers two questions about SARS-CoV-2 in Swiss wastewater, per city and over time:

1. **What share does each variant of my panel have?** Estimated with [LolliPop](https://github.com/cbg-ethz/LolliPop), with growth advantages from [Covvfit](https://github.com/cbg-ethz/covvfit).
2. **Which lineages do the reads show, inside and outside my panel?** Read from co-occurrences: two of a lineage's own mutations on the same read.

The second question checks the first. A deconvolution can only give shares to the variants in its panel; a lineage that circulates and is not in the panel is invisible to it. The page looks for such lineages and offers to add them.

## The four steps

| Step | Where | What it does |
|---|---|---|
| 1 · Set up | left column | Choose the variant panel, the cities and the dates, then **▶ Run**. The panel's place in the Pango tree is shown under it. |
| 2 · Abundance | first tab | The panel check runs for every city. Then, with their own buttons: the deconvolution (LolliPop, with bootstrap intervals) and Covvfit. |
| 3 · Lineages | second tab | The **lineage search** reads every combination of mutations on the reads of each city and names lineages outside the panel. The **cross-check** then checks each found lineage in every city. The result is one tree: the panel's lineages and the found ones, one column per city. |
| 4 · Evidence | third tab | One lineage: what is looked for, its status, the evidence sample by sample and amplicon by amplicon, and whether to add it to the panel. Works for a found lineage, a panel lineage, or any Pango lineage you type. |

`+ Add` on a row of the tree puts the lineage into the panel. Run again to apply it.

## The rules

All numbers below are settings with these defaults (`app/config/cooc_config.yaml`, and `CHECK_DEFAULTS` in `app/process/cooc.py`).

### When a sample is counted for a lineage

A city cell in the tree reads **k/n**: samples counted / samples read.

- **Co-occurrence:** two of the lineage's own mutations on the same read, that is, within one amplicon.
- A pair is seen on a sample when at least **50 reads** carry both mutations, with at least **100 reads** covering them and at least **5 %** of those carrying them, and the reads match the lineage at the neighbouring positions.
- A sample is **counted** when its co-occurrences are on **2 or more amplicons**, and at least one pair has no common mutation. A mutation is common when more than 2,000 Pango lineages carry it.
- **Marker guard:** when 2 or more of the lineage's markers are measured on that sample, at least 2 must be present. A marker is a mutation that at most 5 lineages outside the lineage's family carry.
- **Well covered:** a sample with a median depth of at least 20 over the 96 amplicons and at least 40 % of them at 100 reads or more. Co-occurrences on other samples are shown as "thin samples only" and do not count towards the status.

### The status of a lineage

The status is judged on calendar weeks (Monday to Sunday), all cities together. A week without samples is left out.

| Status | Rule |
|---|---|
| Confirmed | On the last 4 weeks: seen in 2 or more cities and in 2 or more weeks, seen in one of the last 2 weeks, and one city has it on 2 or more samples. |
| Add | Confirmed, and seen in each of the last 3 weeks. `+ Add` is offered. |
| Watch | Seen in the last 4 weeks, without reaching Add. |
| Fading | Seen or confirmed before, not in the last 2 weeks. |
| Earlier only | Last seen before the last 4 weeks, or seen earlier and never confirmed. |

The status always reads the last 7 weeks before the end date, also when the chosen date range is shorter.

### Which found lineages get a row

A lineage outside the panel gets a row in the tree when both hold:

1. the lineage search names it in at least one city, within the chosen dates;
2. the cross-check counts at least one sample for it.

Names without a counted sample are listed in a closed line under the tree.

### Tags in the tree

- **OT:** officially tracked.
- **A Nextstrain clade** (for example `25C`) on the lineage the clade starts with.
- **`new`** on a clade (for example `26F new`): the clade is in the Pango tree in use and not yet in the tree file of the repository (`app/data/pango_summary.json`). The lineage of a new clade is always checked and keeps a row. The tag ends when the updated tree file is committed.

## How it was tested

A scorecard (6 cities, three windows from 8 March to 16 November 2026) compares what the page finds with Europe's clinical sequences. "Not there" are lineages that had gone or were never in Europe; "real" are lineages present in Europe's sequences.

| | Autumn | Summer | Spring |
|---|---|---|---|
| Lineages not there, confirmed or offered as Add | 0 | 0 | 0 |
| Samples of lineages not there, counted | 1 | 0 | 4 |
| Real lineages confirmed | 5 | 2 | 3 |
| Real lineages offered as Add | 4 | 0 | 2 |

Last run: 4 December 2026, on this version.

The page is built on one priority: **no false alarms; missing a signal is acceptable.**

## Known limits

- **The marker guard costs real samples.** In the scorecard it removes 57 counted samples, 55 of them of lineages present in Europe. With the guard off, 7 lineages are confirmed in autumn where the page confirms 5; the two are PQ.16.1.1 and SB.1.1, both rare in Europe. SB.1.1 was also found in spring, when it was absent from Europe's sequences, so its pairs are not specific to it.
- **Sibling lineages.** The check can count a found lineage on pairs it shares with a sibling that is present. A Watch row next to a confirmed sibling on the same amplicons is to be read as the sibling. Example: SB.1.1.1 next to ST.1, pair 22865T+22883A, Chur, November 2026.
- **The list of found lineages can differ between date ranges.** A row needs the lineage search to name the lineage within the chosen dates. The status of the rows that are shown does not depend on the range.
- **Amplicon 55** drops out for genomes with 17334T (the PJ.2 family): mutations on it cannot be read for them.
- **Truth is Europe's, not the sample's.** A lineage present in Europe's sequences is counted as real in the scorecard even where it may not be in the wastewater.
- **A task fails** when the data server does not answer after 3 tries. The failure line names the cause; run again to retry.

## Running times

Measured on 3 December 2026: 6 cities, a worker with 3 processes, date ranges ending 16 November.

| Date range | Sampling dates | Panel check | Lineage search | Cross-check |
|---|---|---|---|---|
| 2 weeks | 5 | 9 s | 73 s | 8 s |
| 4 weeks | 8 | 15 s | 204 s | 9 s |
| 6 weeks | 12 | 22 s | 271 s | 12 s |
| 8 weeks | 17 | 30 s | 306 s | 13 s |
| 12 weeks | 24 | 39 s | 539 s | 15 s |

- The lineage search takes about 22 s per sampling date for 6 cities.
- **Not tested beyond 12 weeks.** For "All dates" (March to November 2026, 69 sampling dates) the page estimates about 25 minutes. The line under ▶ Run shows the estimate for the chosen range.
- A new run cancels the unfinished tasks of the run before.

## For developers

| What | Where |
|---|---|
| The page | `app/subpages/abundance_cooc.py` |
| The tree of step 3 | `app/components/variants_table.py` |
| Step 4 | `app/components/assess_ui.py`, `app/process/assess_evidence.py` |
| The check, the status, the lineage search | `app/process/cooc.py`, `app/process/national.py`, `app/process/scanner.py`, `app/process/variant_explorer.py` |
| Worker tasks | `worker/tasks.py`, `worker/cooc.py`, `worker/covvfit_runner.py` |
| Settings | `app/config/cooc_config.yaml` |
| Pango tree and clades | `app/api/pango_loader.py`, `app/data/pango_summary.json` |

Tests:

```bash
# app (from ./app)
pytest -m "not skip_in_ci"
# worker (from ./worker)
pytest
```

After pulling this version, rebuild the containers once, for the new packages: `docker compose up -d --build`.
