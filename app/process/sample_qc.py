"""Coverage quality of each wastewater sample (2026-10-13).

In low-virus periods (summer 2026) most samples cover only part of the
genome: a median depth near 0, with a few amplicons copied up to hundreds of
thousands of times. Each of those pieces comes from few virus molecules, so
its mutation shares are snapshots of those molecules, not the city's mix,
and they flip between ~0 % and ~100 % from one sample to the next (Lugano
2026-09-04: median depth 2, 724,267 reads at position 8350). The sample is
there; it just says much less than its read count suggests.

Coverage is read from LAPIS at PROBES, one position per amplicon:
/component/nucleotideMutationsOverTime reports the reads covering a position
whatever base is asked for, so each probe asks for a base other than the
reference (its complement).

2026-11-18: one position per ArticV5.4.2 amplicon (96), in the middle of the
part of its insert that no neighbouring insert reaches (insert = between the
primers of ArticV542primers.bed; reference NC_045512.2). Until then 119
positions, one every 250 bases: 34 amplicons were read twice, 62 once, and 11
positions lay in two inserts and read both. Against the "Median amplicon
coverage" panel, Basel, March 2026 (panel · 96 positions · the grid):
10 Mar 225 · 224.5 · 202; 12 Mar 1 · 1 · 1; 16 Mar 1 · 0.5 · 1;
17 Mar 11 · 10.5 · 23; 20 Mar 6 · 6 · 6. On 17 Mar the grid called the sample
well covered (23), the amplicons do not (10.5). Lugano and Zürich, Sep-Oct
2026, 34 samples: no answer changed (worker/diag_probes.py).
A new primer scheme needs a new list.

A sample is "well covered" when its median depth over the amplicons is >=
quality.min_median_depth and >= quality.min_share_100x of them have
>= 100 reads (config)."""
from __future__ import annotations

import asyncio
import logging
import statistics
from typing import Dict, List, Optional

logger = logging.getLogger(__name__)

# amplicon 1..96 in order: position + the complement of the reference base
# (Wuhan-Hu-1, NC_045512.2)
PROBES: List[str] = [
    "222G", "540A", "851A", "1169A", "1468A", "1783A", "2099A", "2411A", "2742C",
    "3057T", "3387T", "3692C", "3996T", "4286C", "4607T", "4920G", "5230C", "5547G",
    "5820A", "6134C", "6400T", "6708T", "7031T", "7341A", "7658T", "7966T", "8286A",
    "8615C", "8917G", "9216C", "9501G", "9801G", "10097C", "10412C", "10726G", "11039A",
    "11348T", "11663G", "11985G", "12303T", "12626T", "12947A", "13278T", "13613T",
    "13944G", "14264A", "14576G", "14895A", "15216G", "15537A", "15867A", "16170A",
    "16517T", "16822C", "17108A", "17420T", "17700A", "18006A", "18333T", "18660A",
    "18974A", "19310T", "19610G", "19912T", "20240C", "20542A", "20874A", "21185C",
    "21490C", "21795C", "22058A", "22366A", "22646C", "22974T", "23189A", "23521A",
    "23731G", "24052A", "24339T", "24655C", "24949T", "25261C", "25552C", "25892A",
    "26205A", "26502A", "26856A", "27108A", "27454G", "27722A", "28047T", "28351A",
    "28671A", "29016T", "29345C", "29689A",
]

# probe -> its ArticV5.4.2 amplicon number
AMPLICON_OF: Dict[str, int] = {p: i + 1 for i, p in enumerate(PROBES)}

QUALITY_DEFAULTS = {"min_median_depth": 20, "min_share_100x": 0.4}


def quality_cfg(cfg: Optional[dict] = None) -> dict:
    out = dict(QUALITY_DEFAULTS)
    try:
        from utils.config import get_cooc_setting
        for k, v in QUALITY_DEFAULTS.items():
            out[k] = type(v)(get_cooc_setting(f"quality.{k}", v))
    except Exception:
        pass
    out.update(cfg or {})
    return out


def summarize(cov: Dict[str, int], cfg: Optional[dict] = None) -> dict:
    """One sample: {median, share_10, share_100, share_1000, top5, max,
    well_covered} from {probe: reads covering it} (missing probe = 0: an
    amplicon without reads counts as 0, it is not left out)."""
    c = quality_cfg(cfg)
    xs = sorted(int(cov.get(p, 0) or 0) for p in PROBES)
    n, tot = len(xs), sum(xs)
    q = {"median": float(statistics.median(xs)) if xs else 0.0,
         "share_10": sum(x >= 10 for x in xs) / n if n else 0.0,
         "share_100": sum(x >= 100 for x in xs) / n if n else 0.0,
         "share_1000": sum(x >= 1000 for x in xs) / n if n else 0.0,
         "top5": sum(xs[-5:]) / tot if tot else 0.0,
         "max": xs[-1] if xs else 0}
    q["well_covered"] = bool(q["median"] >= c["min_median_depth"]
                             and q["share_100"] >= c["min_share_100x"])
    return q


def well_covered(q: Optional[dict], cfg: Optional[dict] = None) -> Optional[bool]:
    """The thresholds applied now (the UI may retune them without a re-run);
    None when the sample has no quality data."""
    if not q:
        return None
    c = quality_cfg(cfg)
    return bool(q.get("median", 0) >= c["min_median_depth"]
                and q.get("share_100", 0) >= c["min_share_100x"])


def quality_text(q: Optional[dict], cfg: Optional[dict] = None) -> str:
    """'low coverage: median depth 2 · 23 % of amplicons ≥ 100 reads · 65 % of
    the reads in 5 amplicons' (or 'well covered: …')."""
    ok = well_covered(q, cfg)
    if ok is None:
        return ""
    head = "well covered" if ok else "low coverage"
    return (f"{head}: median depth {q.get('median', 0):,.0f} · "
            f"{100 * q.get('share_100', 0):.0f} % of amplicons ≥ 100 reads · "
            f"{100 * q.get('top5', 0):.0f} % of the reads in 5 amplicons")


async def fetch_sample_quality(client, location: str, date_range, block: int = 4,
                               waits=(0, 10, 30, 60), cfg: Optional[dict] = None,
                               parallel: int = 3) -> Dict[str, dict]:
    """{date: summarize(...)} for every sampling date of `location` in
    `date_range`. Small requests (`block` dates each) with retries on
    gateway errors: LAPIS answered 504 to 15 dates at once. `parallel` blocks
    at a time (2026-11-02; one after another took 11 s for 9 samples)."""
    import aiohttp
    dates = await client._get_sampling_dates(location, date_range)
    cov: Dict[str, Dict[str, int]] = {}
    sem = asyncio.Semaphore(max(1, int(parallel)))

    async def _block(s, part):
        async with sem:
            for w in waits:
                if w:
                    await asyncio.sleep(w)
                try:
                    return await client._fetch_tallymut_block(s, location, PROBES, part)
                except Exception as e:
                    if not any(code in str(e) for code in ("502", "503", "504", "imeout")):
                        raise
                    logger.warning(f"[quality][{location}] retry {part[0]}…: {e}")
        logger.warning(f"[quality][{location}] gave up on {part[0]}…{part[-1]}")
        return None

    async with aiohttp.ClientSession(timeout=aiohttp.ClientTimeout(total=300)) as s:
        parts = [dates[i:i + block] for i in range(0, len(dates), block)]
        answers = await asyncio.gather(*[_block(s, p) for p in parts])
        for res in answers:
            if res is None:
                continue
            content = (res or {}).get("data", {}) or {}
            names = content.get("mutations", []) or []
            ranges = content.get("dateRanges", []) or []
            for i_m, row in enumerate(content.get("data", []) or []):
                name = names[i_m] if i_m < len(names) else ""
                key = name[1:] if name[:1].isalpha() and name[1:2].isdigit() else name
                for j, cell in enumerate(row or []):
                    if j >= len(ranges):
                        break
                    d = str(ranges[j].get("dateFrom", ""))[:10]
                    cov.setdefault(d, {})[key] = int((cell or {}).get("coverage", 0) or 0)
    return {str(d)[:10]: summarize(cov.get(str(d)[:10], {}), cfg) for d in dates}


def sample_quality(client, location: str, date_range, **kw) -> Dict[str, dict]:
    """Blocking wrapper (the worker runs inside Celery, sometimes with a loop)."""
    try:
        asyncio.get_running_loop()
    except RuntimeError:
        return asyncio.run(fetch_sample_quality(client, location, date_range, **kw))
    import concurrent.futures
    with concurrent.futures.ThreadPoolExecutor(1) as ex:
        return ex.submit(asyncio.run,
                         fetch_sample_quality(client, location, date_range, **kw)).result()
