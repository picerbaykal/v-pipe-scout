"""Apply the pair_needs_markers change to app/process/variant_explorer.py.
Run from the repo root: python3 worker/patch_corroborate.py
Each block must occur exactly once, or nothing is written."""
from pathlib import Path
p = Path("app/process/variant_explorer.py")
s = p.read_text()
edits = [
 ("    c_day = dict(c, cap_reads=0)                 # capped below, link kept whole\n",
  "    c_day = dict(c, cap_reads=0)                 # capped below, link kept whole\n"
  "    day_votes = {}                               # date -> (present, measured), for pair_needs_markers\n"),
 ("        r = check_verdicts(markers, {d: day}, c_day, no_link, own=own)\n",
  "        r = check_verdicts(markers, {d: day}, c_day, no_link, own=own)\n"
  "        day_votes[str(d)[:10]] = (r[\"n_present\"], r[\"n_measured\"])\n"),
 ("    pev = pair_evidence(pd_all, quality, c, common=common_mutations(c.get(\"pair_common\", 2000)))\n",
  "    # pair_needs_markers (2026-11-10): a sample's pairs count only when its own\n"
  "    # markers back them -- 2 or more measured -> at least min_present present\n"
  "    uncorr = ({d for d, (p_, m_) in day_votes.items()\n"
  "               if m_ >= 2 and p_ < int(c.get(\"min_present\", 2))}\n"
  "              if c.get(\"pair_needs_markers\") else set())\n"
  "    pev = pair_evidence(pd_all, quality, c, common=common_mutations(c.get(\"pair_common\", 2000)),\n"
  "                        exclude=uncorr)\n"),
]
for old, new in edits:
    n = s.count(old)
    if n != 1:
        raise SystemExit(f"stopped, nothing written: block found {n} times:\n{old}")
    s = s.replace(old, new)
p.write_text(s)
print("variant_explorer.py patched")
