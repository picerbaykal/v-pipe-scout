"""
Abundance & Co-occurrence tab.

Estimates variant abundance over time using LAPIS-sourced wastewater
mutation data, with LolliPop deconvolution (including bootstrap confidence
intervals) and pango-lineage-based sublineage enrichment.

Co-occurrence features (panel-completeness check, emerging-sublineage and
de-novo variant detection) are live — powered by the LAPIS /aggregated
[position] bracket syntax (PR #1768, deployed 2026-08-19 on WASAP 0.8.5).
"""

import streamlit as st
import os
import json
import time
from celery import Celery
import redis
from api.pango_loader import PangoLoader, get_pango_summary_path
import logging
logger = logging.getLogger(__name__)

from api.wiseloculus import WiseLoculusLapis
from utils.config import get_wiseloculus_url, get_cooc_setting

from components.abundance_cooc_tree import render_panel_tree, recombinant_parents, tree_rows
from components.jaccard_heatmap import render_jaccard_heatmap
from components.assess_ui import render_assess
# the table's decisions, shared with the reproducibility study (2026-10-15)
from process.family import (family_rows as _family_by_jaccard,
                            panel_verdicts as _panel_verdicts, plus_add as _plus_add)

from datetime import datetime
import pandas as pd


@st.cache_data(ttl=86400, show_spinner=False)
def _clinical_weekly(d0: str, d1: str, region):
    """clinical sequences per week and lineage (process.clinical), once a day
    per date range and region; None when LAPIS can't be reached (2026-10-27)"""
    from datetime import date as _date, timedelta as _td
    from process.clinical import fetch_weekly
    a = _date.fromisoformat(str(d0)[:10])
    a -= _td(days=a.weekday())                     # from the Monday of the first week
    return fetch_weekly(a.isoformat(), str(d1)[:10], region)


@st.cache_data(ttl=86400, show_spinner=False)
def _pattern_carriers_cached(muts: tuple, d0: str, d1: str):
    """{lineage: n} of clinical sequences with all of a pattern's mutations,
    once a day per pattern and dates (2026-11-04); raises when LAPIS can't be
    reached, so a failure isn't kept for a day"""
    from datetime import date as _date, timedelta as _td
    from process.clinical import fetch_carriers
    a = _date.fromisoformat(str(d0)[:10])
    a -= _td(days=a.weekday())                     # the same weeks as the clinical rows
    out = fetch_carriers(list(muts), a.isoformat(), str(d1)[:10])
    if out is None:
        raise RuntimeError("LAPIS not reached")
    return out


def _pattern_carriers(muts, d0, d1):
    if not get_cooc_setting("clinical.enabled", default=True):
        return None
    try:
        return _pattern_carriers_cached(tuple(muts), str(d0)[:10], str(d1)[:10])
    except Exception:
        return None


def _signature_of(lineage):
    try:
        return set(cached_get_pango_loader().get_signature(lineage) or [])
    except Exception:
        return set()


def _explorer_clinical(d0, d1):
    """the details' clinical rows for Investigate a variant (2026-10-27)"""
    if not get_cooc_setting("clinical.enabled", default=True):
        return None
    out = {}
    for reg, key in (("Europe", "Europe"), ("World", None)):
        try:
            x = _clinical_weekly(d0, d1, key)
        except Exception:
            x = None
        if x is not None:
            out[reg] = x
    return out or None


celery_app = Celery(
    'tasks',
    broker=os.environ.get('CELERY_BROKER_URL', 'redis://redis:6379/0'),
    backend=os.environ.get('CELERY_RESULT_BACKEND', 'redis://redis:6379/0')
)

redis_client = redis.Redis(
    host=os.environ.get('REDIS_HOST', 'redis'),
    port=int(os.environ.get('REDIS_PORT', 6379)),
    password=os.environ.get('REDIS_PASSWORD', 'defaultpassword123'),
    db=0
)

wise_server_ip = get_wiseloculus_url()
wiseLoculus = WiseLoculusLapis(wise_server_ip)


@st.cache_resource
def _pango_loader_for(tree_id: str, path: str) -> PangoLoader:
    return PangoLoader(path)


def cached_get_pango_loader() -> PangoLoader:
    """The pango tree, loaded once per tree FILE (2026-10-09): keyed by
    tree_info()["id"] (file name + modification time), so after "Update tree"
    the page loads the new tree instead of keeping the old one in memory."""
    from api.pango_loader import tree_info
    t = tree_info()
    return _pango_loader_for(t["id"], t["file"])


@st.cache_data(ttl=24 * 3600, show_spinner=False)
def _cached_tree_check(tree_id: str, etag: str, tree_updated: str) -> dict:
    """The online check for a newer Nextclade tree, at most once a day per
    tree in use (pango_loader.check_tree_update)."""
    from datetime import date as _d
    from api.pango_loader import check_tree_update
    r = dict(check_tree_update({"etag": etag, "tree_updated": tree_updated or None}) or {})
    r["checked_on"] = _d.today().isoformat()      # cached with it: when it really ran
    return r


def _checked_when(chk: dict) -> str:
    """'today' / '8 Oct 2026': when the (cached, once a day) online check ran."""
    from datetime import date as _d
    x = chk.get("checked_on")
    return "today" if not x or x == _d.today().isoformat() else _fmt_day(x)


def _fmt_day(d) -> str:
    try:
        from datetime import date as _d
        x = _d.fromisoformat(str(d)[:10])
        return f"{x.day} {x.strftime('%b')} {x.year}"
    except Exception:
        return str(d) if d else ""


def _render_tree_info() -> None:
    """Under the variant tree (2026-10-09): which pango tree is in use, whether
    a newer one is online, and the Update tree button (never automatic: a new
    tree can change ★ markers and names under existing results)."""
    from api.pango_loader import (tree_info, download_pango_summary,
                                  PANGO_SUMMARY_CACHE)
    t = tree_info()
    # The date is when Nextclade BUILT the tree (its meta.updated), not when
    # it was downloaded; worded so a month-old date doesn't read as outdated
    built = (f"built {_fmt_day(t['tree_updated'])}" if t.get("tree_updated")
             else "build date unknown")
    chk = _cached_tree_check(t["id"], t.get("etag") or "", t.get("tree_updated") or "")
    # "newer" only when our date is known; else just say what's online
    if chk.get("newer") and t.get("tree_updated"):
        line = (f"Pango tree: Nextclade, {built} · a newer tree is online "
                f"(built {_fmt_day(chk.get('online_updated'))})")
    elif chk.get("checked") and t.get("tree_updated"):
        line = f"Pango tree: Nextclade's latest ({built}) · checked {_checked_when(chk)}"
    elif chk.get("checked"):
        line = (f"Pango tree: Nextclade, {built} · online: built "
                f"{_fmt_day(chk.get('online_updated'))}")
    else:
        line = f"Pango tree: Nextclade, {built}" + (
            " · couldn't check for updates" if chk.get("error") else "")
    # Nextstrain clades named since the checked-in tree (2026-12-01): the
    # lineage each starts at gets a tag in the results tree
    try:
        from api.pango_loader import new_clades as _new_clades
        _nc = _new_clades()
    except Exception as _e:
        logger.warning(f"new clades: {_e}")
        _nc = {}
    if _nc:
        from api.pango_loader import clades_known_date as _ckd, clades_known_last as _ckl
        _since, _last = _ckd(), _ckl()
        line += (f" · {len(_nc)} Nextstrain clade{'' if len(_nc) == 1 else 's'} named "
                 + (f"since {_fmt_day(_since)}" if _since else f"after {_last}" if _last
                    else "since this app was set up")
                 + ": " + ", ".join(f"{c} ({v})" for c, v in _nc.items()))
    st.caption(line)
    if chk.get("newer") or (chk.get("checked") and not t.get("tree_updated")):
        if st.button("Update tree", key="acooc_update_tree",
                     help="Downloads the Nextclade tree for both the page and the "
                          "worker. Results already on the page keep the tree they "
                          "were made with; the next ▶ Run uses the new one."):
            with st.spinner("Downloading the Nextclade tree…"):
                r = download_pango_summary(PANGO_SUMMARY_CACHE)
            if r.get("success"):
                _cached_tree_check.clear()
                st.success(f"Tree updated ({_fmt_day(r.get('tree_updated'))}): "
                           f"{r.get('new_variants')} lineages, {len(r.get('added') or [])} new.")
                st.rerun()
            else:
                st.error(f"Update failed: {r.get('error')}")


@st.cache_data
def cached_get_variant_names() -> list:
    """Officially tracked variants — the curated reporting panel. Read from the
    local config (app/config/officially_tracked.yaml), NOT fetched from cowwid,
    so it reflects exactly the set you report on. Falls back to the cowwid list
    only if the config is missing."""
    import os
    import yaml
    _cfg = os.path.join(os.path.dirname(os.path.dirname(__file__)),
                        "config", "officially_tracked.yaml")
    try:
        with open(_cfg) as _f:
            _data = yaml.safe_load(_f) or {}
        _vars = _data.get("officially_tracked") or []
        if _vars:
            return list(_vars)
    except Exception:
        pass
    from api.signatures import get_variant_names
    return get_variant_names()


@st.cache_data(ttl=3600)
def cached_fetch_locations() -> list:
    """Cache locations for an hour so transient LAPIS failures or reruns don't
    empty the options list (which would silently drop the user's selection)."""
    return wiseLoculus.fetch_locations()


def _step_label(n: int, label: str, done: bool = False, active: bool = False) -> None:
    """Render a numbered step header in the left column."""
    if done:
        icon = "✓"
        color = "#3B6D11"
        bg = "#EAF3DE"
    elif active:
        icon = str(n)
        color = "#fff"
        bg = "#E24B4A"
    else:
        icon = str(n)
        color = "var(--text-muted)"
        bg = "var(--surface-1)"
    st.markdown(
        f"<div style='display:flex;align-items:center;gap:8px;margin-bottom:4px;'>"
        f"<span style='width:20px;height:20px;border-radius:50%;background:{bg};"
        f"color:{color};font-size:11px;font-weight:500;display:flex;align-items:center;"
        f"justify-content:center;flex:none;border:0.5px solid var(--border);'>{icon}</span>"
        f"<span style='font-size:13px;font-weight:500;"
        f"color:{'var(--text-muted)' if not done and not active else 'var(--text-primary)'};"
        f"'>{label}</span></div>",
        unsafe_allow_html=True,
    )


# LolliPop settings (2026-10-09: moved from the left column to "Deconvolution
# settings" under the Run deconvolution button)
_BOOTSTRAPS = {"Rapid": 50, "Standard": 100, "Reliable": 300}
_BANDWIDTHS = {"Narrow": 10, "Medium": 20, "Wide": 30}
_SETTINGS_ICON = ":material/tune:"


def _kept(kind: str, label: str, store: str, default, **kw):
    """A widget whose value survives tab switches (2026-10-09). Streamlit
    forgets a widget's value when the widget isn't drawn in a rerun, and the
    settings live in one tab; so the value is kept under `store` and the
    widget (key store + "__w") is drawn from it."""
    st.session_state.setdefault(store, default)
    wkey = store + "__w"

    def _copy():
        st.session_state[store] = st.session_state[wkey]
    cur = st.session_state[store]
    if kind == "slider":
        return st.slider(label, value=cur, key=wkey, on_change=_copy, **kw)
    if kind == "radio":
        opts = list(kw.pop("options"))
        return st.radio(label, opts, index=opts.index(cur) if cur in opts else 0,
                        key=wkey, on_change=_copy, **kw)
    if kind == "multiselect":
        opts = list(kw.pop("options"))
        return st.multiselect(label, opts, default=[x for x in cur if x in opts],
                              key=wkey, on_change=_copy, **kw)
    raise ValueError(kind)


@st.dialog("Start a new run?")
def _confirm_new_run(reasons: list, clears: list) -> None:
    """Before ▶ Run clears results (2026-10-09): says why a new run is needed
    and exactly what it clears."""
    st.markdown(("Changed since the current run: " + "; ".join(reasons) + ". ")
                if reasons else "")
    st.markdown("A new run clears:")
    st.markdown("\n".join(f"- {c}" for c in clears) or "- nothing yet")
    c1, c2 = st.columns(2)
    with c1:
        if st.button("Start new run", type="primary", width="stretch",
                     key="acooc_confirm_new"):
            st.session_state["acooc_trigger_run"] = True
            st.rerun()
    with c2:
        if st.button("Cancel", width="stretch", key="acooc_confirm_cancel"):
            st.rerun()


def _run_scope(selected_locations, all_selected_variants, start_date, end_date) -> dict:
    """How the left side compares with the current run (2026-10-09):
    mode "first" (no run yet), "add" (only locations added: same panel and
    dates), "panel" (the panel changed, same dates: the panel check runs
    again and nothing else is cleared, 2026-10-23), "new" (dates changed, or
    nothing new: a new run). Also the reasons and the tags for the run line.

    Until 2026-10-23 a panel change blocked every button until a new run,
    and a new run cleared the deep scan: adding a lineage the deep scan found
    and then running the deconvolution was impossible without scanning again.
    Now each part keeps the panel it was made with (acooc_ran_panel for the
    panel check, acooc_deconv_panel, acooc_scanner_panels) and says when the
    panel on the left differs."""
    ss = st.session_state
    has_run = bool(ss.get("acooc_cooc_tasks"))
    ran_panel = list(ss.get("acooc_ran_panel") or [])
    ran_locs = list(ss.get("acooc_ran_locations") or [])
    ran_dates = tuple(ss.get("acooc_ran_dates") or ())
    now_dates = (start_date.isoformat(), end_date.isoformat())
    plus = sorted(set(all_selected_variants) - set(ran_panel))
    minus = sorted(set(ran_panel) - set(all_selected_variants))
    new_locs = [c for c in selected_locations if c not in ran_locs]
    reasons = []
    if plus or minus:
        reasons.append("panel " + " ".join([f"+ {v}" for v in plus] + [f"− {v}" for v in minus]))
    if ran_dates and now_dates != ran_dates:
        reasons.append(f"dates {now_dates[0]} – {now_dates[1]}")
    dates_changed = bool(ran_dates and now_dates != ran_dates)
    if not has_run:
        mode = "first"
    elif not reasons and new_locs:
        mode = "add"
    elif (plus or minus) and not dates_changed:
        mode = "panel"
    else:
        mode = "new"
    # what blocks the other buttons: new dates (a new run) or cities not yet
    # added; a changed panel doesn't (2026-10-23)
    pending = has_run and (dates_changed or mode == "add")
    if not pending:
        block = ""
    elif mode == "add":
        block = ("Add " + ", ".join(l.split("(")[0].strip() for l in new_locs)
                 + " to the run first")
    else:
        block = ("The left side changed (" + "; ".join(reasons) + "): start a new run "
                 "first, or undo the change")
    return {"mode": mode, "reasons": reasons, "new_locs": new_locs, "pending": pending,
            "block": block, "ran_panel": ran_panel, "ran_locs": ran_locs,
            "ran_dates": ran_dates, "plus": plus, "minus": minus}


@st.cache_data(ttl=300, show_spinner=False)
def _worker_processes():
    """How many tasks the worker runs at once, asked of the worker itself
    (2026-12-03): the sum of its pools' max-concurrency, or None when no
    worker answers within half a second. Until then the estimate read
    run.parallel_cities (default 6) while the worker ran 3, so a 6-city run
    was announced as one round and took two."""
    try:
        stats = celery_app.control.inspect(timeout=0.5).stats() or {}
        n = sum(int((s.get("pool") or {}).get("max-concurrency") or 0) for s in stats.values())
        return n or None
    except Exception as e:
        logger.warning(f"worker processes: {e}")
        return None


def _run_estimate(n_dates: int, n_locs: int) -> dict:
    """Seconds a run takes. Cities run as many at a time as the worker has
    processes (_worker_processes; run.parallel_cities when the worker doesn't
    answer); a round ends with its slowest city, so the slowest city's time is
    used. The time grows with the sampling dates (one query per batch and
    date).

    Measured 2026-12-03 (worker/bench_times.py: the page's own tasks, 6
    cities, the worker at 3 processes, ranges ending 16 Nov):
      dates   panel check   deep scan   cross-check
        5         9 s          73 s         8 s      (2 weeks)
        8        15 s         204 s         9 s      (4 weeks)
       12        22 s         271 s        12 s      (6 weeks)
       17        30 s         306 s        13 s      (8 weeks)
       24        39 s         539 s        15 s      (12 weeks)
    The panel check fits 1.5 + 0.7 s per date and round as it was. The deep
    scan takes about 10.5 s per date and round with 3 cities reading at once
    (it was set to 6 s from one session on 2026-11-02, with 6 at once, and
    read 1.3 to 1.7 times too low). Not measured beyond 12 weeks."""
    par = _worker_processes()
    if not par:
        try:
            par = max(1, int(get_cooc_setting("run.parallel_cities", default=3)))
        except Exception:
            par = 3
    rounds = -(-max(1, n_locs) // par)
    panel = rounds * (1.5 + 0.7 * n_dates)
    # LAPIS answers more slowly the more cities read at once. 10.5 s per date
    # for the slowest of 3 together (measured, above); the slope with the
    # number at once is kept from 2026-11-02 and not measured again
    at_once = min(max(1, n_locs), par)
    scan = rounds * (8 + (7.5 + 6.0 * at_once / 6) * n_dates) + 15
    return {"panel": panel, "scan": scan, "parallel": par, "rounds": rounds}


def _dur(sec: float) -> str:
    """'~10 s', '~1.5 min', '~4 min'"""
    if sec < 60:
        return f"~{max(5, int(round(sec / 5.0)) * 5)} s"
    m = sec / 60
    return f"~{m:.1f} min" if m < 3 else f"~{m:.0f} min"


def _panel_diff(used, now) -> str:
    """'+ TA.1 − KP.2' between the panel a result was made with and now."""
    used, now = set(used or []), set(now or [])
    return " ".join([f"+ {v}" for v in sorted(now - used)]
                    + [f"− {v}" for v in sorted(used - now)])


# Result tabs follow the loop (2026-11-20): step 1 is the left side (panel,
# cities, dates); 2 abundance (LolliPop, CovvFit), with the panel in the data
# in words; 3 candidates (deep scan and tree); 4 assess one lineage. The tabs
# keep their keys ("Deconvolution", "Lineages") so the session state and the
# run stages stay as they were; _SECTION_LABEL is what the button says.
# Until then: "Panel check" first, with the stacked "explained by the panel"
# graph (removed: see process/panel_summary.py), and a "How to read this page"
# button (removed: each step now ends with what to do next).
_SECTION_GROUPS = [("Step 2 · Abundance", ["Deconvolution"]),
                   ("Step 3 · Candidates", ["Lineages"]),
                   # one lineage at a time (components/assess_ui.py, 2026-11-20;
                   # until then two tabs, "Signal over time" and "Investigate a
                   # variant"): works without the deep scan, uses it when it's there
                   # named Evidence on the page (2026-12-01; "Assess · One lineage"
                   # until then); the key stays "Assess" for the session state
                   ("Step 4 · One lineage", ["Assess"])]
_SECTION_LABEL = {"Deconvolution": "LolliPop and CovvFit", "Lineages": "Deep scan and tree",
                  "Assess": "Evidence"}


def _render_section_tabs(marks: dict) -> str:
    """The tab row (buttons, so the selection survives the autorefresh; st.tabs
    reset to the first tab on each rerun), with a group label above each group
    and a thin line between groups. marks = {tab: " ✓" / " ⟳" / " ■" / " ○"},
    the state of the tab's task. Returns the selected tab. Shown before a run
    too (2026-10-09), so the page looks the same before and after."""
    _all = [x for _, xs in _SECTION_GROUPS for x in xs]
    if st.session_state.get("acooc_section") not in _all:
        st.session_state["acooc_section"] = "Deconvolution"
    spec = []
    for gi, (_, xs) in enumerate(_SECTION_GROUPS):
        if gi:
            spec.append(0.06)                          # separator
        spec += [1 for _x in xs]
    sep = ("<div style='border-left:1px solid rgba(0,0,0,.18);height:{h}px;"
           "width:0;margin:0 auto;'></div>")
    lab_cols, btn_cols = st.columns(spec), st.columns(spec)
    ci = 0
    for gi, (gname, xs) in enumerate(_SECTION_GROUPS):
        if gi:
            lab_cols[ci].markdown(sep.format(h=16), unsafe_allow_html=True)
            btn_cols[ci].markdown(sep.format(h=38), unsafe_allow_html=True)
            ci += 1
        lab_cols[ci].markdown(f"<div style='font-size:11px;color:#898781;'>{gname}</div>",
                              unsafe_allow_html=True)
        for snm in xs:
            with btn_cols[ci]:
                active = st.session_state["acooc_section"] == snm
                # a tab with two tasks brings its whole label ("label:<tab>"),
                # one mark per task
                if st.button(marks.get("label:" + snm)
                             or _SECTION_LABEL.get(snm, snm) + marks.get(snm, ""),
                             key=f"acooc_sec_{snm}",
                             use_container_width=True,
                             type="primary" if active else "secondary"):
                    st.session_state["acooc_section"] = snm
                    st.rerun()
            ci += 1
    return st.session_state["acooc_section"]


def _covvfit_location_figure(df, color_map: dict, height: int = 300):
    """One location's covvfit curves (plotly), from predictions.csv rows of
    that location: samples (dots), fit with its 95 % range (line, light band),
    prediction with its range (dashed, on a grey background). covvfit's own
    "other" is left out (it is 1 minus the panel)."""
    import plotly.graph_objects as go

    def _rgba(c, a):
        """'#rrggbb' or 'rgb(r, g, b)' -> 'rgba(r, g, b, a)' with 0-255 channels
        (multi_location_results.get_rgba_color writes 0-1, which browsers
        read as near black)."""
        c = str(c).strip()
        try:
            if c.startswith("#") and len(c) >= 7:
                r, g, b = int(c[1:3], 16), int(c[3:5], 16), int(c[5:7], 16)
            else:
                r, g, b = [int(float(x)) for x in c[c.index("(") + 1:c.index(")")].split(",")[:3]]
            return f"rgba({r}, {g}, {b}, {a})"
        except Exception:
            return f"rgba(128, 128, 128, {a})"
    fig = go.Figure()
    d = df[df["variant"] != "other"]
    pred_dates = d.loc[d["label"] == "predicted_value", "date"]
    if len(pred_dates):
        fig.add_vrect(x0=pred_dates.min(), x1=pred_dates.max(), fillcolor="#F1EFE8",
                      opacity=0.6, line_width=0, layer="below")
    for v in [x for x in color_map if x in set(d["variant"])] + sorted(
            set(d["variant"]) - set(color_map)):
        c = color_map.get(v, "#6b7280")
        dv = d[d["variant"] == v]

        def _ser(label):
            x = dv[dv["label"] == label].sort_values("date")
            return list(x["date"]), list(x["value"])
        for kind, dash in (("fitted", None), ("predicted", "dot")):
            xs, ys = _ser(f"{kind}_value")
            _, lo = _ser(f"{kind}_lower_ci")
            _, hi = _ser(f"{kind}_upper_ci")
            if not xs:
                continue
            if len(lo) == len(xs) and len(hi) == len(xs):
                fig.add_trace(go.Scatter(x=xs + xs[::-1], y=hi + lo[::-1], fill="toself",
                                         fillcolor=_rgba(c, 0.18),
                                         line=dict(color="rgba(0,0,0,0)"),
                                         hoverinfo="skip", showlegend=False))
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", name=v, showlegend=False,
                                     line=dict(color=c, width=2, dash=dash),
                                     hovertemplate=f"<b>{v}</b> {kind}: %{{y:.1%}}<extra></extra>"))
        xs, ys = _ser("observed_value")
        if xs:
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="markers", name=v, showlegend=False,
                                     marker=dict(color=c, size=5, opacity=0.7),
                                     hovertemplate=f"<b>{v}</b> sample: %{{y:.1%}}<extra></extra>"))
    fig.update_layout(height=height, margin=dict(t=10, b=36, l=48, r=12),
                      template="plotly_white", hovermode="x unified",
                      yaxis=dict(tickformat=".0%", range=[0, 1]))
    return fig


def _render_covvfit(r: dict, color_map: dict = None, checked: list = None) -> None:
    """CovvFit's result (2026-10-09), one section for all locations (the
    growth advantages are shared by them): what was fitted, the advantages
    between panel variants (each pair once, the faster one first), the rows
    against covvfit's "other" apart, the fitted curves per location (drawn
    here from predictions.csv, 2 per row, the deconvolution plots' colours),
    and the downloads (covvfit's own figure too)."""
    import base64 as _b64
    import io as _io
    import math as _math
    import pandas as _pd
    color_map = {k: v for k, v in (color_map or {}).items() if k != "undetermined"}
    checked = list(checked or [])
    locs = list(r.get("locations") or [])
    _short = lambda l: l.split("(")[0].strip()
    st.caption(
        f"Fitted on {len(locs)} {'city' if len(locs) == 1 else 'cities'}, {r.get('date_min', '')} – {r.get('date_max', '')}, "
        f"predicted {r.get('horizon', '')} days ahead. One growth advantage per variant, "
        f"shared by all cities. Panel check covered: "
        f"{', '.join(_short(l) for l in checked) or 'none'}.")
    for _l, _why in (r.get("skipped") or {}).items():
        st.warning(f"Left out: {_l} ({_why})")

    rows = r.get("pairwise") or []
    main = [x for x in rows if not x.get("involves_other") and x["estimate"] > 0]
    if main:
        df = _pd.DataFrame([{
            "Variant": x["variant"], "against": x["reference"],
            "advantage per week": round(x["estimate"], 3),
            "95 % range": f"{x['lower']:.3f} – {x['upper']:.3f}",
            "odds × per week": round(_math.exp(x["estimate"]), 2),
            "reading": "grows faster" if x["lower"] > 0 else "no clear difference"}
            for x in sorted(main, key=lambda x: -x["estimate"])])
        st.markdown("<div style='font-size:13px;font-weight:600;margin-top:6px;'>"
                    "Between your panel variants</div>", unsafe_allow_html=True)
        st.caption("Advantage per week on the log-odds scale: 0.5 means the odds of the "
                   "first variant against the second multiply by e^0.5 ≈ 1.65 each week. "
                   "\"No clear difference\" when the 95 % range includes 0.")
        st.dataframe(df, width="stretch", hide_index=True)
    oth = [x for x in rows if x.get("involves_other") and x["variant"] != "other"]
    if oth:
        with st.expander("Against \"other\" (the share your panel doesn't explain)",
                         expanded=False):
            st.caption("covvfit's \"other\" is 1 minus your panel variants: LolliPop's "
                       "undetermined. When the panel explains almost everything, it is "
                       "near 0 and these advantages can't be estimated (very wide ranges).")
            st.dataframe(_pd.DataFrame([{
                "Variant": x["variant"], "advantage per week vs other": round(x["estimate"], 3),
                "95 % range": f"{x['lower']:.3f} – {x['upper']:.3f}"} for x in oth]),
                width="stretch", hide_index=True)

    # fitted curves per location
    if r.get("predictions_csv"):
        try:
            pdf = _pd.read_csv(_io.StringIO(r["predictions_csv"]), sep="\t")
            pdf["date"] = _pd.to_datetime(pdf["date"])
        except Exception as e:
            pdf = None
            st.caption(f"Could not read covvfit's predictions: {e}")
        if pdf is not None and len(pdf):
            used = [v for v in color_map if v in set(pdf["variant"])]
            st.markdown(
                "<div style='display:flex;justify-content:space-between;align-items:center;"
                "flex-wrap:wrap;margin-top:8px;'><span style='font-size:13px;font-weight:600;'>"
                "Fitted curves per city</span><span style='font-size:12px;color:#5F5E5A;'>"
                + "".join(f"<span style='display:inline-block;width:16px;height:3px;"
                          f"border-radius:2px;background:{color_map[v]};margin:0 5px 3px 12px;'>"
                          f"</span>{v}" for v in used)
                + " &nbsp;·&nbsp; ● samples · — fit · ┈ prediction</span></div>",
                unsafe_allow_html=True)
            names = [l for l in locs if l in set(pdf["location"])] or sorted(set(pdf["location"]))
            for i in range(0, len(names), 2):
                cols = st.columns(2)
                for j, loc in enumerate(names[i:i + 2]):
                    with cols[j]:
                        note = ("panel checked" if loc in checked else "panel not checked")
                        st.markdown(f"<div style='font-size:12.5px;font-weight:600;'>{loc} "
                                    f"<span style='font-weight:400;color:#6b7280;'>· {note}"
                                    f"</span></div>", unsafe_allow_html=True)
                        st.plotly_chart(
                            _covvfit_location_figure(pdf[pdf["location"] == loc], color_map),
                            width="stretch", key=f"acooc_cvf_fig_{loc}")

    c1, c2, c3, c4 = st.columns(4)
    with c1:
        if r.get("figure_png"):
            st.download_button("⬇ covvfit figure (PNG)", _b64.b64decode(r["figure_png"]),
                               file_name="covvfit_figure.png", mime="image/png",
                               key="acooc_cvf_png", width="stretch")
    with c2:
        if r.get("figure_pdf"):
            st.download_button("⬇ covvfit figure (PDF)", _b64.b64decode(r["figure_pdf"]),
                               file_name="covvfit_figure.pdf", mime="application/pdf",
                               key="acooc_cvf_pdf", width="stretch")
    with c3:
        if r.get("pairwise_csv"):
            st.download_button("⬇ Advantages (TSV)", r["pairwise_csv"],
                               file_name="covvfit_pairwise_fitnesses.tsv",
                               mime="text/tab-separated-values",
                               key="acooc_cvf_pw", width="stretch")
    with c4:
        if r.get("predictions_csv"):
            st.download_button("⬇ Predictions (TSV)", r["predictions_csv"],
                               file_name="covvfit_predictions.tsv",
                               mime="text/tab-separated-values",
                               key="acooc_cvf_pred", width="stretch")


def _deconv_mean(location_result: dict, location: str, variant: str):
    """Mean deconvolution proportion of a variant in one city, or None."""
    d = location_result
    if isinstance(d, dict) and location in d and isinstance(d[location], dict):
        d = d[location]
    ts = ((d or {}).get(variant) or {}).get("timeseriesSummary", []) or []
    vals = [e.get("proportion", 0) or 0 for e in ts]
    return (sum(vals) / len(vals)) if vals else None


def _keep_assess_state():
    """The Assess tab's choices survive a page run that stops early (2026-11-20).

    Streamlit forgets a widget's value when a run ends without drawing the
    widget. While tasks finish, the page restarts itself before it reaches the
    tabs (st.rerun after collecting a result), so the lineage picker went back
    to empty and everything under it vanished, heatmap switches included.
    Writing a value back to its own key at the start of a run keeps it. Only
    the pickers and switches: a button's key must not be written."""
    _ss = st.session_state
    for _k in list(_ss.keys()):
        if (_k in ("acooc_assess_pick", "acooc_assess_city", "acooc_assess_shared")
                or str(_k).startswith(("hmc_", "hmm_"))):
            try:
                _ss[_k] = _ss[_k]
            except Exception:
                pass


def app():
    _keep_assess_state()
    # Scanner-added variants live in their OWN plain session key (NOT a widget
    # key), so adding one never mutates the multiselect widgets' state — which
    # was wiping the OT panel on rerun. They're merged into the panel at build
    # time (see all_selected_variants below). Removals just drop from this list
    # or from the widget lists as appropriate.
    st.session_state.setdefault("acooc_scanner_added", [])
    _removal_changed = False
    for key in list(st.session_state.keys()):
        if key.startswith("acooc_remove_variant_pending_"):
            v = st.session_state.pop(key)
            st.session_state["acooc_scanner_added"] = [
                x for x in st.session_state.get("acooc_scanner_added", []) if x != v]
            _panel = st.session_state.get("acooc_panel", [])
            if v in _panel:
                st.session_state["acooc_panel"] = [x for x in _panel if x != v]
            _removal_changed = True
    for key in list(st.session_state.keys()):
        if key.startswith("acooc_add_variant_pending_"):
            v = st.session_state.pop(key)
            # add directly to the unified panel so it shows IN the multiselect.
            # Done here at the top, BEFORE the widget renders, so the widget picks
            # it up. (Also track in acooc_scanner_added for the "from scanner"
            # provenance / heatmap wiring.)
            _panel = st.session_state.get("acooc_panel", [])
            if v not in _panel:
                st.session_state["acooc_panel"] = _panel + [v]
            _sa = st.session_state.setdefault("acooc_scanner_added", [])
            if v not in _sa:
                _sa.append(v)
    if _removal_changed:
        st.rerun()

    st.session_state.setdefault("location_results", {})
    st.session_state.setdefault("acooc_location_tasks", {})
    st.session_state.setdefault("acooc_cooc_tasks", {})
    st.session_state.setdefault("acooc_cooc_results", {})
    st.session_state.setdefault("acooc_scanner_results", {})
    st.session_state.setdefault("acooc_scanner_panels", {})
    # the kinds of task a run can start: (stage, tasks key, results key).
    # Stage names are the keys of acooc_failed; "stopped" there = Stop pressed.
    # Each is {location: task id}, except CovvFit: one task for all locations,
    # under the key _ALL (2026-10-09).
    _RUN_STAGES = [("completeness", "acooc_cooc_tasks", "acooc_cooc_results"),
                   ("deconvolution", "acooc_location_tasks", "location_results"),
                   ("scanner", "acooc_scanner_tasks", "acooc_scanner_results"),
                   ("cross-check", "acooc_xcheck_tasks", "acooc_xcheck_results"),
                   ("covvfit", "acooc_covvfit_tasks", "acooc_covvfit_results")]
    _STOPPED = "stopped"
    _ALL = "all cities"

    def _cancel_unfinished(stages=None):
        """Cancel the tasks of these stages (all when None) that were started
        and are not collected, failed or stopped (2026-12-03). ▶ Run, a panel
        re-run and Re-run deep scan dropped such tasks from the page's lists
        and left them running in the worker, where they kept sending requests
        next to the new run's (2 Dec: two runs close together, and one
        request to the data server timed out). Returns how many."""
        _fl = st.session_state.get("acooc_failed") or {}
        _ids = []
        for _stg, _tk, _rk in _RUN_STAGES:
            if stages and _stg not in stages:
                continue
            _t = st.session_state.get(_tk) or {}
            _r = st.session_state.get(_rk) or {}
            _ids += [tid for l, tid in _t.items()
                     if tid and l not in _r and l not in _fl.get(_stg, {})]
        if _ids:
            try:
                celery_app.control.revoke(_ids, terminate=True)
                logger.info(f"cancelled {len(_ids)} unfinished task(s) of the previous run")
            except Exception as _e:
                logger.warning(f"cancel unfinished: {_e}")
        return len(_ids)

    # ── Header ───────────────────────────────────────────────────────────────
    st.title("Abundance & Co-occurrence")
    st.subheader(
        "Estimate the proportion of variants circulating in wastewater over time, "
        "using live LAPIS mutation data and LolliPop deconvolution with bootstrap "
        "confidence intervals."
    )
    st.caption(
        "Build a custom variant panel and run on-demand deconvolution across one or "
        "more cities. The panel check and the deep scan guide you "
        "to a complete panel iteratively — follow the numbered steps."
    )
    st.markdown("---")

    # ── Two-column layout ─────────────────────────────────────────────────────
    col_controls, col_results = st.columns([1, 3])

    # derive state flags for step indicators
    has_variants = len(list(dict.fromkeys(
        st.session_state.get("acooc_panel", [])
        + st.session_state.get("acooc_scanner_added", [])))) >= 2
    has_locations = len(st.session_state.get("acooc_location_multiselect", [])) >= 1
    # a run = the completeness tasks of ▶ Run (2026-10-08: deconvolution and
    # the deep scan have their own buttons)
    has_run = bool(st.session_state.get("acooc_cooc_tasks"))
    has_completeness = bool(st.session_state.get("acooc_cooc_results"))
    has_scanner = bool(st.session_state.get("acooc_scanner_results"))

    with col_controls:
        curated_variants = cached_get_variant_names()

        # ── Step 1: Variant panel ─────────────────────────────────────────────
        _step_label(1, "Variant panel", done=has_variants)

        pango_loader = cached_get_pango_loader()
        available_lineages = sorted(pango_loader.get_raw_data().keys())

        col_add_ot, col_clear = st.columns(2)
        with col_add_ot:
            if st.button("+ Add officially tracked (OT)",
                         key="acooc_add_all_ot", use_container_width=True,
                         help="Add the officially tracked (OT) variants "
                              f"({len(curated_variants)} variants)"):
                _cur = st.session_state.get("acooc_panel", [])
                st.session_state["acooc_panel"] = list(dict.fromkeys(_cur + curated_variants))
                st.rerun()
        with col_clear:
            if st.button("Clear", key="acooc_clear_variants", use_container_width=True):
                st.session_state["acooc_panel"] = []
                st.session_state["acooc_scanner_added"] = []
                st.rerun()

        # ONE multiselect for the whole panel — any pango lineage. Scanner-added
        # variants are merged in (below) so everything lives in one list the user
        # can edit. OT variants are the curated set; the "Add all OT" button is a
        # convenience to load them. options always include current selections +
        # scanner-added so Streamlit never silently drops a value.
        _scanner_added = st.session_state.get("acooc_scanner_added", [])
        _cur_panel = st.session_state.get("acooc_panel", [])
        _panel_options = sorted(set(available_lineages) | set(_cur_panel)
                                | set(_scanner_added) | set(curated_variants))
        selected_variants = st.multiselect(
            "Variant panel",
            options=_panel_options,
            default=None,
            help="Add any pango lineage. Use “Add officially tracked (OT)” to load the "
                 "officially tracked variants; the tree marks them “OT”. Deep scan "
                 "findings you add appear here too.",
            key="acooc_panel",
            placeholder="Search any pango lineage (e.g. KP.2.3, XFG)…",
        )

        # scanner-added variants are written into acooc_panel directly (above),
        # so the multiselect selection IS the full panel — single source of truth.
        all_selected_variants = list(dict.fromkeys(list(selected_variants)))
        if len(all_selected_variants) >= 2:
            st.caption(f"{len(all_selected_variants)} variants in panel")
        else:
            st.caption("Select at least 2 variants.")

        st.markdown("---")

        # ── Step 2: Variant tree ──────────────────────────────────────────────
        _step_label(2, "Variant tree", done=has_variants)
        st.caption("Your panel (structural). Per-city results are coloured on the "
                   "tree in step 3 (Candidates).")
        # structural tree only — always black, updates live with the selection
        # (no verdicts here, so it never flickers and needs no run).
        render_panel_tree(
            selected_variants=all_selected_variants,
            yaml_variants=curated_variants,
            pango_loader=cached_get_pango_loader(),
            variant_status={},
        )
        _render_tree_info()

        st.markdown("---")

        # ── Step 3: Locations ─────────────────────────────────────────────────
        _step_label(3, "Cities", done=has_locations)
        available_locations = cached_fetch_locations()
        # guard: if the fetch transiently returned empty, fall back to whatever
        # the user already selected so their choice isn't silently dropped
        if not available_locations:
            st.warning("Could not fetch cities from the API; using your current selection.")
            available_locations = st.session_state.get("acooc_location_multiselect", [])
        col_loc_all, col_loc_clear = st.columns(2)
        with col_loc_all:
            if st.button("Select all", key="acooc_loc_select_all", use_container_width=True):
                st.session_state["acooc_location_multiselect"] = available_locations
        with col_loc_clear:
            if st.button("Clear", key="acooc_loc_clear", use_container_width=True):
                st.session_state["acooc_location_multiselect"] = []
        selected_locations = st.multiselect(
            "Select cities",
            options=available_locations,
            placeholder="Select one or more cities...",
            key="acooc_location_multiselect",
            label_visibility="collapsed",
        )
        # Persist a stable copy of the selection. On a mid-rerun (e.g. right
        # after adding a scanner variant), the widget can transiently return
        # empty if its options briefly mismatch; recover from the stable copy
        # so can_run / re-run don't see locs=0 and disable the Run button.
        if selected_locations:
            st.session_state["acooc_locations_stable"] = list(selected_locations)
        elif st.session_state.get("acooc_locations_stable"):
            selected_locations = st.session_state["acooc_locations_stable"]

        st.markdown("---")

        # ── Step 3b: Date range + LolliPop params ─────────────────────────────
        _step_label(4, "Date range", done=has_locations)
        default_start, default_end, min_date, max_date = wiseLoculus.get_cached_date_range_with_bounds("abundance_cooc")
        # quick date-range presets — anchored on the latest available data date
        # (max_date), clamped to the available window [min_date, max_date].
        import datetime as _dt
        def _acooc_set_range(_days):
            _end = max_date
            _start = (min_date if _days is None
                      else max(min_date, _end - _dt.timedelta(days=_days)))
            st.session_state["acooc_start_date"] = _start
            st.session_state["acooc_end_date"] = _end
            st.rerun()
        _pcol1, _pcol3, _pcolall = st.columns(3)
        with _pcol1:
            if st.button("Last month", key="acooc_preset_1m", use_container_width=True):
                _acooc_set_range(30)
        with _pcol3:
            if st.button("Last 3 months", key="acooc_preset_3m", use_container_width=True):
                _acooc_set_range(90)
        with _pcolall:
            if st.button("All", key="acooc_preset_all", use_container_width=True):
                _acooc_set_range(None)
        # seed once, then let the widgets read from session_state (the preset
        # buttons set it). No value= arg → no "default value but also set via
        # Session State" warning.
        st.session_state.setdefault("acooc_start_date", default_start)
        st.session_state.setdefault("acooc_end_date", default_end)
        col_start, col_end = st.columns(2)
        with col_start:
            start_date = st.date_input(
                "Start", min_value=min_date,
                max_value=max_date, key="acooc_start_date",
            )
        with col_end:
            end_date = st.date_input(
                "End", min_value=min_date,
                max_value=max_date, key="acooc_end_date",
            )
        if end_date <= start_date:
            st.warning("End date must be after start date.")

        # LolliPop settings: drawn under "Run deconvolution" (Deconvolution
        # settings); their kept values are read here (2026-10-09)
        bootstraps = _BOOTSTRAPS.get(st.session_state.get("acooc_bootstrap", "Standard"), 100)
        bandwidth = _BANDWIDTHS.get(st.session_state.get("acooc_bandwidth", "Narrow"), 10)

        st.markdown("---")

        # scanner state
        scanner_results = st.session_state.get("acooc_scanner_results", {})
        scanner_panels = st.session_state.get("acooc_scanner_panels", {})

        # is anything currently running? (guards Run button)
        # A task counts as "running" only if it's in a live state AND its result
        # hasn't been collected yet. Celery reports expired/unknown task IDs as
        # PENDING forever, so we cross-check against the results dicts to avoid
        # a stale PENDING keeping the button disabled after everything finished.
        def _any_running():
            _ss = st.session_state
            _fl = _ss.get("acooc_failed", {})
            _checks = [(_stg, _ss.get(_tk, {}), _ss.get(_rk, {}))
                       for _stg, _tk, _rk in _RUN_STAGES]
            for _stg, _tasks, _results in _checks:
                for _loc, _t in _tasks.items():
                    if _loc in _results or _loc in _fl.get(_stg, {}):
                        continue  # collected, failed or stopped — not running
                    if not _t:
                        continue
                    _state = celery_app.AsyncResult(_t).state
                    # PENDING/STARTED/RETRY without a collected result = running.
                    # The results cross-check above already skipped tasks whose
                    # results we have, so a stale expired-PENDING that already
                    # produced a result won't reach here. This keeps the Run
                    # button disabled while work is genuinely in flight.
                    if _state in ("PENDING", "STARTED", "RETRY"):
                        return True
            return False
        _busy = _any_running() or bool(st.session_state.get("acooc_trigger_run"))

        # ── Step 5: Run analysis ──────────────────────────────────────────────
        can_run = (
            len(all_selected_variants) >= 2
            and len(selected_locations) >= 1
            and end_date > start_date
            and not _busy
        )
        # ── timing estimate (measured 2026-11-02, _run_estimate) ──────────
        if end_date > start_date and selected_locations:
            _days = (end_date - start_date).days
            _n_dates = max(1, int(round(_days * 2 / 7)))       # ~2 samples a week
            _n_locs = len(selected_locations)
            _est = _run_estimate(_n_dates, _n_locs)
            _what = (f"{_n_dates} sampling dates × {_n_locs} {'city' if _n_locs == 1 else 'cities'}"
                     + (f", {_est['parallel']} at a time" if _est["rounds"] > 1 else ""))
            _line = (f"⏱ Panel check {_dur(_est['panel'])} · then the deep scan "
                     f"{_dur(_est['scan'])} ({_what})")
            # the levels follow the measurements of 2026-12-03 (_run_estimate):
            # 6 weeks ~5 min, 12 weeks ~10 min, nothing measured beyond
            _long = _days > 84
            if _est["scan"] <= 300 and not _long:
                st.caption(_line)
            elif _est["scan"] <= 600 and not _long:
                st.info(_line + ". Runs in the background; you can keep working.")
            else:
                st.warning(_line + (". Not tested beyond 12 weeks" if _long else "")
                           + ". A shorter date range or fewer cities gives results sooner.")

        _step_label(5, "Run analysis", done=has_run, active=not has_run and can_run)
        # 2026-10-09: results belong to one run. Only locations added (same
        # panel and dates) -> they join the current run, the rest stays; a
        # changed panel or dates -> a new run, which asks before clearing.
        _scope = _run_scope(selected_locations, all_selected_variants, start_date, end_date)
        _short = lambda l: l.split("(")[0].strip()
        if _scope["mode"] == "add":
            _nl = _scope["new_locs"]
            _run_label = ("▶ Add " + " and ".join(_short(l) for l in _nl) + " to the run"
                          if len(_nl) <= 2 else f"▶ Add {len(_nl)} cities to the run")
            _run_note = "keeps the current results"
        elif _scope["mode"] == "panel":
            # 2026-11-04: the panel check, then the deconvolution by itself;
            # the deep scan (slow on long dates) stays, with its own button
            _run_label = "▶ Re-run with the new panel"
            _run_note = ("panel " + _panel_diff(_scope["ran_panel"], all_selected_variants)
                         + " · panel check, then the deconvolution · the deep scan stays "
                         "(Re-run deep scan to update it)")
        elif _scope["mode"] == "new":
            _run_label, _run_note = "▶ Start a new run", "asks before clearing the current results"
        else:
            _run_label, _run_note = "▶ Run analysis", "panel check for all cities"
        # one highlighted button at a time (2026-10-09): Run is it when there
        # is no run yet or the left side changed, and nothing is running
        _run_next = (_scope["mode"] in ("first", "panel") or _scope["pending"]) and not _busy
        if st.button(
            _run_label,
            type="primary" if _run_next else "secondary",
            disabled=not can_run,
            key="acooc_run_button",
            use_container_width=True,
            help="Runs the panel check. Deconvolution and the deep scan have their "
                 "own buttons above the results."
                 if not _busy else "Wait for the current analysis to finish, or stop it.",
        ):
            if _scope["mode"] == "add":
                st.session_state["acooc_trigger_add"] = list(_scope["new_locs"])
            elif _scope["mode"] == "panel":
                st.session_state["acooc_trigger_panel"] = (
                    list(_scope["ran_locs"]) + list(_scope["new_locs"]))
                st.session_state["acooc_chain_deconv"] = True
            elif _scope["mode"] == "new":
                _ss = st.session_state
                _clears = [f"panel check ({', '.join(_short(l) for l in _scope['ran_locs'])})"]
                if _ss.get("location_results"):
                    _clears.append("deconvolution (" + ", ".join(
                        _short(l) for l in _ss["location_results"]) + ")")
                if _ss.get("acooc_scanner_results"):
                    _clears.append("deep scan and cross-check (" + ", ".join(
                        _short(l) for l in _ss["acooc_scanner_results"]) + ")")
                if _ss.get("acooc_covvfit_results"):
                    _clears.append("CovvFit")
                _confirm_new_run(_scope["reasons"], _clears)
            else:
                st.session_state["acooc_trigger_run"] = True
        st.caption(_run_note if not _busy
                   else "⟳ analysis in progress… (Stop is above the results)")
    # ── Right column: all outputs ─────────────────────────────────────────────
    with col_results:

        # adding locations to the current run (2026-10-09): same panel and
        # dates, so the per-location results stay; the new locations get the
        # parts the others had, and the cross-check is redone for all
        if st.session_state.get("acooc_trigger_add"):
            _add = [l for l in st.session_state.pop("acooc_trigger_add")
                    if l not in (st.session_state.get("acooc_cooc_tasks") or {})]
            _ss = st.session_state
            _rd0, _rd1 = _ss.get("acooc_ran_dates")
            _rp = list(_ss.get("acooc_ran_panel") or [])
            _had_deconv = bool(_ss.get("acooc_location_tasks"))
            _had_scan = bool(_ss.get("acooc_scanner_tasks")) or bool(_ss.get("acooc_want_scan"))
            _bs, _bw = _ss.get("acooc_deconv_settings") or (bootstraps, bandwidth)
            for loc in _add:
                _ss["acooc_cooc_tasks"][loc] = celery_app.send_task(
                    "tasks.run_cooc_completeness_lapis",
                    kwargs={"location": loc, "start_date": _rd0, "end_date": _rd1,
                            "variants": _rp}).id
                if _had_deconv:
                    _ss["acooc_location_tasks"][loc] = celery_app.send_task(
                        "tasks.run_deconvolve_lapis",
                        kwargs={"location": loc, "start_date": _rd0, "end_date": _rd1,
                                "variants": list(_ss.get("acooc_deconv_panel") or _rp),
                                "bootstraps": _bs, "bandwidth": _bw}).id
            _ss["acooc_ran_locations"] = sorted(set(_ss.get("acooc_ran_locations") or []) | set(_add))
            if _had_scan:
                # the new locations' deep scans start when their panel check
                # is in; the cross-check (every scan x every location) starts over
                _ss["acooc_want_scan"] = True
                _cancel_unfinished({"cross-check"})
                _ss["acooc_xcheck_tasks"] = {}
                _ss["acooc_xcheck_results"] = {}
                _ss.pop("acooc_xcheck_found_in", None)
                (_ss.get("acooc_failed") or {}).pop("cross-check", None)
            for _k in ("completeness", "deconvolution", "scanner"):
                _ss.setdefault("acooc_phase_t0", {}).pop(_k, None)
            _names = ", ".join(l.split("(")[0].strip() for l in _add)
            _parts = ["panel check"] + (["deconvolution"] if _had_deconv else []) + (
                ["deep scan"] if _had_scan else [])
            _ss["acooc_notice"] = (
                f"{_names} added to the run: " + ", ".join(_parts) + " running"
                + ("; the cross-check will be redone for all cities once every deep "
                   "scan is in" if _had_scan else "") + ".")
            logger.info(f"Added to the run: {_add}")

        # the panel changed, same dates (2026-10-23): only the panel check runs
        # again, for the run's cities (and any city added on the left); the
        # deconvolution, deep scan and CovvFit stay and say they were made
        # with the previous panel
        if st.session_state.get("acooc_trigger_panel"):
            _locs = list(dict.fromkeys(st.session_state.pop("acooc_trigger_panel")))
            _ss = st.session_state
            _rd0, _rd1 = _ss.get("acooc_ran_dates")
            _cancel_unfinished({"completeness"})
            _ss["acooc_cooc_tasks"] = {
                loc: celery_app.send_task(
                    "tasks.run_cooc_completeness_lapis",
                    kwargs={"location": loc, "start_date": _rd0, "end_date": _rd1,
                            "variants": all_selected_variants}).id
                for loc in _locs}
            _ss["acooc_cooc_results"] = {}
            (_ss.get("acooc_failed") or {}).pop("completeness", None)
            _old = list(_ss.get("acooc_ran_panel") or [])
            _ss["acooc_ran_panel"] = sorted(all_selected_variants)
            _ss["acooc_ran_locations"] = sorted(_locs)
            _ss.setdefault("acooc_phase_t0", {})["completeness"] = time.time()
            _ss["acooc_section"] = "Deconvolution"
            _ss["acooc_notice"] = ("Panel check running again with the panel "
                                   + _panel_diff(_old, all_selected_variants)
                                   + ("; the deconvolution follows when it is in" if
                                      _ss.get("acooc_chain_deconv") else
                                      "; the deconvolution is kept")
                                   + "; the deep scan is kept (Re-run deep scan to update it).")
            logger.info(f"Panel check re-run: {_panel_diff(_old, all_selected_variants)}")

        # task submission
        if st.session_state.get("acooc_trigger_run"):
            st.session_state["acooc_trigger_run"] = False
            st.session_state.pop("acooc_notice", None)
            # a new run: whatever the previous one still has running is cancelled
            _cancel_unfinished()
            # ▶ Run = completeness only (2026-10-08). Deconvolution, the deep
            # scan (+ cross-check) and CovvFit start from their buttons, with
            # the cities, panel and dates saved here (acooc_ran_*).
            cooc_tasks = {}
            for loc in selected_locations:
                cooc_task = celery_app.send_task(
                    "tasks.run_cooc_completeness_lapis",
                    kwargs={
                        "location": loc,
                        "start_date": start_date.isoformat(),
                        "end_date": end_date.isoformat(),
                        "variants": all_selected_variants,
                    }
                )
                cooc_tasks[loc] = cooc_task.id
                logger.info(f"Submitted task {cooc_task.id} for {loc}")

            st.session_state["acooc_location_tasks"] = {}
            st.session_state["acooc_deconv_settings"] = None
            st.session_state["acooc_deconv_panel"] = None
            st.session_state["acooc_want_scan"] = False
            st.session_state["acooc_stopped"] = False
            st.session_state["acooc_section"] = "Deconvolution"
            st.session_state["acooc_ran_panel"] = sorted(all_selected_variants)
            st.session_state["acooc_ran_locations"] = sorted(selected_locations)
            st.session_state["acooc_ran_dates"] = (start_date.isoformat(), end_date.isoformat())
            st.session_state["location_results"] = {}
            st.session_state["acooc_cooc_tasks"] = cooc_tasks
            st.session_state["acooc_cooc_results"] = {}
            # clear scanner state too so it re-scans fresh (was showing stale 6/6)
            st.session_state["acooc_scanner_results"] = {}
            st.session_state["acooc_failed"] = {}
            st.session_state["acooc_scanner_tasks"] = {}
            st.session_state["acooc_scanner_panels"] = {}
            st.session_state["acooc_xcheck_tasks"] = {}
            st.session_state["acooc_xcheck_results"] = {}
            st.session_state["acooc_covvfit_tasks"] = {}
            st.session_state["acooc_covvfit_results"] = {}
            # start times of the two progress phases (for "time left")
            st.session_state["acooc_phase_t0"] = {"completeness": time.time()}
            # reset bucket expand flags so scanner starts collapsed on a new run
            st.session_state["acooc_exp_missing"] = False
            st.session_state["acooc_exp_sub"] = False

        from components.multi_location_results import (
            render_single_location_result,
            render_location_progress,
        )

        location_tasks = st.session_state.get("acooc_location_tasks", {})

        if not st.session_state.get("acooc_cooc_tasks"):
            # before a run (2026-10-09): the same tabs as after one. The
            # look-up works without a run (★ markers and relatives come from
            # the pango tree; "Check in data" needs a run's cities); the
            # other tabs say what fills them.
            _sec0 = _render_section_tabs({"label:Deconvolution": "LolliPop ○ · CovvFit ○",
                                          "Lineages": " ○"})
            st.markdown("<hr style='margin:2px 0 10px;opacity:.12;'>", unsafe_allow_html=True)
            if _sec0 == "Assess":
                # no run needed: the left side's cities, dates and panel; the
                # worker reads each sample's coverage itself, the heatmaps read
                # LAPIS, regions from ★ markers
                render_assess(pango_loader=cached_get_pango_loader(), client=wiseLoculus,
                              panel=all_selected_variants,
                              cities=list(selected_locations),
                              start_date=start_date.isoformat(),
                              end_date=end_date.isoformat(), celery_app=celery_app,
                              clinical=_explorer_clinical(start_date.isoformat(),
                                                          end_date.isoformat()),
                              pango_parent=st.session_state.get("acooc_pango_parent"),
                              scanner_results={})
            else:
                st.info({
                    "Deconvolution": "Press ▶ Run (on the left). You then get, in this order: "
                                     "your panel checked in the data, the variant shares "
                                     "over time (LolliPop), and CovvFit's growth advantages.",
                    "Lineages": "Available after ▶ Run: the deep scan for what is outside "
                                "your panel, and the tree of every lineage per city.",
                }[_sec0])
        else:
            # The run line (2026-10-09, replaces the "re-run needed" warnings):
            # what the results belong to, and how the left side differs.
            _scope = _run_scope(selected_locations, all_selected_variants, start_date, end_date)
            _sh = lambda l: l.split("(")[0].strip()
            _rl = list(st.session_state.get("acooc_cooc_tasks") or {})
            _rdates = st.session_state.get("acooc_ran_dates") or ("", "")
            _tags = []
            if _scope["new_locs"]:
                _tags.append(", ".join(_sh(l) for l in _scope["new_locs"]) + " not in the run yet")
            _tags += _scope["reasons"]
            # the pango tree the run's panel checks used (worker) vs the tree in
            # use now (2026-10-09)
            try:
                from api.pango_loader import tree_info as _ti
                _now_tree = _ti()
                _used = {(r or {}).get("pango_tree", {}).get("id"): (r or {}).get("pango_tree", {})
                         for r in (st.session_state.get("acooc_cooc_results") or {}).values()
                         if (r or {}).get("pango_tree")}
                _other = [t for i, t in _used.items() if i and i != _now_tree["id"]]
                if _other:
                    _tags.append("run used another pango tree ("
                                 + (_fmt_day(_other[0].get("tree_updated")) or "older")
                                 + "): re-run to use the current one")
            except Exception:
                pass
            st.markdown(
                "<div style='display:flex;flex-wrap:wrap;gap:8px;align-items:center;"
                "font-size:13px;background:#F6F5F1;border-radius:8px;padding:6px 10px;"
                "margin-bottom:6px;'><b>Run</b>"
                f"<span>{', '.join(_sh(l) for l in _rl)} · "
                f"{len(st.session_state.get('acooc_ran_panel') or [])} variants · "
                f"{str(_rdates[0])[:10]} – {str(_rdates[1])[:10]}</span>"
                + "".join(f"<span style='font-size:11.5px;padding:1px 8px;border-radius:8px;"
                          f"background:#FAEEDA;color:#854F0B;'>{t}</span>" for t in _tags)
                + "</div>", unsafe_allow_html=True)
            if st.session_state.get("acooc_notice"):
                st.caption(st.session_state["acooc_notice"])
            # collect completed results — track if anything new arrives this cycle
            _new_collected = False
            # failed tasks: {stage: {city: message}}. A failed task is "ready" but
            # has no result; without recording it the poller saw it as a fresh
            # result on every tick and reran the whole page every 3 s forever
            # (flickering, clicks lost).
            _failed = st.session_state.setdefault("acooc_failed", {})

            def _fail(stage, loc, err):
                _failed.setdefault(stage, {})[loc] = str(err)[:300]
                logger.error(f"{stage} task failed for {loc}: {err}")

            # ── the run's saved settings: every button below uses them, never
            #    the sidebar as it is now (2026-10-08). Before, the deep scan
            #    and cross-check read the sidebar when they started, so a panel
            #    or date change during a run gave a city a scan for other
            #    settings than its graph. ──────────────────────────────────────
            location_names = list(st.session_state.get("acooc_cooc_tasks", {}).keys())
            _run_panel = list(st.session_state.get("acooc_ran_panel") or all_selected_variants)
            _run_d0, _run_d1 = (st.session_state.get("acooc_ran_dates")
                                or (start_date.isoformat(), end_date.isoformat()))
            # the found lineages' check reads at least check.weekly_days back
            # (2026-10-27), for the weekly grade; cells keep the chosen dates
            from process.national import check_start as _check_start, trim_check as _trim_check
            _check_d0 = _check_start(_run_d0, _run_d1)

            def _stage_open(stage, tkey, rkey):
                """Cities whose task of this stage was started and is not yet
                collected, failed or stopped."""
                _t = st.session_state.get(tkey, {}) or {}
                _r = st.session_state.get(rkey, {}) or {}
                _f = _failed.get(stage, {})
                return [l for l, tid in _t.items() if tid and l not in _r and l not in _f]

            # ── Buttons (2026-10-08): each sits in the tab where its result
            #    appears (Deconvolution, CovvFit: Deconvolution tab; deep scan:
            #    Lineages tab); ■ Stop in the progress box. ─────────────────────
            def _btn_deconv():
                _open = _stage_open(*_RUN_STAGES[1])
                _label = "Run deconvolution" if not location_tasks else "Re-run deconvolution"
                _lr = st.session_state.get("location_results") or {}
                _used = st.session_state.get("acooc_deconv_settings")
                _changed = bool(location_tasks and _used
                                and tuple(_used) != (bootstraps, bandwidth))
                # the panel the deconvolution was made with (2026-10-23; older
                # results: the run's panel) vs the panel on the left now
                _dpan = list(st.session_state.get("acooc_deconv_panel") or _run_panel)
                _pchg = bool(location_tasks) and set(_dpan) != set(all_selected_variants)
                if _scope["pending"]:
                    _why = _scope["block"]
                elif _open:
                    _why = "Running for " + ", ".join(_l.split("(")[0].strip() for _l in _open)
                elif _pchg:
                    _why = ("Made with the previous panel (now "
                            + _panel_diff(_dpan, all_selected_variants) + "): re-run to apply")
                elif _changed:
                    _why = (f"Settings changed since the last deconvolution ({_used[0]} → "
                            f"{bootstraps} bootstraps, bandwidth {_used[1]} → {bandwidth}): "
                            "re-run to apply")
                elif _lr:
                    _why = "Done for " + ", ".join(_l.split("(")[0].strip() for _l in _lr)
                else:
                    _why = f"{bootstraps} bootstraps, bandwidth {bandwidth} (settings below)"
                # the next step when the panel check is in and there is no
                # deconvolution yet, or its settings changed (2026-10-09)
                _next = (not _scope["pending"] and not _outstanding
                         and ((not location_tasks) or _changed or _pchg))
                _clicked = st.button(_label, key="acooc_btn_deconv", use_container_width=True,
                             type="primary" if _next else "secondary",
                             disabled=bool(_open) or _scope["pending"],
                             help=("Running…" if _open else
                                   f"LolliPop per city ({bootstraps} bootstraps, "
                                   f"bandwidth {bandwidth})."))
                st.caption(_why)
                with st.expander("Deconvolution settings", expanded=False, icon=_SETTINGS_ICON):
                    _kept("radio", "Bootstrap iterations", "acooc_bootstrap", "Standard",
                          options=list(_BOOTSTRAPS),
                          format_func=lambda k: f"{k} · {_BOOTSTRAPS[k]} bootstraps")
                    _kept("radio", "Bandwidth", "acooc_bandwidth", "Narrow",
                          options=list(_BANDWIDTHS),
                          format_func=lambda k: f"{k} · bandwidth {_BANDWIDTHS[k]}")
                if _clicked:
                    _new = {}
                    for _l in location_names:
                        _new[_l] = celery_app.send_task(
                            "tasks.run_deconvolve_lapis",
                            kwargs={"location": _l, "start_date": _run_d0,
                                    "end_date": _run_d1,
                                    # the panel on the left now, not the panel
                                    # check's (2026-10-23): deconvolution needs
                                    # no panel check
                                    "variants": sorted(all_selected_variants),
                                    "bootstraps": bootstraps, "bandwidth": bandwidth}).id
                    st.session_state["acooc_location_tasks"] = _new
                    st.session_state["location_results"] = {}
                    st.session_state["acooc_deconv_settings"] = (bootstraps, bandwidth)
                    st.session_state["acooc_deconv_panel"] = sorted(all_selected_variants)
                    _failed.pop("deconvolution", None)
                    st.session_state.setdefault("acooc_phase_t0", {})["deconvolution"] = time.time()
                    logger.info(f"Deconvolution submitted for {len(_new)} location(s)")
                    st.rerun()

            def _variant_colors():
                """{variant: '#rrggbb'}: the deconvolution plots' colours (one per
                variant, the same in every location), as hex for covvfit."""
                from components.multi_location_results import build_variant_color_map
                cm = build_variant_color_map(st.session_state.get("location_results", {}) or {},
                                             location_names)
                out = {}
                for v, c in cm.items():
                    c = str(c).strip()
                    if c.startswith("rgb"):
                        try:
                            r, g, b = [int(float(x)) for x in
                                       c[c.index("(") + 1:c.index(")")].split(",")[:3]]
                            c = f"#{r:02x}{g:02x}{b:02x}"
                        except Exception:
                            continue
                    out[v] = c
                return out

            def _btn_covvfit():
                """CovvFit (2026-10-09): growth advantages of the panel variants
                from the locations whose deconvolution is in. Settings in a
                closed expander under the button."""
                _open = _stage_open(*_RUN_STAGES[4])
                _lr = st.session_state.get("location_results", {}) or {}
                # the button waits for the run's deconvolution (workflow; the
                # colours come from it); covvfit gets the chosen locations
                _ready = (any(l in _lr for l in location_names)
                          and not _stage_open(*_RUN_STAGES[1]))
                _done = _ALL in (st.session_state.get("acooc_covvfit_results") or {})
                _h = int(st.session_state.get("acooc_covvfit_horizon", 60))  # kept (_kept)
                # covvfit fits from (run end - past days) to the run end, not the
                # run's window: a run is often a month, too short for a stable fit
                # with several variants (2026-10-09). The worker fetches the
                # deconvolution for that period itself.
                _past = int(st.session_state.get("acooc_covvfit_past", 180))
                # locations (2026-10-09): covvfit's advantages are shared by the
                # locations it gets, so all available ones by default; the
                # run's own are the only ones whose panel was checked
                try:
                    _all_locs = [str(x) for x in (cached_fetch_locations() or [])]
                except Exception:
                    _all_locs = []
                _all_locs = _all_locs or list(location_names)
                st.session_state.setdefault("acooc_covvfit_locs", list(_all_locs))
                _cv_locs = [l for l in st.session_state["acooc_covvfit_locs"] if l in _all_locs]
                from datetime import date as _date, timedelta as _td
                _cv_d0 = (_date.fromisoformat(str(_run_d1)[:10]) - _td(days=_past)).isoformat()
                _cv_panel = sorted(st.session_state.get("acooc_deconv_panel") or _run_panel)
                _now_cvf = (tuple(sorted(_cv_locs)), _past, _h, tuple(_cv_panel))
                _used_cvf = st.session_state.get("acooc_covvfit_used")
                _changed_cvf = bool(_done and _used_cvf
                                    and tuple(tuple(x) if isinstance(x, list) else x
                                              for x in _used_cvf) != _now_cvf)
                if _scope["pending"]:
                    _why = _scope["block"]
                elif _open:
                    _why = "Running"
                elif not _ready:
                    _why = "Waits for the deconvolution"
                elif _changed_cvf:
                    _why = "Settings changed since the last CovvFit: re-run to apply"
                elif not _cv_locs:
                    _why = "Choose cities in the settings below"
                elif _done:
                    _why = (f"Done · {len((st.session_state.get('acooc_covvfit_results') or {}).get(_ALL, {}).get('locations') or [])}"
                            f" city/cities")
                else:
                    _why = f"{len(_cv_locs)} {'city' if len(_cv_locs) == 1 else 'cities'}, {_past} days back"
                if st.button("Re-run CovvFit" if _done else "Run CovvFit",
                             key="acooc_btn_covvfit", use_container_width=True,
                             type=("primary" if _changed_cvf and not _scope["pending"]
                                   and not _outstanding else "secondary"),
                             disabled=(bool(_open) or not _ready or not _cv_locs
                                       or _scope["pending"]),
                             help=("Running…" if _open else
                                   "Available once the deconvolution is done." if not _ready else
                                   "Choose at least one city in CovvFit settings."
                                   if not _cv_locs else
                                   f"Growth advantage of each panel variant, shared by "
                                   f"{len(_cv_locs)} {'city' if len(_cv_locs) == 1 else 'cities'}; "
                                   f"fits {_cv_d0} – {str(_run_d1)[:10]}, predicts "
                                   f"{_h} days ahead.")):
                    _tid = celery_app.send_task(
                        "tasks.run_covvfit_lapis",
                        kwargs={"locations": _cv_locs, "start_date": _cv_d0,
                                "end_date": _run_d1, "variants": _cv_panel,
                                "horizon": _h, "colors": _variant_colors()}).id
                    st.session_state["acooc_covvfit_tasks"] = {_ALL: _tid}
                    st.session_state["acooc_covvfit_used"] = list(_now_cvf)
                    st.session_state["acooc_covvfit_results"] = {}
                    _failed.pop("covvfit", None)
                    st.session_state.setdefault("acooc_phase_t0", {}).pop("covvfit", None)
                    logger.info(f"CovvFit submitted for {len(_cv_locs)} location(s)")
                    st.rerun()
                st.caption(_why)
                with st.expander("CovvFit settings", expanded=False, icon=_SETTINGS_ICON):
                    _kept("multiselect", "Cities", "acooc_covvfit_locs", list(_all_locs),
                                   options=_all_locs,
                                   help="covvfit fits one growth advantage per variant, "
                                        "shared by these cities: more cities, "
                                        "narrower ranges. Each takes its own "
                                        "deconvolution over the period below.")
                    _unchecked = [l for l in _cv_locs if l not in location_names]
                    if _unchecked:
                        st.caption(
                            "The panel check covered only "
                            + ", ".join(l.split("(")[0].strip() for l in location_names)
                            + ". A city where the panel misses a variant biases the "
                            "shared advantages: check the others first, or leave them out.")
                    _kept("slider", "Days of past data to fit", "acooc_covvfit_past", 180,
                              min_value=30, max_value=365, step=1,
                              help="Counted back from the run's end date. Longer than a "
                                   "typical run on purpose: a month of samples is too "
                                   "short for a stable fit with several variants.")
                    _kept("slider", "Days to predict after the last date",
                              "acooc_covvfit_horizon", 60, min_value=7, max_value=120, step=1,
                              help="covvfit's --horizon.")

            def _btn_scan():
                _scan_req = (bool(st.session_state.get("acooc_want_scan"))
                             or bool(st.session_state.get("acooc_scanner_tasks")))
                _scan_stopped = [l for l, m in _failed.get("scanner", {}).items()
                                 if m == _STOPPED]
                _xc_stopped = any(m == _STOPPED for m in _failed.get("cross-check", {}).values())
                _resume = bool(_scan_stopped) or _xc_stopped
                _wait_graph = _cooc_outstanding and not _scan_req
                _done = (bool(st.session_state.get("acooc_xcheck_tasks"))
                         and not _stage_open(*_RUN_STAGES[2])
                         and not _stage_open(*_RUN_STAGES[3]))
                # 2026-10-23: the deep scan reads what the panel check's panel
                # doesn't explain, so it follows the panel check's panel. Panel
                # changed on the left -> re-run the panel check first; a scan
                # made with an older panel stays and can be re-run.
                _left_new = set(all_selected_variants) != set(_run_panel)
                _sp = st.session_state.get("acooc_scanner_panels") or {}
                _scan_old = _done and any(set(p) != set(_run_panel) for p in _sp.values())
                _old_pan = next((p for p in _sp.values() if set(p) != set(_run_panel)), [])
                if _scope["pending"]:
                    _why = _scope["block"]
                elif _left_new and not _scan_req:
                    _why = ("Panel changed (" + _panel_diff(_run_panel, all_selected_variants)
                            + "): re-run the panel check first (▶ on the left)")
                elif _scan_old and _cooc_outstanding:
                    _why = "Made with the previous panel: re-run once the panel check is in"
                elif _scan_old:
                    _why = ("Made with the previous panel (now "
                            + _panel_diff(_old_pan, _run_panel) + "): re-run to update")
                elif _wait_graph:
                    _why = "Waits for the panel check of every city"
                elif _resume:
                    _why = "Stopped: resumes the stopped locations, then the cross-check"
                elif _scan_req and _done:
                    _why = "Done for " + ", ".join(
                        _l.split("(")[0].strip() for _l in st.session_state.get("acooc_scanner_results") or {})
                elif _scan_req:
                    _why = ("Running: the lineages it finds appear when the cross-check "
                            "ends (progress above)")
                else:
                    # how long (2026-11-02): the run's dates and cities
                    _crs = st.session_state.get("acooc_cooc_results") or {}
                    _nd = max([len((r or {}).get("dates") or []) for r in _crs.values()] or [0])
                    if not _nd:
                        _rd = st.session_state.get("acooc_ran_dates") or (start_date.isoformat(),
                                                                          end_date.isoformat())
                        _nd = max(1, int(round((datetime.fromisoformat(str(_rd[1])[:10])
                                                - datetime.fromisoformat(str(_rd[0])[:10])).days
                                               * 2 / 7)))
                    _nl = len(st.session_state.get("acooc_cooc_tasks") or {}) or len(selected_locations)
                    _why = ("Looks outside your panel in every city · "
                            + _dur(_run_estimate(_nd, _nl)["scan"]))
                if st.button("Resume deep scan" if _resume else
                             "Re-run deep scan" if _scan_old else "Run deep scan",
                             key="acooc_btn_scan", use_container_width=True,
                             type="primary" if (_scan_old and not _outstanding) else "secondary",
                             disabled=(_wait_graph
                                       or (_scan_req and not _resume and not _scan_old)
                                       or (_scan_old and _cooc_outstanding)
                                       or (_left_new and not _scan_req)
                                       or _scope["pending"]),
                             help=("Waits for the panel check of every city."
                                   if _wait_graph else
                                   ("Done for these results; press ▶ Run for new ones."
                                    if _done else "Running: every city, then the cross-check.")
                                   if _scan_req and not _resume else
                                   "Looks for variants outside your panel in every city; "
                                   "the cross-check follows.")):
                    _cancel_unfinished({"cross-check"})
                    if _scan_old:
                        # made with an older panel: every city scans again
                        _cancel_unfinished({"scanner"})
                        st.session_state["acooc_scanner_tasks"] = {}
                        st.session_state["acooc_scanner_results"] = {}
                        st.session_state["acooc_scanner_panels"] = {}
                        _failed.pop("scanner", None)
                        st.session_state.setdefault("acooc_phase_t0", {}).pop("scanner", None)
                    # after a Stop: the stopped locations scan again; the
                    # cross-check (it needs every scan) starts over
                    _st = st.session_state.get("acooc_scanner_tasks", {})
                    for _l in _scan_stopped:
                        _st.pop(_l, None)
                        _failed.get("scanner", {}).pop(_l, None)
                    _failed.pop("cross-check", None)
                    st.session_state["acooc_xcheck_tasks"] = {}
                    st.session_state["acooc_xcheck_results"] = {}
                    st.session_state["acooc_want_scan"] = True
                    st.session_state["acooc_stopped"] = False
                    st.rerun()
                st.caption(_why)

            def _btn_stop():
                if st.button("■ Stop", key="acooc_btn_stop", use_container_width=True,
                             help="Cancels every task of this run that hasn't finished. "
                                  "Results already in stay."):
                    _ids = []
                    for _stg, _tk, _rk in _RUN_STAGES:
                        for _l in _stage_open(_stg, _tk, _rk):
                            _ids.append(st.session_state[_tk][_l])
                            _failed.setdefault(_stg, {})[_l] = _STOPPED
                    if _ids:
                        # terminate=True also ends tasks already running
                        # (the worker runs Celery's default prefork pool)
                        celery_app.control.revoke(_ids, terminate=True)
                    st.session_state["acooc_want_scan"] = False
                    st.session_state["acooc_stopped"] = True
                    logger.info(f"Stop: revoked {len(_ids)} task(s)")
                    st.rerun()

            # deconvolution results
            _loc_res = st.session_state.get("location_results", {})
            for _loc, _tid in list(location_tasks.items()):
                if _loc not in _loc_res and _loc not in _failed.get("deconvolution", {}):
                    _t = celery_app.AsyncResult(_tid)
                    if _t.ready():
                        try:
                            _loc_res[_loc] = _t.get()
                            st.session_state["location_results"] = _loc_res
                        except Exception as _e:
                            _fail("deconvolution", _loc, _e)
                        _new_collected = True

            # CovvFit result (one task for all locations, 2026-10-09)
            _cvr_all = st.session_state.setdefault("acooc_covvfit_results", {})
            for _k, _tid in list((st.session_state.get("acooc_covvfit_tasks") or {}).items()):
                if _tid and _k not in _cvr_all and _k not in _failed.get("covvfit", {}):
                    _t = celery_app.AsyncResult(_tid)
                    if _t.ready():
                        try:
                            _cvr_all[_k] = _t.get()
                        except Exception as _e:
                            _fail("covvfit", _k, _e)
                        _new_collected = True

            # scanner results
            scanner_tasks_map = st.session_state.get("acooc_scanner_tasks", {})
            for _loc, _tid in list(scanner_tasks_map.items()):
                if _loc not in scanner_results and _loc not in _failed.get("scanner", {}):
                    _t = celery_app.AsyncResult(_tid)
                    if _t.ready():
                        try:
                            scanner_results[_loc] = _t.get()
                            st.session_state["acooc_scanner_results"] = scanner_results
                            logger.info(f"Scanner results collected for {_loc}")
                        except Exception as _e:
                            _fail("scanner", _loc, _e)
                        _new_collected = True

            # cooc results + auto-submit scanner
            _cooc_res = st.session_state.get("acooc_cooc_results", {})
            _scanner_tasks = st.session_state.get("acooc_scanner_tasks", {})
            try:
                _ref_locs = [str(x) for x in (cached_fetch_locations() or [])]
            except Exception:
                _ref_locs = list(location_names)
            for _loc, _tid in list(st.session_state.get("acooc_cooc_tasks", {}).items()):
                if _loc not in _cooc_res and _loc not in _failed.get("completeness", {}):
                    _t = celery_app.AsyncResult(_tid)
                    if _t.ready():
                        try:
                            _cooc_res[_loc] = _t.get()
                            st.session_state["acooc_cooc_results"] = _cooc_res
                        except Exception as _e:
                            _fail("completeness", _loc, _e)
                        _new_collected = True
            # phase 2 — the deep scan: the worker reads today's positions plus
            # those where the data shows a mutation and runs the scanner on them
            # (scope.data_positions; the graph stays on phase 1). Only after
            # "Run deep scan" was pressed, which is possible once completeness
            # is in for every location (2026-10-08: was per location as soon as
            # its own completeness was in). All locations start together, with
            # the run's saved settings. The task doesn't use the completeness
            # result; the wait is for the workflow (look at the graph, then decide).
            if st.session_state.get("acooc_want_scan"):
                for _loc in location_names:
                    if (_loc in _cooc_res
                            and _loc not in _scanner_tasks
                            and _loc not in scanner_results):
                        _stask = celery_app.send_task(
                            "tasks.run_cooc_deep_scan_lapis",
                            kwargs={
                                "location": _loc,
                                "start_date": _run_d0,
                                "end_date": _run_d1,
                                "check_start_date": _check_d0,
                                "variants": _run_panel,
                                # error hotspots come from every available
                                # location, not only the run's cities
                                "reference_locations": _ref_locs,
                            }
                        )
                        _scanner_tasks[_loc] = _stask.id
                        scanner_panels[_loc] = list(_run_panel)
                        logger.info(f"Submitted deep scan for {_loc}")
            st.session_state["acooc_scanner_tasks"] = _scanner_tasks
            st.session_state["acooc_scanner_panels"] = scanner_panels

            # ── phase 3: cross-check (2026-10-02) ─────────────────────────────
            # A lineage the deep scan named in SOME city is checked by its ★
            # markers in EVERY city (the panel's check). A city's scan names a
            # lineage only from reads with >= 2 mutations beyond the panel, so a
            # young sublineage of a panel variant (PQ.16.1.1 under NB.1.8.1 in
            # Basel: one extra mutation per read) stayed "–" although its marker
            # was on 44 % of the reads.
            _xt = st.session_state.setdefault("acooc_xcheck_tasks", {})
            _xr = st.session_state.setdefault("acooc_xcheck_results", {})
            for _ln, _tid in list(_xt.items()):
                if _ln not in _xr and _ln not in _failed.get("cross-check", {}):
                    _t = celery_app.AsyncResult(_tid)
                    if _t.ready():
                        try:
                            _xr[_ln] = _t.get()
                        except Exception as _e:
                            _fail("cross-check", _ln, _e)
                        _new_collected = True
            _scan_all = st.session_state.get("acooc_scanner_results", {})
            _scans_done = all(_l in _scan_all or _l in _failed.get("scanner", {})
                              for _l in location_names)
            if (st.session_state.get("acooc_want_scan")
                    and _scans_done and not _xt and _scan_all):
                _found_in = {}
                for _l, _r in _scan_all.items():
                    for _k in ("resolved_clade", "one_day"):
                        for _c in (_r.get(_k) or []):
                            if _c.get("node"):
                                _found_in.setdefault(_c["node"], set()).add(_l)
                _ran_pan = set(_run_panel)
                # the lineage a NEW Nextstrain clade starts at is checked in
                # every city too, named by a scan or not (2026-12-01): a clade
                # is named when it is large worldwide, so "not seen" here is
                # worth a look. First in the list, so the cap can't drop it.
                try:
                    from api.pango_loader import new_clades as _new_clades
                    _clade_new = {_v: _c for _c, _v in _new_clades().items() if _v not in _ran_pan}
                except Exception as _e:
                    logger.warning(f"new clades: {_e}")
                    _clade_new = {}
                for _n in _clade_new:
                    _found_in.setdefault(_n, set())
                st.session_state["acooc_xcheck_clades"] = dict(_clade_new)
                _xmax = int(get_cooc_setting("lists.cross_check_max", default=40))
                for _l in location_names:
                    _miss_all = sorted((n for n, cs in _found_in.items()
                                        if _l not in cs and n not in _ran_pan),
                                       key=lambda n: (n not in _clade_new, n))
                    _miss = _miss_all[:_xmax]
                    if len(_miss_all) > _xmax:
                        logger.warning(f"Cross-check {_l}: checking {_xmax} of "
                                       f"{len(_miss_all)} lineages (lists.cross_check_max)")
                    if not _miss or _l in _failed.get("scanner", {}):
                        _xr[_l] = {"dates": [], "per_variant": {}, "found_in": {}}
                        _xt[_l] = ""
                        continue
                    _xtask = celery_app.send_task("tasks.run_cooc_lineages_check_lapis", kwargs={
                        "location": _l, "start_date": _check_d0,
                        "end_date": _run_d1, "variants": _miss,
                        "panel": sorted(_ran_pan)})
                    _xt[_l] = _xtask.id
                st.session_state["acooc_xcheck_found_in"] = {n: sorted(cs) for n, cs in _found_in.items()}
                logger.info(f"Cross-check submitted: {sum(1 for t in _xt.values() if t)} cities")

            # ── Autorefresh decision — AFTER collection + scanner submission ───
            # Base it on "is there outstanding work?" rather than raw task state,
            # so newly-submitted scanner tasks keep the refresh alive and the bars
            # update to green without needing a manual click.
            # Three kinds of outstanding work (2026-10-08), so a long
            # deconvolution doesn't hold back the scan's results and the reverse:
            #   completeness — the graph; deconvolution — the LolliPop plots;
            #   scan — deep scan + cross-check, once "Deep scan" was pressed.
            _cr_now = st.session_state.get("acooc_cooc_results", {})
            _sr_now = st.session_state.get("acooc_scanner_results", {})
            _want_scan = bool(st.session_state.get("acooc_want_scan"))
            _cooc_outstanding = any(
                _ln not in _cr_now and _ln not in _failed.get("completeness", {})
                for _ln in location_names)
            _deconv_outstanding = bool(_stage_open(
                "deconvolution", "acooc_location_tasks", "location_results"))
            _scan_outstanding = False
            if _want_scan:
                for _ln in location_names:
                    # requested (completeness is in everywhere) but the scan
                    # not yet done → running
                    if _ln in _failed.get("completeness", {}):
                        continue
                    if _ln not in _sr_now and _ln not in _failed.get("scanner", {}):
                        _scan_outstanding = True
                        break
                # phase 3 (cross-check) not yet in → running
                if not _scan_outstanding and _sr_now:
                    _xt_now = st.session_state.get("acooc_xcheck_tasks", {})
                    _xr_now = st.session_state.get("acooc_xcheck_results", {})
                    if not _xt_now or any(_l not in _xr_now and _l not in _failed.get("cross-check", {})
                                          for _l in location_names):
                        _scan_outstanding = True
            # "Re-run with the new panel" (2026-11-04): the panel check is in
            # -> the deconvolution with the same panel, by itself
            if (st.session_state.get("acooc_chain_deconv") and not _cooc_outstanding
                    and _cr_now and not _deconv_outstanding):
                st.session_state["acooc_chain_deconv"] = False
                _cd0, _cd1 = st.session_state.get("acooc_ran_dates")
                _cpan = sorted(st.session_state.get("acooc_ran_panel") or all_selected_variants)
                st.session_state["acooc_location_tasks"] = {
                    _l: celery_app.send_task(
                        "tasks.run_deconvolve_lapis",
                        kwargs={"location": _l, "start_date": _cd0, "end_date": _cd1,
                                "variants": _cpan, "bootstraps": bootstraps,
                                "bandwidth": bandwidth}).id
                    for _l in location_names if _l in _cr_now}
                st.session_state["location_results"] = {}
                st.session_state["acooc_deconv_settings"] = (bootstraps, bandwidth)
                st.session_state["acooc_deconv_panel"] = _cpan
                _failed.pop("deconvolution", None)
                st.session_state.setdefault("acooc_phase_t0", {})["deconvolution"] = time.time()
                logger.info(f"Deconvolution chained after the panel check: {_cpan}")
                st.rerun()
            _covvfit_outstanding = bool(_stage_open(*_RUN_STAGES[4]))
            _outstanding = (_cooc_outstanding or _deconv_outstanding or _scan_outstanding
                            or _covvfit_outstanding)
            if not _outstanding and _new_collected:
                # final result(s) just arrived and nothing is left running —
                # force one full-page rerun so the left column (Run button) and
                # the progress bars reflect the completed state without a click.
                st.rerun()

            # ── Progress header ───────────────────────────────────────────────
            _lr = st.session_state.get("location_results", {})

            def _deconv_download():
                """Zip of the deconvolution CSVs (were in the progress header)."""
                _completed_locs = [loc for loc in location_names if loc in _lr]
                if _completed_locs:
                    # build the deconvolution zip inline so the button
                    # downloads directly (no intermediate report view)
                    import io as _io, csv as _csv, zipfile as _zip
                    _zbuf = _io.BytesIO(); _n_dl = 0
                    with _zip.ZipFile(_zbuf, "w", _zip.ZIP_DEFLATED) as _zf:
                        for _loc in _completed_locs:
                            _res = st.session_state.location_results[_loc]
                            # deconv result is wrapped by location name; unwrap
                            if isinstance(_res, dict) and _loc in _res and isinstance(_res[_loc], dict):
                                _res = _res[_loc]
                            _rows = []
                            for _variant, _data in _res.items():
                                if _variant == "undetermined":
                                    continue
                                for _e in (_data.get("timeseriesSummary", []) or []):
                                    _rows.append({
                                        "location": _loc, "variant": _variant,
                                        "date": _e.get("date", ""),
                                        "proportion": _e.get("proportion", ""),
                                        "proportion_lower": _e.get("proportionLower", _e.get("ci_lower", "")),
                                        "proportion_upper": _e.get("proportionUpper", _e.get("ci_upper", "")),
                                    })
                            if not _rows:
                                continue
                            _sio = _io.StringIO()
                            _w = _csv.DictWriter(_sio, fieldnames=["location","variant","date","proportion","proportion_lower","proportion_upper"])
                            _w.writeheader(); _w.writerows(_rows)
                            _safe = _loc.split("(")[0].strip().replace(" ", "_")
                            _zf.writestr(f"deconvolution_{_safe}.csv", _sio.getvalue())
                            _n_dl += 1
                    if _n_dl:
                        st.download_button(
                            "⬇ Download deconvolution (CSV)",
                            data=_zbuf.getvalue(),
                            file_name="vpipe_scout_deconvolution.zip",
                            mime="application/zip",
                            key="acooc_download_zip",
                            use_container_width=True)

            # Progress box (2026-10-08): one summary line for every kind of task
            # that was started, a bar only for what is running now (% of the
            # work from the worker's own progress, time left at the pace so
            # far). Drawn inside a fragment that reruns every 3 s while work is
            # outstanding, so the bars move without redrawing the charts; the
            # whole page reruns only when a task has finished.
            _deep_on = get_cooc_setting("scope.data_positions", default=True)
            _ws = bool(st.session_state.get("acooc_want_scan"))
            # (key, short name, bar title, [(stage, tasks key, results key)]).
            # The deep scan and its cross-check are ONE bar (2026-10-08): the
            # tree updates only when both are done, so "done" must mean both.
            _PHASES = [
                ("completeness", "Panel check", "Panel check", [_RUN_STAGES[0]]),
                ("deconvolution", "Deconvolution", "Deconvolution", [_RUN_STAGES[1]]),
                ("covvfit", "CovvFit", "CovvFit — growth advantages", [_RUN_STAGES[4]]),
                ("scanner", "Deep scan",
                 "Deep scan — then the cross-check of what it found"
                 + ("" if _deep_on else " (panel positions only)"),
                 [_RUN_STAGES[2], _RUN_STAGES[3]]),
            ]

            # each step's share of a task's time (2026-11-02, measured): the
            # deep scan's 5 steps (positions, reading, naming, the checks at
            # once, done) and the panel check's 4 (preparing x2, reading,
            # aggregating). Equal shares made the bar and its "time left" jump.
            _STEP_W = {5: (0.03, 0.66, 0.17, 0.14, 0.0),
                       4: (0.05, 0.05, 0.85, 0.05)}

            def _task_frac(tid):
                """0-1 for a running task, from task_progress:{id} in redis."""
                try:
                    _raw = redis_client.get(f"task_progress:{tid}")
                    if not _raw:
                        return 0.0, ""
                    _d = json.loads(_raw)
                    _tot = max(1, int(_d.get("total") or 4))
                    _cur = max(1, int(_d.get("current") or 1))
                    _w = _STEP_W.get(_tot)
                    if _w and _cur <= len(_w):
                        _f = sum(_w[:_cur - 1]) + _w[_cur - 1] * float(_d.get("frac") or 0)
                    else:
                        _f = (_cur - 1 + float(_d.get("frac") or 0)) / _tot
                    return min(0.99, max(0.0, _f)), str(_d.get("status") or "")
                except Exception:
                    return 0.0, ""

            def _left(sec):
                if sec < 60:
                    return f"~{max(5, int(round(sec / 5.0)) * 5)} s left"
                return f"~{int(round(sec / 60))} min left"

            def _expected(pk):
                """the measured estimate for this phase (_run_estimate), or
                None: the run's sampling dates and cities"""
                _crs = st.session_state.get("acooc_cooc_results") or {}
                _nd = max([len((r or {}).get("dates") or []) for r in _crs.values()] or [0])
                if not _nd:
                    return None
                _e = _run_estimate(_nd, len(location_names))
                return {"completeness": _e["panel"], "scanner": _e["scan"]}.get(pk)

            def _phase_bars(live):
                """The progress box: a summary line, then one bar per kind of
                task that is running, split in one segment per location (each
                with its name and state under it). For the deep scan a
                location's segment is half its scan, half its cross-check."""
                import time as _time
                _ss = st.session_state
                _fl = _ss.get("acooc_failed", {})
                _t0s = _ss.setdefault("acooc_phase_t0", {})
                _ready = [False]
                # per stage: tasks finished but not collected yet / still running
                # (2026-11-20, for the Assess tab: see _poll_tasks)
                _fin, _run = {}, {}
                _summary, _bars = [], ""

                def _one(stage, tk, rk, l):
                    """(fraction 0-1, state, status message) of one location's task:
                    state = done / failed / stopped / running / none."""
                    _tasks, _done = _ss.get(tk, {}), _ss.get(rk, {})
                    _bad = _fl.get(stage, {})
                    if l in _bad:
                        return 1.0, ("stopped" if _bad[l] == _STOPPED else "failed"), ""
                    if l in _done:
                        return 1.0, "done", ""
                    if _tasks.get(l):
                        if live and celery_app.AsyncResult(_tasks[l]).ready():
                            _ready[0] = True
                            _fin[stage] = _fin.get(stage, 0) + 1
                        elif live:
                            _run[stage] = _run.get(stage, 0) + 1
                        _f, _msg = _task_frac(_tasks[l]) if live else (0.0, "")
                        return _f, "running", _msg
                    return 0.0, "none", ""

                _MARKS = {"done": "✓", "stopped": "■", "failed": "✗"}
                for _pk, _short, _title, _stages in _PHASES:
                    _has_tasks = any(_ss.get(_tk) for _, _tk, _ in _stages)
                    if not (_has_tasks or (_pk == "scanner" and _ws)):
                        continue
                    _segs, _now_txt = [], ""
                    for _l in ([_ALL] if _pk == "covvfit" else location_names):
                        _nm = _l.split("(")[0].strip()
                        _f, _st, _msg = _one(*_stages[0], _l)
                        if len(_stages) == 2 and _st == "done":
                            # deep scan done here → its cross-check
                            _f2, _st2, _msg2 = _one(*_stages[1], _l)
                            # the cross-check is ~15 s of a ~1.5 min scan
                            # (2026-11-02; was half the bar)
                            _f = 0.9 + 0.1 * _f2
                            _st, _msg = _st2, _msg2
                            _lab = (_MARKS.get(_st2) if _st2 in _MARKS else
                                    "cross-check" if _st2 == "running" else "scanned")
                        elif len(_stages) == 2:
                            _f = 1.0 if _st in ("failed", "stopped") else 0.9 * _f
                            _lab = (_MARKS.get(_st) if _st in _MARKS else
                                    f"{_f / 0.9 * 100:.0f} %" if _st == "running" else "starting")
                        else:
                            _lab = (_MARKS.get(_st) if _st in _MARKS else
                                    f"{_f * 100:.0f} %" if _st == "running" else "waiting")
                        if _msg and not _now_txt:
                            _now_txt = f"{_nm}: {_msg}"
                        _segs.append((_nm, _f, _st, _lab))
                    _frac = sum(x[1] for x in _segs) / len(_segs) if _segs else 0.0
                    _n_bad = sum(1 for x in _segs if x[2] == "failed")
                    _n_stop = sum(1 for x in _segs if x[2] == "stopped")
                    _extra = ((f" · {_n_bad} failed" if _n_bad else "")
                              + (f" · {_n_stop} stopped" if _n_stop else ""))
                    if _frac >= 0.999:
                        _summary.append(f"{_short} {'done' if not (_n_bad or _n_stop) else 'ended'}{_extra}")
                        continue
                    _summary.append(f"{_short} running{_extra}")
                    if _pk not in _t0s:
                        _t0s[_pk] = _time.time()
                    _right = f"{_frac * 100:.0f}%"
                    if live and _frac > 0.03:
                        _el = _time.time() - _t0s[_pk]
                        _sec = _el * (1 - _frac) / _frac       # at the pace so far
                        # until halfway the pace so far is the quick start
                        # (positions, first queries): not less than the
                        # measured estimate says is left (2026-11-02)
                        _exp = _expected(_pk) if _frac < 0.5 else None
                        if _exp:
                            _sec = max(_sec, _exp - _el)
                        _right += " · " + _left(max(0.0, _sec))
                    # one segment per location; at < 110 px each (many
                    # locations) they wrap onto a second row
                    _track = "".join(
                        f"<div style='flex:1 1 0;min-width:110px;'>"
                        f"<div style='height:8px;background:#D3D1C7;border-radius:4px;overflow:hidden;'>"
                        f"<div style='height:100%;width:{f * 100:.0f}%;background:#475569;"
                        f"border-radius:4px;'></div></div>"
                        f"<div style='font-size:12px;color:#5F5E5A;margin-top:3px;white-space:nowrap;"
                        f"overflow:hidden;text-overflow:ellipsis;'>{nm} {lab}</div></div>"
                        for nm, f, _, lab in _segs)
                    _sub = (f"<div style='font-size:12px;color:#898781;margin-top:2px;"
                            f"white-space:nowrap;overflow:hidden;text-overflow:ellipsis;'>"
                            f"{_now_txt}</div>" if (live and _now_txt) else "")
                    _bars += (
                        f"<div style='margin-top:10px;'>"
                        f"<div style='display:flex;justify-content:space-between;font-size:13px;"
                        f"margin-bottom:4px;'><span style='font-weight:500;'>{_title}</span>"
                        f"<span style='color:#898781;font-size:12px;'>{_right}</span></div>"
                        f"<div style='display:flex;flex-wrap:wrap;gap:6px 4px;'>{_track}</div>{_sub}</div>")
                st.markdown(f"<div style='font-size:13px;color:#5F5E5A;'>{' · '.join(_summary)}</div>"
                            + _bars, unsafe_allow_html=True)
                # a whole stage is in: every task of it that was started has finished
                _ss["acooc_stage_whole"] = any(_n and not _run.get(_s) for _s, _n in _fin.items())
                return _ready[0]

            _pbox = st.container(border=True)
            with _pbox:
                _pb1, _pb2 = st.columns([5, 1])
                with _pb1:
                    if _outstanding:
                        @st.fragment(run_every=3)
                        def _poll_tasks():
                            if _phase_bars(live=True):
                                # A finished task is collected by redrawing the whole
                                # page. On the Assess tab that wipes what is being read
                                # (its check row and heatmaps vanish and come back), once
                                # per city and task. There, wait until a whole stage is in
                                # (2026-11-20): the next stage starts from all cities
                                # anyway, and the bars above stay live meanwhile.
                                if (st.session_state.get("acooc_section") != "Assess"
                                        or st.session_state.get("acooc_stage_whole")):
                                    st.rerun(scope="app")
                        _poll_tasks()
                    else:
                        _phase_bars(live=False)
                with _pb2:
                    if _outstanding:
                        _btn_stop()
            with _pbox:
              _fl_all = st.session_state.get("acooc_failed", {})
              _err = {_stg: [c for c, m in _cs.items() if m != _STOPPED]
                      for _stg, _cs in _fl_all.items()}
              _stp = {_stg: [c for c, m in _cs.items() if m == _STOPPED]
                      for _stg, _cs in _fl_all.items()}

              _SHOWN = {"completeness": "panel check", "scanner": "deep scan", "covvfit": "CovvFit"}

              def _by_stage(d):
                  return " · ".join(f"{_SHOWN.get(_stg, _stg)} in "
                                    f"{', '.join(c.split('(')[0].strip() for c in _cs)}"
                                    for _stg, _cs in d.items() if _cs)
              def _cause(msg):
                  """The saved error of a failed task, as a few plain words
                  (2026-12-03). Until then every failure read "the worker may
                  have restarted or run out of memory", also when the data
                  server had not answered (Zürich, 2 Dec)."""
                  m = str(msg or "").lower()
                  if "did not answer in time" in m or "timeout" in m:
                      return "the data server did not answer in time"
                  if "connection error" in m or "cannot connect" in m or "connection refused" in m:
                      return "the data server could not be reached"
                  for _code in ("502", "503", "504"):
                      if f"status {_code}" in m:
                          return f"the data server answered with an error ({_code})"
                  if "workerlost" in m or "sigkill" in m or "signal 9" in m:
                      return "the worker process was killed (out of memory)"
                  if "memoryerror" in m:
                      return "the worker ran out of memory"
                  if "revoked" in m or "terminated" in m:
                      return "the task was cancelled"
                  return "error: " + (str(msg or "no message")[:120])
              if any(_err.values()):
                  _why_f = {}
                  for _stg, _cs in _err.items():
                      for _c in _cs:
                          _why_f.setdefault(_cause(_fl_all[_stg][_c]), {}).setdefault(_stg, []).append(_c)
                  st.error("Failed: " + " · ".join(f"{_by_stage(_d)}: {_w}" for _w, _d in _why_f.items())
                           + " · re-run to retry.")
              if any(_stp.values()):
                  st.info("Stopped: " + _by_stage(_stp)
                          + ". Results already in are kept; press a button again to restart that part.")

            st.markdown("<hr style='margin:10px 0 8px;opacity:.15;'>", unsafe_allow_html=True)

            # ── Section switcher (top-level tabs) ─────────────────────────────
            # Buttons persist selection across autorefresh (st.tabs ghosted +
            # reset to the first tab on each rerun). Grouped (2026-10-08) in the
            # order results arrive: panel and abundance (is the panel good
            # enough for a deconvolution? then the deconvolution), the deep scan
            # (lineages, signal over time), and the look-up. A mark on the label
            # tells the state of the tab's task: ✓ done, ⟳ running, ■ stopped,
            # ○ not started.
            def _mark(running, stages):
                if running:
                    return " ⟳"
                if any(m == _STOPPED for _sg in stages for m in _failed.get(_sg[0], {}).values()):
                    return " ■"
                if any(st.session_state.get(_sg[1]) for _sg in stages):
                    return " ✓"
                return " ○"
            # the abundance tab holds two tasks: one mark each (2026-11-20; one
            # mark for both showed ✓ after LolliPop with CovvFit not run)
            _MARK = {"label:Deconvolution":
                         "LolliPop" + _mark(_deconv_outstanding, _RUN_STAGES[1:2])
                         + " · CovvFit" + _mark(_covvfit_outstanding, _RUN_STAGES[4:5]),
                     "Lineages": _mark(_scan_outstanding, _RUN_STAGES[2:4])}
            _render_section_tabs(_MARK)
            _active_section = st.session_state["acooc_section"]
            st.markdown("<hr style='margin:2px 0 10px;opacity:.12;'>", unsafe_allow_html=True)

            if _active_section == "Deconvolution":
              st.markdown("#### Abundance")
              # 2026-11-20: your panel in the data, in words, from the tree's own
              # panel rows (process/panel_summary.py). LolliPop gives every panel
              # lineage a share whether it is in the data or not, so this comes
              # before the plots.
              _crA = st.session_state.get("acooc_cooc_results", {}) or {}
              _locsA = [_l for _l in location_names if _crA.get(_l) is not None]
              if _locsA:
                  _keyA = (tuple(_locsA), tuple(_run_panel),
                           tuple(len(_crA[_l].get("dates") or []) for _l in _locsA),
                           tuple(st.session_state.get("acooc_ran_dates") or ()))
                  _cacheA = st.session_state.get("acooc_panel_summary")
                  if not _cacheA or _cacheA[0] != _keyA:
                      from process.panel_summary import (panel_summary as _psum,
                                                         summary_lines as _plines,
                                                         usable_samples as _pusable)
                      from process.variant_explorer import own_of as _own_ofA
                      _plA = cached_get_pango_loader()
                      _ownA = {_v: _own_ofA(_v, _plA) for _v in _run_panel}
                      _cacheA = (_keyA, _plines(_psum(
                          {_l: _panel_verdicts(_crA[_l], _run_panel, _ownA) for _l in _locsA},
                          {_l: _pusable(_crA[_l]) for _l in _locsA}, list(_run_panel),
                          int(get_cooc_setting("check.thin_well_min", default=2)))))
                      st.session_state["acooc_panel_summary"] = _cacheA
                  _lA = _cacheA[1]
                  st.markdown(f"**{_lA['headline']}**"
                              + "".join(f"\n- {_b}" for _b in _lA["bullets"]))
                  for _w in _lA["warnings"]:
                      st.warning(_w)
                  _waitA = len(location_names) - len(_locsA)
                  st.caption(_lA["samples"]
                             + (f" · {_waitA} cit{'ies' if _waitA != 1 else 'y'} still being "
                                "checked" if _waitA else "")
                             + " · Seen = its own combinations of mutations on 2 or more "
                             "amplicons of a sample, as in the tree (step 3).")
              elif _cooc_outstanding:
                  st.caption("\u23f3 Checking your panel in the data\u2026")
              st.caption("Variant shares over time per city, with LolliPop. The plots can only "
                         "show lineages that are in the panel; what is outside it is step 3. "
                         "Undetermined = the share no panel variant can take; a low "
                         "value doesn't prove the panel is complete.")
              _dc1, _dc2, _dc3 = st.columns(3)
              with _dc1:
                  _btn_deconv()
              with _dc2:
                  _btn_covvfit()
              with _dc3:
                  _deconv_download()
              # ── City selector (radio — lighter than the section tabs above) ───
              _city_options = [f"📍 {loc}" for loc in location_names]
              if ("acooc_selected_city" not in st.session_state or
                      st.session_state.get("acooc_selected_city") not in _city_options):
                  st.session_state["acooc_selected_city"] = _city_options[0] if _city_options else ""
              # City radio removed — the deconv plots for all cities are shown
              # together in a small-multiples grid below.

              _selected = st.session_state.get("acooc_selected_city", _city_options[0] if _city_options else "")
              st.markdown("<hr style='margin:6px 0 10px;opacity:.15;'>", unsafe_allow_html=True)

              def _city_tab_content(location, task_id, show_deconv=True,
                                    show_similarity=True):
                  """One city's deconvolution plot (the co-occurrence check and
                  per-city tree moved to Co-occurrence results)."""

                  # ── deconvolution (primary output) ────────────────────────────
                  # In the multi-city grid the deconv plots are drawn once by
                  # render_location_grid; here only when show_deconv is set.
                  if show_deconv:
                      st.markdown("#### Variant deconvolution")
                      st.caption("Primary output — estimated variant proportions over time. "
                                 "Undetermined = the share no panel variant can take; a low "
                                 "value doesn't prove the panel is complete.")
                      if location in st.session_state.location_results:
                          # one colour per variant in every location, the same
                          # colours CovvFit gets (2026-10-09; was by position)
                          from components.multi_location_results import (
                              build_variant_color_map, create_variant_plot)
                          _rd = st.session_state.location_results[location]
                          _vd = _rd.get(location) if isinstance(_rd, dict) and location in _rd else _rd
                          _fig = create_variant_plot(
                              _vd, location, color_map=build_variant_color_map(
                                  st.session_state.location_results, location_names))
                          if _fig is not None:
                              st.plotly_chart(_fig, use_container_width=True,
                                              key=f"deconv_plot_{location}")
                          else:
                              st.warning("No plottable deconvolution data.")
                      else:
                          render_location_progress(
                              location, task_id, celery_app, redis_client
                          )

                  # ── Jaccard (signature similarity) — city-independent, so it's
                  #    shown once above the tabs (show_similarity=False here). ──
                  if show_similarity and len(all_selected_variants) >= 2:
                      st.markdown("---")
                      st.markdown("<div style='font-weight:600;font-size:13px;'>"
                                  "🧬 Signature similarity (Jaccard)</div>",
                                  unsafe_allow_html=True)
                      st.caption("How much each pair of panel variants shares mutations "
                                 "— high similarity means deconvolution may struggle to "
                                 "tell them apart.")
                      with st.expander("Show similarity heatmap", expanded=False):
                          render_jaccard_heatmap(
                              variants=all_selected_variants,
                              pango_loader=cached_get_pango_loader(),
                          )

                  # scanner results shown in a combined summary below all city tabs
                  # (not per-tab) — see the "Scanner findings" section after the tabs

              # ── signature-similarity matrix: city-independent, shown ONCE
              #    above the tabs (not repeated per city). ──
              if len(all_selected_variants) >= 2:
                  st.markdown("<div style='font-weight:600;font-size:13px;'>"
                              "🧬 Signature similarity (Jaccard)</div>",
                              unsafe_allow_html=True)
                  st.caption("How much each pair of panel variants shares mutations "
                             "— high similarity means deconvolution may struggle to "
                             "tell them apart. (Same for every city.)")
                  with st.expander("Show similarity heatmap", expanded=False):
                      render_jaccard_heatmap(
                          variants=_run_panel,
                          pango_loader=cached_get_pango_loader(),
                      )
              # deconvolution has its own button (2026-10-08)
              _dset = st.session_state.get("acooc_deconv_settings")
              if not location_tasks:
                  st.info("Deconvolution hasn't run for these results yet: press "
                          "Run deconvolution.")
              elif _dset:
                  st.caption(f"Plots below: LolliPop with {_dset[0]} bootstraps (the shaded "
                             f"ranges) and smoothing over {_dset[1]} days.")
              # ── per-city TABS: each tab is one city's full-size deconvolution
              #    plot (with confidence bands). ──
              _dtabs = st.tabs([loc for loc in location_names])
              for _dtab, _loc in zip(_dtabs, location_names):
                  with _dtab:
                      if _loc in location_tasks:
                          _city_tab_content(_loc, location_tasks[_loc],
                                            show_deconv=True, show_similarity=False)
                      else:
                          st.caption("Not started.")

              # ── CovvFit: growth advantages (2026-10-09) ────────────────────
              _cvr = (st.session_state.get("acooc_covvfit_results") or {}).get(_ALL)
              _cvf = _failed.get("covvfit", {}).get(_ALL)
              if _cvr or _covvfit_outstanding or _cvf:
                  st.markdown("---")
                  st.markdown("#### Growth advantages (CovvFit)")
                  if _covvfit_outstanding:
                      st.caption("CovvFit running (progress above).")
                  elif _cvf == _STOPPED:
                      st.caption("CovvFit was stopped. Press Re-run CovvFit to start it again.")
                  elif _cvf:
                      st.error(f"CovvFit failed: {_cvf}")
                  if _cvr and not _covvfit_outstanding:
                      _render_covvfit(_cvr, color_map=_variant_colors(),
                                      checked=list(location_names))

              st.markdown("---")
              _nxa, _nxb = st.columns([2, 1])
              _nxa.markdown("**Next · step 3.** These plots only show the lineages in your "
                            "panel. The deep scan names what is outside it.")
              with _nxb:
                  if st.button("Find what is outside the panel \u2192", key="acooc_go_scan",
                               use_container_width=True):
                      st.session_state["acooc_section"] = "Lineages"
                      st.rerun()


            if _active_section == "Lineages":
              # panel-changed warning: scanner findings reflect the panel that was
              # run, so flag when the current selection differs.
              # (2026-10-09: the run line above the progress box says when
              # the left side differs from the run)
              # ── Panel completeness (at top of scanner — shows what each city's
              #    signal is made of, before the findings that fill the gaps) ─────
              _cr_all = st.session_state.get("acooc_cooc_results", {})
              _sr_all = st.session_state.get("acooc_scanner_results", {})
              # phase 1 is enough for the graph and the tree (panel variants and
              # their +1 changes); the deep scan adds findings when it ends
              _ready_locs = [l for l in location_names if _cr_all.get(l) is not None]
              # last sampling date with data per city — the window may run past it
              _win_end = str((st.session_state.get("acooc_ran_dates")
                              or (None, end_date.isoformat()))[1])[:10]
              _data_until = {l: max(str(d)[:10] for d in (_cr_all[l].get("dates") or []))
                             for l in location_names
                             if _cr_all.get(l) and _cr_all[l].get("dates")}
              _until_short = {l: d for l, d in _data_until.items() if d < _win_end}

              def _dshort(d):
                  try:
                      from datetime import date as _dt
                      _x = _dt.fromisoformat(d)
                      return f"{_x.day} {_x.strftime('%b')}"
                  except Exception:
                      return d
              # 2026-11-20: the stacked "explained by the panel" graph that stood
              # here is removed (process/panel_summary.py says why); the panel in
              # the data is now said in words on the abundance tab.

              if _active_section == "Lineages":
                st.markdown("#### Candidates")
                st.caption("Which lineages are really there. Your panel rows have their ★ "
                           "check now; the deep scan adds what's outside your panel, then the "
                           "cross-check checks them in every city. The evidence for one "
                           "lineage: step 4.")
                _ls1, _ls2 = st.columns([1, 2])
                with _ls1:
                    _btn_scan()
                # ── Variants: one city selector; the tree (left) and one table for
                #    everything co-occurrence says (right); then the chosen city's
                #    signal over time. Uses the panel that was RUN, so the colours
                #    always match the results. (2026-09-30) ─────────────────────
                _run_panel = st.session_state.get("acooc_ran_panel") or all_selected_variants
                # the mutations each lineage gained itself, not its parent's:
                # "seen" needs one of them when they're measured (2026-10-23)
                from process.variant_explorer import own_of as _own_of
                _pl_own = cached_get_pango_loader()

                def _own(_v):
                    return _own_of(_v, _pl_own)

                _own_map = {_v: _own(_v) for _v in _run_panel}
                _verdicts_by_city = {
                    _l: _panel_verdicts(_cr_all[_l], _run_panel, _own_map)
                    for _l in location_names if _cr_all.get(_l) is not None}
                # scanner findings only when NOTHING is still running
                # (_outstanding drives the autorefresh), so partial results
                # never leak into the table
                # (2026-10-08: only the scan's own work counts — a deconvolution
                # still running doesn't hide the findings)
                _scan_running = _scan_outstanding
                _scan_res_all = ({} if _scan_running
                                 else st.session_state.get("acooc_scanner_results", {}) or {})
                # the check of found lineages may read further back (weekly
                # grade): cut it to the chosen dates for everything else
                _scan_res_all = {_l: (dict(_r, findings_check=_trim_check(_r.get("findings_check"), _run_d0, _run_d1),
                                           findings_check_ext=_r.get("findings_check"))
                                      if isinstance(_r, dict) else _r)
                                 for _l, _r in _scan_res_all.items()}
                _agg_new, _agg_sub, _agg_unres, _agg_mnh, _agg_one = {}, {}, {}, {}, {}
                _novel_total, _novel_pats = 0, 0

                def _human_reads(_n):
                    if _n >= 1_000_000:
                        return f"{_n/1_000_000:.1f}M".replace(".0M", "M")
                    if _n >= 1_000:
                        return f"{_n/1_000:.0f}K"
                    return str(_n)

                def _q_week(_loc):
                    """the run's sample coverage plus the deep scan's for the
                    weeks before the chosen dates (2026-10-27), for the
                    weekly grade: without it those samples never counted
                    as well covered"""
                    _sr = _scan_res_all.get(_loc)
                    _q = dict(((_sr if isinstance(_sr, dict) else {}).get("sample_qc_ext")) or {})
                    _q.update((_cr_all.get(_loc) or {}).get("sample_qc") or {})
                    return _q or None

                if _scan_res_all:
                    # ══ Option C scanner rendering ══════════════════════════════
                    # signatures for heatmap classification (lazy, cached in session)
                    _all_sigs = st.session_state.get("acooc_all_sigs_cache")
                    if _all_sigs is None:
                        try:
                            from api.pango_loader import PangoLoader, get_pango_summary_path
                            _pl = PangoLoader(get_pango_summary_path())
                            _all_sigs = {lin: _pl.get_signature(lin) for lin in _pl.raw_data}
                            st.session_state["acooc_all_sigs_cache"] = _all_sigs
                        except Exception:
                            _all_sigs = {}
                    # Aggregate the new clade-based scanner output across cities.
                    # Categories: not-in-panel clades, sublineage clades,
                    # unresolved, novel. Honest clade labels, member counts.
                    # collect clade findings across cities, keyed by node
                    _agg_new = {}      # node -> {reads, cities, member_count, members, designation, muts}
                    _agg_sub = {}
                    _agg_unres = {}    # frozenset(fp) -> {reads, cand, anc}
                    _agg_mnh = {}      # node -> matched-but-no-haplotype
                    _agg_one = {}      # node -> ★ evidence on 1 day only, in every city
                    _novel_total = 0
                    _novel_pats = 0

                    from process.variant_explorer import check_in_data as _cid

                    def _fcheck(_loc, _node):
                        """The ★ check for a found lineage in one city (the deep
                        scan's findings_check): same measure as the panel cells."""
                        _fc = (_scan_res_all.get(_loc) or {}).get("findings_check") or {}
                        _pv = (_fc.get("per_variant") or {}).get(_node)
                        if not _pv:
                            return None
                        return _cid(_pv.get("markers") or [], _pv.get("per_date") or {},
                                    _fc.get("dates") or [],
                                    quality=(_cr_all.get(_loc) or {}).get("sample_qc"),
                                    own=_own(_node))

                    def _xcheck(_loc, _node):
                        """Phase 3: the ★ marker check of a lineage named in another
                        city, for this city (None when it wasn't checked here)."""
                        _x = _trim_check((st.session_state.get("acooc_xcheck_results", {}) or {}).get(_loc) or {},
                                         _run_d0, _run_d1) or {}
                        _pv = (_x.get("per_variant") or {}).get(_node)
                        if not _pv or not _pv.get("markers"):
                            return None
                        return _cid(_pv.get("markers") or [], _pv.get("per_date") or {},
                                    _x.get("dates") or [],
                                    quality=(_cr_all.get(_loc) or {}).get("sample_qc"),
                                    own=_own(_node))

                    def _raw(_loc, _node):
                        """check_in_data's inputs for a found lineage in one city
                        (deep scan first, else the cross-check), for the weekly
                        grade (process.national.weekly, 2026-10-27)"""
                        for _src in ((_scan_res_all.get(_loc) or {}).get("findings_check_ext")
                                     or (_scan_res_all.get(_loc) or {}).get("findings_check") or {},
                                     (st.session_state.get("acooc_xcheck_results", {}) or {}).get(_loc) or {}):
                            _pv = (_src.get("per_variant") or {}).get(_node)
                            if _pv and _pv.get("markers"):
                                return {"markers": _pv["markers"], "per_date": _pv.get("per_date") or {},
                                        "dates": _src.get("dates") or [],
                                        "quality": _q_week(_loc),
                                        "own": _own(_node)}
                        return None

                    def _ingest_clade(_c, _loc, _bucket=None):
                        # Route one finding (top-level OR a promoted sub-finding) into
                        # the new/sub bucket and aggregate its reads across cities.
                        if _bucket is None:
                            _bucket = _agg_new if _c.get("relationship") == "new_lineage" else _agg_sub
                        _node = _c["node"]
                        _slot = _bucket.setdefault(_node, {
                            "node": _node, "reads": 0, "signal_reads": 0,
                            "cities": [],
                            "member_count": _c.get("member_count", 1),
                            "members": _c.get("members", []),
                            "designation": _c.get("designation", ""),
                            "panel_ancestor": _c.get("panel_ancestor", ""),
                            "muts": _c.get("observed_mutations", []),
                            "member_blocks": _c.get("member_blocks", []),
                            "shared_mutations": _c.get("shared_mutations", []),
                            "associated": _c.get("associated_members", []),
                            "confidence": _c.get("confidence", "weak"),
                            "verdict": _c.get("verdict", ""),
                            "trend": _c.get("trend", "flat"),
                            "trend_series": list(_c.get("trend_series", [])),
                            "peak_date": _c.get("peak_date", ""),
                            "trend_by_city": {},
                            "per_city": {},
                        })
                        _slot["reads"] += int(_c.get("total_reads", 0))
                        # signal_reads is the strongest discriminating region's
                        # reads; across cities take the MAX (summing would
                        # double-count the same discriminating reads and can
                        # exceed the total). Capped at total as a safety net.
                        _slot["signal_reads"] = max(
                            _slot.get("signal_reads", 0),
                            int(_c.get("signal_reads", 0)))
                        if _loc not in _slot["cities"]:
                            _slot["cities"].append(_loc)
                        # keep each city's own series so trend can be shown
                        # per-city or aggregated (summed element-wise)
                        _slot["trend_by_city"][_loc] = list(_c.get("trend_series", []))
                        # per-city ★ mutations (the scanner's mut_star). Kept per
                        # city so the card shows which city has which. Regex-free
                        # leading-digit position sort.
                        def _pcpos(_m):
                            _d = ""
                            for _ch in _m:
                                if _ch.isdigit():
                                    _d += _ch
                                else:
                                    break
                            return int(_d) if _d else 0
                        _pc_car, _pc_flag, _pc_out = {}, {}, {}
                        for _blk in _c.get("member_blocks", []):
                            _pc_car.update(_blk.get("mut_carriers", {}))
                            _pc_flag.update(_blk.get("mut_star", {}) or {})
                            _pc_out.update(_blk.get("mut_outside", {}) or {})
                        # ★ = rare outside the finding's own family, decided by the
                        # scanner (mut_star)
                        _pc_star = sorted(
                            {_m for _blk in _c.get("member_blocks", [])
                             for _m in _blk.get("discriminating", [])
                             if _pc_flag.get(_m, False)},
                            key=_pcpos)
                        _slot["per_city"][_loc] = {
                            "star": _pc_star,
                            "car": {_m: _pc_out.get(_m, _pc_car.get(_m)) for _m in _pc_star},
                            # days with ★ evidence in this city (shown on the chip)
                            "days": len(_c.get("counted_days", []) or []),
                            # which samples: the table says whether they are
                            # well covered (2026-10-13)
                            "ev_dates": sorted(str(_x)[:10] for _x in
                                               (_c.get("counted_days", []) or [])),
                            # facts for the table (scanner _add_notes)
                            "evidence_days": dict(_c.get("evidence_days", {}) or {}),
                            "regions": list(_c.get("evidence_regions", []) or []),
                            # one-day findings: what happened after that day
                            "after": _c.get("one_day_after"),
                            # the ★ check on its markers (2026-10-02)
                            "check": _fcheck(_loc, _node),
                            # this city's own blocks, for this city's heatmap
                            "blocks": _c.get("member_blocks", []) or [],
                        }
                        _slot.setdefault("descendants", set()).update(
                            _c.get("confirmed_descendants", []) or [])

                    for _loc, _res in _scan_res_all.items():
                        for _c in _res.get("resolved_clade", []):
                            _ingest_clade(_c, _loc)
                            # A confirmed sub-finding (e.g. LF.7 nested under JN.1) is
                            # its own real finding — surface it as a card too, else a
                            # tiny parent (e.g. a 4k-read JN.1) hides a huge descendant
                            # (a 460k-read LF.7). Only promote sub-findings that are
                            # actually confirmed (have discriminating blocks); their
                            # reads are disjoint from the parent's, so no double count.
                            for _sf in _c.get("sub_findings", []) or []:
                                if _sf.get("member_blocks"):
                                    _ingest_clade(_sf, _loc)
                        for _u in _res.get("unresolved", []):
                            _k = tuple(_u["fingerprint"])
                            _s = _agg_unres.setdefault(_k, {
                                "fp": _u["fingerprint"], "reads": 0,
                                "cand": _u.get("candidate_count", 0),
                                "anc": _u.get("common_ancestor", ""),
                            })
                            _s["reads"] += int(_u.get("total_reads", 0))
                            _s.setdefault("days", {})[_loc] = len(_u.get("days", []) or [])
                        for _mnh in _res.get("matched_no_haplotype", []):
                            _k = _mnh["node"]
                            _s = _agg_mnh.setdefault(_k, {
                                "node": _mnh["node"], "reads": 0,
                                "member_count": _mnh.get("member_count", 1),
                                "muts": _mnh.get("observed_mutations", []),
                                "relationship": _mnh.get("relationship", ""),
                                "cities": [],
                            })
                            _s["reads"] += int(_mnh.get("total_reads", 0))
                            if _loc not in _s["cities"]:
                                _s["cities"].append(_loc)
                        _nv = _res.get("novel", {})
                        _novel_total += int(_nv.get("total_reads", 0))
                        _novel_pats += int(_nv.get("pattern_count", 0))
                    # ★ evidence on 1 day only: a node confirmed in another city
                    # shows this city as a "1 day" chip on its card; otherwise it
                    # goes to "Seen on 1 day only" (a possible jackpot — watch it)
                    for _loc, _res in _scan_res_all.items():
                        for _c in _res.get("one_day", []) or []:
                            _b = (_agg_new if _c["node"] in _agg_new
                                  else _agg_sub if _c["node"] in _agg_sub else _agg_one)
                            _ingest_clade(_c, _loc, _b)

                if _ready_locs:
                    from components import variants_table as _vt
                    st.markdown("---")
                    st.markdown("**Every lineage, per city**")
                    st.caption("Evidence from reads only, one column per city. The overview "
                               "covers all cities; click a city cell for its details. Hover "
                               "anything for more; + Add puts a lineage in your panel — "
                               "re-run to apply.")
                    # the chosen city (click a city code in the table header)
                    if st.session_state.get("acooc_tree_city") not in _ready_locs:
                        st.session_state["acooc_tree_city"] = min(
                            _ready_locs, key=lambda l: _vt.city_name(l).lower())
                    _tcity = st.session_state["acooc_tree_city"]
                    # columns in a fixed order, by city name (2026-10-09): in the
                    # order picked, a city moved between runs and its cells were
                    # easy to compare with the wrong city
                    _cities_all = sorted((l for l in location_names
                                          if l in _verdicts_by_city or l in _scan_res_all),
                                         key=lambda l: _vt.city_name(l).lower())

                    # ---- findings not in the panel ----
                    _conf = sorted(list(_agg_new.values()) + list(_agg_sub.values()),
                                   key=lambda x: -x["reads"])
                    _broader = [x for x in _conf if x.get("descendants")]
                    _conf = [x for x in _conf if not x.get("descendants")]
                    _ED = int(get_cooc_setting("evidence.min_days", default=2))
                    _conf_ok = [x for x in _conf if any(
                        (p.get("days") or 0) >= _ED for p in x["per_city"].values())]
                    _one = ([x for x in _conf if x not in _conf_ok]
                            + sorted(_agg_one.values(), key=lambda x: -x["reads"]))
                    _shown = {x["node"] for x in _conf + _broader + _one}
                    # a node confirmed in one city but only named in another is
                    # one row (its city cells say which)
                    _named_all = [x for x in sorted(_agg_mnh.values(), key=lambda x: -x["reads"])
                                  if x["node"] not in _shown]
                    _named = _named_all[:int(get_cooc_setting("lists.named_only_max", default=25))]

                    # findings as the view wants them: node -> {status, per_city, addable}
                    def _f(_slot, _status):
                        if _status == "named":
                            _pc = {c: {"days": 0} for c in _slot.get("cities", [])}
                        else:
                            _pc = {c: {"days": p.get("days", 0), "stars": p.get("star", []),
                                       "regions": p.get("regions", []), "after": p.get("after"),
                                       "check": p.get("check"), "ev_dates": p.get("ev_dates", [])}
                                   for c, p in (_slot.get("per_city") or {}).items()}
                            # phase 3: the other cities, by the cross-check
                            _fin = (st.session_state.get("acooc_xcheck_found_in") or {}).get(
                                _slot.get("node"), sorted(_pc))
                            for _xc in location_names:
                                if _xc in _pc:
                                    continue
                                _chk = _xcheck(_xc, _slot.get("node"))
                                if _chk is not None:
                                    _pc[_xc] = {"days": 0, "check": _chk, "xcheck": True,
                                                "found_in": [c for c in _fin if c != _xc]}
                        _ok = any((d.get("days") or 0) >= _ED for d in _pc.values())
                        # + Add: process.family.plus_add (the ★ check confirms it in
                        # a city, more than one sample; never "named" / "family")
                        # all cities pooled (process.national.grade, 2026-10-23):
                        # confirmed / early in the row (finding stays per city)
                        _gr = None
                        if _status != "named":
                            try:
                                from process.national import grade as _grade
                                _gr = _grade({c: d["check"] for c, d in _pc.items()
                                              if d.get("check")})
                            except Exception:
                                _gr = None
                        # + Add (2026-10-27): confirmed in the 4 weeks up to each
                        # of the last check.add_weeks Sundays, in a row
                        # (process.national.weekly); the row stays "New" without it
                        _add = _plus_add(_pc, _status, _ED)
                        _wk = None
                        if _status != "named":
                            _rw = {c: _raw(c, _slot.get("node")) for c in _pc}
                            _rw = {c: r for c, r in _rw.items() if r}
                            # "w1": bump when process.national.weekly changes, so a
                            # rerun after a code change doesn't reuse old weeks
                            _key = ("w4", _slot.get("node"), _check_d0, _run_d1,
                                    tuple(sorted((c, len(r["per_date"])) for c, r in _rw.items())))
                            _wc = st.session_state.setdefault("acooc_weekly_cache", {})
                            if _key not in _wc:
                                try:
                                    from process.national import weekly as _weekly
                                    _wc[_key] = _weekly(_rw, _check_d0, _run_d1) if _rw else None
                                except Exception as _e:
                                    logger.warning(f"weekly grade {_slot.get('node')}: {_e}")
                                    _wc[_key] = None
                            _wk = _wc[_key]
                        return {"status": _status if _status != "confirmed" or _ok else "1 day",
                                "per_city": _pc, "grade": _gr, "weekly": _wk,
                                "addable": _add,
                                # 2026-10-27: the weeks decide, not the marker vote
                                "add_ready": bool(_status != "named" and _wk and _wk.get("ready"))}

                    _findings = {}
                    if not _scan_running:
                        for x in _named:
                            _findings[x["node"]] = _f(x, "named")
                        for x in _one:
                            _findings[x["node"]] = _f(x, "1 day")
                        for x in _conf_ok + _broader:
                            _findings[x["node"]] = _f(x, "confirmed")
                        # a lineage added since the deep scan is a panel row now
                        # (2026-11-04): not also a found row until the next scan
                        for _v in [v for v in _findings if v in set(_run_panel)]:
                            _findings.pop(_v)
                        # the lineage of a new Nextstrain clade (2026-12-01): a row
                        # of its own from the cross-check when no scan named it;
                        # a row a scan did name only gets the mark. Only once the
                        # cross-check that included it is in for every city.
                        _xres = st.session_state.get("acooc_xcheck_results") or {}
                        for _v, _c in (st.session_state.get("acooc_xcheck_clades") or {}).items():
                            if _v in set(_run_panel):
                                continue
                            if _v not in _findings:
                                if not location_names or not all(_l in _xres for _l in location_names):
                                    continue
                                _findings[_v] = _f({"node": _v, "per_city": {}}, "1 day")
                            _findings[_v]["clade"] = _c

                    # ---- unnamed signal: novel patterns grouped by mutations ----
                    _nov = {}   # mutations -> {city: days}
                    _nov_info = {}   # mutations -> {city: {timeline, clue}}
                    # error-hotspot patterns the scanner left out (_drop_hotspots)
                    _hot_p = sum(int(((_r.get("novel") or {}).get("hotspot") or {}).get("patterns", 0))
                                 for _r in _scan_res_all.values())
                    _hot_r = sum(int(((_r.get("novel") or {}).get("hotspot") or {}).get("reads", 0))
                                 for _r in _scan_res_all.values())
                    for _loc, _res in _scan_res_all.items():
                        for _g in (_res.get("novel", {}) or {}).get("groups", []) or []:
                            if _g.get("likely_error"):      # results from before 2026-10-02
                                continue
                            _k = tuple(_g["mutations"])
                            _nov.setdefault(_k, {})[_loc] = len(_g.get("days", []))
                            _nov_info.setdefault(_k, {})[_loc] = {
                                "timeline": _g.get("timeline"), "clue": _g.get("clue")}
                    _nov_order = lambda kv: (-max(kv[1].values(), default=0),
                                             -sum(kv[1].values()), kv[0])
                    _nov_list = sorted([(list(k), v) for k, v in _nov.items()], key=_nov_order)
                    _nov_listed = sum(
                        _g.get("reads", 0) for _res in _scan_res_all.values()
                        for _g in (_res.get("novel", {}) or {}).get("groups", []) or [])
                    _nov_rest = max(0, _novel_total - _nov_listed)
                    _broad = [(u["fp"], u.get("days", {}), u["cand"], u["anc"])
                              for u in sorted(_agg_unres.values(), key=lambda x: -x["reads"])[
                                  :int(get_cooc_setting("lists.broad_max", default=25))]]

                    if _scan_running:
                        st.markdown(
                            "<style>@keyframes acoocspin{to{transform:rotate(360deg)}}"
                            "@keyframes acoocpulse{50%{box-shadow:0 0 0 4px rgba(71,85,105,.15)}}</style>"
                            "<div style='display:flex;align-items:center;gap:10px;padding:9px 14px;"
                            "margin:4px 0 10px;border-radius:8px;background:#f8fafc;"
                            "border:1px solid #cbd5e1;border-left:4px solid #475569;"
                            "animation:acoocpulse 2s ease-in-out infinite;'>"
                            "<span style='width:14px;height:14px;border-radius:50%;flex:none;"
                            "border:2px solid #cbd5e1;border-top-color:#475569;"
                            "animation:acoocspin .9s linear infinite;'></span>"
                            "<span style='font-size:13px;color:#1f2937;'><b>Deep scan running</b> — "
                            "lineages not in your panel and novel patterns appear here when it ends."
                            "</span></div>", unsafe_allow_html=True)
                    if "acooc_recomb_parents" not in st.session_state:
                        st.session_state["acooc_recomb_parents"] = recombinant_parents()
                    # names without coocs of their own (2026-10-27) leave the tree:
                    # no spine is drawn for them, they cover nothing, and their
                    # rows go flat into the closed line under the tree
                    _fold = set()
                    for _n, _fx in _findings.items():
                        if _fx.get("status") in ("named", "family") or _fx.get("clade"):
                            continue      # a new clade's row always stays in the tree
                        try:
                            if _vt._finding_status(_n, _fx, _cities_all)[0] == "folded":
                                _fold.add(_n)
                        except Exception as _e:
                            logger.warning(f"fold {_n}: {_e}")
                    _rows = tree_rows(_run_panel, curated_variants, cached_get_pango_loader(),
                                      findings=[n for n in _findings if n not in _fold],
                                      recomb_parents=st.session_state["acooc_recomb_parents"])
                    _rows = list(_rows) + [
                        {"node": n, "kind": "finding", "depth": 0, "guides": [], "last": True,
                         "has_children": False} for n in sorted(_fold)]
                    _family_by_jaccard(_findings, _scan_res_all, _cr_all, _run_panel, _own_map,
                                       exclude=_fold)
                    # ── panel variant ± 1 change (the amber band, per change) ──
                    from process.near_changes import near_changes, where_in_tree
                    from process.scanner import (EVIDENCE_MIN_DAYS, EVIDENCE_MIN_READS,
                                                 EVIDENCE_MIN_SHARE)
                    _near = near_changes({c: _cr_all[c] for c in _cities_all if _cr_all.get(c)},
                                         _run_panel, EVIDENCE_MIN_READS, EVIDENCE_MIN_SHARE)
                    if _near:
                        _pl_raw = cached_get_pango_loader().get_raw_data()
                        if "acooc_pango_children" not in st.session_state:
                            _kids = {}
                            for _l, _e in _pl_raw.items():
                                if _e.get("parent"):
                                    _kids.setdefault(_e["parent"], []).append(_l)
                            st.session_state["acooc_pango_children"] = _kids
                        _sigs_n = st.session_state.get("acooc_all_sigs_cache")
                        if _sigs_n is None:
                            _ld = cached_get_pango_loader()
                            _sigs_n = {l: _ld.get_signature(l) for l in _pl_raw}
                            st.session_state["acooc_all_sigs_cache"] = _sigs_n
                        for _v, _chs in _near.items():
                            for _ch in _chs:
                                _ch["where"] = where_in_tree(
                                    _v, _ch["sign"], _ch["mut"], _sigs_n,
                                    st.session_state["acooc_pango_children"])
                    # samples well covered per city (2026-10-13), under each city code
                    from process.sample_qc import well_covered as _wc
                    _qual = {}
                    for _c in _cities_all:
                        _sq = (_cr_all.get(_c) or {}).get("sample_qc") or {}
                        if _sq:
                            _qual[_c] = (sum(1 for _q in _sq.values() if _wc(_q)), len(_sq))
                    # weekly grades of the panel lineages too (2026-10-27): the
                    # weeks strip and "not confirmed since …" on their rows
                    _pweekly = {}
                    _wc = st.session_state.setdefault("acooc_weekly_cache", {})
                    for _pv in _run_panel:
                        _rw = {}
                        for _c in _cities_all:
                            _cr = _cr_all.get(_c) or {}
                            # the deep scan's 7-week check of the panel when there
                            # is one (2026-10-27), else the chosen dates' panel check
                            _ext = (((_scan_res_all.get(_c) or {}).get("panel_check_ext") or {})
                                    if isinstance(_scan_res_all.get(_c), dict) else {})
                            _ev = (_ext.get("per_variant") or {}).get(_pv) or {}
                            if _ev.get("markers"):
                                _rw[_c] = {"markers": _ev["markers"], "per_date": _ev.get("per_date") or {},
                                           "dates": [str(d)[:10] for d in (_ext.get("dates") or [])],
                                           "quality": _q_week(_c),
                                           "own": (_own_map or {}).get(_pv)}
                                continue
                            _ci = (_cr.get("panel_check") or {}).get(_pv) or {}
                            if _ci.get("markers"):
                                _rw[_c] = {"markers": _ci["markers"], "per_date": _ci.get("per_date") or {},
                                           "dates": [str(d)[:10] for d in (_cr.get("dates") or [])],
                                           "quality": _cr.get("sample_qc"),
                                           "own": (_own_map or {}).get(_pv)}
                        if not _rw:
                            continue
                        _ext_any = any(((_scan_res_all.get(c) or {}).get("panel_check_ext"))
                                       for c in _cities_all if isinstance(_scan_res_all.get(c), dict))
                        _pd0 = _check_d0 if _ext_any else _run_d0
                        _key = ("w4-panel", _pv, _pd0, _run_d1,
                                tuple(sorted((c, len(r["per_date"])) for c, r in _rw.items())))
                        if _key not in _wc:
                            try:
                                from process.national import weekly as _weekly
                                _wc[_key] = _weekly(_rw, _pd0, _run_d1)
                            except Exception as _e:
                                logger.warning(f"weekly grade {_pv}: {_e}")
                                _wc[_key] = None
                        _pweekly[_pv] = _wc[_key]
                    # clinical counts for the details' week columns (2026-10-27)
                    _clin = {}
                    if get_cooc_setting("clinical.enabled", default=True):
                        for _reg, _key2 in (("Europe", "Europe"), ("World", None)):
                            try:
                                _clin[_reg] = _clinical_weekly(_run_d0, _run_d1, _key2)
                            except Exception as _e:
                                logger.warning(f"clinical counts ({_reg}): {_e}")
                    if "acooc_pango_parent" not in st.session_state:
                        try:
                            from process.variant_explorer import _indices as _vx_idx
                            st.session_state["acooc_pango_parent"] = _vx_idx(cached_get_pango_loader())[2]
                        except Exception:
                            st.session_state["acooc_pango_parent"] = {}
                    # ── shares from YOUR deconvolution (process.track) ──
                    # 2026-11-05: the trial deconvolution and its button are gone.
                    # Coocs decide whether to add a lineage; its size is read
                    # afterwards from your own deconvolution, on the panel row.
                    # The trial ran a second fit of panel + every found row,
                    # which cost a run and made the other shares less stable
                    # (adding 3 lineages moved them by up to 1.9 % points).
                    _tr_all, _tr_note, _tr_st = None, None, None
                    from process.track import trial_shares as _tshares, trial_stats as _tstats
                    _thin = int(get_cooc_setting("check.thin_well_min", default=2))
                    _wellc = [c for c, (k, _n) in _qual.items() if k >= _thin]
                    _wcodes = ", ".join(_c.split('(')[-1].rstrip(')') for _c in sorted(_wellc))
                    # panel rows: their share from YOUR deconvolution when there
                    # is one with the same dates (2026-11-03), so a tracked
                    # lineage's size shows next to its cells without the trial
                    _own_res = st.session_state.get("location_results") or {}
                    _own_pan = list(st.session_state.get("acooc_deconv_panel") or [])
                    _own_tk = st.session_state.get("acooc_location_tasks") or {}
                    _own_done = all(_c in _own_res for _c in _own_tk)
                    if _own_res and _own_pan and _own_done:
                        # every lineage in it, whatever the panel check's panel
                        # (2026-11-04: added + deconvolution re-run before ▶ Run
                        # lost TA.1's and PJ.2.1's shares)
                        _own_sh = _tshares(_own_res, _own_pan, _wellc)
                        _own_st = _tstats(_own_res, _own_pan, _wellc)
                        if _own_sh:
                            _tr_all = {**(_tr_all or {}), **_own_sh}
                            _tr_st = {**(_tr_st or {}), **_own_st}
                            for _v, _f in _findings.items():
                                if _v in _own_sh and not _f.get("trial"):
                                    _f["trial"] = _own_sh[_v]
                                    _f["trial_stats"] = _own_st.get(_v, {})
                            _tr_note = ((_tr_note + " · " if _tr_note else "")
                                        + "Shares from your deconvolution: the last 2 weeks, "
                                        f"well-covered cities ({_wcodes}) · a found row gets one "
                                        "after you add it and re-run the deconvolution")
                    # a city whose checks failed (2026-11-05, worker tasks
                    # "failed"): its found-row cells fall back to raw evidence
                    # counts and its weeks are missing, which can turn an Add
                    # into a Watch — say so instead of letting it look like a
                    # result
                    _bad = {}
                    for _l, _r in (_scan_res_all or {}).items():
                        for _k in ((_r or {}).get("failed") or {}):
                            _bad.setdefault(_k, []).append(_l.split("(")[0].strip())
                    if _bad:
                        _what = {"findings_check": "the found lineages' check",
                                 "panel_check_ext": "the panel's weeks",
                                 "sample_qc_ext": "the earlier samples' coverage"}
                        st.warning("The last deep scan could not finish everything: "
                                   + " · ".join(f"{_what.get(_k, _k)} in {', '.join(sorted(_c))}"
                                                for _k, _c in sorted(_bad.items()))
                                   + ". Those cities' rows are incomplete — a lineage can show "
                                     "fewer weeks than it has, and lose its + Add. Re-run the "
                                     "deep scan.")
                    # the found rows come from a deep scan with another panel
                    # (2026-11-04): say so once, above the tree
                    _scp = st.session_state.get("acooc_scanner_panels") or {}
                    _scp_old = next((p for p in _scp.values() if set(p) != set(_run_panel)), None)
                    if _scp_old is not None and _findings:
                        _tr_note = ("Found rows: deep scan with the previous panel ("
                                    + _panel_diff(_scp_old, _run_panel)
                                    + ") · Re-run deep scan to update them"
                                    + (" · " + _tr_note if _tr_note else ""))
                    # 2026-11-20: the found rows in one sentence above the tree
                    # (process/candidates.py): which lineages are ready, how many
                    # are not. The tree below is the detail.
                    if _findings:
                        from process.candidates import (candidate_rows as _cand_rows,
                                                        candidates_line as _cand_line)
                        _cl = _cand_line(_cand_rows(_findings))
                        if _cl:
                            st.markdown(_cl)
                            st.caption("Confirmed = seen in enough cities and weeks on "
                                       "well-covered samples. Ready to add = confirmed several "
                                       "weeks in a row (+ Add on its row in the tree).")
                    elif not _scan_running and not _scan_res_all:
                        st.caption("Outside your panel: nothing yet. Run the deep scan to "
                                   "find the lineages your panel does not have.")
                    from process.sample_qc import well_covered as _wc_q
                    _swell = {_c: {str(_d)[:10]: bool(_wc_q(_q)) for _d, _q in
                                   ((_cr_all.get(_c) or {}).get("sample_qc") or {}).items()}
                              for _c in _cities_all}
                    try:
                        from api.pango_loader import (clade_lineages as _clade_lineages,
                                                      clades_known_date as _ckd,
                                                      clades_known_last as _ckl,
                                                      new_clades as _new_clades)
                        _ncl = {_v: _c for _c, _v in _new_clades().items()}
                        _cla = {_v: _c for _c, _v in _clade_lineages(
                            cached_get_pango_loader().get_raw_data()).items()}
                        _csince = (f"{_fmt_day(_ckd())}, the date of the tree this app was set up with"
                                   if _ckd() else
                                   f"{_ckl()}, the last clade in the tree this app was set up with"
                                   if _ckl() else None)
                    except Exception as _e:
                        logger.warning(f"clades: {_e}")
                        _ncl, _cla, _csince = {}, {}, None
                    _view = _vt.build(_cities_all, _tcity, _rows, _verdicts_by_city, _findings,
                                      new_clades=_ncl, clades=_cla, clades_since=_csince,
                                      trial=_tr_all, trial_note=_tr_note, trial_stats=_tr_st,
                                      sample_well=_swell if any(_swell.values()) else None,
                                      clinical={k: x for k, x in _clin.items() if x is not None} or None,
                                      pango_parent=st.session_state["acooc_pango_parent"],
                                      panel_weekly=_pweekly, dates=(_run_d0, _run_d1),
                                      quality=_qual,
                                      current_panel=set(all_selected_variants),
                                      ot=curated_variants, novel=_nov_list, broad=_broad,
                                      novel_hotspot=((_hot_p, _human_reads(_hot_r))
                                                     if _hot_p else None),
                                      novel_info=_nov_info,
                                      novel_rest=_human_reads(_nov_rest) if _nov_rest else None,
                                      broad_total=len(_agg_unres),
                                      named_hidden=(0 if _scan_running
                                                    else len(_named_all) - len(_named)),
                                      near=_near, near_min_days=EVIDENCE_MIN_DAYS,
                                      data_until={l: _dshort(d) for l, d in _until_short.items()},
                                      pattern_clinical=lambda _m: _pattern_carriers(_m, _run_d0, _run_d1),
                                      signature_of=_signature_of)
                    _click = _vt.render(_view, key="acooc_variants_view")
                    if _click and _click.get("t") != st.session_state.get("acooc_vv_last_click"):
                        st.session_state["acooc_vv_last_click"] = _click.get("t")
                        if _click.get("add"):
                            st.session_state[f"acooc_add_variant_pending_{_click['add']}"] = _click["add"]
                        elif _click.get("assess"):
                            # the name of a row (2026-11-20): open it in step 4
                            st.session_state["acooc_assess_pick"] = _click["assess"]
                            st.session_state["acooc_section"] = "Assess"
                        elif _click.get("city") in _ready_locs:
                            st.session_state["acooc_tree_city"] = _click["city"]
                        st.rerun()

                    st.caption("Next · step 4: click a lineage's name for its evidence, "
                               "sample by sample.")

            def _assess_checks(_v):
                """a lineage's check results as the tree has them, one per
                city (the deep scan's, else the cross-check's, else the panel
                check's), each with its city and its sample dates (2026-12-01),
                so step 4 can draw a city's samples without a check of its own"""
                _out = []
                _ss = st.session_state
                for _l in location_names:
                    _sr = (_ss.get("acooc_scanner_results") or {}).get(_l) or {}
                    _fc = _sr.get("findings_check") or {}
                    _xc = (_ss.get("acooc_xcheck_results") or {}).get(_l) or {}
                    _cc = (_ss.get("acooc_cooc_results") or {}).get(_l) or {}
                    for _pv, _dates in (((_fc.get("per_variant") or {}).get(_v), _fc.get("dates")),
                                        ((_xc.get("per_variant") or {}).get(_v), _xc.get("dates")),
                                        ((_cc.get("panel_check") or {}).get(_v), _cc.get("dates"))):
                        if _pv:
                            _out.append(dict(_pv, _city=_l,
                                             _dates=[str(_d)[:10] for _d in (_dates or [])]))
                return _out

            if _active_section == "Assess":
              # ── one lineage (2026-11-20): Check in data, its signal per week,
              #    what the tree says. The run's cities, window and panel, so the
              #    answer matches the tree's. ─────────────────────────────────────
              _rd = st.session_state.get("acooc_ran_dates") or (start_date.isoformat(),
                                                                end_date.isoformat())
              render_assess(
                  pango_loader=cached_get_pango_loader(), client=wiseLoculus,
                  panel=st.session_state.get("acooc_ran_panel") or all_selected_variants,
                  cities=list(location_names), start_date=_rd[0], end_date=_rd[1],
                  # "Check in data" waits for the panel check only (its sample
                  # coverage), not the deep scan
                  celery_app=None if _cooc_outstanding else celery_app,
                  # the tree's inputs, so the answer is the tree's
                  quality={_l: (_r or {}).get("sample_qc") for _l, _r in
                           (st.session_state.get("acooc_cooc_results") or {}).items()},
                  clinical=_explorer_clinical(_rd[0], _rd[1]),
                  pango_parent=st.session_state.get("acooc_pango_parent"),
                  # the scan's groups and evidence days once it is done; before
                  # that, every lineage uses its ★ marker groups
                  scanner_results=({} if _scan_outstanding else
                                   st.session_state.get("acooc_scanner_results", {}) or {}),
                  default_city=st.session_state.get("acooc_tree_city"),
                  scanning=_scan_outstanding,
                  checks_of=_assess_checks,
              )



if __name__ == "__main__":
    app()