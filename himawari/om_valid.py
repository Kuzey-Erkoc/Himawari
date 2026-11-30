#!/usr/bin/env python3
"""
Sunshine forecasts of the weather models vs. what actually arrived, along our race route.

For a period (default: the race week 22–29 Aug 2026, local dates) the script fetches, for
every point of route_locations.py (--every N: every N-th point):

  forecasts   hourly global irradiance (GHI, W/m²) of the weather models via Open-Meteo
              (default ECMWF and GFS; others with --models)
                * "short lead": the newest forecast for each hour, made a few hours before
                * "1 day ahead" … "5 days ahead": what the model said 1 … 5 days before
  actual      hourly GHI derived from the Himawari satellite (Open-Meteo Satellite Radiation
              API) – a satellite estimate, not a ground measurement

No averages are computed. Besides the values themselves the script counts cloud events: an
hour is cloudy if less than 60 % of the clear-sky sunshine arrives, a day if its energy is below
80 % of a clear day. For every forecast it counts how many cloudy hours/days it caught (hit),
missed, and how often it forecast clouds that did not come (false alarm).
The models forecast systematically too little sunshine, so each forecast is also written
multiplied by the fixed factor of main.py / trip_forecast.py ("… | corrected", ECMWF × 1.06,
GFS × 1.03; off with --no-bias-correction).

Output (folder validation_openmeteo_<start date>/):
  data_hourly.csv      all hourly values per route point (time UTC and local ACST, clear sky,
                       actual, every forecast) – daytime hours only
  cloud_events.csv     counts per model and lead time: cloud hours/days that were forecast (hit),
                       missed, false alarms – hourly, hourly with ±1 h tolerance, and per day
                       plus confidence in %: clouds caught (share of actual clouds that were
                       forecast), warning right (share of forecast clouds that came), all right
  fig_cloud_events.png the same as bar chart for ECMWF × 1.06 and GFS × 1.03 (counts, no averages)
  reliability.csv      how far off is each forecast: deviation forecast − actual in % of clear sky,
                       per point-day (energy) and point-hour, per lead time, calm vs. unsettled
                       days and per period: share within ±10 %, share with too little / too much
                       sun, 50 % / 90 % percentile and maximum of the deviation (no averages)
  fig_deltas.png       every single deviation as a dot, per lead time, calm vs. unsettled
  fig_reliability.png  per lead time: how often within ±10 %, 90 % and worst-case deviation
  cloud_strength.csv   how cloudy: class of forecast vs. class of actual hour (clear ≥ 80 %,
  fig_cloud_strength.png light 60–80 %, medium 30–60 %, heavy < 30 % of clear sky), counts
  fig_timeseries.png   ECMWF × 1.06 only: newest forecast, 1 day and 2 days before in one figure,
                       actual vs. forecast hour by hour at the four places
  fig_timeseries_short_lead.png, fig_timeseries_1day.png … fig_timeseries_5days.png
                       one figure per lead time: actual vs. forecast hour by hour at Darwin,
                       Alice Springs, Coober Pedy and Adelaide

Open-Meteo gives hourly values as the average over the hour before the time stamp; that is how
the data come and not something this script computes.

Usage:
    pip install numpy requests matplotlib
    python om_valid.py                                    # race week 22–29 Aug 2026, all points
    python om_valid.py --period 2025-08-22 2025-08-29     # race week 2025
    python om_valid.py --race-weeks                       # 22–29 Aug 2024, 2025 and 2026 together
    python om_valid.py --models ecmwf_ifs025,gfs_global,icon_global
"""
import argparse
import ast
import collections
import concurrent.futures as cf
import csv
import datetime as dt
import json
import os
import sys
import threading
import time

import numpy as np

HIST_URL = "https://historical-forecast-api.open-meteo.com/v1/forecast"
PREV_URL = "https://previous-runs-api.open-meteo.com/v1/forecast"
SAT_URL = "https://satellite-api.open-meteo.com/v1/archive"
# weather models (Open-Meteo names). A model Open-Meteo has no archive for is left out with a note.
# (UK Met Office, Météo-France and ICON were left out after the race-week-2026 check: worse
# than ECMWF/GFS, false cloud alarms; add them with --models if wanted)
DEFAULT_MODELS = "ecmwf_ifs025,gfs_global"
CLOUDY_HOUR = 0.6          # an hour is "cloudy" if less than 60 % of the clear-sky sunshine arrives
CLOUDY_DAY = 0.8           # a day is "cloudy" if its energy is below 80 % of a clear day
MAX_LEAD_DAYS = 5           # forecasts from 1 … 5 days before (Open-Meteo Previous Runs API)
LEADS = [(0, "short lead")] + [(d, f"{d} day{'s' if d > 1 else ''} ahead") for d in range(1, MAX_LEAD_DAYS + 1)]
DEFAULT_PERIODS = [("2026-08-22", "2026-08-29")]       # race week 2026, local dates (ACST)
# --race-weeks: the same calendar week in every year Open-Meteo has archived forecasts for
# (Previous Runs API: from January 2024)
RACE_WEEKS = [("2024-08-22", "2024-08-29"), ("2025-08-22", "2025-08-29"), ("2026-08-22", "2026-08-29")]
CALM_DAY = 0.9              # a day is "calm" if at least 90 % of a clear day's energy arrived
WITHIN = 10                 # "reliable": forecast within ±10 % of the clear-sky value
# how cloudy: share of the clear-sky sunshine that arrives in an hour
STRENGTH = [("clear", 0.8), ("light", 0.6), ("medium", 0.3), ("heavy", 0.0)]
# fixed bias-correction factors – the same as in main.py / trip_forecast.py (from the 2025+2026
# seasons and the car's weather station).
BIAS_FACTOR = {"ecmwf_ifs025": 1.06, "gfs_global": 1.03, "icon_global": 1.09, "best_match": 1.06}
MIN_COVERAGE = 0.9          # a forecast needs values for 90 % of the daytime hours, else left out
NORTH_LAT = -23.44          # Tropic of Capricorn
LOCAL_OFFSET_H = 9.5        # ACST: NT and SA in August (no daylight saving yet)
BATCH = 50
TIMEOUT = 60
RATE_WAIT = 65              # Open-Meteo allows ~600 location-requests per minute: wait and retry
UA = "himawari-nowcast-validation/1.0 (research)"
DOWN = set()


# ---------------------------------------------------------------- helpers
def load_route(path):
    """Route points [(lat, lon, name)] from a .py file with a list of dicts (read, not run),
    a .json list or a .csv with latitude/longitude columns."""
    ext = os.path.splitext(path)[1].lower()
    if ext == ".py":
        data = None
        for node in ast.parse(open(path, encoding="utf-8").read()).body:
            if isinstance(node, ast.Assign):
                try:
                    val = ast.literal_eval(node.value)
                except ValueError:
                    continue
                if isinstance(val, list):
                    data = val
                    break
    elif ext == ".json":
        data = json.load(open(path, encoding="utf-8"))
        data = data.get("locations", []) if isinstance(data, dict) else data
    else:
        data = list(csv.DictReader(open(path, encoding="utf-8")))
    if not data:
        sys.exit(f"No route points found in {path}")
    return [(float(d["latitude"]), float(d["longitude"]), str(d.get("name", f"P{i + 1}")))
            for i, d in enumerate(data)]


def local_date(t):
    """Local (ACST) date of the hour that ends at UTC stamp t."""
    return (t - dt.timedelta(hours=1) + dt.timedelta(hours=LOCAL_OFFSET_H)).date()


def haversine_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    a = (np.sin((p2 - p1) / 2) ** 2
         + np.cos(p1) * np.cos(p2) * np.sin(np.radians(lon2 - lon1) / 2) ** 2)
    return 6371.0 * 2 * np.arcsin(np.sqrt(a))


def cos_zenith(lat, lon, t):
    la = np.radians(np.asarray(lat, float))
    hour = t.hour + t.minute / 60
    g = 2 * np.pi / 365 * (t.timetuple().tm_yday - 1 + (hour - 12) / 24)
    eqt = 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g)
                    - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))
    decl = (0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g) - 0.006758 * np.cos(2 * g)
            + 0.000907 * np.sin(2 * g) - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g))
    ha = np.radians((hour * 60 + eqt + 4 * np.asarray(lon, float)) / 4 - 180)
    return np.sin(la) * np.sin(decl) + np.cos(la) * np.cos(decl) * np.cos(ha)


def clear_sky_hour(lat, lon, t_end):
    """Clear-sky GHI averaged over the hour before t_end (Haurwitz, 6 sub-steps), W/m²."""
    vals = []
    for m in range(5, 60, 10):
        cz = cos_zenith(lat, lon, t_end - dt.timedelta(minutes=60 - m))
        czp = np.maximum(cz, 1e-3)
        vals.append(np.where(cz > 0, 1098.0 * czp * np.exp(-0.057 / czp), 0.0))
    return np.mean(vals, axis=0)


def fetch(url, pts, params, label):
    """All points (BATCH per request, parallel), per-point fallback if lists are refused.
    Returns list of JSON per point (None where missing) or None + prints the reason."""
    import requests
    host = url.split("/")[2]
    if host in DOWN:
        print(f"  ! {label}: {host} did not answer before – skipped")
        return None
    local = threading.local()
    err = {"msg": ""}
    lock = threading.Lock()
    note = {"rate": False}

    def get(idx):
        if not hasattr(local, "s"):
            local.s = requests.Session()
            local.s.headers["User-Agent"] = UA
        p = dict(params, latitude=",".join(f"{pts[i][0]:.4f}" for i in idx),
                 longitude=",".join(f"{pts[i][1]:.4f}" for i in idx))
        for attempt in range(4):
            try:
                r = local.s.get(url, params=p, timeout=TIMEOUT)
            except requests.RequestException as e:
                err["msg"] = f"no answer from {host} ({type(e).__name__})"
                DOWN.add(host)
                return None
            if r.status_code != 429 or attempt == 3:
                break
            # too many requests per minute: Open-Meteo's free limit – wait and try again
            with lock:
                if not note["rate"]:
                    print(f"  … Open-Meteo request limit reached, waiting {RATE_WAIT} s")
                    note["rate"] = True
            time.sleep(RATE_WAIT)
        if r.status_code != 200:
            err["msg"] = f"HTTP {r.status_code}: {r.text[:200]}"
            return None
        d = r.json()
        d = d if isinstance(d, list) else [d]
        return d if len(d) == len(idx) else None

    batches = [list(range(b, min(len(pts), b + BATCH))) for b in range(0, len(pts), BATCH)]
    with cf.ThreadPoolExecutor(2) as ex:
        res = list(ex.map(get, batches))
    if all(r is None for r in res) and host not in DOWN and len(batches[0]) > 1:
        if get(batches[0][:1]) is not None:          # lists refused -> one point per request
            with cf.ThreadPoolExecutor(2) as ex:
                single = list(ex.map(lambda i: get([i]), range(len(pts))))
            return [s[0] if s else None for s in single]
    if all(r is None for r in res):
        print(f"  ! {label}: {err['msg'] or 'no data'}")
        return None
    out = [None] * len(pts)
    for idx, r in zip(batches, res):
        if r:
            for i, d in zip(idx, r):
                out[i] = d
    return out


def to_grid(answers, var, times, n):
    """(n points × len(times)) array of var, NaN where missing."""
    pos = {t: j for j, t in enumerate(times)}
    arr = np.full((n, len(times)), np.nan)
    if answers is None:
        return arr
    for i, d in enumerate(answers):
        if not d:
            continue
        block = next((d[k] for k in ("hourly", "minutely_15") if isinstance(d.get(k), dict)
                      and var in d[k]), None)
        if block is None:
            continue
        for ts, v in zip(block["time"], block[var]):
            j = pos.get(dt.datetime.strptime(ts[:16], "%Y-%m-%dT%H:%M"))
            if j is not None and v is not None:
                arr[i, j] = v
    return arr




def main():
    here = os.path.dirname(os.path.abspath(__file__))
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--route", default=os.path.join(here, "route_locations.py"))
    p.add_argument("--period", nargs=2, action="append", metavar=("START", "END"),
                   help="local dates (ACST) YYYY-MM-DD YYYY-MM-DD, both included (repeatable); "
                        "default the race week 22–29 Aug 2026")
    p.add_argument("--race-weeks", action="store_true",
                   help="22–29 Aug of 2024, 2025 and 2026 together (more weather situations)")
    p.add_argument("--models", default=DEFAULT_MODELS)
    p.add_argument("--every", type=int, default=1,
                   help="use every N-th route point (default 1 = all points)")
    p.add_argument("--no-bias-correction", action="store_true",
                   help="do not add the corrected forecasts (× BIAS_FACTOR)")
    p.add_argument("--out", default=None,
                   help="output folder (default validation_openmeteo_<first start date>)")
    a = p.parse_args()

    route = load_route(a.route)
    km = np.concatenate([[0.0], np.cumsum([haversine_km(route[i][0], route[i][1], route[i + 1][0],
                                                         route[i + 1][1]) for i in range(len(route) - 1)])])
    sel = list(range(0, len(route), max(1, a.every)))
    if sel[-1] != len(route) - 1:
        sel.append(len(route) - 1)
    pts = [route[i] for i in sel]
    pkm = km[sel]
    lat = np.array([q[0] for q in pts])
    lon = np.array([q[1] for q in pts])
    north = lat > NORTH_LAT
    models = [m.strip() for m in a.models.split(",") if m.strip()]
    periods = [tuple(x) for x in (a.period or (RACE_WEEKS if a.race_weeks else DEFAULT_PERIODS))]
    pdates = [(dt.date.fromisoformat(s), dt.date.fromisoformat(e)) for s, e in periods]
    if a.out is None:
        a.out = os.path.join(here, "validation_openmeteo_raceweeks" if a.race_weeks and not a.period
                             else f"validation_openmeteo_{periods[0][0]}")
    os.makedirs(a.out, exist_ok=True)
    print(f"{len(pts)} route points ({'all' if a.every == 1 else f'every {a.every}th'}, "
          f"{pkm[-1]:.0f} km), models: {', '.join(models)}")

    # hourly time axis (stamp = end of the averaging hour, as Open-Meteo labels it). The periods
    # are LOCAL days (ACST): a local day runs from 14:30 UTC the day before.
    times = []
    for d0, d1 in pdates:
        t = dt.datetime.combine(d0 - dt.timedelta(days=2), dt.time())
        t_end = dt.datetime.combine(d1 + dt.timedelta(days=1), dt.time())
        while t < t_end:
            if d0 - dt.timedelta(days=1) <= local_date(t) <= d1:
                times.append(t)
            t += dt.timedelta(hours=1)
    times = sorted(set(times))
    n, T = len(pts), len(times)

    series = collections.OrderedDict()      # name -> (n × T) array
    for (s, e), (d0, d1) in zip(periods, pdates):
        print(f"\nPeriod {s} … {e} (local dates)")
        base = dict(start_date=f"{d0 - dt.timedelta(days=2)}", end_date=e, timezone="GMT")
        print("  actual (satellite) …")
        sat = fetch(SAT_URL, pts, dict(base, hourly="shortwave_radiation",
                                       models="satellite_radiation_seamless"), "satellite")
        arr = to_grid(sat, "shortwave_radiation", times, n)
        series["actual"] = np.where(np.isfinite(series["actual"]), series["actual"], arr) \
            if "actual" in series else arr
        for m in models:
            print(f"  {m}: short lead …")
            h = fetch(HIST_URL, pts, dict(base, hourly="shortwave_radiation", models=m), f"{m} short lead")
            key = f"{m} | short lead"
            arr = to_grid(h, "shortwave_radiation", times, n)
            series[key] = np.where(np.isfinite(series[key]), series[key], arr) if key in series else arr
            print(f"  {m}: 1 to {MAX_LEAD_DAYS} days ahead …")
            vars_ = ",".join(f"shortwave_radiation_previous_day{d}" for d in range(1, MAX_LEAD_DAYS + 1))
            pr = fetch(PREV_URL, pts, dict(base, hourly=vars_, models=m), f"{m} previous runs")
            for d, lab in LEADS[1:]:
                key = f"{m} | {lab}"
                arr = to_grid(pr, f"shortwave_radiation_previous_day{d}", times, n)
                series[key] = np.where(np.isfinite(series[key]), series[key], arr) if key in series else arr

    y = series["actual"]
    if np.isfinite(y).sum() == 0:
        sys.exit("No satellite values – nothing to compare. Check the messages above.")
    empty = [k for k, v in series.items() if np.isfinite(v).sum() == 0]
    for k in empty:
        print(f"  (no data for {k} – left out)")
        del series[k]

    # clear sky (upper limit), computed from the sun position
    cs = np.stack([clear_sky_hour(lat, lon, t) for t in times], axis=1)

    # keep only the hours of the requested local days
    keep = np.array([any(d0 <= local_date(t) <= d1 for d0, d1 in pdates) for t in times])
    times = [t for t, k_ in zip(times, keep) if k_]
    T = len(times)
    series = collections.OrderedDict((k, v[:, keep]) for k, v in series.items())
    cs = cs[:, keep]
    y = series["actual"]
    day = cs > 50                       # daytime hours (sun clearly up)


    # a forecast that is missing for many hours is left out (with a note)
    base_h = day & np.isfinite(y)
    for k in [k for k in series if " | " in k]:
        cov = float(np.isfinite(series[k])[base_h].sum() / max(base_h.sum(), 1))
        if cov < MIN_COVERAGE:
            print(f"  ({k}: values for only {100 * cov:.0f} % of the daytime hours – left out)")
            del series[k]
    # broken archive values: far above what is physically possible (clear sky) in many hours
    for k in [k for k in series if " | " in k]:
        f = series[k]
        ok = day & np.isfinite(f)
        too_high = (f > 1.3 * cs + 50) & ok
        if ok.any() and too_high.sum() > 0.2 * ok.sum():
            print(f"  ({k}: values far above clear sky in many hours – implausible, left out)")
            del series[k]
    models = [m for m in models if any(k.startswith(f"{m} | ") for k in series)]

    # bias correction with the fixed factors of main.py / trip_forecast.py
    raw = [k for k in series if " | " in k]
    if not a.no_bias_correction:
        for k in raw:
            fac = BIAS_FACTOR.get(k.split(" | ")[0])
            if fac:
                series[f"{k} | corrected"] = series[k] * fac
        used = sorted({k.split(" | ")[0] for k in raw if BIAS_FACTOR.get(k.split(" | ")[0])})
        if used:
            print("\nCorrected forecasts added: " + ", ".join(f"{m} × {BIAS_FACTOR[m]:.2f}" for m in used))
    order = ["actual"] + [x for k in raw for x in (k, f"{k} | corrected")]
    series = collections.OrderedDict((k, series[k]) for k in order if k in series)

    # ---- hourly data file (daytime hours)
    with open(os.path.join(a.out, "data_hourly.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_utc_end_of_hour", "time_local_end_of_hour", "point", "km", "latitude",
                    "longitude", "region", "clear_sky_wm2"] + list(series))
        for j, t in enumerate(times):
            if not day[:, j].any():
                continue
            for i in range(n):
                w.writerow([t.strftime("%Y-%m-%d %H:%M"),
                            (t + dt.timedelta(hours=LOCAL_OFFSET_H)).strftime("%Y-%m-%d %H:%M"),
                            pts[i][2], round(float(pkm[i]), 1),
                            pts[i][0], pts[i][1], "north" if north[i] else "south",
                            round(float(cs[i, j]), 1)]
                           + ["" if not np.isfinite(v[i, j]) else round(float(v[i, j]), 1)
                              for v in series.values()])

    # ---- cloud events: counts, no averages. For every forecast and lead time:
    #      hit = clouds forecast and clouds came, miss = clouds came but not forecast,
    #      false alarm = clouds forecast but did not come, correct clear = neither.
    #      Hourly (exact hour, and with ±1 h tolerance for timing) and per whole day.
    strong = (cs > 200) & np.isfinite(y)          # hours with enough sun to judge clouds
    act_h = strong & (y < CLOUDY_HOUR * cs)

    def widen(m):                                  # cloudy within ±1 h at the same point
        out = m.copy()
        out[:, 1:] |= m[:, :-1]
        out[:, :-1] |= m[:, 1:]
        return out
    local_day = [local_date(t) for t in times]
    days = sorted(set(local_day))
    dpos = {d: [j for j, ld in enumerate(local_day) if ld == d] for d in days}

    def day_energy(v):                             # kWh/m² per point and local day (sum, daytime)
        out = np.full((n, len(days)), np.nan)
        for di, d in enumerate(days):
            js = dpos[d]
            need = day[:, js]
            vv = v[:, js]
            ok = np.all(np.isfinite(vv) | ~need, axis=1) & need.any(axis=1)
            out[:, di] = np.where(ok, np.where(need, vv, 0).sum(axis=1) / 1000.0, np.nan)
        return out
    e_act, e_cs = day_energy(y), day_energy(cs)
    act_d = np.isfinite(e_act) & (e_act < CLOUDY_DAY * e_cs)
    ok_d_act = np.isfinite(e_act)

    ev_rows = []
    for m in models:
        for d, lab in LEADS:
            k = f"{m} | {lab} | corrected" if f"{m} | {lab} | corrected" in series else f"{m} | {lab}"
            if k not in series:
                continue
            f = series[k]
            ok = strong & np.isfinite(f)
            pred_h = ok & (f < CLOUDY_HOUR * cs)
            a_h = act_h & ok
            for scale, A, P in (("hour", a_h, pred_h), ("hour ±1 h", widen(a_h) & ok, widen(pred_h) & ok)):
                # hit/miss: each actual cloud hour – was clouds forecast for it (within ±1 h)?
                # false alarm: each forecast cloud hour – no actual clouds (within ±1 h)?
                hits = int((a_h & P).sum())
                misses = int((a_h & ~P).sum())
                false_al = int((pred_h & ~A).sum())
                confirmed = int((pred_h & A).sum())       # forecast cloud hours that came true
                clear_ok = int((ok & ~a_h & ~pred_h).sum())
                ev_rows.append(dict(model=m, lead=lab, scale=scale, cloud_events=int(a_h.sum()),
                                    hits=hits, misses=misses, false_alarms=false_al, correct_clear=clear_ok,
                                    forecast_clouds=int(pred_h.sum()), confirmed=confirmed,
                                    forecast_clear=int((ok & ~P).sum())))
            e_f = day_energy(f)
            ok_d = ok_d_act & np.isfinite(e_f)
            pred_d = ok_d & (e_f < CLOUDY_DAY * e_cs)
            a_d = act_d & ok_d
            ev_rows.append(dict(model=m, lead=lab, scale="day", cloud_events=int(a_d.sum()),
                                hits=int((pred_d & a_d).sum()), misses=int((a_d & ~pred_d).sum()),
                                false_alarms=int((pred_d & ~a_d).sum()),
                                correct_clear=int((ok_d & ~a_d & ~pred_d).sum()),
                                forecast_clouds=int(pred_d.sum()), confirmed=int((pred_d & a_d).sum()),
                                forecast_clear=int((ok_d & ~pred_d).sum())))
    # confidence in % (shares of counted cases): caught = share of actual clouds that were
    # forecast; warning right = share of forecast clouds that came; all right = share of all
    # judged hours/days where forecast and reality agreed (cloudy or clear).
    # Read as probabilities: model warns → warning_right_pct % chance the clouds come;
    # model says clear → clouds_despite_clear_pct % chance they come anyway.
    pct = lambda num, den: round(100 * num / den) if den else ""
    for r in ev_rows:
        r["caught_pct"] = pct(r["hits"], r["cloud_events"])
        r["warning_right_pct"] = pct(r["confirmed"], r["forecast_clouds"])
        sp = 100 * r["misses"] / r["forecast_clear"] if r["forecast_clear"] else None
        r["clouds_despite_clear_pct"] = "" if sp is None else (round(sp, 1) if sp < 10 else round(sp))
        r["all_right_pct"] = pct(r["hits"] + r["correct_clear"],
                                 r["cloud_events"] + r["correct_clear"] + r["false_alarms"])
    with open(os.path.join(a.out, "cloud_events.csv"), "w", newline="") as fcsv:
        w = csv.DictWriter(fcsv, fieldnames=["model", "lead", "scale", "cloud_events", "hits", "misses",
                                             "false_alarms", "correct_clear", "forecast_clouds", "confirmed",
                                             "forecast_clear", "caught_pct", "warning_right_pct",
                                             "clouds_despite_clear_pct", "all_right_pct"])
        w.writeheader()
        w.writerows(ev_rows)
    if ev_rows:
        print(f"\nCloud events (hour: < {CLOUDY_HOUR:.0%} of clear sky; day: < {CLOUDY_DAY:.0%} of a clear day):")
        for r in ev_rows:
            if r["scale"] in ("hour ±1 h", "day"):
                print(f"  {r['model']:<13} {r['lead']:<13} {r['scale']:<10} "
                      f"{r['hits']} of {r['cloud_events']} cloud {'days' if r['scale'] == 'day' else 'hours'} forecast, "
                      f"{r['misses']} missed, {r['false_alarms']} false alarms → clouds caught {r['caught_pct']} %, "
                      f"warning right {r['warning_right_pct']} %, clouds despite 'clear' "
                      f"{r['clouds_despite_clear_pct']} %")

    # ---- reliability: how far off is each forecast? Every single point-day and point-hour is
    #      kept and described by shares, percentiles and the maximum – no averages.
    #        day:  energy forecast − actual, in % of a clear day's energy at that point
    #        hour: GHI forecast − actual, in % of the clear-sky GHI of that hour (and in W/m²),
    #              hours with clear sky > 200 W/m²
    #      weather: calm = the day was (nearly) clear, actual ≥ 90 % of a clear day;
    #               unsettled = all other days (clouds, fronts)
    calm_d = np.isfinite(e_act) & (e_act >= CALM_DAY * e_cs)
    hour_day = np.array([days.index(ld) for ld in local_day])
    calm_h = calm_d[:, hour_day]
    day_period = np.array([next(i for i, (d0, d1) in enumerate(pdates) if d0 <= d <= d1) for d in days])
    hour_period = day_period[hour_day]
    plabels = [f"{d0:%d.%m.}–{d1:%d.%m.%Y}" for d0, d1 in pdates]

    def describe(v, wm2=None):
        """Shares, percentiles and maximum of the deviations v (in % of clear sky)."""
        ok = np.isfinite(v)
        v = v[ok]
        if not len(v):
            return None
        av = np.abs(v)
        r = dict(n=len(v), within_10_pct=round(100 * float((av <= WITHIN).mean()), 1),
                 too_little_sun_pct=round(100 * float((v < -WITHIN).mean()), 1),
                 too_much_sun_pct=round(100 * float((v > WITHIN).mean()), 1),
                 abs_p50=round(float(np.percentile(av, 50)), 1), abs_p90=round(float(np.percentile(av, 90)), 1),
                 abs_max=round(float(av.max()), 1),
                 p10=round(float(np.percentile(v, 10)), 1), p90=round(float(np.percentile(v, 90)), 1))
        if wm2 is not None:
            aw = np.abs(wm2[ok])
            r.update(abs_p90_wm2=round(float(np.percentile(aw, 90))), abs_max_wm2=round(float(aw.max())))
        return r

    deltas = {}           # (model, lead, scale) -> (deviation % of clear sky, calm mask)
    rel_rows = []
    for m in models:
        for d, lab in LEADS:
            k = f"{m} | {lab} | corrected" if f"{m} | {lab} | corrected" in series else f"{m} | {lab}"
            if k not in series:
                continue
            f = series[k]
            e_f = day_energy(f)
            dd = np.where(np.isfinite(e_f) & np.isfinite(e_act) & (e_cs > 0),
                          100 * (e_f - e_act) / np.where(e_cs > 0, e_cs, 1), np.nan)
            ok_h = strong & np.isfinite(f)
            dh = np.where(ok_h, 100 * (f - y) / np.where(cs > 0, cs, 1), np.nan)
            dh_w = np.where(ok_h, f - y, np.nan)
            deltas[(m, lab, "day")] = (dd, calm_d)
            deltas[(m, lab, "hour")] = (dh, calm_h)
            for scale, v, calm, per, w_ in (("day", dd, calm_d, day_period[None, :].repeat(n, 0), None),
                                            ("hour", dh, calm_h, hour_period[None, :].repeat(n, 0), dh_w)):
                groups = [("all", "all", np.ones_like(calm)), ("all", "calm", calm), ("all", "unsettled", ~calm)]
                if len(pdates) > 1:
                    groups += [(plabels[pi], wx, msk & (per == pi)) for pi in range(len(pdates))
                               for wx, msk in (("all", np.ones_like(calm)), ("calm", calm), ("unsettled", ~calm))]
                for plab, wx, msk in groups:
                    r = describe(np.where(msk, v, np.nan), None if w_ is None else np.where(msk, w_, np.nan))
                    if r:
                        rel_rows.append(dict(model=m, lead=lab, scale=scale, period=plab, weather=wx, **r))
    rel_fields = ["model", "lead", "scale", "period", "weather", "n", "within_10_pct", "too_little_sun_pct",
                  "too_much_sun_pct", "abs_p50", "abs_p90", "abs_max", "p10", "p90", "abs_p90_wm2", "abs_max_wm2"]
    with open(os.path.join(a.out, "reliability.csv"), "w", newline="") as fcsv:
        w = csv.DictWriter(fcsv, fieldnames=rel_fields)
        w.writeheader()
        w.writerows(rel_rows)
    if rel_rows:
        print(f"\nReliability (deviation in % of clear sky; 'within' = at most ±{WITHIN:.0f} %):")
        for r in rel_rows:
            if r["period"] == "all" and r["scale"] == "day":
                print(f"  {r['model']:<13} {r['lead']:<13} day  {r['weather']:<9} {r['n']:>5} point-days: "
                      f"{r['within_10_pct']:>5} % within, in 90 % of cases off by ≤ {r['abs_p90']} %, "
                      f"worst {r['abs_max']} %; too little sun {r['too_little_sun_pct']} %, "
                      f"too much {r['too_much_sun_pct']} %")

    # ---- how cloudy? Classes of the share of clear-sky sunshine that arrives (per hour),
    #      forecast class vs. actual class – counts per model and lead time
    def strength(k):
        return np.select([k >= STRENGTH[0][1], k >= STRENGTH[1][1], k >= STRENGTH[2][1]], [0, 1, 2], 3)
    k_act = np.where(strong, y / np.where(cs > 0, cs, 1), np.nan)
    str_rows, mats = [], {}
    for m in models:
        for d, lab in LEADS:
            k = f"{m} | {lab} | corrected" if f"{m} | {lab} | corrected" in series else f"{m} | {lab}"
            if k not in series:
                continue
            ok = strong & np.isfinite(series[k])
            cf_ = strength(series[k][ok] / cs[ok])
            ca_ = strength(k_act[ok])
            mat = np.zeros((4, 4), int)
            np.add.at(mat, (cf_, ca_), 1)
            mats[(m, lab)] = mat
            for i_ in range(4):
                for j_ in range(4):
                    str_rows.append(dict(model=m, lead=lab, forecast=STRENGTH[i_][0], actual=STRENGTH[j_][0],
                                         point_hours=int(mat[i_, j_])))
    with open(os.path.join(a.out, "cloud_strength.csv"), "w", newline="") as fcsv:
        w = csv.DictWriter(fcsv, fieldnames=["model", "lead", "forecast", "actual", "point_hours"])
        w.writeheader()
        w.writerows(str_rows)

    # ---- figure: hour by hour at four places
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.dates as mdates
        pal = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2",
               "#17becf", "#bcbd22"]
        mcol = {m: pal[i % len(pal)] for i, m in enumerate(models)}
        mcol.update({"ecmwf_ifs025": "#ff7f0e", "gfs_global": "#2ca02c", "icon_global": "#d62728",
                     "best_match": "#1f77b4"})           # same colours as before

        def shown(m, lab):
            """The series the plot shows for model m: corrected if there is a factor."""
            k = f"{m} | {lab} | corrected"
            if k in series:
                return k, f"{m} × {BIAS_FACTOR.get(m, 0):.2f}"
            k = f"{m} | {lab}"
            return (k, m) if k in series else (None, None)
        loc = lambda tt: [t + dt.timedelta(hours=LOCAL_OFFSET_H) - dt.timedelta(minutes=30) for t in tt]

        # one figure per lead time: hour by hour at four places (local time; middle of each hour)
        places = [("Darwin", -12.46, 130.84), ("Alice Springs", -23.70, 133.88),
                  ("Coober Pedy", -29.01, 134.76), ("Adelaide", -34.93, 138.60)]
        nper = len(periods)
        saved = []
        for d, lab in LEADS:
            if not any(shown(m, lab)[0] for m in models):
                print(f"  (no forecasts '{lab}' – no figure)")
                continue
            fig, axs = plt.subplots(len(places), nper, figsize=(8 * nper, 2.6 * len(places)), squeeze=False)
            for r_i, (pname, pla, plo) in enumerate(places):
                i = int(np.argmin(haversine_km(lat, lon, pla, plo)))
                for c_i, (d0, d1) in enumerate(pdates):
                    ax = axs[r_i, c_i]
                    js = [j for j, t in enumerate(times) if d0 <= local_date(t) <= d1]
                    tt = loc([times[j] for j in js])
                    ax.fill_between(tt, cs[i, js], color="0.9", label="clear sky")
                    ax.plot(tt, y[i, js], color="k", lw=1.6, label="actual (satellite)")
                    for m in models:
                        k, name = shown(m, lab)
                        if k:
                            ax.plot(tt, series[k][i, js], color=mcol[m], lw=1.2, label=name)
                    ax.set_title(f"{pname} ({pts[i][2]}, km {pkm[i]:.0f})", fontsize=10)
                    ax.set_ylabel("GHI [W/m²]")
                    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d.%m"))
                    if r_i == 0 and c_i == 0:
                        ax.legend(fontsize=7, loc="upper right", ncol=2)
            when = "newest forecast (a few hours before)" if d == 0 else \
                f"forecast made {d} day{'s' if d > 1 else ''} before"
            fig.suptitle(f"Sunshine at four places: actual (satellite) vs. {when} – local time ACST")
            fig.tight_layout()
            name = "fig_timeseries_short_lead.png" if d == 0 else f"fig_timeseries_{d}day{'s' if d > 1 else ''}.png"
            fig.savefig(os.path.join(a.out, name), dpi=110)
            plt.close(fig)
            saved.append(name)

        # ECMWF only, corrected: newest, 1 day and 2 days before in one figure
        ec = "ecmwf_ifs025"
        ec_leads = [(lab, f"{ec} | {lab} | corrected", ls, col) for lab, ls, col in
                    (("short lead", "-", "#ff7f0e"), ("1 day ahead", "--", "#c0560a"), ("2 days ahead", ":", "#7a3300"))]
        ec_leads = [x for x in ec_leads if x[1] in series]
        if ec_leads:
            fig, axs = plt.subplots(len(places), nper, figsize=(8 * nper, 2.6 * len(places)), squeeze=False)
            for r_i, (pname, pla, plo) in enumerate(places):
                i = int(np.argmin(haversine_km(lat, lon, pla, plo)))
                for c_i, (d0, d1) in enumerate(pdates):
                    ax = axs[r_i, c_i]
                    js = [j for j, t in enumerate(times) if d0 <= local_date(t) <= d1]
                    tt = loc([times[j] for j in js])
                    ax.fill_between(tt, cs[i, js], color="0.9", label="clear sky")
                    ax.plot(tt, y[i, js], color="k", lw=1.6, label="actual (satellite)")
                    for lab, k, ls, col in ec_leads:
                        ax.plot(tt, series[k][i, js], ls, color=col, lw=1.2,
                                label=f"ECMWF × {BIAS_FACTOR[ec]:.2f}, {lab}")
                    ax.set_title(f"{pname} ({pts[i][2]}, km {pkm[i]:.0f})", fontsize=10)
                    ax.set_ylabel("GHI [W/m²]")
                    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d.%m"))
                    if r_i == 0 and c_i == 0:
                        ax.legend(fontsize=7, loc="upper right", ncol=2)
            fig.suptitle("Sunshine at four places: actual (satellite) vs. ECMWF corrected – local time ACST")
            fig.tight_layout()
            fig.savefig(os.path.join(a.out, "fig_timeseries.png"), dpi=110)
            plt.close(fig)
            saved.append("fig_timeseries.png")

        # cloud events: hits / misses / false alarms per lead time, one row per model (corrected)
        ev_models = [m for m in ("ecmwf_ifs025", "gfs_global") if any(r["model"] == m for r in ev_rows)] \
            or sorted({r["model"] for r in ev_rows})
        if ev_models:
            fig, axs = plt.subplots(len(ev_models), 2, figsize=(16, 4.5 * len(ev_models)), squeeze=False)
            for c_i, (scale, unit) in enumerate((("hour ±1 h", "point-hours"), ("day", "point-days"))):
                ymax = max([max(r["hits"], r["misses"], r["false_alarms"]) for r in ev_rows
                            if r["scale"] == scale and r["model"] in ev_models] or [1])
                for r_i, m in enumerate(ev_models):
                    ax = axs[r_i, c_i]
                    rows = [r for r in ev_rows if r["model"] == m and r["scale"] == scale]
                    x = np.arange(len(rows))
                    wbar = 0.27
                    for off, key, col, name in ((-wbar, "hits", "#2f9e44", "hit: clouds forecast and came"),
                                                (0, "misses", "#d62728", "missed: clouds came, not forecast"),
                                                (wbar, "false_alarms", "#f0a03c", "false alarm: forecast, did not come")):
                        vals = [r[key] for r in rows]
                        bars = ax.bar(x + off, vals, wbar, color=col, label=name)
                        for b_, v in zip(bars, vals):
                            ax.text(b_.get_x() + b_.get_width() / 2, b_.get_height(), str(v), ha="center",
                                    va="bottom", fontsize=7)
                    ax.set_xticks(x, [r["lead"].replace(" ahead", " before").replace("short lead", "newest")
                                      + f"\ncaught {r['caught_pct']} %\nwarning right {r['warning_right_pct']} %"
                                      + f"\nif clear: {r['clouds_despite_clear_pct']} %"
                                      for r in rows], fontsize=7.5)
                    ax.set_ylim(0, ymax * 1.12)                  # same scale for both models
                    ax.set_ylabel(f"number of {unit}")
                    total = rows[0]["cloud_events"] if rows else 0
                    fac = f" × {BIAS_FACTOR[m]:.2f}" if m in BIAS_FACTOR else ""
                    ax.set_title(f"{m}{fac}: " + ("cloudy hours (timing ±1 h)" if scale != "day" else "cloudy days")
                                 + f" – {total} actual cloudy {unit}", fontsize=10)
                    ax.grid(axis="y", alpha=0.3)
            h_, l_ = axs[0, 0].get_legend_handles_labels()
            fig.legend(h_, l_, loc="lower center", ncol=3, fontsize=8)
            fig.suptitle("Did the models forecast the clouds? Counts per lead time "
                         "(point-hours / point-days = summed over all route points)\n"
                         "caught = share of actual clouds that were forecast · "
                         "warning right = chance clouds come when the model warns · "
                         "if clear = chance clouds come anyway when the model says clear", fontsize=11)
            fig.tight_layout(rect=(0, 0.04, 1, 1))
            fig.savefig(os.path.join(a.out, "fig_cloud_events.png"), dpi=110)
            plt.close(fig)

        # deviations: every point-day / point-hour as a dot, per lead time, calm vs. unsettled
        dm = [m for m in ("ecmwf_ifs025", "gfs_global") if any(k[0] == m for k in deltas)] \
            or sorted({k[0] for k in deltas})
        wcol = {"calm": "#3b7dd8", "unsettled": "#e8590c"}
        if dm:
            rng = np.random.default_rng(0)
            fig, axs = plt.subplots(len(dm), 2, figsize=(16, 4.8 * len(dm)), squeeze=False)
            for r_i, m in enumerate(dm):
                fac = f" × {BIAS_FACTOR[m]:.2f}" if m in BIAS_FACTOR and not a.no_bias_correction else ""
                for c_i, (scale, unit) in enumerate((("day", "point-day: energy of the day"),
                                                     ("hour", "point-hour"))):
                    ax = axs[r_i, c_i]
                    labs = [lab for _, lab in LEADS if (m, lab, scale) in deltas]
                    for x_i, lab in enumerate(labs):
                        v, calm = deltas[(m, lab, scale)]
                        for off, wx, msk in ((-0.18, "calm", calm), (0.18, "unsettled", ~calm)):
                            vv = v[msk & np.isfinite(v)]
                            if not len(vv):
                                continue
                            xs = x_i + off + rng.uniform(-0.12, 0.12, len(vv))
                            ax.scatter(xs, vv, s=2 if scale == "hour" else 5, color=wcol[wx], alpha=0.15,
                                       lw=0, rasterized=True)
                            lo, hi = np.percentile(vv, [10, 90])
                            ax.plot([x_i + off] * 2, [lo, hi], color="k", lw=3, solid_capstyle="butt")
                            ax.plot([x_i + off - 0.13, x_i + off + 0.13], [vv.min()] * 2, color="k", lw=1)
                            ax.plot([x_i + off - 0.13, x_i + off + 0.13], [vv.max()] * 2, color="k", lw=1)
                        r = next((q for q in rel_rows if q["model"] == m and q["lead"] == lab and
                                  q["scale"] == scale and q["period"] == "all" and q["weather"] == "all"), None)
                        if r:
                            ax.text(x_i, 1.0, f"within ±{WITHIN} %: {r['within_10_pct']:.0f} %\n"
                                    f"90 % of cases ≤ {r['abs_p90']:.0f} %\nworst {r['abs_max']:.0f} %",
                                    transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=7)
                    ax.axhspan(-WITHIN, WITHIN, color="#2f9e44", alpha=0.1)
                    ax.axhline(0, color="k", lw=0.8)
                    ax.set_xticks(range(len(labs)),
                                  [lab.replace(" ahead", " before").replace("short lead", "newest") for lab in labs])
                    ax.set_ylabel("forecast − actual, % of clear sky")
                    ax.set_ylim(-100, 100)
                    ax.set_title(f"{m}{fac}: each {unit}\n\n\n", fontsize=10)
                    ax.grid(axis="y", alpha=0.3)
                    ax.text(0.005, 0.02, "below 0: forecast too little sun (too careful)", transform=ax.transAxes,
                            fontsize=7, color="0.3")
                    ax.text(0.005, 0.97, "above 0: forecast too much sun", transform=ax.transAxes, fontsize=7,
                            color="0.3", va="top")
            from matplotlib.lines import Line2D
            fig.legend([Line2D([], [], marker="o", ls="", color=wcol["calm"]),
                        Line2D([], [], marker="o", ls="", color=wcol["unsettled"]),
                        Line2D([], [], color="k", lw=3), Line2D([], [], color="k", lw=1)],
                       [f"calm day (≥ {CALM_DAY:.0%} of a clear day arrived)", "unsettled day (clouds, fronts)",
                        "80 % of the cases lie on the thick bar (10–90 %)", "smallest / largest deviation"],
                       loc="lower center", ncol=4, fontsize=8)
            fig.suptitle("How far off are the forecasts? Every dot is one route point on one day (left) or "
                         f"in one hour (right) – green band = within ±{WITHIN} %", fontsize=11)
            fig.tight_layout(rect=(0, 0.04, 1, 0.97))
            fig.savefig(os.path.join(a.out, "fig_deltas.png"), dpi=110)
            plt.close(fig)

            # when do the forecasts become reliable? share within ±10 % and the 90 % / worst deviation
            fig, axs = plt.subplots(2, 2, figsize=(14, 8.5), squeeze=False)
            lstyle = {"all": "-", "calm": ":", "unsettled": "--"}
            for c_i, scale in enumerate(("day", "hour")):
                for m in dm:
                    col = mcol.get(m, "k")
                    for wx in ("all", "calm", "unsettled"):
                        rr = [next((q for q in rel_rows if q["model"] == m and q["lead"] == lab and q["scale"] == scale
                                    and q["period"] == "all" and q["weather"] == wx), None) for _, lab in LEADS]
                        xs = [i for i, q in enumerate(rr) if q]
                        if not xs:
                            continue
                        name = f"{m}, {wx}"
                        axs[0, c_i].plot(xs, [rr[i]["within_10_pct"] for i in xs], lstyle[wx], marker="o",
                                         color=col, label=name)
                        if wx == "all":
                            axs[1, c_i].plot(xs, [rr[i]["abs_p90"] for i in xs], "-", marker="o", color=col,
                                             label=f"{m}: in 90 % of cases at most")
                            axs[1, c_i].plot(xs, [rr[i]["abs_max"] for i in xs], ":", marker="x", color=col,
                                             label=f"{m}: worst case")
                ticks = [lab.replace(" ahead", " before").replace("short lead", "newest") for _, lab in LEADS]
                for r_i in range(2):
                    axs[r_i, c_i].set_xticks(range(len(LEADS)), ticks)
                    axs[r_i, c_i].grid(alpha=0.3)
                axs[0, c_i].set_ylim(0, 100)
                axs[0, c_i].set_ylabel(f"% of point-{scale}s within ±{WITHIN} %")
                axs[0, c_i].set_title(f"{'Energy per day' if scale == 'day' else 'Hourly sunshine'}: "
                                      f"how often is the forecast right (within ±{WITHIN} % of clear sky)?",
                                      fontsize=10)
                axs[1, c_i].set_ylabel("deviation, % of clear sky")
                axs[1, c_i].set_title("How large is the deviation at most?", fontsize=10)
                axs[0, c_i].legend(fontsize=7, ncol=2)
                axs[1, c_i].legend(fontsize=7)
            fig.suptitle("Reliability by lead time" + (f" – {len(pdates)} periods: " + ", ".join(plabels)
                                                       if len(pdates) > 1 else f" – {plabels[0]}"), fontsize=11)
            fig.tight_layout()
            fig.savefig(os.path.join(a.out, "fig_reliability.png"), dpi=110)
            plt.close(fig)

        # how cloudy: forecast class vs. actual class (point-hours), per model and lead time
        sm = [m for m in ("ecmwf_ifs025", "gfs_global") if any(k[0] == m for k in mats)] \
            or sorted({k[0] for k in mats})
        if sm:
            names = [f"{s[0]}\n≥ {int(100 * s[1])} %" if i == 0 else
                     f"{s[0]}\n< {int(100 * STRENGTH[i - 1][1])} %" if i == len(STRENGTH) - 1 else
                     f"{s[0]}\n{int(100 * s[1])}–{int(100 * STRENGTH[i - 1][1])} %"
                     for i, s in enumerate(STRENGTH)]
            fig, axs = plt.subplots(len(sm), len(LEADS), figsize=(3.2 * len(LEADS), 3.6 * len(sm) + 0.8),
                                    squeeze=False)
            for r_i, m in enumerate(sm):
                for c_i, (_, lab) in enumerate(LEADS):
                    ax = axs[r_i, c_i]
                    mat = mats.get((m, lab))
                    if mat is None:
                        ax.axis("off")
                        continue
                    tot = mat.sum()
                    share = mat / np.maximum(mat.sum(axis=0, keepdims=True), 1)     # per actual class
                    ax.imshow(share, cmap="Greens", vmin=0, vmax=1)
                    for i_ in range(4):
                        for j_ in range(4):
                            ax.text(j_, i_, f"{mat[i_, j_]}\n{100 * share[i_, j_]:.0f} %", ha="center",
                                    va="center", fontsize=6.5, color="w" if share[i_, j_] > 0.6 else "k")
                    exact = np.trace(mat) / max(tot, 1)
                    near = sum(mat[i_, j_] for i_ in range(4) for j_ in range(4) if abs(i_ - j_) <= 1) / max(tot, 1)
                    ax.set_title(f"{m.split('_')[0].upper()} {lab.replace(' ahead', ' before').replace('short lead', 'newest')}"
                                 f"\nexact {100 * exact:.0f} % · ±1 class {100 * near:.0f} %", fontsize=8.5)
                    ax.set_xticks(range(4), names if r_i == len(sm) - 1 else [""] * 4, fontsize=6.5)
                    ax.set_yticks(range(4), names if c_i == 0 else [""] * 4, fontsize=6.5)
                    if r_i == len(sm) - 1:
                        ax.set_xlabel("actual (satellite)", fontsize=8)
                    if c_i == 0:
                        ax.set_ylabel("forecast", fontsize=8)
            fig.suptitle("How cloudy? Share of the clear-sky sunshine that arrives, forecast vs. actual "
                         "(point-hours; % = share of each actual class, column sums to 100 %)", fontsize=10)
            fig.tight_layout()
            fig.savefig(os.path.join(a.out, "fig_cloud_strength.png"), dpi=110)
            plt.close(fig)

    except ImportError:
        print("matplotlib not installed – no figure (pip install matplotlib)")

    print(f"\n→ results in {a.out}/: data_hourly.csv, cloud_events.csv, reliability.csv, cloud_strength.csv, "
          f"fig_cloud_events.png, fig_deltas.png, fig_reliability.png, fig_cloud_strength.png, "
          f"fig_timeseries.png (ECMWF corrected: newest, "
          f"1 and 2 days before) and one figure per lead time "
          f"(fig_timeseries_short_lead.png, fig_timeseries_1day.png … fig_timeseries_{MAX_LEAD_DAYS}days.png)")


if __name__ == "__main__":
    main()
