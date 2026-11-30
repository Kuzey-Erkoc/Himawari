#!/usr/bin/env python3
"""
Weather scenarios with probabilities for the race-strategy optimisation.

In the race we optimise the driving strategy for several weather scenarios and decide from
those results how to drive. This script delivers the scenarios: sunshine AND wind for every
route point and hour of the next days, each scenario with a clear meaning.

Where the probabilities come from: the ECMWF ensemble. ECMWF computes its forecast 51 times
with slightly changed starting conditions (Open-Meteo: ensemble API). Where the 51 versions
agree, the forecast is certain; where they spread, it is uncertain. "35 of 51 versions
forecast a cloudy day" = 69 % probability of a cloudy day.

Scenarios (one complete, physically consistent weather development each – not a mix of
percentiles, so sun and wind fit together):
  main      the normal ECMWF forecast (× 1.06, like everywhere in the project)
  dark      the ensemble version with the 10 %-least sun along the route that day:
            only about 1 in 10 versions is darker → plan the reserve for this one
  middle    the version in the middle (50 %)
  bright    the version with the 10 %-most sun: only about 1 in 10 versions is brighter
The versions are ranked per local day by their total sunshine energy over all route points.

With --reliability <om_valid output>/reliability.csv a second band is added: the main
forecast shifted by how far ECMWF was off in the past at the same lead time (10 % / 90 % of
the deviations of the point-days). This works also when the ensemble is not available.

Output (folder race_scenarios/):
  scenarios_hourly.csv   per scenario, route point and hour: GHI (W/m²), clear sky, wind speed,
                         gusts, direction, headwind (m/s; + = against us), is_driving_hour
  scenarios_days.csv     per route point and local day: energy of every scenario, ensemble
                         10 / 50 / 90 % and the probability of a cloudy day; strongest headwind
                         and gust in the driving hours (10 / 50 / 90 % over the versions)
  fig_scenarios.png      per day along the route: energy (scenarios and band), probability of a
                         cloudy day, strongest headwind in the driving hours

Usage (same folder as trip_forecast.py):
    python race_scenarios.py                       # next 5 days
    python race_scenarios.py --days 3
    python race_scenarios.py --reliability validation_openmeteo_raceweeks/reliability.csv
"""
import argparse
import csv
import datetime as dt
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trip_forecast as tf   # noqa: E402  (route, clear sky, fetch, URLs, correction factor)
from om_wind import bearing, headwind   # noqa: E402

MODEL = "ecmwf_ifs025"
HOURLY = ["shortwave_radiation", "wind_speed_10m", "wind_gusts_10m", "wind_direction_10m"]
CLOUDY_DAY = 0.8          # cloudy day: less than 80 % of a clear day's energy (as om_valid.py)
DRIVE_HOURS = (8, 17)     # local driving time
SCEN = [("dark", 10), ("middle", 50), ("bright", 90)]
LEAD_LABEL = {0: "short lead", 1: "1 day ahead"}


def members(ans, var, n_stamps):
    """{member name: (points × hours)} for var from an ensemble answer."""
    first = next((d for d in ans if d and d.get("hourly")), None)
    keys = sorted(k for k in (first or {}).get("hourly", {}) if k == var or k.startswith(var + "_member"))
    out = {}
    for key in keys:
        arr = np.full((len(ans), n_stamps), np.nan)
        for i, d in enumerate(ans):
            v = ((d or {}).get("hourly") or {}).get(key)
            if v and len(v) == n_stamps:
                arr[i] = [np.nan if x is None else x for x in v]
        if np.isfinite(arr).any():
            out["control" if key == var else key.split("_member")[1]] = arr
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--days", type=int, default=5)
    ap.add_argument("--route", default=os.path.join(here, "route_locations.py"))
    ap.add_argument("--reliability", default=None, help="reliability.csv from om_valid.py (optional)")
    ap.add_argument("--no-bias-correction", action="store_true")
    ap.add_argument("--out", default="race_scenarios")
    a = ap.parse_args()

    pts = tf.load_route(a.route)
    lat = np.array([p[0] for p in pts])
    lon = np.array([p[1] for p in pts])
    km = np.concatenate([[0.0], np.cumsum([float(tf.haversine_km(lat[i], lon[i], lat[i + 1], lon[i + 1]))
                                           for i in range(len(pts) - 1)])])
    i0 = np.clip(np.arange(len(pts)) - 1, 0, len(pts) - 1)
    i1 = np.clip(np.arange(len(pts)) + 1, 0, len(pts) - 1)
    head = bearing(lat[i0], lon[i0], lat[i1], lon[i1])
    fac = 1.0 if a.no_bias_correction else tf.BIAS_FACTOR.get(MODEL, 1.0)
    now_local = dt.datetime.now(dt.timezone.utc).replace(tzinfo=None) + tf.LOCAL
    today = now_local.date()
    days = [today + dt.timedelta(days=k) for k in range(a.days)]
    print(f"{len(pts)} route points, days (local) {days[0]:%d.%m.} – {days[-1]:%d.%m.}")

    base = dict(hourly=",".join(HOURLY), models=MODEL, timezone="GMT", wind_speed_unit="ms",
                forecast_days=a.days + 2)
    print("  ECMWF main forecast …")
    det = tf.fetch(tf.FC_URL, pts, base, "ECMWF")
    print("  ECMWF ensemble (51 versions) …")
    ens = tf.fetch(tf.ENS_URL, pts, base, "ECMWF ensemble")
    if not det:
        sys.exit("No ECMWF forecast received.")
    stamps = next(d for d in det if d and d.get("hourly"))["hourly"]["time"]
    starts = [dt.datetime.fromisoformat(s) - dt.timedelta(hours=1) for s in stamps]   # hour starts, UTC
    S = len(stamps)

    def grid(ans, var):
        arr = np.full((len(pts), S), np.nan)
        for i, d in enumerate(ans or []):
            v = ((d or {}).get("hourly") or {}).get(var)
            if v and len(v) == S:
                arr[i] = [np.nan if x is None else x for x in v]
        return arr
    main_f = {v: grid(det, v) for v in HOURLY}
    main_f["shortwave_radiation"] = main_f["shortwave_radiation"] * fac
    ens_f = {}
    if ens:
        es = next((d for d in ens if d and d.get("hourly")), {}).get("hourly", {}).get("time")
        if es == stamps:
            ens_f = {v: members(ens, v, S) for v in HOURLY}
            ens_f["shortwave_radiation"] = {k: x * fac for k, x in ens_f["shortwave_radiation"].items()}
    n_mem = len(ens_f.get("shortwave_radiation", {}))
    if n_mem < 10:
        print("  ! no usable ensemble – only the main forecast" + (" and the historical band" if a.reliability else ""))
        ens_f = {}
    else:
        print(f"  {n_mem} ensemble versions; wind in the ensemble: "
              + ", ".join(v for v in HOURLY[1:] if len(ens_f.get(v, {})) >= 10) or "none")

    loc = [s + tf.LOCAL for s in starts]
    cs = np.stack([tf.clear_sky(lat, lon, s + dt.timedelta(minutes=30)) for s in starts], axis=1)
    drive = np.array([DRIVE_HOURS[0] <= t.hour < DRIVE_HOURS[1] for t in loc])
    day_idx = {d: [j for j, t in enumerate(loc) if t.date() == d] for d in days}
    days = [d for d in days if len(day_idx[d]) == 24]          # only complete days
    if not days:
        sys.exit("The forecast does not cover a complete local day.")

    def energy(g, js):                         # kWh/m² per point
        sub = g[:, js]
        return np.where(np.isfinite(sub).all(axis=1), np.nansum(sub, axis=1) / 1000, np.nan)

    # historical band from om_valid's reliability.csv (deviation of the point-day energy in % of a clear day)
    hist = {}
    if a.reliability:
        for r in csv.DictReader(open(a.reliability, encoding="utf-8")):
            if r["model"] == MODEL and r["scale"] == "day" and r["period"] == "all" and r["weather"] == "all":
                hist[r["lead"]] = (float(r["p10"]), float(r["p90"]))
        print(f"  historical band from {a.reliability}: " + (", ".join(hist) or "nothing found"))

    scen_member = {}                            # day -> {scenario: member}
    rows_d = []
    for d in days:
        js = day_idx[d]
        lead = (d - today).days
        e_cs = energy(cs, js)
        e_main = energy(main_f["shortwave_radiation"], js)
        hw_main = headwind(main_f["wind_speed_10m"], main_f["wind_direction_10m"], head[:, None])
        jd = [j for j in js if drive[j]]
        rec = {i: dict(point=pts[i][2], km=round(km[i], 1), latitude=pts[i][0], longitude=pts[i][1],
                       local_day=d.isoformat(), lead_days=lead, clear_day_kwh_m2=round(e_cs[i], 2),
                       main_kwh_m2=round(e_main[i], 2),
                       main_max_headwind_ms=round(float(np.nanmax(hw_main[i, jd])), 1),
                       main_max_gust_ms=round(float(np.nanmax(main_f["wind_gusts_10m"][i, jd])), 1))
               for i in range(len(pts))}
        lab = LEAD_LABEL.get(lead, f"{lead} days ahead")
        if lab in hist:
            lo, hi = hist[lab]
            for i in rec:
                rec[i]["hist_p10_kwh_m2"] = round(e_main[i] + lo / 100 * e_cs[i], 2)
                rec[i]["hist_p90_kwh_m2"] = round(e_main[i] + hi / 100 * e_cs[i], 2)
        if ens_f:
            mem = ens_f["shortwave_radiation"]
            names = list(mem)
            E = np.stack([energy(mem[k], js) for k in names])            # members × points
            total = np.nansum(E, axis=1)
            order = np.argsort(total)
            scen_member[d] = {s: names[order[int(round(q / 100 * (len(names) - 1)))]] for s, q in SCEN}
            for i in rec:
                e = E[:, i][np.isfinite(E[:, i])]
                if len(e):
                    p10, p50, p90 = np.percentile(e, [10, 50, 90])
                    rec[i].update(ens_p10_kwh_m2=round(p10, 2), ens_p50_kwh_m2=round(p50, 2),
                                  ens_p90_kwh_m2=round(p90, 2), versions=len(e),
                                  cloudy_day_prob_pct=round(100 * float((e < CLOUDY_DAY * e_cs[i]).mean())))
                for s, _ in SCEN:
                    rec[i][f"{s}_kwh_m2"] = round(float(E[names.index(scen_member[d][s]), i]), 2)
            ws, wd, wg = (ens_f.get(v, {}) for v in ("wind_speed_10m", "wind_direction_10m", "wind_gusts_10m"))
            common = [k for k in ws if k in wd]
            if len(common) >= 10:
                hmax = np.stack([np.nanmax(headwind(ws[k], wd[k], head[:, None])[:, jd], axis=1) for k in common])
                for i in rec:
                    p = np.nanpercentile(hmax[:, i], [10, 50, 90])
                    rec[i].update(max_headwind_p10_ms=round(p[0], 1), max_headwind_p50_ms=round(p[1], 1),
                                  max_headwind_p90_ms=round(p[2], 1))
            if len(wg) >= 10:
                gmax = np.stack([np.nanmax(wg[k][:, jd], axis=1) for k in wg])
                for i in rec:
                    rec[i]["max_gust_p90_ms"] = round(float(np.nanpercentile(gmax[:, i], 90)), 1)
        rows_d += list(rec.values())

    os.makedirs(a.out, exist_ok=True)
    fields = list(dict.fromkeys(k for r in rows_d for k in r))
    with open(os.path.join(a.out, "scenarios_days.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows_d)

    with open(os.path.join(a.out, "scenarios_hourly.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["scenario", "ensemble_version", "hour_start_local", "hour_start_utc", "point", "km",
                    "latitude", "longitude", "driving_direction_deg", "is_driving_hour", "clear_sky_wm2", "ghi_wm2",
                    "wind_speed_ms", "wind_gusts_ms", "wind_direction_deg", "headwind_ms"])
        for d in days:
            srcs = [("main", "", main_f)]
            for s, _ in SCEN:
                k = scen_member.get(d, {}).get(s)
                if k:
                    srcs.append((s, k, {v: ens_f.get(v, {}).get(k) for v in HOURLY}))
            for name, k, F in srcs:
                for j in day_idx[d]:
                    for i in range(len(pts)):
                        val = lambda v: (None if F.get(v) is None or not np.isfinite(F[v][i, j]) else float(F[v][i, j]))
                        sp, di = val("wind_speed_10m"), val("wind_direction_10m")
                        hw = None if sp is None or di is None else float(headwind(sp, di, head[i]))
                        r_ = lambda x, nd=1: "" if x is None else round(x, nd)
                        w.writerow([name, k, f"{loc[j]:%Y-%m-%d %H:%M}", f"{starts[j]:%Y-%m-%d %H:%M}", pts[i][2],
                                    round(km[i], 1), pts[i][0], pts[i][1], round(float(head[i])), int(drive[j]),
                                    round(float(cs[i, j])), r_(val("shortwave_radiation"), 0), r_(sp),
                                    r_(val("wind_gusts_10m")), r_(di, 0), r_(hw)])

    # printed summary per day (no averages: ranges along the route)
    print("\nPer day (along the whole route):")
    for d in days:
        rr = [r for r in rows_d if r["local_day"] == d.isoformat()]
        line = f"  {d:%a %d.%m.}: main {min(r['main_kwh_m2'] for r in rr):.1f}–{max(r['main_kwh_m2'] for r in rr):.1f} kWh/m²"
        if "cloudy_day_prob_pct" in rr[0]:
            risky = [r for r in rr if r.get("cloudy_day_prob_pct", 0) >= 30]
            line += (f"; cloudy day ≥ 30 % likely at {len(risky)} of {len(rr)} points"
                     + (f" (km {risky[0]['km']:.0f}–{risky[-1]['km']:.0f})" if risky else ""))
        line += f"; strongest headwind {max(r['main_max_headwind_ms'] for r in rr):.1f} m/s"
        print(line)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed – no figure")
        return
    fig, axs = plt.subplots(len(days), 3, figsize=(18, 3.2 * len(days)), squeeze=False,
                            gridspec_kw=dict(width_ratios=[2, 1.2, 1.2]))
    scol = {"dark": "#495057", "middle": "#1971c2", "bright": "#f59f00"}
    for r_i, d in enumerate(days):
        rr = [r for r in rows_d if r["local_day"] == d.isoformat()]
        g = lambda key: np.array([r.get(key, np.nan) for r in rr], float)
        ax = axs[r_i, 0]
        ax.plot(km, g("clear_day_kwh_m2"), color="0.6", lw=0.8, label="clear day")
        if "ens_p10_kwh_m2" in rr[0]:
            ax.fill_between(km, g("ens_p10_kwh_m2"), g("ens_p90_kwh_m2"), color="#a5d8ff", alpha=0.6,
                            label="ensemble: 8 of 10 versions in here")
            for s, _ in SCEN:
                ax.plot(km, g(f"{s}_kwh_m2"), color=scol[s], lw=1.2, label=f"scenario {s}")
        if "hist_p10_kwh_m2" in rr[0]:
            ax.fill_between(km, g("hist_p10_kwh_m2"), g("hist_p90_kwh_m2"), color="none", hatch="///",
                            edgecolor="0.5", lw=0, label="past errors: 8 of 10 cases in here")
        ax.plot(km, g("main_kwh_m2"), color="#ff7f0e", lw=1.8, label=f"ECMWF × {fac:.2f} (main)")
        ax.set_ylabel(f"{d:%a %d.%m.}\nkWh/m² per day")
        if r_i == 0:
            ax.legend(fontsize=7, ncol=3, loc="lower left")
            ax.set_title("Energy per day at every route point")
        ax = axs[r_i, 1]
        if "cloudy_day_prob_pct" in rr[0]:
            ax.fill_between(km, g("cloudy_day_prob_pct"), color="#868e96", alpha=0.6)
        ax.set_ylim(0, 100)
        if r_i == 0:
            ax.set_title("Probability of a cloudy day (%)")
        ax = axs[r_i, 2]
        if "max_headwind_p10_ms" in rr[0]:
            ax.fill_between(km, g("max_headwind_p10_ms"), g("max_headwind_p90_ms"), color="#ffc9c9", alpha=0.8,
                            label="ensemble 10–90 %")
        ax.plot(km, g("main_max_headwind_ms"), color="#c92a2a", lw=1.2, label="ECMWF main")
        ax.axhline(0, color="k", lw=0.6)
        if r_i == 0:
            ax.set_title("Strongest headwind in the driving hours (m/s, − = tailwind)")
            ax.legend(fontsize=7)
        for c_i in range(3):
            axs[r_i, c_i].grid(alpha=0.3)
            axs[r_i, c_i].set_xlim(km[0], km[-1])
    for c_i in range(3):
        axs[-1, c_i].set_xlabel("route km (Darwin → Adelaide)")
    fig.suptitle(f"Weather scenarios for the strategy, from {now_local:%d.%m.%Y %H:%M} local time", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(a.out, "fig_scenarios.png"), dpi=110)
    plt.close(fig)
    print(f"\n→ {a.out}/: scenarios_hourly.csv, scenarios_days.csv, fig_scenarios.png")


if __name__ == "__main__":
    main()
