#!/usr/bin/env python3
"""
Weather scenarios with probabilities for the race-strategy optimisation – hour by hour.

In the race we optimise the driving strategy for several weather scenarios and decide from
those results how to drive. This script delivers the scenarios: irradiance (W/m²) AND wind for
every route point and every hour of the next days, each scenario with a clear meaning.

Where the probabilities come from: the ECMWF ensemble. ECMWF computes its forecast 51 times
with slightly changed starting conditions (Open-Meteo: ensemble API). Where the 51 versions
agree, the forecast is certain; where they spread, it is uncertain. "35 of 51 versions forecast
a cloudy hour" = 69 % probability of a cloudy hour (irradiance below 60 % of clear sky).

Scenarios (one complete, physically consistent weather development each – not a mix of
percentiles, so sun and wind fit together):
  main      the normal ECMWF forecast (× 1.06, like everywhere in the project)
  dark      the ensemble version with the 10 %-least sunshine over the route that day:
            only about 1 in 10 versions is darker → plan the reserve for this one
  middle    the version in the middle (50 %)
  bright    the version with the 10 %-most sunshine: only about 1 in 10 versions is brighter
The versions are ranked per local day by their irradiance summed over all route points and hours.

With --reliability <om_valid output>/reliability.csv a second band is added: the main
forecast shifted by how far the hourly irradiance of ECMWF was off in the past at the same lead
time (10 % / 90 % of the deviations in W/m²). This works also when the ensemble is missing.

Output (folder race_scenarios/):
  scenarios_hourly.csv   per scenario, route point and hour: irradiance (W/m²), clear sky, wind
                         speed, gusts, direction, headwind (m/s; + = against us), driving hour
  ensemble_hourly.csv    per route point and hour: main forecast, band from past errors,
                         ensemble 10 / 50 / 90 % (W/m²), probability of a cloudy hour, headwind
                         (main and ensemble 10 / 50 / 90 %), gusts (ensemble 90 %)
  fig_scenarios.png      per day: irradiance per route km and hour for main, dark, middle, bright
  fig_scenario_risk.png  per day, per km and hour: probability of a cloudy hour, uncertainty
                         (ensemble 90 % − 10 %), headwind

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
CLOUDY_HOUR = 0.6         # cloudy hour: irradiance below 60 % of clear sky (as om_valid.py)
MIN_CS = 200              # judge clouds only when clear sky > 200 W/m² (as om_valid.py)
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

    # historical band from om_valid's reliability.csv: how far the hourly irradiance was off in the past
    hist = {}
    if a.reliability:
        for r in csv.DictReader(open(a.reliability, encoding="utf-8")):
            if (r.get("model") == MODEL and r.get("period") == "all" and r.get("weather") == "all"
                    and r.get("p10_wm2") not in (None, "")):
                hist[r["lead"]] = (float(r["p10_wm2"]), float(r["p90_wm2"]))
        print(f"  historical band from {a.reliability}: " + (", ".join(hist) or
              "nothing found (run the new om_valid.py first – it writes the deviations in W/m²)"))

    G = main_f["shortwave_radiation"]
    hw_main = headwind(main_f["wind_speed_10m"], main_f["wind_direction_10m"], head[:, None])
    scen_member = {}                            # day -> {scenario: member}
    stats = {}                                  # name -> points × hours (ensemble statistics)
    if ens_f:
        mem = ens_f["shortwave_radiation"]
        names = list(mem)
        M = np.stack([mem[k] for k in names])                          # members × points × hours
        stats["ens_p10"], stats["ens_p50"], stats["ens_p90"] = np.nanpercentile(M, [10, 50, 90], axis=0)
        cloudy = (M < CLOUDY_HOUR * cs[None]) & np.isfinite(M)
        stats["cloud_prob"] = np.where(cs > MIN_CS, 100 * cloudy.sum(axis=0) / np.maximum(np.isfinite(M).sum(axis=0), 1),
                                       np.nan)
        for d in days:
            js = day_idx[d]
            total = np.nansum(M[:, :, js], axis=(1, 2))                    # sunshine over route and day
            order = np.argsort(total)
            scen_member[d] = {s: names[order[int(round(q / 100 * (len(names) - 1)))]] for s, q in SCEN}
        ws, wd, wg = (ens_f.get(v, {}) for v in ("wind_speed_10m", "wind_direction_10m", "wind_gusts_10m"))
        common = [k for k in ws if k in wd]
        if len(common) >= 10:
            HW = np.stack([headwind(ws[k], wd[k], head[:, None]) for k in common])
            stats["hw_p10"], stats["hw_p50"], stats["hw_p90"] = np.nanpercentile(HW, [10, 50, 90], axis=0)
        if len(wg) >= 10:
            stats["gust_p90"] = np.nanpercentile(np.stack(list(wg.values())), 90, axis=0)
    lead_of = {j: (loc[j].date() - today).days for j in range(S)}
    hist_lo = np.full_like(G, np.nan)
    hist_hi = np.full_like(G, np.nan)
    for j in range(S):
        lab = LEAD_LABEL.get(lead_of[j], f"{lead_of[j]} days ahead")
        if lab in hist and np.any(cs[:, j] > 0):
            night = cs[:, j] <= 0
            hist_lo[:, j] = np.where(night, 0, np.clip(G[:, j] + hist[lab][0], 0, None))
            hist_hi[:, j] = np.where(night, 0, np.clip(G[:, j] + hist[lab][1], 0, cs[:, j] * 1.3))

    os.makedirs(a.out, exist_ok=True)
    rnd = lambda x, nd=0: "" if x is None or not np.isfinite(x) else round(float(x), nd)
    with open(os.path.join(a.out, "ensemble_hourly.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["hour_start_local", "hour_start_utc", "lead_days", "point", "km", "latitude", "longitude",
                    "is_driving_hour", "clear_sky_wm2", "main_wm2", "past_errors_p10_wm2", "past_errors_p90_wm2",
                    "ens_p10_wm2", "ens_p50_wm2", "ens_p90_wm2", "cloudy_hour_prob_pct",
                    "main_headwind_ms", "headwind_p10_ms", "headwind_p50_ms", "headwind_p90_ms", "gust_p90_ms"])
        for d in days:
            for j in day_idx[d]:
                if not np.any(cs[:, j] > 0):
                    continue
                for i in range(len(pts)):
                    sv = lambda k: rnd(stats[k][i, j], 1 if k.startswith(("hw", "gust")) else 0) if k in stats else ""
                    w.writerow([f"{loc[j]:%Y-%m-%d %H:%M}", f"{starts[j]:%Y-%m-%d %H:%M}", lead_of[j], pts[i][2],
                                round(km[i], 1), pts[i][0], pts[i][1], int(drive[j]), rnd(cs[i, j]), rnd(G[i, j]),
                                rnd(hist_lo[i, j]), rnd(hist_hi[i, j]), sv("ens_p10"), sv("ens_p50"), sv("ens_p90"),
                                sv("cloud_prob"), rnd(hw_main[i, j], 1), sv("hw_p10"), sv("hw_p50"), sv("hw_p90"),
                                sv("gust_p90")])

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

    # printed summary per day (no averages)
    print("\nPer day (driving hours 08–17, whole route):")
    for d in days:
        jd = [j for j in day_idx[d] if drive[j]]
        line = f"  {d:%a %d.%m.}: ECMWF main up to {np.nanmax(G[:, jd]):.0f} W/m²"
        if "cloud_prob" in stats:
            cp = stats["cloud_prob"][:, jd]
            risky = np.where(np.nanmax(np.nan_to_num(cp, nan=0), axis=1) >= 30)[0]
            line += (f"; cloudy hour ≥ 30 % likely at {len(risky)} of {len(pts)} points"
                     + (f" (km {km[risky[0]]:.0f}–{km[risky[-1]]:.0f})" if len(risky) else ""))
        line += f"; strongest headwind {np.nanmax(hw_main[:, jd]):.1f} m/s"
        print(line)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed – no figure")
        return
    hours = [h for h in range(5, 20)]                       # local hours shown (sunrise … sunset)
    km_edges = np.concatenate([[km[0]], (km[:-1] + km[1:]) / 2, [km[-1]]])

    def cols(d):
        """hour indices of day d for the shown local hours (None where missing)."""
        by_h = {loc[j].hour: j for j in day_idx[d]}
        return [by_h.get(h) for h in hours]

    def grid(arr, d):
        out = np.full((len(pts), len(hours)), np.nan)
        for c, j in enumerate(cols(d)):
            if j is not None and arr is not None:
                out[:, c] = arr[:, j]
        return out

    def draw(ax, data, cmap, vmin, vmax):
        return ax.pcolormesh(np.arange(len(hours) + 1), km_edges, data, cmap=cmap, vmin=vmin, vmax=vmax,
                             shading="flat")

    def style(ax, r_i, c_i, d, n_rows):
        ax.invert_yaxis()
        ax.set_xticks(np.arange(0, len(hours), 2), [f"{hours[k]:02d}:30" for k in range(0, len(hours), 2)],
                      fontsize=7)          # cells are the hours hh:30–hh+1:30 local (ACST = UTC + 9:30)
        ax.axvspan(hours.index(DRIVE_HOURS[0]), hours.index(DRIVE_HOURS[1]), color="none", ec="w", lw=1.2, ls="--")
        if c_i == 0:
            ax.set_ylabel(f"{d:%a %d.%m.}\nroute km")
        if r_i == n_rows - 1:
            ax.set_xlabel("local time (ACST)")

    # 1) the scenarios: irradiance per route km and hour
    srcs = [("main", f"ECMWF × {fac:.2f} (main forecast)")] + [(s, f"scenario {s}") for s, _ in SCEN
                                                              if scen_member]
    fig, axs = plt.subplots(len(days), len(srcs), figsize=(4.2 * len(srcs) + 1, 3.3 * len(days)), squeeze=False)
    for r_i, d in enumerate(days):
        for c_i, (name, title) in enumerate(srcs):
            arr = G if name == "main" else ens_f["shortwave_radiation"][scen_member[d][name]]
            pc = draw(axs[r_i, c_i], grid(arr, d), "inferno", 0, 1100)
            style(axs[r_i, c_i], r_i, c_i, d, len(days))
            if r_i == 0:
                axs[r_i, c_i].set_title(title, fontsize=10)
    fig.colorbar(pc, ax=axs, label="irradiance [W/m²]", shrink=0.6)
    fig.suptitle(f"Weather scenarios: irradiance along the route, hour by hour (dashed = driving hours) – "
                 f"from {now_local:%d.%m.%Y %H:%M} local time", fontsize=12)
    fig.savefig(os.path.join(a.out, "fig_scenarios.png"), dpi=110, bbox_inches="tight")
    plt.close(fig)

    # 2) the risks: probability of a cloudy hour, ensemble spread, headwind
    panels = []
    if "cloud_prob" in stats:
        panels.append(("cloud_prob", f"probability of a cloudy hour (%)\n(< {CLOUDY_HOUR:.0%} of clear sky)",
                       "Greys", 0, 100))
        stats["spread"] = stats["ens_p90"] - stats["ens_p10"]
        panels.append(("spread", "uncertainty: ensemble 90 % − 10 % [W/m²]", "Purples", 0, 600))
    panels.append(("hw_main", "headwind, ECMWF main [m/s]\n(red = against us, blue = from behind)", "RdBu_r", -8, 8))
    stats["hw_main"] = hw_main
    fig, axs = plt.subplots(len(days), len(panels), figsize=(4.6 * len(panels) + 1, 3.3 * len(days)), squeeze=False)
    for c_i, (key, title, cmap, vmin, vmax) in enumerate(panels):
        for r_i, d in enumerate(days):
            pc = draw(axs[r_i, c_i], grid(stats[key], d), cmap, vmin, vmax)
            style(axs[r_i, c_i], r_i, c_i, d, len(days))
            if r_i == 0:
                axs[r_i, c_i].set_title(title, fontsize=10)
        fig.colorbar(pc, ax=axs[:, c_i], shrink=0.6)
    fig.suptitle("Where and when is the forecast uncertain? (dashed = driving hours)", fontsize=12)
    fig.savefig(os.path.join(a.out, "fig_scenario_risk.png"), dpi=110, bbox_inches="tight")
    plt.close(fig)
    print(f"\n→ {a.out}/: scenarios_hourly.csv, ensemble_hourly.csv, fig_scenarios.png, fig_scenario_risk.png")


if __name__ == "__main__":
    main()
