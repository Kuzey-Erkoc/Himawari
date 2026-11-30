#!/usr/bin/env python3
"""
Wind forecasts of the weather models vs. what actually blew, along our race route.

Wind matters for the car as much as the sun: speed, gusts and direction. For the car the
important number is the HEADWIND: the part of the wind that blows against the direction we
drive (route Darwin → Adelaide, the driving direction is taken from the route points).

For every route point and every hour of the period the script fetches (Open-Meteo, m/s):
  forecasts   wind speed and gusts at 10 m and wind direction, ECMWF and GFS
                * "short lead": the newest forecast for each hour
                * "1 day ahead" … "5 days ahead": what the model said 1 … 5 days before
  actual      ERA5 reanalysis (Copernicus/ECMWF): the best reconstruction of the weather that
              includes the measurements of the weather stations. Not a measurement on the
              route itself, but independent of the forecasts. Gusts: ERA5 has none, so they come
              from ERA5-Land (if Open-Meteo delivers them), otherwise gusts are left out.

Only driving hours (08–17 local time) are evaluated. No averages: every single point-hour is
kept and described by shares, percentiles and the maximum.

Output (folder validation_wind_<start date>/):
  wind_hourly.csv           all values per route point and hour (driving hours)
  wind_reliability.csv      per model, lead time and variable: share within ±2 m/s (direction
                            ±30°), share too weak / too strong, 50 % / 90 % percentile and
                            maximum of the deviation
  fig_wind_deltas.png       every single deviation as a dot, per lead time
  fig_wind_reliability.png  per lead time: how often within ±2 m/s / ±30°, and the 90 % deviation
  fig_wind_timeseries.png   ECMWF newest / 1 day / 2 days before vs. actual at four places

Usage (same folder as om_valid.py):
    python om_wind.py                                   # race week 22–29 Aug 2026
    python om_wind.py --race-weeks                      # 22–29 Aug 2024, 2025 and 2026
    python om_wind.py --period 2025-08-22 2025-08-29
"""
import argparse
import collections
import csv
import datetime as dt
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import om_valid as ov  # noqa: E402  (route, fetch, time helpers, periods)

ARCHIVE_URL = "https://archive-api.open-meteo.com/v1/archive"
VARS = ["wind_speed_10m", "wind_gusts_10m", "wind_direction_10m"]
DRIVE_HOURS = (8, 17)          # local time: driving from 08:00 to 17:00
WITHIN_MS = 2.0                # "right" if within ±2 m/s (≈ ±7 km/h)
WITHIN_DEG = 30.0              # direction "right" if within ±30°
MIN_SPEED_DIR = 3.0            # judge the direction only when the wind blows with ≥ 3 m/s
VARIABLES = [("speed", "wind speed", "m/s"), ("gusts", "gusts", "m/s"),
             ("headwind", "headwind (+ against us, − from behind)", "m/s"), ("direction", "direction", "°")]


def bearing(lat1, lon1, lat2, lon2):
    """Compass direction from point 1 to point 2, degrees (0 = north, 90 = east)."""
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(lon2 - lon1)
    x = np.sin(dl) * np.cos(p2)
    y = np.cos(p1) * np.sin(p2) - np.sin(p1) * np.cos(p2) * np.cos(dl)
    return (np.degrees(np.arctan2(x, y)) + 360) % 360


def headwind(speed, direction_from, heading):
    """Part of the wind against the driving direction (m/s). Wind directions are where the wind
    comes FROM; wind from straight ahead = full headwind, from behind = negative (tailwind)."""
    return speed * np.cos(np.radians(direction_from - heading))


def angle_diff(a, b):
    """a − b wrapped to −180 … 180°."""
    return (a - b + 180) % 360 - 180


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--route", default=os.path.join(here, "route_locations.py"))
    p.add_argument("--period", nargs=2, action="append", metavar=("START", "END"))
    p.add_argument("--race-weeks", action="store_true", help="22–29 Aug of 2024, 2025 and 2026")
    p.add_argument("--models", default=ov.DEFAULT_MODELS)
    p.add_argument("--every", type=int, default=1, help="use every N-th route point")
    p.add_argument("--out", default=None)
    a = p.parse_args()

    route = ov.load_route(a.route)
    km = np.concatenate([[0.0], np.cumsum([ov.haversine_km(route[i][0], route[i][1], route[i + 1][0],
                                                            route[i + 1][1]) for i in range(len(route) - 1)])])
    # driving direction at each point: from the point before to the point after
    rlat = np.array([q[0] for q in route])
    rlon = np.array([q[1] for q in route])
    i0 = np.clip(np.arange(len(route)) - 1, 0, len(route) - 1)
    i1 = np.clip(np.arange(len(route)) + 1, 0, len(route) - 1)
    rhead = bearing(rlat[i0], rlon[i0], rlat[i1], rlon[i1])
    sel = list(range(0, len(route), max(1, a.every)))
    if sel[-1] != len(route) - 1:
        sel.append(len(route) - 1)
    pts = [route[i] for i in sel]
    pkm, head = km[sel], rhead[sel]
    lat = np.array([q[0] for q in pts])
    lon = np.array([q[1] for q in pts])
    models = [m.strip() for m in a.models.split(",") if m.strip()]
    periods = [tuple(x) for x in (a.period or (ov.RACE_WEEKS if a.race_weeks else ov.DEFAULT_PERIODS))]
    pdates = [(dt.date.fromisoformat(s), dt.date.fromisoformat(e)) for s, e in periods]
    plabels = [f"{d0:%d.%m.}–{d1:%d.%m.%Y}" for d0, d1 in pdates]
    if a.out is None:
        a.out = os.path.join(here, "validation_wind_raceweeks" if a.race_weeks and not a.period
                             else f"validation_wind_{periods[0][0]}")
    os.makedirs(a.out, exist_ok=True)
    print(f"{len(pts)} route points, models: {', '.join(models)}")

    times = []
    for d0, d1 in pdates:
        t = dt.datetime.combine(d0 - dt.timedelta(days=1), dt.time())
        while t < dt.datetime.combine(d1 + dt.timedelta(days=1), dt.time()):
            if d0 <= ov.local_date(t) <= d1:
                times.append(t)
            t += dt.timedelta(hours=1)
    times = sorted(set(times))
    n, T = len(pts), len(times)

    data = collections.OrderedDict()        # (source, variable) -> n × T, variable in VARS
    def put(key, arr):
        data[key] = np.where(np.isfinite(data[key]), data[key], arr) if key in data else arr

    for (s, e), (d0, d1) in zip(periods, pdates):
        print(f"\nPeriod {s} … {e} (local dates)")
        base = dict(start_date=f"{d0 - dt.timedelta(days=1)}", end_date=e, timezone="GMT", wind_speed_unit="ms")
        print("  actual (ERA5) …")
        tr = ov.fetch(ARCHIVE_URL, pts, dict(base, hourly="wind_speed_10m,wind_direction_10m", models="era5"),
                      "ERA5")
        for v in ("wind_speed_10m", "wind_direction_10m"):
            put(("actual", v), ov.to_grid(tr, v, times, n))
        tg = ov.fetch(ARCHIVE_URL, pts, dict(base, hourly="wind_gusts_10m", models="era5_land"), "ERA5-Land gusts")
        put(("actual", "wind_gusts_10m"), ov.to_grid(tg, "wind_gusts_10m", times, n))
        for m in models:
            print(f"  {m}: short lead …")
            h = ov.fetch(ov.HIST_URL, pts, dict(base, hourly=",".join(VARS), models=m), f"{m} short lead")
            for v in VARS:
                put((f"{m} | short lead", v), ov.to_grid(h, v, times, n))
            print(f"  {m}: 1 to {ov.MAX_LEAD_DAYS} days ahead …")
            vs = ",".join(f"{v}_previous_day{d}" for v in VARS for d in range(1, ov.MAX_LEAD_DAYS + 1))
            pr = ov.fetch(ov.PREV_URL, pts, dict(base, hourly=vs, models=m), f"{m} previous runs")
            for d, lab in ov.LEADS[1:]:
                for v in VARS:
                    put((f"{m} | {lab}", v), ov.to_grid(pr, f"{v}_previous_day{d}", times, n))

    act_s, act_d, act_g = (data[("actual", v)] for v in ("wind_speed_10m", "wind_direction_10m", "wind_gusts_10m"))
    if not np.isfinite(act_s).any():
        sys.exit("No ERA5 wind – nothing to compare. Check the messages above.")
    has_gusts = np.isfinite(act_g).sum() > 0.5 * np.isfinite(act_s).sum()
    if not has_gusts:
        print("  (no actual gusts from ERA5-Land – gusts are shown as forecast only, not judged)")
    sources = [s for s in dict.fromkeys(k[0] for k in data) if s != "actual"
               and np.isfinite(data[(s, "wind_speed_10m")]).sum() > 0.5 * np.isfinite(act_s).sum()]
    for s in dict.fromkeys(k[0] for k in data):
        if s != "actual" and s not in sources:
            print(f"  (no or too few values for {s} – left out)")
    models = [m for m in models if any(s.startswith(f"{m} | ") for s in sources)]

    hloc = np.array([((t - dt.timedelta(hours=1) + dt.timedelta(hours=ov.LOCAL_OFFSET_H)).hour) for t in times])
    drive = (hloc >= DRIVE_HOURS[0]) & (hloc < DRIVE_HOURS[1])            # hour starts 08:00 … 16:00
    H = head[:, None]
    act_hw = headwind(act_s, act_d, H)

    # ---- hourly file (driving hours)
    with open(os.path.join(a.out, "wind_hourly.csv"), "w", newline="") as f:
        w = csv.writer(f)
        cols = []
        for s in ["actual"] + sources:
            cols += [f"{s} | speed", f"{s} | gusts", f"{s} | direction"]
        w.writerow(["time_utc_end_of_hour", "time_local_end_of_hour", "point", "km", "latitude", "longitude",
                    "driving_direction_deg"] + cols)
        for j, t in enumerate(times):
            if not drive[j]:
                continue
            for i in range(n):
                row = []
                for s in ["actual"] + sources:
                    for v in ("wind_speed_10m", "wind_gusts_10m", "wind_direction_10m"):
                        x = data[(s, v)][i, j]
                        row.append("" if not np.isfinite(x) else round(float(x), 1))
                w.writerow([t.strftime("%Y-%m-%d %H:%M"),
                            (t + dt.timedelta(hours=ov.LOCAL_OFFSET_H)).strftime("%Y-%m-%d %H:%M"),
                            pts[i][2], round(float(pkm[i]), 1), pts[i][0], pts[i][1], round(float(head[i]))] + row)

    # ---- deviations, every point-hour in driving hours
    deltas, rows = {}, []
    hour_period = np.array([next(pi for pi, (d0, d1) in enumerate(pdates) if d0 <= ov.local_date(t) <= d1)
                            for t in times])
    for s in sources:
        m, lab = s.split(" | ")
        fs, fg, fd = (data[(s, v)] for v in ("wind_speed_10m", "wind_gusts_10m", "wind_direction_10m"))
        ok = drive[None, :] & np.isfinite(fs) & np.isfinite(act_s)
        dv = {"speed": np.where(ok, fs - act_s, np.nan),
              "headwind": np.where(ok & np.isfinite(fd) & np.isfinite(act_d), headwind(fs, fd, H) - act_hw, np.nan),
              "direction": np.where(ok & np.isfinite(fd) & np.isfinite(act_d) & (act_s >= MIN_SPEED_DIR),
                                    angle_diff(fd, act_d), np.nan)}
        if has_gusts:
            dv["gusts"] = np.where(drive[None, :] & np.isfinite(fg) & np.isfinite(act_g), fg - act_g, np.nan)
        for var, v in dv.items():
            deltas[(m, lab, var)] = v
            thr = WITHIN_DEG if var == "direction" else WITHIN_MS
            groups = [("all", np.ones_like(v, bool))]
            if len(pdates) > 1:
                groups += [(plabels[pi], np.broadcast_to(hour_period == pi, v.shape)) for pi in range(len(pdates))]
            for plab, msk in groups:
                x = v[msk & np.isfinite(v)]
                if not len(x):
                    continue
                ax_ = np.abs(x)
                rows.append(dict(model=m, lead=lab, variable=var, period=plab, n=len(x),
                                 unit="deg" if var == "direction" else "m/s",
                                 within_pct=round(100 * float((ax_ <= thr).mean()), 1),
                                 too_low_pct=round(100 * float((x < -thr).mean()), 1),
                                 too_high_pct=round(100 * float((x > thr).mean()), 1),
                                 abs_p50=round(float(np.percentile(ax_, 50)), 1),
                                 abs_p90=round(float(np.percentile(ax_, 90)), 1),
                                 abs_max=round(float(ax_.max()), 1),
                                 p10=round(float(np.percentile(x, 10)), 1), p90=round(float(np.percentile(x, 90)), 1)))
    with open(os.path.join(a.out, "wind_reliability.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["model", "lead", "variable", "period", "unit", "n", "within_pct",
                                          "too_low_pct", "too_high_pct", "abs_p50", "abs_p90", "abs_max", "p10", "p90"])
        w.writeheader()
        w.writerows(rows)
    print(f"\nWind (driving hours {DRIVE_HOURS[0]:02d}–{DRIVE_HOURS[1]:02d} local; within = ±{WITHIN_MS:.0f} m/s, "
          f"direction ±{WITHIN_DEG:.0f}°):")
    for r in rows:
        if r["period"] == "all":
            u = r["unit"]
            print(f"  {r['model']:<13} {r['lead']:<13} {r['variable']:<9} {r['within_pct']:>5} % within, "
                  f"90 % of hours off by ≤ {r['abs_p90']} {u}, worst {r['abs_max']} {u}; "
                  f"too weak/left {r['too_low_pct']} %, too strong/right {r['too_high_pct']} %")

    # ---- figures
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.dates as mdates
    except ImportError:
        print("matplotlib not installed – no figures")
        return
    mcol = {"ecmwf_ifs025": "#ff7f0e", "gfs_global": "#2ca02c", "icon_global": "#d62728", "best_match": "#1f77b4"}
    tick = lambda lab: lab.replace(" ahead", " before").replace("short lead", "newest")
    vars_shown = [v for v in VARIABLES if any(k[2] == v[0] for k in deltas)]
    rng = np.random.default_rng(0)

    fig, axs = plt.subplots(len(vars_shown), len(models), figsize=(8 * len(models), 3.6 * len(vars_shown)),
                            squeeze=False)
    for c_i, m in enumerate(models):
        for r_i, (var, name, unit) in enumerate(vars_shown):
            ax = axs[r_i, c_i]
            thr = WITHIN_DEG if var == "direction" else WITHIN_MS
            labs = [lab for _, lab in ov.LEADS if (m, lab, var) in deltas]
            for x_i, lab in enumerate(labs):
                v = deltas[(m, lab, var)]
                v = v[np.isfinite(v)]
                if not len(v):
                    continue
                ax.scatter(x_i + rng.uniform(-0.25, 0.25, len(v)), v, s=2, color=mcol.get(m, "k"), alpha=0.12,
                           lw=0, rasterized=True)
                lo, hi = np.percentile(v, [10, 90])
                ax.plot([x_i, x_i], [lo, hi], color="k", lw=3, solid_capstyle="butt")
                ax.plot([x_i - 0.28, x_i + 0.28], [v.min()] * 2, "k", lw=1)
                ax.plot([x_i - 0.28, x_i + 0.28], [v.max()] * 2, "k", lw=1)
                r = next((q for q in rows if q["model"] == m and q["lead"] == lab and q["variable"] == var
                          and q["period"] == "all"), None)
                if r:
                    ax.text(x_i, 1.0, f"within: {r['within_pct']:.0f} %\n90 %: ≤ {r['abs_p90']:g} {unit}",
                            transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=7)
            ax.axhspan(-thr, thr, color="#2f9e44", alpha=0.1)
            ax.axhline(0, color="k", lw=0.8)
            ax.set_xticks(range(len(labs)), [tick(lab) for lab in labs], fontsize=8)
            ax.set_ylabel(f"forecast − actual [{unit}]")
            if var == "direction":
                ax.set_ylim(-180, 180)
            ax.set_title(f"{m}: {name}\n\n", fontsize=10)
            ax.grid(axis="y", alpha=0.3)
    fig.suptitle(f"Wind: how far off are the forecasts? Every dot = one route point in one driving hour "
                 f"(thick bar: 80 % of the hours, lines: smallest/largest; green: within ±{WITHIN_MS:g} m/s, "
                 f"direction ±{WITHIN_DEG:g}°)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(a.out, "fig_wind_deltas.png"), dpi=110)
    plt.close(fig)

    fig, axs = plt.subplots(2, len(vars_shown), figsize=(4.6 * len(vars_shown), 7.5), squeeze=False)
    for c_i, (var, name, unit) in enumerate(vars_shown):
        for m in models:
            rr = [next((q for q in rows if q["model"] == m and q["lead"] == lab and q["variable"] == var
                        and q["period"] == "all"), None) for _, lab in ov.LEADS]
            xs = [i for i, q in enumerate(rr) if q]
            axs[0, c_i].plot(xs, [rr[i]["within_pct"] for i in xs], "-o", color=mcol.get(m, "k"), label=m)
            axs[1, c_i].plot(xs, [rr[i]["abs_p90"] for i in xs], "-o", color=mcol.get(m, "k"),
                             label=f"{m}: 90 % of hours at most")
            axs[1, c_i].plot(xs, [rr[i]["abs_max"] for i in xs], ":x", color=mcol.get(m, "k"),
                             label=f"{m}: worst hour")
            if len(pdates) > 1:
                for pi, pl in enumerate(plabels):
                    rp = [next((q for q in rows if q["model"] == m and q["lead"] == lab and q["variable"] == var
                                and q["period"] == pl), None) for _, lab in ov.LEADS]
                    xp = [i for i, q in enumerate(rp) if q]
                    axs[0, c_i].plot(xp, [rp[i]["within_pct"] for i in xp], "-", color=mcol.get(m, "k"),
                                     alpha=0.3, lw=0.8)
        thr = f"±{WITHIN_DEG:g}°" if var == "direction" else f"±{WITHIN_MS:g} m/s"
        axs[0, c_i].set_title(f"{name}: % of hours within {thr}", fontsize=9)
        axs[0, c_i].set_ylim(0, 100)
        axs[1, c_i].set_title(f"{name}: deviation [{unit}]", fontsize=9)
        for r_i in range(2):
            axs[r_i, c_i].set_xticks(range(len(ov.LEADS)), [tick(lab) for _, lab in ov.LEADS], fontsize=7,
                                     rotation=30)
            axs[r_i, c_i].grid(alpha=0.3)
    axs[0, 0].legend(fontsize=7)
    axs[1, 0].legend(fontsize=7)
    fig.suptitle("Wind reliability by lead time" + (" (thin lines: the single periods " + ", ".join(plabels) + ")"
                                                    if len(pdates) > 1 else f" – {plabels[0]}"), fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "fig_wind_reliability.png"), dpi=110)
    plt.close(fig)

    places = [("Darwin", -12.46, 130.84), ("Alice Springs", -23.70, 133.88),
              ("Coober Pedy", -29.01, 134.76), ("Adelaide", -34.93, 138.60)]
    ec = "ecmwf_ifs025"
    ec_src = [(f"{ec} | {lab}", lab, ls) for lab, ls in (("short lead", "-"), ("1 day ahead", "--"),
                                                         ("2 days ahead", ":")) if f"{ec} | {lab}" in sources]
    if ec_src:
        loc = [t + dt.timedelta(hours=ov.LOCAL_OFFSET_H) - dt.timedelta(minutes=30) for t in times]
        fig, axs = plt.subplots(len(places), len(pdates), figsize=(8 * len(pdates), 2.8 * len(places)), squeeze=False)
        for r_i, (pname, pla, plo) in enumerate(places):
            i = int(np.argmin(ov.haversine_km(lat, lon, pla, plo)))
            for c_i, (d0, d1) in enumerate(pdates):
                ax = axs[r_i, c_i]
                js = [j for j, t in enumerate(times) if d0 <= ov.local_date(t) <= d1]
                tt = [loc[j] for j in js]
                for j0 in js:
                    if drive[j0]:
                        ax.axvspan(loc[j0] - dt.timedelta(minutes=30), loc[j0] + dt.timedelta(minutes=30),
                                   color="#fff3bf", lw=0)
                ax.plot(tt, act_s[i, js], "k", lw=1.6, label="actual speed (ERA5)")
                if has_gusts:
                    ax.plot(tt, act_g[i, js], color="0.5", lw=1, label="actual gusts (ERA5-Land)")
                for s, lab, ls in ec_src:
                    ax.plot(tt, data[(s, "wind_speed_10m")][i, js], ls, color="#ff7f0e", lw=1.2,
                            label=f"ECMWF speed, {tick(lab)}")
                    if lab == "short lead":
                        ax.plot(tt, data[(s, "wind_gusts_10m")][i, js], color="#ffc078", lw=1,
                                label="ECMWF gusts, newest")
                ax.set_title(f"{pname} (km {pkm[i]:.0f}, driving direction {head[i]:.0f}°)", fontsize=9)
                ax.set_ylabel("m/s")
                ax.xaxis.set_major_formatter(mdates.DateFormatter("%d.%m"))
                if r_i == 0 and c_i == 0:
                    ax.legend(fontsize=7, ncol=2)
        fig.suptitle("Wind at four places: actual vs. ECMWF (yellow = driving hours), local time ACST", fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(a.out, "fig_wind_timeseries.png"), dpi=110)
        plt.close(fig)
    print(f"\n→ results in {a.out}/: wind_hourly.csv, wind_reliability.csv, fig_wind_deltas.png, "
          f"fig_wind_reliability.png, fig_wind_timeseries.png")


if __name__ == "__main__":
    main()
