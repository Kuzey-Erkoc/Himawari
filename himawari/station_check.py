#!/usr/bin/env python3
"""
How good is the satellite value? Open-Meteo's Himawari irradiance vs. a ground station.

All our validations use the satellite (Open-Meteo Satellite Radiation API, from the
Himawari images) as "what actually arrived". This script checks the satellite itself against
a pyranometer on the ground.

Ground stations ON our route with minute data of the global irradiance (GHI):
  Darwin Airport      BoM 014015   Bureau of Meteorology one-minute solar data
  Alice Springs       BoM 015590   (free after registration, one station-month per download:
  Adelaide            BoM 023034    bom.gov.au/climate/data/oneminsolar – online currently only
  Woomera             BoM 016001    up to 2020, newer data on request from BoM Climate Data Services)
  Alice Springs BSRN  ASP          Baseline Surface Radiation Network, the reference quality
                                   station of BoM, one file per month (pangaea.de, search "BSRN ASP")
  our own car         WSC 2025     station_data/ – compared along the track by validate_car.py
Between Alice Springs and Woomera there is no public pyranometer – the satellite is all we have there.

Supported files (the format is detected from the content):
  * BoM one-minute solar data (comma separated, rows starting with "hm", UTC columns)
  * BSRN / PANGAEA .tab files (header in /* … */, columns "Date/Time" and "SWD [W/m**2]")
  * any CSV with a time column and a GHI column: --time-col, --ghi-col, --utc-offset

The station minutes are put together into the same intervals as the satellite values
(hourly, or 10 minutes with --native) and compared – no averages over the period: every
interval is kept and described by shares, percentiles and the maximum.

Output (folder station_check_<station>_<first day>/):
  station_vs_satellite.csv   per interval: station, satellite, clear sky, minutes with data
  fig_station.png            time series, station vs. satellite, deviations clear vs. cloudy hours
  printed                    share within ±10 % of clear sky, 90 % and worst deviation, the
                             energy ratio station / satellite (cf. the factor 1.06 of the forecasts)

Usage:
    python station_check.py sl_015590_2025_08.txt --station alice
    python station_check.py ASP_2025-08.tab --station asp
    python station_check.py my.csv --lat -23.8 --lon 133.89 --time-col time --ghi-col ghi --utc-offset 9.5
    python station_check.py file1 file2 … --station darwin --native        # 10-minute values
"""
import argparse
import csv
import datetime as dt
import io
import os
import sys
import zipfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import om_valid as ov  # noqa: E402  (fetch, clear sky, satellite URL)

STATIONS = {
    "darwin": ("Darwin Airport (BoM 014015)", -12.4239, 130.8925),
    "alice": ("Alice Springs Airport (BoM 015590)", -23.7951, 133.8890),
    "asp": ("Alice Springs BSRN (ASP)", -23.7980, 133.8880),
    "adelaide": ("Adelaide (BoM 023034)", -34.9524, 138.5204),
    "woomera": ("Woomera (BoM 016001)", -31.1558, 136.8054),
}
WITHIN = 10          # within ±10 % of the clear-sky value
MIN_SHARE = 0.8      # an interval needs station data for 80 % of its minutes


def read_text(path):
    if path.lower().endswith(".zip"):
        with zipfile.ZipFile(path) as z:
            return "\n".join(z.read(nm).decode("utf-8", "replace") for nm in z.namelist()
                             if not nm.endswith("/"))
    return open(path, encoding="utf-8", errors="replace").read()


def parse(text, a):
    """[(utc minute start, GHI W/m²)] and the detected format."""
    out = []
    lines = text.splitlines()
    if "*/" in text and "Date/Time" in text:                         # BSRN / PANGAEA
        end = next(i for i, l in enumerate(lines) if l.strip().startswith("*/"))
        head = lines[end + 1].split("\t")
        it = head.index("Date/Time")
        ig = next(i for i, h in enumerate(head) if h.startswith("SWD"))
        for l in lines[end + 2:]:
            f = l.split("\t")
            if len(f) > ig and f[ig].strip():
                try:
                    out.append((dt.datetime.fromisoformat(f[it][:16]), float(f[ig])))
                except ValueError:
                    pass
        return out, "BSRN/PANGAEA"
    if any(l.startswith("hm,") for l in lines[:50]):                 # BoM one-minute solar
        for l in lines:
            f = [x.strip() for x in l.split(",")]
            if len(f) < 13 or f[0] != "hm" or not f[1].isdigit():
                continue
            try:
                t = dt.datetime(*(int(x) for x in f[7:12]))            # UTC columns
                if f[12]:
                    out.append((t, float(f[12])))
            except ValueError:
                pass
        return out, "BoM one-minute"
    if not (a.time_col and a.ghi_col):
        sys.exit("Unknown file format – give --time-col and --ghi-col (and --utc-offset if the time is local).")
    for r in csv.DictReader(io.StringIO(text)):
        try:
            t = dt.datetime.fromisoformat(r[a.time_col].strip()[:19]) - dt.timedelta(hours=a.utc_offset)
            out.append((t, float(r[a.ghi_col])))
        except (ValueError, KeyError):
            pass
    return out, "CSV"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+")
    ap.add_argument("--station", choices=sorted(STATIONS))
    ap.add_argument("--lat", type=float)
    ap.add_argument("--lon", type=float)
    ap.add_argument("--name", default=None)
    ap.add_argument("--time-col")
    ap.add_argument("--ghi-col")
    ap.add_argument("--utc-offset", type=float, default=0.0, help="hours the CSV time is ahead of UTC")
    ap.add_argument("--native", action="store_true", help="compare 10-minute instead of hourly values")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    if a.station:
        name, lat, lon = STATIONS[a.station]
    elif a.lat is not None and a.lon is not None:
        name, lat, lon = a.name or f"{a.lat:.3f}, {a.lon:.3f}", a.lat, a.lon
    else:
        sys.exit("Give --station or --lat/--lon.")

    obs = {}
    for f in a.files:
        rows, fmt = parse(read_text(f), a)
        print(f"{f}: {len(rows)} minutes ({fmt})")
        for t, v in rows:
            if -10 < v < 1600:                         # drop error codes
                obs[t.replace(second=0, microsecond=0)] = max(v, 0.0)
    if not obs:
        sys.exit("No station values read.")
    t0, t1 = min(obs), max(obs)
    print(f"{name}: {len(obs)} minutes, {t0:%Y-%m-%d %H:%M} – {t1:%Y-%m-%d %H:%M} UTC")
    if max(obs.values()) > 1400 or max(obs.values()) < 300:
        print("  ! the largest value looks implausible – check that the right column was read")

    params = dict(start_date=f"{t0.date()}", end_date=f"{t1.date()}", timezone="GMT",
                  hourly="shortwave_radiation", models="satellite_radiation_seamless")
    if a.native:
        params["temporal_resolution"] = "native"
    sat = ov.fetch(ov.SAT_URL, [(lat, lon, name)], params, "satellite")
    if not sat or not sat[0]:
        sys.exit("No satellite values.")
    h = sat[0]["hourly"]
    stamps = [dt.datetime.fromisoformat(s[:16]) for s in h["time"]]
    step = (stamps[1] - stamps[0]) if len(stamps) > 1 else dt.timedelta(hours=1)
    mins = int(step.total_seconds() // 60)
    print(f"satellite: {len(stamps)} values every {mins} min")

    rows = []
    for ts, sv in zip(stamps, h["shortwave_radiation"]):
        if sv is None or not (t0 <= ts <= t1 + dt.timedelta(minutes=1)):
            continue
        # satellite value at ts = average of the interval BEFORE ts → same minutes from the station
        vals = [obs[m] for m in (ts - dt.timedelta(minutes=k) for k in range(1, mins + 1)) if m in obs]
        if len(vals) < MIN_SHARE * mins:
            continue
        cs = float(np.mean([ov.clear_sky_hour(lat, lon, ts - dt.timedelta(minutes=mins / 2 - 30))]))
        rows.append(dict(time_utc_end=ts, station=float(np.mean(vals)), satellite=float(sv), clear_sky=cs,
                         minutes=len(vals)))
    if not rows:
        sys.exit("No interval where station and satellite overlap.")

    out = a.out or os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                f"station_check_{a.station or 'point'}_{t0:%Y-%m-%d}")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "station_vs_satellite.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_utc_end_of_interval", "time_local_acst", "station_wm2", "satellite_wm2", "clear_sky_wm2",
                    "station_minutes"])
        for r in rows:
            w.writerow([f"{r['time_utc_end']:%Y-%m-%d %H:%M}",
                        f"{r['time_utc_end'] + dt.timedelta(hours=ov.LOCAL_OFFSET_H):%Y-%m-%d %H:%M}",
                        round(r["station"], 1), round(r["satellite"], 1), round(r["clear_sky"], 1), r["minutes"]])

    st = np.array([r["station"] for r in rows])
    sa = np.array([r["satellite"] for r in rows])
    cs = np.array([r["clear_sky"] for r in rows])
    t = [r["time_utc_end"] for r in rows]
    strong = cs > 200
    dev = np.where(strong, 100 * (sa - st) / np.where(cs > 0, cs, 1), np.nan)
    clear = strong & (st >= 0.8 * cs)
    cloudy = strong & (st < 0.8 * cs)
    print(f"\nSatellite − station, in % of clear sky ({mins}-minute intervals with clear sky > 200 W/m²):")
    for lab, msk in (("all", strong), ("clear (station ≥ 80 % of clear sky)", clear), ("cloudy", cloudy)):
        v = dev[msk & np.isfinite(dev)]
        if len(v):
            av = np.abs(v)
            print(f"  {lab:<36} {len(v):>5} intervals: {100 * (av <= WITHIN).mean():.0f} % within ±{WITHIN} %, "
                  f"90 % off by ≤ {np.percentile(av, 90):.0f} %, worst {av.max():.0f} %; "
                  f"satellite too bright in {100 * (v > WITHIN).mean():.0f} %, too dark in {100 * (v < -WITHIN).mean():.0f} %")
    ratio = st[strong].sum() / max(sa[strong].sum(), 1e-9)
    print(f"  energy over all these intervals: station / satellite = {ratio:.3f} "
          f"(> 1: satellite too dark, < 1: satellite too bright)")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.dates as mdates
    except ImportError:
        return
    loc = [x + dt.timedelta(hours=ov.LOCAL_OFFSET_H) - dt.timedelta(minutes=mins / 2) for x in t]
    fig = plt.figure(figsize=(15, 8.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1])
    ax = fig.add_subplot(gs[0, :])
    ax.fill_between(loc, cs, color="0.9", label="clear sky")
    ax.plot(loc, st, ".", ms=2.5 if mins < 60 else 4, color="k", label="station (ground)")
    ax.plot(loc, sa, ".", ms=2.5 if mins < 60 else 4, color="#e8590c", label="satellite (Open-Meteo)")
    ax.set_ylabel("GHI [W/m²]")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d.%m"))
    ax.legend(fontsize=8, ncol=3, loc="upper right")
    ax.set_title(f"{name}: station vs. satellite, local time ACST ({mins}-minute values)")
    ax = fig.add_subplot(gs[1, 0])
    ax.scatter(st[strong], sa[strong], s=5, c=np.where(clear[strong], "#3b7dd8", "#e8590c"), alpha=0.5, lw=0)
    mx = max(st.max(), sa.max()) * 1.05
    ax.plot([0, mx], [0, mx], "k", lw=0.8)
    ax.set_xlabel("station [W/m²]")
    ax.set_ylabel("satellite [W/m²]")
    ax.set_title("each interval (blue: clear, orange: cloudy)")
    ax = fig.add_subplot(gs[1, 1])
    rng = np.random.default_rng(0)
    for x_i, (lab, msk) in enumerate((("all", strong), ("clear", clear), ("cloudy", cloudy))):
        v = dev[msk & np.isfinite(dev)]
        if not len(v):
            continue
        ax.scatter(x_i + rng.uniform(-0.25, 0.25, len(v)), v, s=4, alpha=0.3, lw=0,
                   color={"all": "0.4", "clear": "#3b7dd8", "cloudy": "#e8590c"}[lab])
        lo, hi = np.percentile(v, [10, 90])
        ax.plot([x_i, x_i], [lo, hi], "k", lw=3)
        ax.text(x_i, 1.0, f"{100 * (np.abs(v) <= WITHIN).mean():.0f} % within ±{WITHIN} %",
                transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=8)
    ax.axhspan(-WITHIN, WITHIN, color="#2f9e44", alpha=0.1)
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(range(3), ["all", "clear sky", "cloudy"])
    ax.set_ylabel("satellite − station, % of clear sky")
    ax.set_title("deviation (thick bar: 80 % of the intervals)\n", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_station.png"), dpi=110)
    plt.close(fig)
    print(f"\n→ {out}/: station_vs_satellite.csv, fig_station.png")


if __name__ == "__main__":
    main()
