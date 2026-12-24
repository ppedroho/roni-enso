"""Scores stored GFS forecast grids (weather_model_grids, written by
weather_models.py) against NCEP's GDAS analysis -- the operational data-
assimilation product GFS itself is initialized from and verified against.

Why GDAS and not NCEP/NCAR Reanalysis 1 (the dataset originally asked for):
NCEP/NCAR R1's "current year" file on NOAA PSL's THREDDS server was found to be
stale by ~5.5 months when checked (last updated 2026-03-19) and is a coarse
2.5deg global grid -- unusable for scoring runs a day or two old on a regional
southern-Brazil domain. GDAS is NCEP's own analysis, published on the same
NOMADS grib-filter service already used for GFS, same 0.25deg grid, same bbox
mechanism, with same-day availability. It's not an independent verification
source in the way ERA5 would be (both come from the NCEP modeling system), but
it IS the actual observationally-constrained analysis GFS is scored against
operationally, and it's the only near-real-time, regional-resolution option
that doesn't require standing up new credentials (ERA5/Copernicus CDS needs an
API key + registration -- deferred unless GDAS turns out to be insufficient).

Run once daily (see README.md / crontab) -- verification can only be computed
once a forecast's valid_time has actually passed and GDAS for that hour is
published, so this runs well after weather_models.py, scoring runs from the
prior day or two across all their lead times.
"""
import argparse
import json
import os
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

from dotenv import load_dotenv

# see weather_models.py for why this points at production/, not pipeline/
load_dotenv(Path(__file__).parent.parent / "production" / ".env")

import numpy as np  # noqa: E402
import psycopg2  # noqa: E402
import psycopg2.extras  # noqa: E402
from scipy.interpolate import RegularGridInterpolator  # noqa: E402

from weather_models import BBOX, CACHE_DIR, PARAMS, load_grid  # noqa: E402

NOMADS_GDAS_FILTER = "https://nomads.ncep.noaa.gov/cgi-bin/filter_gdas_0p25.pl"
REQUEST_DELAY_S = 0.4

# GDAS ships short forecast steps f000-f009 off each of its own 4 analysis
# cycles (00/06/12/18Z). f000 is the analysis itself but PRATE has no
# accumulation window there (same issue GFS has); f003 (a 3h first-guess
# forecast) is the standard NCEP convention for an "analysis-equivalent"
# precip field, so it's used for all params for consistency rather than
# switching field-by-field.
GDAS_LEAD_FOR_ANALYSIS = 3

# Params scored against GDAS. mslp uses PRMSL like GFS; olr_anom is excluded
# (see module docstring in weather_models.py's fetch loop -- no GDAS analog).
VERIFY_PARAMS = ["temp2m", "mslp", "precip"]


def nearest_gdas_cycle(valid_time):
    """GDAS analyses run every 6h (00/06/12/18Z), same as GFS. The
    "observation" for a given valid_time is that cycle's f000 slot, but we
    fetch f003 from the cycle 3h *before* valid_time so the field is always
    the same short-forecast lead (see GDAS_LEAD_FOR_ANALYSIS above) rather
    than mixing f000 for exact-cycle hits and f003 for others."""
    target = valid_time - timedelta(hours=GDAS_LEAD_FOR_ANALYSIS)
    cycle_hour = (target.hour // 6) * 6
    cycle = target.replace(hour=cycle_hour, minute=0, second=0, microsecond=0)
    return cycle, GDAS_LEAD_FOR_ANALYSIS


def fetch_gdas_grib(cycle_time, fhour, param_key):
    p = PARAMS[param_key]
    yyyymmdd = cycle_time.strftime("%Y%m%d")
    hh = cycle_time.strftime("%H")
    fname = f"gdas.t{hh}z.pgrb2.0p25.f{fhour:03d}"
    query = {
        "file": fname,
        p["lev"]: "on",
        p["var"]: "on",
        "subregion": "",
        "leftlon": BBOX["leftlon"], "rightlon": BBOX["rightlon"],
        "toplat": BBOX["toplat"], "bottomlat": BBOX["bottomlat"],
        "dir": f"/gdas.{yyyymmdd}/{hh}/atmos",
    }
    url = NOMADS_GDAS_FILTER + "?" + urllib.parse.urlencode(query)
    dest = CACHE_DIR / "gdas" / yyyymmdd / hh / f"{param_key}_f{fhour:03d}.grib2"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    with urllib.request.urlopen(url, timeout=30) as resp:
        data = resp.read()
    if len(data) < 200:
        raise RuntimeError(f"unexpected short response for gdas {param_key} f{fhour:03d}: {data[:200]!r}")
    dest.write_bytes(data)
    return dest


def regrid_to(src_lats, src_lons, src_grid, dst_lats, dst_lons):
    """Bilinear interpolation of one grid onto another's points -- GFS and
    GDAS are both nominally 0.25deg but NOMADS' subregion crop can return
    slightly different point counts/offsets near the bbox edges, so an exact
    elementwise diff isn't safe without first putting both on the same grid."""
    interp = RegularGridInterpolator((src_lats, src_lons), src_grid, method="linear", bounds_error=False, fill_value=None)
    grid_lat, grid_lon = np.meshgrid(dst_lats, dst_lons, indexing="ij")
    points = np.stack([grid_lat.ravel(), grid_lon.ravel()], axis=-1)
    return interp(points).reshape(len(dst_lats), len(dst_lons))


def ensure_schema(conn):
    with conn.cursor() as cur:
        cur.execute("""
            CREATE TABLE IF NOT EXISTS weather_verification (
                id BIGSERIAL PRIMARY KEY,
                model TEXT NOT NULL,
                param TEXT NOT NULL,
                run_time TIMESTAMPTZ NOT NULL,
                valid_time TIMESTAMPTZ NOT NULL,
                lead_hours INTEGER NOT NULL,
                rmse DOUBLE PRECISION NOT NULL,
                mae DOUBLE PRECISION NOT NULL,
                bias DOUBLE PRECISION NOT NULL,  -- mean(forecast - analysis); + = forecast runs high
                n_points INTEGER NOT NULL,
                reference TEXT NOT NULL DEFAULT 'gdas',
                scored_at TIMESTAMPTZ NOT NULL DEFAULT now(),
                UNIQUE (model, param, run_time, valid_time, reference)
            );
            CREATE INDEX IF NOT EXISTS idx_weather_verification_lookup
                ON weather_verification (model, param, lead_hours);
        """)
    conn.commit()


def unscored_grids(conn):
    """Forecast grids that have a valid_time already in the past (so GDAS for
    that hour should exist) and don't have a weather_verification row yet."""
    with conn.cursor(cursor_factory=psycopg2.extras.RealDictCursor) as cur:
        cur.execute("""
            SELECT g.model, g.run_time, g.param, g.valid_time, g.lats, g.lons, g.grid
            FROM weather_model_grids g
            LEFT JOIN weather_verification v
                ON v.model = g.model AND v.param = g.param
                AND v.run_time = g.run_time AND v.valid_time = g.valid_time
                AND v.reference = 'gdas'
            WHERE v.id IS NULL
              AND g.valid_time < now() - interval '1 hour'
              AND g.param = ANY(%s)
            ORDER BY g.valid_time
        """, (VERIFY_PARAMS,))
        return cur.fetchall()


def store_verification(conn, row, rmse, mae, bias, n_points):
    lead_hours = round((row["valid_time"] - row["run_time"]).total_seconds() / 3600)
    with conn.cursor() as cur:
        cur.execute("""
            INSERT INTO weather_verification
                (model, param, run_time, valid_time, lead_hours, rmse, mae, bias, n_points, reference)
            VALUES (%s, %s, %s, %s, %s, %s, %s, %s, %s, 'gdas')
            ON CONFLICT (model, param, run_time, valid_time, reference)
            DO UPDATE SET rmse = EXCLUDED.rmse, mae = EXCLUDED.mae, bias = EXCLUDED.bias,
                          n_points = EXCLUDED.n_points, scored_at = now()
        """, (row["model"], row["param"], row["run_time"], row["valid_time"],
              lead_hours, rmse, mae, bias, n_points))
    conn.commit()


def main(site_base):
    db_url = os.environ.get("WEATHER_DB_URL")
    if not db_url:
        raise SystemExit("WEATHER_DB_URL not set -- weather_verify.py needs Postgres, nothing to score without it.")
    conn = psycopg2.connect(db_url)
    ensure_schema(conn)

    pending = unscored_grids(conn)
    print(f"{len(pending)} forecast grid(s) awaiting verification")

    gdas_cache = {}  # (cycle_time, fhour, param) -> (lats, lons, grid) or None on fetch failure
    scored = 0
    for row in pending:
        param_key = row["param"]
        cycle_time, gdas_fhour = nearest_gdas_cycle(row["valid_time"])
        cache_key = (cycle_time, gdas_fhour, param_key)
        if cache_key not in gdas_cache:
            try:
                grib_path = fetch_gdas_grib(cycle_time, gdas_fhour, param_key)
                lats, lons, grid = load_grid(grib_path, PARAMS[param_key]["var_name"])
                grid = PARAMS[param_key]["convert"](grid)
                gdas_cache[cache_key] = (lats, lons, grid)
                time.sleep(REQUEST_DELAY_S)
            except Exception as exc:
                print(f"  {param_key} valid={row['valid_time']}: GDAS fetch failed ({exc}) -- skipping, will retry next run")
                gdas_cache[cache_key] = None
        cached = gdas_cache[cache_key]
        if cached is None:
            continue
        gdas_lats, gdas_lons, gdas_grid = cached

        fcst_lats = np.array(row["lats"])
        fcst_lons = np.array(row["lons"])
        fcst_grid = np.array(row["grid"]).reshape(len(fcst_lats), len(fcst_lons))

        analysis_on_fcst_grid = regrid_to(gdas_lats, gdas_lons, gdas_grid, fcst_lats, fcst_lons)
        diff = fcst_grid - analysis_on_fcst_grid
        valid_mask = np.isfinite(diff)
        n_points = int(valid_mask.sum())
        if n_points == 0:
            print(f"  {param_key} valid={row['valid_time']}: no overlapping valid points, skipping")
            continue
        diff = diff[valid_mask]
        rmse = float(np.sqrt(np.mean(diff ** 2)))
        mae = float(np.mean(np.abs(diff)))
        bias = float(np.mean(diff))

        store_verification(conn, row, rmse, mae, bias, n_points)
        lead_hours = round((row["valid_time"] - row["run_time"]).total_seconds() / 3600)
        print(f"  {param_key} run={row['run_time']:%m-%d %HZ} +{lead_hours:03d}h: "
              f"RMSE={rmse:.2f} MAE={mae:.2f} bias={bias:+.2f} (n={n_points})")
        scored += 1

    splice_dashboard(conn, site_base)

    conn.close()
    print(f"\nScored {scored}/{len(pending)} pending grid(s).")


# How far back to aggregate when building the skill-vs-lead-time curve for the
# dashboard. 14 days gives a stable per-lead-hour average (each lead hour has
# ~4 runs/day x 14 days = ~56 samples) without the curve going stale-looking
# from ancient data once the pipeline has been running a while.
DASHBOARD_LOOKBACK_DAYS = 14


def fetch_dashboard_curves(conn):
    """Aggregates weather_verification into one skill-vs-lead-time curve per
    param: mean RMSE/MAE/bias across all scored runs at each lead hour over
    the lookback window. A single run's score at one lead hour is noisy (one
    weather situation); averaging across many runs is what actually answers
    "how accurate is this model at +24h" rather than "how accurate was
    yesterday's +24h forecast"."""
    with conn.cursor() as cur:
        cur.execute("""
            SELECT param, lead_hours,
                   avg(rmse) AS rmse, avg(mae) AS mae, avg(bias) AS bias, count(*) AS n_runs
            FROM weather_verification
            WHERE reference = 'gdas' AND run_time > now() - interval '%s days'
            GROUP BY param, lead_hours
            ORDER BY param, lead_hours
        """, (DASHBOARD_LOOKBACK_DAYS,))
        rows = cur.fetchall()
    curves = {}
    for param, lead_hours, rmse, mae, bias, n_runs in rows:
        curves.setdefault(param, []).append({
            "lead_hours": lead_hours,
            "rmse": round(float(rmse), 3),
            "mae": round(float(mae), 3),
            "bias": round(float(bias), 3),
            "n_runs": n_runs,
        })
    return curves


def splice_dashboard(conn, site_base):
    """Embeds the skill-vs-lead-time curves into weather.html's
    verification-data script tag, same regex-replace-in-place technique as
    splice_weather.py uses for the forecast data. Separate script tag (not
    reusing weather-data's) since this is written by weather_verify.py's own
    run, on a different schedule than weather_models.py's forecast splice."""
    html_path = site_base / "weather.html"
    if not html_path.exists():
        print(f"  {html_path} not found -- skipping dashboard splice (pass --site-base if weather.html lives elsewhere)")
        return
    curves = fetch_dashboard_curves(conn)
    payload = json.dumps({
        "reference": "gdas",
        "lookback_days": DASHBOARD_LOOKBACK_DAYS,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "curves": curves,
    }, separators=(",", ":"))
    payload_safe = payload.replace("</script>", "<\\/script>")

    text = html_path.read_text(encoding="utf-8")
    pattern = re.compile(
        r'(<script id="verification-data" type="application/json">).*?(</script>)', re.S
    )
    new_text, n = pattern.subn(lambda m: m.group(1) + payload_safe + m.group(2), text, count=1)
    if n == 0:
        print(f"  verification-data script tag not found in {html_path} -- skipping (add it to weather.html first)")
        return
    html_path.write_text(new_text, encoding="utf-8")
    print(f"  spliced verification-data into {html_path} ({len(payload)} bytes, {sum(len(v) for v in curves.values())} lead-hour points across {len(curves)} params)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--site-base", default=".", type=Path,
                     help="Directory containing weather.html to splice verification metrics into (default: cwd)")
    cli_args = ap.parse_args()
    main(cli_args.site_base)
