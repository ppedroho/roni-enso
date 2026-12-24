"""Fetch GFS 0.25deg forecast (precip rate, 2m temperature, mean sea level pressure)
for a southern Brazil bounding box, compute contour bands, store in Postgres, and
emit a GeoJSON export per parameter for the dashboard's regional model map.

Data source: NOAA NOMADS grib-filter service (subregion + parameter subset, so each
request pulls only a few hundred KB instead of the ~500MB global grib2 file):
  https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl

ICON is not included here. ICON-Global ships only on an icosahedral grid (no lat/lon
variant) for this region, which needs `cdo`/`earthkit-regrid` plus a separate grid
definition file to crop -- deferred for now. ICON-EU's domain (~23N-70.5N) does not
reach southern Brazil at all, so it can't substitute.

Setup (Windows): cfgrib depends on the eccodes C library, which the `eccodes` pip
wheel does NOT bundle. Install `ecmwflibs` (bundles precompiled DLLs) and point
ECCODES_DIR at a `lib/` folder containing its DLLs renamed/copied so `libeccodes.dll`
exists alongside the rest (findlibs expects a `lib<name>.dll` file under `<DIR>/lib/`).
See README.md for the one-time shim setup.
"""
import base64
import http.client
import json
import os
import time
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

os.environ.setdefault("ECCODES_DIR", str(Path.home() / ".eccodes_shim"))

from dotenv import load_dotenv  # noqa: E402

# .env lives in production/ (next to docker-compose.yml, so `docker compose`
# picks it up automatically) -- this load only matters for a non-Docker
# direct run; inside the container WEATHER_DB_URL is injected via compose's
# `environment:`, not read from a file.
load_dotenv(Path(__file__).parent.parent / "production" / ".env")

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import psycopg2  # noqa: E402
import xarray as xr  # noqa: E402
import cfgrib  # noqa: E402
from scipy.ndimage import zoom, minimum_filter, maximum_filter  # noqa: E402

NOMADS_FILTER = "https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl"
BBOX = {"leftlon": -66, "rightlon": -38, "toplat": -15, "bottomlat": -38}  # southern Brazil + Uruguay, Paraguay, Argentina, wider Atlantic margin
FORECAST_HOURS = list(range(0, 73))  # 0..72h inclusive, hourly -- stored in Postgres
EMBED_HOURS = set(range(0, 73, 3))  # 3-hourly subset -- written to the dashboard's embed JSON
REQUEST_DELAY_S = 0.4  # be polite to shared NOMADS infra

PARAMS = {
    "temp2m": {"var": "var_TMP", "lev": "lev_2_m_above_ground", "var_name": "t2m",
               "unit": "°C", "convert": lambda k: k - 273.15,
               "levels": [10, 15, 20, 22, 24, 26, 28, 30, 32, 35, 40], "cmap": "RdYlBu_r"},
    "mslp": {"var": "var_PRMSL", "lev": "lev_mean_sea_level", "var_name": "prmsl",
              "unit": "hPa", "convert": lambda pa: pa / 100.0, "is_line": True,
              "levels": [1000, 1004, 1008, 1012, 1016, 1020, 1024]},  # 4 hPa spacing, WMO/NOAA isobar convention
    "precip": {"var": "var_PRATE", "lev": "lev_surface", "var_name": "prate",
               "unit": "mm/h", "convert": lambda kgm2s: kgm2s * 3600.0,
               "levels": [0.2, 1, 3, 8, 20], "cmap": "Blues"},
    # ULWRF at top-of-atmosphere == outgoing longwave radiation (OLR). GFS ships
    # this as a running-average flux (e.g. "18-24 hour ave fcst"), not instant.
    # "convert" is a no-op here -- the actual anomaly = forecast - climatology
    # subtraction happens in main() (needs valid_time + the climatology dataset,
    # which doesn't fit the single-grid convert() signature used by the others).
    "olr_anom": {"var": "var_ULWRF", "lev": "lev_top_of_atmosphere", "var_name": "sulwrf",
                 "unit": "W/m²", "convert": lambda w: w, "is_anomaly": True,
                 "levels": [-60, -30, -15, 15, 30, 60],  # diverging around 0; negative = more convection = El Nino-like
                 "ramp": ["#a62121", "#e05f3f", "#f2ab6d", "#f0f0f0", "#7eb2e6", "#467bc7", "#294994"]},  # 7 bands (extend="both")
}

CACHE_DIR = Path(__file__).parent / "weather_cache"
OUT_DIR = Path(__file__).parent / "weather_geojson"

BASEMAP_URL = "https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/export"
BASEMAP_ATTRIBUTION = ("Imagery © Esri — Source: Esri, Vantor, Earthstar Geographics, "
                        "and the GIS User Community. Map image is the intellectual property of "
                        "Esri and is used herein under license.")


def fetch_basemap_image(bbox, width=1000, height=None):
    """Fetches a single static cloud-free satellite composite (Esri World
    Imagery `MapServer/export`) for the given bbox, cached to disk. Per Esri's
    "Terms of Use for Static Maps" (doc.arcgis.com/en/arcgis-online/reference/
    static-maps.htm), a fetched static image embedded in a document for
    internal use is permitted, with attribution -- see BASEMAP_ATTRIBUTION."""
    if height is None:
        height = round(width * (bbox["toplat"] - bbox["bottomlat"]) / (bbox["rightlon"] - bbox["leftlon"]))
    dest = CACHE_DIR / f"basemap_{bbox['leftlon']}_{bbox['bottomlat']}_{bbox['rightlon']}_{bbox['toplat']}_{width}x{height}.jpg"
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    query = {
        "bbox": f"{bbox['leftlon']},{bbox['bottomlat']},{bbox['rightlon']},{bbox['toplat']}",
        "bboxSR": 4326, "imageSR": 4326,
        "size": f"{width},{height}", "format": "jpg", "f": "image",
    }
    url = BASEMAP_URL + "?" + urllib.parse.urlencode(query)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(url, timeout=30) as resp:
        data = resp.read()
    if len(data) < 1000:
        raise RuntimeError(f"unexpected short basemap response: {data[:200]!r}")
    dest.write_bytes(data)
    return dest


OLR_CLIMATOLOGY_URL = "https://psl.noaa.gov/thredds/fileServer/Datasets/interp_OLR/olr.day.ltm.1991-2020.nc"


def fetch_olr_climatology():
    """Fetches (once, cached) NOAA PSL's daily OLR climatology (1991-2020 long-
    term mean, Liebmann & Smith interpolated OLR, 2.5deg global grid, 365 days --
    no year, a repeating calendar-day cycle). Used as the anomaly baseline for
    the OLR-anomaly map (GFS forecast ULWRF has no baked-in anomaly of its own).
    Read via an in-memory buffer, not a path string -- netCDF4's C bindings choke
    on this machine's non-ASCII home directory path when opened by filename."""
    dest = CACHE_DIR / "olr.day.ltm.1991-2020.nc"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not (dest.exists() and dest.stat().st_size > 9_000_000):  # full file is ~10.5MB
        last_exc = None
        for attempt in range(3):
            try:
                with urllib.request.urlopen(OLR_CLIMATOLOGY_URL, timeout=60) as resp:
                    data = resp.read()
                break
            except (http.client.IncompleteRead, TimeoutError, ConnectionError) as exc:
                last_exc = exc
                print(f"  climatology fetch attempt {attempt + 1} failed ({exc}), retrying...")
        else:
            raise RuntimeError(f"climatology fetch failed after 3 attempts: {last_exc}")
        dest.write_bytes(data)
    with open(dest, "rb") as f:
        buf = f.read()
    return xr.open_dataset(buf, engine="netcdf4")


def olr_climatology_for_day(clim_ds, valid_time, lats, lons):
    """Selects the climatology's day-of-year slice matching valid_time and
    bilinearly interpolates it (2.5deg) up to the target grid (lats/lons, the
    already-upsampled GFS grid) so it can be directly subtracted from a forecast
    ULWRF field of the same shape."""
    from scipy.interpolate import RegularGridInterpolator

    doy = valid_time.timetuple().tm_yday
    doy = min(doy, 365)  # climatology has no leap day; clamp Dec 31 on a leap year
    day_slice = clim_ds["olr"].isel(time=doy - 1)

    clim_lat = day_slice["lat"].values  # descending, 90..-90
    clim_lon = day_slice["lon"].values  # 0..357.5, ascending
    clim_vals = day_slice.values
    if clim_lat[0] > clim_lat[-1]:
        clim_lat = clim_lat[::-1]
        clim_vals = clim_vals[::-1, :]

    interp = RegularGridInterpolator((clim_lat, clim_lon), clim_vals, method="linear", bounds_error=False, fill_value=None)
    lons_360 = np.where(lons < 0, lons + 360, lons)
    grid_lat, grid_lon = np.meshgrid(lats, lons_360, indexing="ij")
    points = np.stack([grid_lat.ravel(), grid_lon.ravel()], axis=-1)
    return interp(points).reshape(len(lats), len(lons))


def latest_gfs_run(now=None):
    """Picks the most recent GFS cycle (00/06/12/18Z) that should be available,
    allowing ~4h publication latency."""
    now = now or datetime.now(timezone.utc)
    candidate = now - timedelta(hours=4)
    cycle_hour = (candidate.hour // 6) * 6
    run = candidate.replace(hour=cycle_hour, minute=0, second=0, microsecond=0)
    return run


def fetch_grib(run_time, fhour, param_key):
    p = PARAMS[param_key]
    yyyymmdd = run_time.strftime("%Y%m%d")
    hh = run_time.strftime("%H")
    fname = f"gfs.t{hh}z.pgrb2.0p25.f{fhour:03d}"
    query = {
        "file": fname,
        p["lev"]: "on",
        p["var"]: "on",
        "subregion": "",
        "leftlon": BBOX["leftlon"], "rightlon": BBOX["rightlon"],
        "toplat": BBOX["toplat"], "bottomlat": BBOX["bottomlat"],
        "dir": f"/gfs.{yyyymmdd}/{hh}/atmos",
    }
    url = NOMADS_FILTER + "?" + urllib.parse.urlencode(query)
    dest = CACHE_DIR / yyyymmdd / hh / f"{param_key}_f{fhour:03d}.grib2"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    with urllib.request.urlopen(url, timeout=30) as resp:
        data = resp.read()
    if len(data) < 200:  # NOMADS returns a short error page, not grib, on failure
        raise RuntimeError(f"unexpected short response for {param_key} f{fhour:03d}: {data[:200]!r}")
    dest.write_bytes(data)
    return dest


def load_grid(grib_path, var_name):
    try:
        ds = xr.open_dataset(grib_path, engine="cfgrib",
                              backend_kwargs={"indexpath": ""})
    except cfgrib.dataset.DatasetBuildError:
        # some params (e.g. PRATE past f000) carry both instant and avg
        # stepType messages in one file; instant is the point-in-time rate.
        ds = xr.open_dataset(grib_path, engine="cfgrib",
                              backend_kwargs={"indexpath": "", "filter_by_keys": {"stepType": "instant"}})
    da = ds[var_name]
    lons = ((da.longitude.values + 180) % 360) - 180  # 0-360 -> -180..180
    order = np.argsort(lons)
    return da.latitude.values, lons[order], da.values[:, order]


UPSAMPLE_FACTOR = 4  # moderate smoothing -- native 0.25deg grid -> ~0.0625deg for contouring


def upsample_grid(lats, lons, grid, factor=UPSAMPLE_FACTOR):
    """Cubic-spline upsamples the grid before contouring so band edges read as
    smooth curves instead of following the raw 0.25deg grid-cell steps -- the
    same technique consumer weather-map services use; doesn't add real spatial
    detail, just interpolates between the model's actual grid points."""
    grid_smooth = zoom(grid, factor, order=3, mode="nearest")
    lats_smooth = np.linspace(lats[0], lats[-1], grid_smooth.shape[0])
    lons_smooth = np.linspace(lons[0], lons[-1], grid_smooth.shape[1])
    return lats_smooth, lons_smooth, grid_smooth


def simplify_polyline(points, tolerance):
    """Douglas-Peucker simplification. `points` is an Nx2 array; `tolerance` is
    the max perpendicular distance (in the same units as the coordinates) a
    dropped point may deviate by. Smoothing the source grid (see upsample_grid)
    multiplies vertex count ~UPSAMPLE_FACTOR^2; this brings it back down without
    losing the smoother shape, since only near-collinear points are dropped."""
    if len(points) < 3:
        return points
    start, end = points[0], points[-1]
    line = end - start
    line_len = np.hypot(*line)
    if line_len == 0:
        dists = np.hypot(*(points - start).T)
    else:
        # perpendicular distance from each point to the start-end chord
        # (2D cross product z-component: line.x*d.y - line.y*d.x)
        d = points - start
        cross_z = line[0] * d[:, 1] - line[1] * d[:, 0]
        dists = np.abs(cross_z) / line_len
    idx = np.argmax(dists)
    if dists[idx] > tolerance:
        left = simplify_polyline(points[:idx + 1], tolerance)
        right = simplify_polyline(points[idx:], tolerance)
        return np.vstack([left[:-1], right])
    return np.array([start, end])


def contour_geojson(lats, lons, grid, levels, param_key, valid_time, extend="max"):
    fig, ax = plt.subplots()
    # extend="max": one extra band above the highest level (values > max), values
    # below the lowest level left unfilled. extend="both": also one extra band
    # below the lowest level (for diverging fields like OLR anomaly that have
    # meaningful negative values past the last labeled threshold).
    cs = ax.contourf(lons, lats, grid, levels=levels, extend=extend)
    features = []
    # matplotlib >=3.8: QuadContourSet no longer exposes .collections. With
    # extend="max", cs.get_paths() has len(levels) entries: bands
    # [levels[0],levels[1]), ..., [levels[-2],levels[-1]), [levels[-1], +inf).
    # extend="both" adds one more at the start: (-inf,levels[0]), then the same
    # len(levels)-1 middle bands, then (levels[-1],+inf) -- len(levels)+1 total.
    all_paths = cs.get_paths()
    lo_offset = 1 if extend == "both" else 0
    for i, paths in enumerate(all_paths):
        lo = levels[i - lo_offset] if (i - lo_offset) >= 0 else None
        hi = levels[i - lo_offset + 1] if (i - lo_offset + 1) < len(levels) else None
        # drop tiny single-cell speckle polygons (contourf noise) -- keep only
        # rings enclosing a meaningfully sized area (~2 grid cells at 0.25deg)
        min_area = 2 * (0.25 ** 2)
        rings = []
        for poly in paths.to_polygons():
            if len(poly) < 4:
                continue
            area = 0.5 * abs(np.dot(poly[:-1, 0], poly[1:, 1]) - np.dot(poly[1:, 0], poly[:-1, 1]))
            if area >= min_area:
                # simplify before rounding -- the upsampled/smoothed grid produces
                # far more near-collinear points per ring than the payload needs
                simplified = simplify_polyline(poly, tolerance=0.06)
                rings.append(np.round(simplified, 2).tolist())
        if not rings:
            continue
        features.append({
            "type": "Feature",
            "properties": {
                "param": param_key,
                "level_index": i,
                "value_min": float(lo) if lo is not None else None,
                "value_max": float(hi) if hi is not None else None,
                "valid_time": valid_time.isoformat(),
            },
            "geometry": {
                "type": "Polygon",
                "coordinates": [rings[0]],
            } if len(rings) == 1 else {
                "type": "MultiPolygon",
                "coordinates": [[r] for r in rings],
            },
        })
    plt.close(fig)
    return {"type": "FeatureCollection", "features": features}


def line_contour_geojson(lats, lons, grid, levels, param_key, valid_time):
    """Isobar-style LINE contours (not filled bands) -- the actual meteorological
    convention for sea level pressure: solid black lines at fixed intervals with
    value labels, never a filled color scale (WMO/NOAA/BOM surface analysis
    convention -- see roni.html's PARAMS notes)."""
    fig, ax = plt.subplots()
    cs = ax.contour(lons, lats, grid, levels=levels)
    features = []
    min_len = 3  # drop degenerate single-point noise
    for i, path in enumerate(cs.get_paths()):
        level_val = float(cs.levels[i]) if i < len(cs.levels) else None
        if level_val is None:
            continue
        segments = []
        for poly in path.to_polygons(closed_only=False):
            if len(poly) >= min_len:
                simplified = simplify_polyline(poly, tolerance=0.06)
                segments.append(np.round(simplified, 2).tolist())
        if not segments:
            continue
        features.append({
            "type": "Feature",
            "properties": {"param": param_key, "value": level_val, "valid_time": valid_time.isoformat()},
            "geometry": {"type": "LineString", "coordinates": segments[0]} if len(segments) == 1
                        else {"type": "MultiLineString", "coordinates": segments},
        })
    plt.close(fig)

    # local extrema (H/L centers): a cell is a genuine local min/max if it equals
    # the min/max filter response over its neighborhood (scipy's standard local-
    # extrema technique), filtered by a minimum prominence so only real pressure
    # systems are marked, and with domain-edge cells excluded since the window
    # there is truncated and always looks like an extremum.
    extrema = []
    window = 6 * UPSAMPLE_FACTOR  # ~1.5deg physical neighborhood radius, scaled for the upsampled grid
    ny, nx = grid.shape
    edge_margin = window
    domain_mean = float(np.nanmean(grid))
    min_prominence = max(2.0, float(np.nanstd(grid)) * 1.0)  # hPa the extremum must clear the domain mean
    local_min = minimum_filter(grid, size=2 * window + 1, mode="nearest")
    local_max = maximum_filter(grid, size=2 * window + 1, mode="nearest")
    min_sep = window * 4  # grid cells between accepted extrema, so one system isn't reported twice
    accepted = []
    for typ, mask in [("L", grid == local_min), ("H", grid == local_max)]:
        ys, xs = np.nonzero(mask)
        for ey, ex in zip(ys, xs):
            if ey < edge_margin or ey >= ny - edge_margin or ex < edge_margin or ex >= nx - edge_margin:
                continue
            v = float(grid[ey, ex])
            prominence = (domain_mean - v) if typ == "L" else (v - domain_mean)
            if prominence <= min_prominence:
                continue
            if any(abs(ey - ay) < min_sep and abs(ex - ax) < min_sep for ay, ax in accepted):
                continue
            accepted.append((ey, ex))
            extrema.append({"type": typ, "lat": float(lats[ey]), "lon": float(lons[ex]), "value": round(v, 1)})

    return {"type": "FeatureCollection", "features": features}, extrema


def ensure_schema(conn):
    with conn.cursor() as cur:
        cur.execute("""
            CREATE TABLE IF NOT EXISTS weather_model_runs (
                id BIGSERIAL PRIMARY KEY,
                model TEXT NOT NULL,
                run_time TIMESTAMPTZ NOT NULL,
                param TEXT NOT NULL,
                valid_time TIMESTAMPTZ NOT NULL,
                geojson JSONB NOT NULL,
                fetched_at TIMESTAMPTZ NOT NULL DEFAULT now(),
                UNIQUE (model, run_time, param, valid_time)
            );
            CREATE INDEX IF NOT EXISTS idx_weather_model_runs_lookup
                ON weather_model_runs (model, param, run_time, valid_time);
        """)
    conn.commit()


def store(conn, model, run_time, param_key, valid_time, geojson_obj):
    with conn.cursor() as cur:
        cur.execute("""
            INSERT INTO weather_model_runs (model, run_time, param, valid_time, geojson)
            VALUES (%s, %s, %s, %s, %s::jsonb)
            ON CONFLICT (model, run_time, param, valid_time)
            DO UPDATE SET geojson = EXCLUDED.geojson, fetched_at = now()
        """, (model, run_time, param_key, valid_time, json.dumps(geojson_obj)))
    conn.commit()


def ensure_verification_schema(conn):
    """weather_model_grids: raw (native-resolution, pre-upsample) forecast grids,
    kept separately from weather_model_runs' contoured GeoJSON -- contour bands
    can't be un-diffed back into point values, so scoring against a reanalysis
    needs the actual numbers. Only written for a small set of lead hours (see
    VERIFY_LEAD_HOURS below), not all 73 -- storing the full hourly set at
    native resolution would multiply weather_model_runs' footprint many times
    over for a feature that only needs a handful of lead-time samples."""
    with conn.cursor() as cur:
        cur.execute("""
            CREATE TABLE IF NOT EXISTS weather_model_grids (
                id BIGSERIAL PRIMARY KEY,
                model TEXT NOT NULL,
                run_time TIMESTAMPTZ NOT NULL,
                param TEXT NOT NULL,
                valid_time TIMESTAMPTZ NOT NULL,
                lats DOUBLE PRECISION[] NOT NULL,
                lons DOUBLE PRECISION[] NOT NULL,
                grid DOUBLE PRECISION[] NOT NULL,  -- flattened row-major lats x lons
                fetched_at TIMESTAMPTZ NOT NULL DEFAULT now(),
                UNIQUE (model, run_time, param, valid_time)
            );
            CREATE INDEX IF NOT EXISTS idx_weather_model_grids_lookup
                ON weather_model_grids (model, param, valid_time);
        """)
    conn.commit()


def store_grid(conn, model, run_time, param_key, valid_time, lats, lons, grid):
    with conn.cursor() as cur:
        cur.execute("""
            INSERT INTO weather_model_grids (model, run_time, param, valid_time, lats, lons, grid)
            VALUES (%s, %s, %s, %s, %s, %s, %s)
            ON CONFLICT (model, run_time, param, valid_time)
            DO UPDATE SET lats = EXCLUDED.lats, lons = EXCLUDED.lons, grid = EXCLUDED.grid, fetched_at = now()
        """, (model, run_time, param_key, valid_time,
              lats.tolist(), lons.tolist(), grid.ravel().tolist()))
    conn.commit()


# Lead hours to keep a raw-grid snapshot for verification. Every fetched hour
# would be excessive storage for a feature that just needs a skill-vs-lead-time
# curve; 3-hourly out to 72h (same cadence as EMBED_HOURS) is enough resolution
# for that curve without tracking each of the 73 hourly steps individually.
VERIFY_LEAD_HOURS = set(range(0, 73, 3))


def main():
    run_time = latest_gfs_run()
    print(f"GFS run: {run_time.isoformat()}")

    db_url = os.environ.get("WEATHER_DB_URL")
    conn = None
    if db_url:
        conn = psycopg2.connect(db_url)
        ensure_schema(conn)
        ensure_verification_schema(conn)
    else:
        print("WEATHER_DB_URL not set -- skipping Postgres write, GeoJSON export only.")

    OUT_DIR.mkdir(exist_ok=True)

    basemap_out = OUT_DIR / "basemap.json"
    if os.environ.get("ENABLE_ESRI_BASEMAP") == "1":
        # Opt-in: imagem Esri World Imagery baixada na hora, conforme os termos da Esri
        # para o seu uso. Nao e distribuida com este repositorio.
        basemap_path = fetch_basemap_image(BBOX, width=1000)
        basemap_b64 = base64.b64encode(basemap_path.read_bytes()).decode("ascii")
        basemap_out = OUT_DIR / "basemap.json"
        basemap_out.write_text(json.dumps({
            "format": "image/jpeg",
            "data_b64": basemap_b64,
            "attribution": BASEMAP_ATTRIBUTION,
            "bbox": BBOX,
        }, separators=(",", ":")), encoding="utf-8")
        print(f"Wrote {basemap_out} ({basemap_path.stat().st_size // 1024} KB source image)")
    else:
        basemap_out.write_text("null", encoding="utf-8")
        print("Basemap desativado (defina ENABLE_ESRI_BASEMAP=1 para baixar a imagem Esri).")

    olr_clim = None
    if any(p.get("is_anomaly") for p in PARAMS.values()):
        print("Fetching OLR climatology (cached after first run)...")
        olr_clim = fetch_olr_climatology()

    per_param_embed = {k: [] for k in PARAMS}
    fetched_hours = []

    for fhour in FORECAST_HOURS:
        valid_time = run_time + timedelta(hours=fhour)
        row_ok = True
        for param_key, p in PARAMS.items():
            if param_key == "olr_anom" and fhour == 0:
                # ULWRF is a running-average flux (e.g. "0-6 hour ave fcst") --
                # it has no value at f000, there's no preceding window to
                # average over. Not a fetch failure; just genuinely absent.
                continue
            try:
                grib_path = fetch_grib(run_time, fhour, param_key)
            except Exception as exc:
                print(f"  f{fhour:03d} {param_key}: fetch failed ({exc}) -- stopping (likely run incomplete past this hour)")
                row_ok = False
                break
            lats, lons, grid = load_grid(grib_path, p["var_name"])
            grid = p["convert"](grid)
            # native-resolution snapshot, before upsample_grid's cubic-spline
            # smoothing -- verification needs the model's actual grid-point
            # values, not an interpolated display grid. olr_anom is skipped:
            # GDAS has no comparable climatological-anomaly product to score
            # against.
            if conn and fhour in VERIFY_LEAD_HOURS and not p.get("is_anomaly"):
                store_grid(conn, "gfs", run_time, param_key, valid_time, lats, lons, grid)
            lats, lons, grid = upsample_grid(lats, lons, grid)
            if p.get("is_anomaly"):
                clim = olr_climatology_for_day(olr_clim, valid_time, lats, lons)
                grid = grid - clim
            extrema = None
            if p.get("is_line"):
                fc, extrema = line_contour_geojson(lats, lons, grid, p["levels"], param_key, valid_time)
            else:
                extend = "both" if p.get("is_anomaly") else "max"
                fc = contour_geojson(lats, lons, grid, p["levels"], param_key, valid_time, extend=extend)
            if conn:
                store(conn, "gfs", run_time, param_key, valid_time, fc)
            if fhour in EMBED_HOURS:
                per_param_embed[param_key].append((valid_time, fc, extrema))
            time.sleep(REQUEST_DELAY_S)
        if not row_ok:
            break
        fetched_hours.append(fhour)
        print(f"  f{fhour:03d} ({valid_time:%Y-%m-%d %H:%M}Z) done")

    if conn:
        conn.close()

    for param_key, entries in per_param_embed.items():
        out = {
            "model": "gfs",
            "run_time": run_time.isoformat(),
            "param": param_key,
            "unit": PARAMS[param_key]["unit"],
            "levels": PARAMS[param_key]["levels"],
            "is_line": bool(PARAMS[param_key].get("is_line")),
            "steps": [
                {"valid_time": vt.isoformat(), "geojson": fc, "extrema": extrema}
                for vt, fc, extrema in entries
            ],
        }
        out_path = OUT_DIR / f"gfs_{param_key}.json"
        out_path.write_text(json.dumps(out, separators=(",", ":")), encoding="utf-8")
        print(f"Wrote {out_path} ({len(entries)} steps, 3-hourly embed subset)")

    print(f"\nFetched {len(fetched_hours)}/{len(FORECAST_HOURS)} forecast hours "
          f"({fetched_hours[0]}..{fetched_hours[-1]}h)" if fetched_hours else "No hours fetched.")


if __name__ == "__main__":
    main()
