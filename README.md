# RONI / ENSO index + regional weather model dashboards

Two self-contained dashboards plus a homepage:

- **`site/roni.html`** — RONI/ENSO history, statistical projection, and
  companion climate indices (SST/OLR/SOI). Historical/observed data, no live
  model.
- **`site/weather.html`** — a live GFS regional forecast for southern South
  America: precipitation, 2m temperature, sea level pressure, and OLR
  anomaly, shown as a synchronized 2×2 map grid with one shared 0–72h
  forecast-hour slider, plus a "Forecast skill" verification panel.
- **`site/index.html`** — a homepage linking to both.

## Repo layout

```
pipeline/     fetch/compute/splice scripts + their own JSON/GeoJSON output
production/   Docker deploy infra (Dockerfile, docker-compose.yml, .env)
site/         the published dashboards (self-contained HTML, no build step)
```

Separated so pipeline logic, deploy config, and published output don't mix
in one flat directory — each has a different lifecycle (pipeline code
changes with the fetch logic, production changes with the deploy target,
site changes with every data refresh via splicing).

## Data sources (all plain text, `cpc.ncep.noaa.gov/data/indices/`)

| Index | File | Description |
|---|---|---|
| RONI | `RONI.ascii.txt` | Relative Oceanic Niño Index, seasonal, 1950–present |
| SOI | `soi` | Southern Oscillation Index (Tahiti − Darwin SLP anomaly), monthly, 1951–present |
| OLR | `olr` | Outgoing longwave radiation, Equator/160°E–160°W, monthly, 1974–present |
| SST | `sstoi.indices` | Niño 1+2 / 3 / 4 / 3.4 SST (raw + anomaly), monthly, 1982–present |

Plus a regional forecast model (separate from the ENSO indices above, powers `weather.html`):

| Field | Source | Description |
|---|---|---|
| Precipitation, 2m temp, MSLP | NOAA NOMADS grib-filter (GFS) | 0.25°, 0–72h ahead, hourly, cropped to southern South America |
| OLR anomaly | GFS `ULWRF`@top-of-atmosphere minus NOAA PSL daily climatology | Forecast OLR (outgoing longwave radiation) minus its 1991–2020 day-of-year normal — negative = more convection than usual (El Niño-like) |

## Scripts (all in `pipeline/`)

- `roni_analysis.py` — fetches RONI, detects El Niño/La Niña episodes (±0.5 °C for
  ≥5 consecutive overlapping seasons), computes summary stats. Writes `roni_data.json`.
- `enso_indices.py` — fetches RONI + SOI + OLR + SST, merges into one monthly table,
  and fits a simple statistical projection (linear trend + AR(1) on the residual) for
  the next 9 seasons. Writes `enso_indices.json`.
- `weather_models.py` — fetches the latest GFS run (precip/2m temp/MSLP/OLR
  anomaly, 0–72h, hourly) for a southern South America bounding box via NOAA
  NOMADS' grib-filter service (targeted ~15KB requests per param/hour, not the
  full ~500MB global file), upsamples + smooths the grid, computes contour
  bands (or isobar lines for MSLP), optionally writes them to Postgres, and
  exports a 3-hourly GeoJSON subset per parameter to `weather_geojson/` for
  `weather.html`'s map grid. OLR anomaly additionally fetches (once, cached)
  NOAA PSL's daily OLR climatology and subtracts it from the forecast field.
- `weather_verify.py` — scores stored forecasts against NOAA GDAS analysis
  (see "Forecast verification" below).
- `splice_weather.py` — embeds `weather_geojson/*.json` into `site/weather.html`
  in place (see "Serving the dashboards" below).
- `run_weather.sh` — the `roni-weather` container's entrypoint: runs
  `weather_models.py` then `splice_weather.py` in one step.

Run directly (writes output next to the scripts, in `pipeline/`):

```
cd pipeline
python roni_analysis.py
python enso_indices.py
python weather_models.py
```

### weather_models.py setup (Windows)

`cfgrib` needs the eccodes C library, which its pip wheel does **not** bundle on
Windows. One-time setup:

```
pip install cfgrib xarray matplotlib psycopg2-binary python-dotenv ecmwflibs scipy netcdf4
```

Then build the DLL shim `findlibs` expects (`ecmwflibs` ships the compiled DLLs,
but not under the `lib/libeccodes.dll` layout `findlibs` looks for):

```powershell
New-Item -ItemType Directory -Force "$env:USERPROFILE\.eccodes_shim\lib"
Copy-Item "$env:APPDATA\Python\Python3*\site-packages\ecmwflibs\*.dll" "$env:USERPROFILE\.eccodes_shim\lib\"
Copy-Item "$env:USERPROFILE\.eccodes_shim\lib\eccodes.dll" "$env:USERPROFILE\.eccodes_shim\lib\libeccodes.dll"
```

`weather_models.py` points `ECCODES_DIR` at `~/.eccodes_shim` automatically.

### weather_models.py setup (Docker / Linux — recommended for a server deploy)

The DLL shim above is Windows-only. On Linux, `eccodes` is a normal apt/system
package and `cfgrib` finds it without any shim — this is what `production/Dockerfile`
and `production/docker-compose.yml` do. The compose build context is the repo
root (not `production/`) so the Dockerfile's `COPY` can reach `pipeline/`:

```
cd production
cp .env.example .env   # then set RONI_DB_PASSWORD
docker compose build
docker compose up -d roni-db roni-web  # start Postgres + the static file server, wait for healthy
docker compose run --rm roni-weather   # one GFS fetch + Postgres write + GeoJSON export + splice into weather.html
```

`roni-weather`'s entrypoint (`pipeline/run_weather.sh`) runs `weather_models.py`
then `splice_weather.py` in one step, so `site/weather.html` on disk always
reflects the data from the most recent run — nothing to remember as a
separate step.

`roni-weather` is a run-to-completion job, not a long-lived service — schedule it
with host cron to match GFS's 6-hourly cadence (00/06/12/18 UTC, with a delay
since a run isn't published on NOMADS the instant it's nominally valid).
Cron `cd`s into `production/` since that's where `docker-compose.yml` lives:

```
# crontab -e
15 1,7,13,19 * * * cd /path/to/roni/production && docker compose run --rm roni-weather >> /var/log/roni-weather.log 2>&1
30 5 * * * cd /path/to/roni/production && docker compose run --rm roni-verify >> /var/log/roni-verify.log 2>&1
```

`roni-verify` (see "Forecast verification" below) runs once daily, well after
`roni-weather` — verification for a given lead hour can only be computed once
that hour's `valid_time` has actually passed and GDAS for it is published.

`roni_analysis.py`/`enso_indices.py` have no third-party dependencies (stdlib
only) and don't touch Postgres — run them with whatever Python 3 is on the host,
no container needed, on whatever cadence you want the RONI/ENSO dashboard data
refreshed (they're not time-sensitive the way a forecast is; daily or weekly is
plenty). They live in `pipeline/`, e.g.:

```
30 3 * * * cd /path/to/roni/pipeline && python3 roni_analysis.py >> /var/log/roni-analysis.log 2>&1 && python3 enso_indices.py >> /var/log/roni-analysis.log 2>&1
```

### Postgres

`docker-compose.yml` runs a dedicated `roni-db` Postgres 16 container (its own
named volume, `roni_pgdata`) — kept fully separate from any other project's
database, by design. `weather_models.py` writes every
fetched forecast hour (73 hourly steps × 4 params per GFS run, ~8–9MB/run,
~35MB/day at 4 runs/day) to `weather_model_runs`, upserting on
`(model, run_time, param, valid_time)` — nothing is pruned, by design, so this
accumulates into a forecast-verification archive (compare predicted vs. actual
over time) rather than just a rolling cache. It additionally writes a much
smaller raw-grid snapshot (3-hourly, 3 params, ~1.9MB/run, ~7.7MB/day) to
`weather_model_grids` for `weather_verify.py` to score (see "Forecast
verification" below) — `weather_verification` itself (the computed RMSE/MAE/
bias rows) is negligible, well under 1MB/year. At roughly a year's combined
growth (~16GB) this is still trivial disk, but if the LXC's disk is small,
watch it (`docker exec roni-roni-db-1 psql -U roni -d roni -c "SELECT
pg_size_pretty(pg_database_size('roni'));"`).

Without `WEATHER_DB_URL` set (either directly, or via `docker compose run`,
which derives it from `RONI_DB_PASSWORD` automatically), the script still runs
fine and just writes the GeoJSON files locally, skipping the Postgres write.

**ICON is not included.** ICON-Global only ships on an icosahedral grid (no lat/lon
version) over southern Brazil, which needs `cdo`/`earthkit-regrid` plus a separate
grid-definition file to crop — deferred as a heavier dependency. ICON-EU's domain
(~23°N–70.5°N) doesn't reach South America at all, so it isn't a substitute.

### Forecast verification

`weather_verify.py` scores stored GFS forecasts against NOAA's GDAS analysis —
the operational data-assimilation product GFS is itself initialized from and
verified against. This was originally scoped for NCEP/NCAR Reanalysis 1 (the
classic long-running reanalysis), but that dataset's current-year file on
NOAA PSL's server turned out to be stale by months when checked, and it's a
coarse 2.5° global grid — unusable for scoring a day-old run on a regional
domain. GDAS is NCEP's own near-real-time analysis, published on the same
NOMADS grib-filter service already used for GFS, same 0.25° resolution, same
bbox mechanism — same-day availability, no new credentials needed. It's not
an independent source the way ERA5 would be (both come from the NCEP modeling
system), but it IS what GFS is actually scored against operationally, and the
only near-real-time regional-resolution option that didn't need standing up
a new API registration (ERA5/Copernicus CDS needs one — worth reconsidering
later if GDAS turns out insufficient).

How it works:
- `weather_models.py` additionally stores a small set of **raw, native-
  resolution** grids (`weather_model_grids` table, 3-hourly lead times out to
  72h, temp2m/mslp/precip only — `olr_anom` has no GDAS analog) separately
  from the contoured GeoJSON in `weather_model_runs`. Contour bands can't be
  un-diffed back into point values, so scoring needs the actual numbers.
- `weather_verify.py` finds forecast grids whose `valid_time` has passed,
  fetches the matching GDAS analysis (a 3h first-guess forecast off the
  nearest cycle — the standard NCEP convention for an analysis-equivalent
  precip field, applied to all params for consistency), regrids both onto a
  common lat/lon grid, and computes RMSE/MAE/bias per param per lead hour
  into `weather_verification`. Skips (and retries next run) if GDAS for that
  hour isn't published yet — normal, not an error.
- It also aggregates the trailing 14 days into a skill-vs-lead-time curve per
  param and splices it into `weather.html`'s "Forecast skill" panel (own
  `<script id="verification-data">` tag, separate from the forecast embed
  since it's written on a different schedule).

```
docker compose run --rm roni-verify   # score pending runs + splice the dashboard panel
```

### Serving the dashboards over HTTP

`roni-web` (in `docker-compose.yml`) is a plain `python -m http.server` over
`index.html`/`weather.html`/`roni.html`, published on port 8091 (pick a free
port if something else already uses it on the same host). Once
`docker compose up -d roni-web` is running, open `http://<host>:8091/` for
the homepage (a hub linking to both dashboards), or go straight to
`http://<host>:8091/weather.html` / `http://<host>:8091/roni.html` — no
rebuild/republish step, `roni-weather`'s cron run keeps `weather.html`
current automatically (see above). This is a bare static file server, not a
reverse proxy or app server — fine for LAN-only access; put it behind
TLS/auth (e.g. a reverse proxy) before exposing it beyond the LAN.

`index.html` is a static hub page — hero + two preview cards (Regional
Weather Model / RONI-ENSO Index) in a neutral slate-blue palette. It does
NOT auto-update — the preview stat tiles are illustrative snapshots, not
live data (this is a static file server, no runtime fetch by design, same
as both dashboards). Update it by hand if the illustrative numbers drift
too far from reality.

`roni.html` does NOT auto-refresh the same way — it only changes when
`roni_analysis.py`/`enso_indices.py` are re-run AND spliced back in (there's
no `splice_roni.py` equivalent yet; the original ad-hoc splice for `roni.html`
lived outside this repo). Until that's added, `roni.html` served here reflects
whatever was last built into the file.

## Dashboards

Both are self-contained pages (embed their own data, no external requests at
runtime). Open directly in a browser (or via `roni-web`, see above), or
re-run the scripts and re-open (or re-publish) to refresh with current data.

**`roni.html`:**
- **Anomaly over time** — RONI time series with episode shading.
- **RONI projection** — the statistical projection panel.
- **Companion indices** — three tabs, one per index (sea surface temperature,
  radiation/OLR, atmospheric pressure/SOI), each with its own chart.
- Detected-episode table.

**`weather.html`:**
- A 2×2 grid — precipitation, 2m temperature, sea level pressure (isobar lines,
  not filled — the actual synoptic-chart convention), and OLR anomaly — all
  four driven by one shared 0–72h forecast-hour slider, so moving it updates
  every panel in sync.
- Optional satellite basemap: `weather_models.py` can fetch an Esri World Imagery
  static image at build time, only when `ENABLE_ESRI_BASEMAP=1` is set (check Esri's terms for your use). The image is NOT
  shipped in this repository; without it the panels draw on a plain background.
- State/country outline overlay (RS/SC/PR/MS/SP + Uruguay/Paraguay/Argentina).
- **Forecast skill** panel — RMSE vs. lead time per param, scored against NOAA
  GDAS analysis (see "Forecast verification" above). Empty until `roni-verify`
  has scored at least one run.

## On the projection

The IRI Data Library — the usual source for NOAA/IRI's official multi-model
Niño3.4/RONI forecast plume — now requires login on every endpoint and the whole
service is being sunset (~Oct 2026). No plain-text forecast file was available at
time of writing, so the projection in this repo is a **simple statistical
extrapolation of RONI's own history** (linear trend + AR(1) residual), not an
official CPC/IRI forecast. Treat it as a rough baseline only.
