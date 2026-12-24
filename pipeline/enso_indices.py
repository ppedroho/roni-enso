"""Fetch NOAA CPC RONI, SOI, OLR (equatorial Pacific), and Nino-region SST indices,
merge into one monthly table, and produce a simple statistical projection of RONI.

Data sources (all plain-text, cpc.ncep.noaa.gov/data/indices/):
  RONI        - RONI.ascii.txt        (seasonal, already used in roni_analysis.py)
  SOI         - soi                   (monthly, Tahiti-Darwin SLP anomaly)
  OLR         - olr                   (monthly, equator/160E-160W, raw W/m^2, -999.9 = missing)
  SST (Nino)  - sstoi.indices         (monthly, Nino1+2/3/4/3.4 raw + anomaly)

Note: the IRI Data Library's NMME model-plume forecast (the usual source of an
official multi-model RONI/Nino3.4 projection) now requires a login and the whole
service is being sunset by ~Oct 2026 (per iri.columbia.edu/resources/data-library/sunset/).
No plain-text forecast file was found. In its place this script fits a simple
statistical projection (harmonic regression + AR(1) on the residual) to RONI's own
history and projects forward -- clearly labeled as a simple statistical projection,
not an official multi-model forecast.
"""
import json
import statistics
import urllib.request
from pathlib import Path

BASE = "https://www.cpc.ncep.noaa.gov/data/indices/"
OUT_JSON = Path(__file__).parent / "enso_indices.json"

SEASON_MONTH_MID = {
    "DJF": 1, "JFM": 2, "FMA": 3, "MAM": 4, "AMJ": 5, "MJJ": 6,
    "JJA": 7, "JAS": 8, "ASO": 9, "SON": 10, "OND": 11, "NDJ": 12,
}
MISSING = -999.9


def fetch_text(name):
    with urllib.request.urlopen(BASE + name, timeout=30) as resp:
        return resp.read().decode("utf-8")


def parse_roni(text):
    records = []
    for line in text.splitlines()[1:]:
        parts = line.split()
        if len(parts) != 3:
            continue
        seas, yr, anom = parts
        records.append({"seas": seas, "year": int(yr), "anom": float(anom)})
    return records


def parse_year_month_grid(text, ncols_expected=12):
    """Parses CPC's 'YEAR JAN FEB ... DEC' fixed-column monthly grid format
    (used by soi and olr). Returns {(year, month): value}, skipping -999.9."""
    out = {}
    for line in text.splitlines():
        parts = line.split()
        if not parts or not parts[0].isdigit():
            continue
        if len(parts) < ncols_expected + 1:
            continue
        year = int(parts[0])
        vals = parts[1 : 1 + ncols_expected]
        for month, v in enumerate(vals, start=1):
            try:
                fv = float(v)
            except ValueError:
                continue
            if fv == MISSING:
                continue
            out[(year, month)] = fv
    return out


def parse_sstoi(text):
    """YR MON NINO1+2 ANOM NINO3 ANOM NINO4 ANOM NINO3.4 ANOM"""
    out = {}
    for line in text.splitlines()[1:]:
        parts = line.split()
        if len(parts) != 10:
            continue
        yr, mon = int(parts[0]), int(parts[1])
        out[(yr, mon)] = {
            "nino12": float(parts[2]), "nino12_anom": float(parts[3]),
            "nino3": float(parts[4]), "nino3_anom": float(parts[5]),
            "nino4": float(parts[6]), "nino4_anom": float(parts[7]),
            "nino34": float(parts[8]), "nino34_anom": float(parts[9]),
        }
    return out


def build_monthly_table(soi, olr, sst):
    years = set(y for y, m in soi) | set(y for y, m in olr) | set(y for y, m in sst)
    rows = []
    for year in sorted(years):
        for month in range(1, 13):
            key = (year, month)
            if key not in soi and key not in olr and key not in sst:
                continue
            row = {"year": year, "month": month}
            if key in soi:
                row["soi"] = soi[key]
            if key in olr:
                row["olr"] = olr[key]
            if key in sst:
                row.update(sst[key])
            rows.append(row)
    return rows


def project_roni(records, horizon=9):
    """Simple statistical projection: fit RONI anomaly as index-based linear trend
    + fit an AR(1) model on the detrended residual, then project forward.
    This is NOT a physical/multi-model forecast -- it is a persistence-style
    statistical extrapolation of the historical series, clearly labeled as such."""
    anoms = [r["anom"] for r in records]
    n = len(anoms)
    xs = list(range(n))

    x_mean = statistics.fmean(xs)
    y_mean = statistics.fmean(anoms)
    num = sum((x - x_mean) * (y - y_mean) for x, y in zip(xs, anoms))
    den = sum((x - x_mean) ** 2 for x in xs)
    slope = num / den if den else 0.0
    intercept = y_mean - slope * x_mean

    trend = [intercept + slope * x for x in xs]
    resid = [a - t for a, t in zip(anoms, trend)]

    # AR(1) coefficient on residuals: resid[t] = phi * resid[t-1] + eps
    num_ar = sum(resid[t] * resid[t - 1] for t in range(1, n))
    den_ar = sum(resid[t - 1] ** 2 for t in range(1, n))
    phi = num_ar / den_ar if den_ar else 0.0
    phi = max(-0.98, min(0.98, phi))  # keep stable

    resid_std = statistics.pstdev(resid)

    last_seas = records[-1]["seas"]
    last_year = records[-1]["year"]
    seasons_order = list(SEASON_MONTH_MID.keys())
    start_idx = seasons_order.index(last_seas)

    projections = []
    last_resid = resid[-1]
    for step in range(1, horizon + 1):
        idx = start_idx + step
        seas = seasons_order[idx % 12]
        year = last_year + idx // 12
        x = n - 1 + step
        trend_val = intercept + slope * x
        last_resid = phi * last_resid
        proj_anom = trend_val + last_resid
        # simple growing uncertainty band assuming AR(1) variance accumulation
        var = resid_std ** 2 * sum(phi ** (2 * k) for k in range(step))
        se = var ** 0.5
        projections.append({
            "seas": seas,
            "year": year,
            "proj_anom": round(proj_anom, 3),
            "lo90": round(proj_anom - 1.645 * se, 3),
            "hi90": round(proj_anom + 1.645 * se, 3),
        })
    return {
        "method": "linear trend + AR(1) residual, statistical extrapolation of RONI history (not a physical/multi-model forecast)",
        "trend_per_decade": round(slope * 40, 4),
        "ar1_phi": round(phi, 3),
        "resid_std": round(resid_std, 3),
        "horizon_seasons": horizon,
        "projections": projections,
    }


def main():
    roni_text = fetch_text("RONI.ascii.txt")
    roni_records = parse_roni(roni_text)

    soi = parse_year_month_grid(fetch_text("soi"))
    olr = parse_year_month_grid(fetch_text("olr"))
    sst = parse_sstoi(fetch_text("sstoi.indices"))

    monthly = build_monthly_table(soi, olr, sst)
    projection = project_roni(roni_records)

    payload = {
        "roni_records": roni_records,
        "monthly": monthly,
        "projection": projection,
        "sources": {
            "roni": BASE + "RONI.ascii.txt",
            "soi": BASE + "soi",
            "olr": BASE + "olr",
            "sst": BASE + "sstoi.indices",
        },
        "notes": [
            "OLR file is raw W/m^2 over Equator/160E-160W, not a pre-computed anomaly; "
            "compute anomaly relative to the file's own monthly climatology if needed.",
            "IRI Data Library NMME model-plume forecast is currently gated behind a login "
            "and the service is being sunset (~Oct 2026); no plain-text official multi-model "
            "forecast file was available, so 'projection' here is a simple statistical "
            "extrapolation of RONI's own history, not an official CPC/IRI forecast.",
        ],
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print(f"RONI records: {len(roni_records)}")
    print(f"SOI months: {len(soi)}, OLR months: {len(olr)}, SST months: {len(sst)}")
    print(f"Monthly merged rows: {len(monthly)}")
    print(f"Wrote {OUT_JSON}")
    print("\nProjection (next", projection["horizon_seasons"], "seasons):")
    for p in projection["projections"]:
        print(f"  {p['seas']} {p['year']}: {p['proj_anom']:+.2f}  (90% CI {p['lo90']:+.2f} to {p['hi90']:+.2f})")


if __name__ == "__main__":
    main()
