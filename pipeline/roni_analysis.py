"""Fetch NOAA CPC RONI (Relative Oceanic Nino Index), detect ENSO episodes,
compute summary stats, and emit a JSON blob consumed by roni.html.
"""
import json
import statistics
import urllib.request
from pathlib import Path

URL = "https://www.cpc.ncep.noaa.gov/data/indices/RONI.ascii.txt"
OUT_JSON = Path(__file__).parent / "roni_data.json"

SEASON_MONTH_MID = {
    "DJF": 1, "JFM": 2, "FMA": 3, "MAM": 4, "AMJ": 5, "MJJ": 6,
    "JJA": 7, "JAS": 8, "ASO": 9, "SON": 10, "OND": 11, "NDJ": 12,
}

EPISODE_THRESHOLD = 0.5
EPISODE_MIN_LEN = 5


def fetch_lines():
    with urllib.request.urlopen(URL, timeout=30) as resp:
        text = resp.read().decode("utf-8")
    return text.splitlines()


def parse(lines):
    records = []
    for line in lines[1:]:
        parts = line.split()
        if len(parts) != 3:
            continue
        seas, yr, anom = parts
        records.append({
            "seas": seas,
            "year": int(yr),
            "anom": float(anom),
        })
    return records


def detect_episodes(records):
    """Contiguous runs of >=EPISODE_MIN_LEN seasons with anom on one side of +-threshold."""
    sign = []
    for r in records:
        if r["anom"] >= EPISODE_THRESHOLD:
            sign.append(1)
        elif r["anom"] <= -EPISODE_THRESHOLD:
            sign.append(-1)
        else:
            sign.append(0)

    episodes = []
    i = 0
    n = len(records)
    while i < n:
        s = sign[i]
        if s == 0:
            i += 1
            continue
        j = i
        while j < n and sign[j] == s:
            j += 1
        run_len = j - i
        if run_len >= EPISODE_MIN_LEN:
            block = records[i:j]
            peak = max(block, key=lambda r: abs(r["anom"]))
            episodes.append({
                "type": "El Nino" if s == 1 else "La Nina",
                "start_seas": block[0]["seas"],
                "start_year": block[0]["year"],
                "end_seas": block[-1]["seas"],
                "end_year": block[-1]["year"],
                "length_seasons": run_len,
                "peak_anom": peak["anom"],
                "peak_seas": peak["seas"],
                "peak_year": peak["year"],
            })
        i = j
    return episodes


def summary_stats(records, episodes):
    anoms = [r["anom"] for r in records]
    mean = statistics.fmean(anoms)
    stdev = statistics.pstdev(anoms)

    max_r = max(records, key=lambda r: r["anom"])
    min_r = min(records, key=lambda r: r["anom"])

    nino = [e for e in episodes if e["type"] == "El Nino"]
    nina = [e for e in episodes if e["type"] == "La Nina"]

    strongest_nino = max(nino, key=lambda e: e["peak_anom"]) if nino else None
    strongest_nina = min(nina, key=lambda e: e["peak_anom"]) if nina else None

    latest = records[-1]
    if latest["anom"] >= EPISODE_THRESHOLD:
        current_status = "El Nino conditions" if any(
            e["type"] == "El Nino" and e["end_seas"] == latest["seas"] and e["end_year"] == latest["year"]
            for e in episodes
        ) else "Warm (not yet 5-season episode)"
    elif latest["anom"] <= -EPISODE_THRESHOLD:
        current_status = "La Nina conditions" if any(
            e["type"] == "La Nina" and e["end_seas"] == latest["seas"] and e["end_year"] == latest["year"]
            for e in episodes
        ) else "Cool (not yet 5-season episode)"
    else:
        current_status = "Neutral"

    # simple linear trend (least squares) over index vs anom, expressed per decade (~40 seasons)
    n = len(anoms)
    xs = list(range(n))
    x_mean = statistics.fmean(xs)
    y_mean = mean
    num = sum((x - x_mean) * (y - y_mean) for x, y in zip(xs, anoms))
    den = sum((x - x_mean) ** 2 for x in xs)
    slope_per_season = num / den if den else 0.0
    slope_per_decade = slope_per_season * 40  # ~40 overlapping seasons per decade

    return {
        "mean": mean,
        "stdev": stdev,
        "max": {"anom": max_r["anom"], "seas": max_r["seas"], "year": max_r["year"]},
        "min": {"anom": min_r["anom"], "seas": min_r["seas"], "year": min_r["year"]},
        "n_records": n,
        "record_start": {"seas": records[0]["seas"], "year": records[0]["year"]},
        "record_end": {"seas": records[-1]["seas"], "year": records[-1]["year"]},
        "n_nino_episodes": len(nino),
        "n_nina_episodes": len(nina),
        "avg_nino_length": statistics.fmean([e["length_seasons"] for e in nino]) if nino else 0,
        "avg_nina_length": statistics.fmean([e["length_seasons"] for e in nina]) if nina else 0,
        "strongest_nino": strongest_nino,
        "strongest_nina": strongest_nina,
        "current": {
            "seas": latest["seas"],
            "year": latest["year"],
            "anom": latest["anom"],
            "status": current_status,
        },
        "trend_per_decade": slope_per_decade,
    }


def main():
    lines = fetch_lines()
    records = parse(lines)
    episodes = detect_episodes(records)
    stats = summary_stats(records, episodes)

    payload = {
        "records": records,
        "episodes": episodes,
        "stats": stats,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Parsed {len(records)} records, {len(episodes)} episodes")
    print(f"Wrote {OUT_JSON}")

    # spot checks
    def find_episode(type_, year):
        return [e for e in episodes if e["type"] == type_ and e["start_year"] <= year <= e["end_year"]]

    print("\nSpot checks:")
    print("1997-98 El Nino ->", find_episode("El Nino", 1997))
    print("2015-16 El Nino ->", find_episode("El Nino", 2015))
    print("2010-11 La Nina ->", find_episode("La Nina", 2010))
    print("2020-23 La Nina (2021) ->", find_episode("La Nina", 2021))


if __name__ == "__main__":
    main()
