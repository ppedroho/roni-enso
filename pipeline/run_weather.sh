#!/bin/sh
# weather_models.py writes weather_geojson/*.json relative to its own file
# location (/app), regardless of cwd -- so /app/weather_geojson and
# /app/site/weather_geojson are bind-mounted to the SAME host directory (see
# docker-compose.yml) rather than threading a --out-dir flag through the
# fetch script. splice_weather.py then reads that same data from the
# site-side mount to update weather.html in place.
set -e
python /app/weather_models.py
python /app/splice_weather.py --base /app/site
