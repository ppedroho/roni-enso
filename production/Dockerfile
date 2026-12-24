FROM python:3.12-slim

# eccodes: the only genuinely OS-level dependency. On Debian/Ubuntu this is a
# normal apt package -- no DLL shim needed (that was a Windows-only workaround,
# see README.md).
RUN apt-get update && apt-get install -y --no-install-recommends \
      libeccodes-dev \
      libeccodes-tools \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

COPY production/requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY pipeline/roni_analysis.py pipeline/enso_indices.py pipeline/weather_models.py pipeline/weather_verify.py pipeline/splice_weather.py ./
COPY pipeline/run_weather.sh ./
RUN chmod +x run_weather.sh

CMD ["./run_weather.sh"]
