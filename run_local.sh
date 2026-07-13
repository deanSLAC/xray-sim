#!/bin/sh
# xray-counts dev launcher: venv + deps + uvicorn on 127.0.0.1:8082
# (never port 5000 — macOS AirPlay).
set -e
cd "$(dirname "$0")"

PY=${PY:-/opt/homebrew/bin/python3.11}
[ -d venv ] || "$PY" -m venv venv
. venv/bin/activate
pip install -q -e '.[dev]'

exec uvicorn xraycounts.app:app --host 127.0.0.1 --port 8082 "$@"
