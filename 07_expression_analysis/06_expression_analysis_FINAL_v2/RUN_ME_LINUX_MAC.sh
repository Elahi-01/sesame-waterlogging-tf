#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
echo "Sesame Expression FINAL - automatic setup and run"
python3 --version
if [ ! -d .venv ]; then
  python3 -m venv .venv
fi
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python run_all.py
echo "DONE. Open analysis_run_summary.txt and 06_figures/."
