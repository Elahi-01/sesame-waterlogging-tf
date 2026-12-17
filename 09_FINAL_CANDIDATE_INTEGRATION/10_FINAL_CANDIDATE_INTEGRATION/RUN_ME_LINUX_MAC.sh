#!/usr/bin/env bash
set -e
cd "$(dirname "$0")"
export MPLBACKEND=Agg
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
python run_final_integration.py
