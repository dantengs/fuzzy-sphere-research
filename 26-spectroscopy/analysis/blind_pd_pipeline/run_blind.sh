#!/usr/bin/env bash
# usage: ./run_blind.sh config/blind_v1.json results/<run_id>
set -euo pipefail
cd "$(dirname "$0")"
python3 tests/test_units.py
python3 tests/test_regression_kk.py "$1"
python3 -m blindpd.run "$1" "$2"
