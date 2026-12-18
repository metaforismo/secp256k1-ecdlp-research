#!/usr/bin/env bash
# Reproduce the full verification suite: tests + readable report.
set -euo pipefail
cd "$(dirname "$0")/.."

if ! command -v uv >/dev/null 2>&1; then
  echo "uv is required: https://docs.astral.sh/uv/" >&2
  exit 1
fi

uv venv --python 3.14 .venv
uv pip install -p .venv -e ".[test]"
.venv/bin/python -m pytest -q
.venv/bin/python -m ecdlp_lab.report
echo "Done. The report is saved to results/report.txt"
