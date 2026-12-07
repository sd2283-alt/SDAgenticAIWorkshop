#!/usr/bin/env bash
# Rerun the whole analysis (about 2 minutes). Download the data first: see README.md.
set -e
cd "$(dirname "$0")"
for script in scripts/0[3-7]_*.py; do
  echo "== $script"
  python "$script"
done
{ python --version; python -m pip freeze; } > results/sessionInfo.txt
