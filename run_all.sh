#!/bin/sh
set -eu

mkdir -p logs

echo "Running primary verification..."
if ! python3 code/verify_primary.py > logs/verify_primary.log 2>&1; then
  cat logs/verify_primary.log >&2
  exit 1
fi
cat logs/verify_primary.log

echo "Running independent verification..."
if ! python3 code/verify_independent.py > logs/verify_independent.log 2>&1; then
  cat logs/verify_independent.log >&2
  exit 1
fi
cat logs/verify_independent.log

echo "All checks completed cleanly."
