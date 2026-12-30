#!/usr/bin/env bash
set -euo pipefail
ruff check flyby tests
echo "Passes ruff check"
ty check --error-on-warning flyby
echo "Passes ty check"
