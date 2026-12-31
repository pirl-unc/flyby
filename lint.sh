#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
"${PYTHON:-python}" -m ruff check flyby tests benchmarks
"${PYTHON:-python}" -m ty check --error-on-warning flyby
