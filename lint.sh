#!/usr/bin/env bash
set -euo pipefail
ruff check ponder tests
echo "Passes ruff check"
ty check --error-on-warning ponder
echo "Passes ty check"
