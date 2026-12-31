#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if (( $# == 0 )); then
    set -- tests/
fi
exec "${PYTHON:-python}" -m pytest -q "$@"
