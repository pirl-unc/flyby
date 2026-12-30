#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
VERSION=$(python -c "from flyby.version import __version__; print(__version__)")
if [[ -n "$(git status --porcelain)" ]]; then
    echo "Release requires a clean working tree"
    exit 1
fi
if [[ "$(git rev-parse --verify "refs/tags/v$VERSION^{commit}")" != "$(git rev-parse HEAD)" ]]; then
    echo "Expected v$VERSION to point at HEAD"
    exit 1
fi
./lint.sh
./test.sh
mkdir -p dist
artifacts=$(mktemp -d "dist/flyby-$VERSION.XXXXXXXX")
python -m build --outdir "$artifacts"
python -m twine check --strict "$artifacts"/*
python -m twine upload "$artifacts"/*
