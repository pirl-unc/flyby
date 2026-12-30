#!/usr/bin/env bash
set -euo pipefail

VERSION=$(python -c "from ponder.version import __version__; print(__version__)")
echo "=== Deploying ponder $VERSION ==="

if [[ -n "$(git status --porcelain)" ]]; then
    echo "ERROR: working tree is not clean"
    git status --short
    exit 1
fi

if ! git tag -l "v$VERSION" | grep -q .; then
    echo "ERROR: tag v$VERSION does not exist. Run: git tag v$VERSION && git push origin v$VERSION"
    exit 1
fi

bash lint.sh
bash test.sh

rm -rf dist/
python -m build
python -m twine check dist/*
python -m twine upload dist/*
echo "=== ponder $VERSION deployed to PyPI ==="
