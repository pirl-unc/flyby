# Development and release checks

Use a local environment. The development script installs editable dependencies into the active Python environment.

```sh
python3 -m venv .venv
source .venv/bin/activate
./develop.sh
./lint.sh
./test.sh
```

Use a feature branch and bump `flyby/version.py` for every PR. Run the [example](README.md#start-with-one-specimen) and check both the NumPy path and a working Parakeet backend for numerical changes. CI exercises Python 3.11 through 3.14. Install the optional RNA and single-cell extras for full input coverage. Local tests also exercise Magnetar and Vaxrank readers when installed.

Build and inspect distributions in a clean release environment. Keep earlier Ponder artifacts separate.

```sh
python -m pip install build twine
python -m build --outdir dist/flyby
python -m twine check --strict dist/flyby/*
```

Verify the wheel outside the checkout, including `flyby --version`, `import flyby` and the example. A release requires an approved merge, a matching version tag at HEAD and explicit publication. The deploy script uploads to PyPI. A local build and an unlisted package name do not reserve the name.
