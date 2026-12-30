# AGENTS.md — ponder

Guide for coding agents working in `pirl-unc/ponder`.

- Never commit directly to `main`; use feature branches + PRs once `v0.1.0` lands.
- Every PR bumps `ponder/version.py`.
- Python 3.11+, NumPy 2+, Pandas 3+ (optional). Reuse `mhcgnomes`, `datacache`, `pirlygenes`, `trufflepig`, and `parakeet` instead of duplicating allele parsing, downloads, or curated gene lists.
- Keep Parakeet kernels small, readable, and parity-tested against clean NumPy/Python reference paths.
- Run `./lint.sh` and `./test.sh` before considering any task complete.
