"""Generate offline inputs for depth.py and reads.py. No files are overwritten."""

import argparse
import json
from pathlib import Path

import numpy as np

from benchmarks.check_synthetic import reads


def generate_bins(path, n, step, width):
    rng = np.random.default_rng(287)
    with path.open("x") as handle:
        handle.write("[")
        for i in range(n):
            chrom, j = divmod(i, (n + 21) // 22)
            start = j * step
            ratio = (1.5 if chrom % 2 else 0.5) if 30_000_000 <= start < 60_000_000 else 1.0
            if i:
                handle.write(",")
            handle.write(
                json.dumps(
                    dict(
                        chrom=str(chrom + 1),
                        start=start,
                        end=start + width,
                        normal_depth=0 if i % 509 == 0 else 40,
                        tumor_depth=round(float(40 * ratio * rng.lognormal(0, 0.07)), 3),
                        gc_fraction=round(float(rng.uniform(0.3, 0.65)), 3),
                        minor_baf=None if i % 3 else 0.48 if ratio == 1 else 0.25,
                    )
                )
            )
        handle.write("]")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root = args.output
    root.mkdir(parents=True, exist_ok=False)
    reads(root, 287)
    with (root / "targets.bed").open("x") as bed, (root / "sites.vcf").open("x") as sites:
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", sep="\t", file=sites)
        for start in range(0, 25 * 1050, 1050):
            print(1, start, start + 100, sep="\t", file=bed)
            print(1, start + 45, ".", "A", "T", ".", "PASS", ".", sep="\t", file=sites)
    generate_bins(root / "wgs.json", 3000, 1000000, 1000000)
    generate_bins(root / "wes.json", 247600, 10000, 150)


if __name__ == "__main__":
    main()
