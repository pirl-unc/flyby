"""Reproducible warm WGS benchmark. See benchmarks/README.md for workload boundaries."""

import argparse
import csv
import gc
import gzip
import json
import os
import platform
import re
import resource
import statistics
import sys
import tempfile
import time
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from unittest.mock import patch

import numpy as np

import flyby
from flyby import pipeline, variants
from flyby.models import CopyNumberResult, CopyNumberSegment, ScreenResult, SvEvent


def fixture(root, count):
    rng = np.random.default_rng(42)
    path = root / "somatic.vcf.gz"
    with gzip.open(path, "wt") as stream:
        stream.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\n")
        depths = rng.integers(20, 85, size=count)
        for i, depth in enumerate(depths):
            chrom = i % 22 + 1
            fraction = 0.1 if i % 5 == 0 else 0.8 / (2 + 0.8 * (chrom % 3))
            alt = rng.binomial(depth, fraction)
            stream.write(f"{chrom}\t{i + 1}\t.\tA\tC\t.\tPASS\t.\tGT:AD\t0/1:{depth - alt},{alt}\n")
    segments = tuple(CopyNumberSegment(f"chr{c}", 0, 250_000_000, 1 + c % 3, 1, 2 + c % 3, 0.0) for c in range(1, 23))
    cn = CopyNumberResult(0.8, 3.0, False, "XY", segments, purity_range=(0.75, 0.85))
    expression = {f"GENE_{i}": float(x) for i, x in enumerate(rng.lognormal(size=20460))}
    expression.update({"B2M": 15.0, "TAP1": 7.0, "HLA-B": 200.0, "HLA-C": 100.0})
    events = tuple(
        SvEvent(f"s{i}", "chr1", 10000 + i * 1000, "chr1", 10200 + i * 1000, "DEL", 0.3, 10) for i in range(163)
    )
    counts = {"B*08:01": 40, "B*40:02": 50, "C*03:04": 50, "C*07:06": 60}
    return dict(
        patient_id="bench",
        screen_result=ScreenResult("bench", cn_preliminary=cn),
        somatic_vcf=path,
        sv_events=events,
        expression_tpm=expression,
        hla_dna_counts=counts,
        normal_hla_dna_counts=counts,
        hla_rna_counts=counts,
    )


def local_inputs(folder):
    import yaml

    doc = yaml.load((folder / "tumor_state.yaml").read_bytes(), Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
    data = doc["cn"]
    if not data or data.get("purity") is None:
        raise ValueError("Provide a profile with measured CN and identifiable purity")
    data["segments"] = tuple(CopyNumberSegment(**s) for s in data["segments"])
    cn = CopyNumberResult(**data)
    with (folder / "hla.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))

    def counts(key):
        return {row["allele"]: int(row[key]) for row in rows if row[key]}

    return dict(
        patient_id="bench",
        screen_result=ScreenResult("bench", cn_preliminary=cn),
        somatic_vcf=folder / "somatic.vcf.gz",
        sv_vcf=folder / "sv.vcf.gz",
        expression_tpm=folder / "gene-expression.tsv",
        typed_alleles=[row["allele"] for row in rows],
        hla_dna_counts=counts("dna_reads"),
        normal_hla_dna_counts=counts("normal_dna_reads"),
        hla_rna_counts=counts("rna_reads"),
    )


def measure(inputs, root, repeats, *, check_targets=False):
    stages = (
        "_somatic_calls",
        "_copy_number",
        "contextualize_rna",
        "_fit_mutations",
        "fit_clonality",
        "clonality_rows",
        "merge_variants",
        "parse_sv_vcf",
        "annotate_svs",
        "profile_hla",
        "write_profile",
    )

    def timed(fn):
        def invoke(*a, **kw):
            start = time.perf_counter()
            value = fn(*a, **kw)
            row[fn.__name__] = time.perf_counter() - start
            return value

        return invoke

    runs = []
    with patch.multiple(pipeline, **{name: timed(getattr(pipeline, name)) for name in stages}):
        for i in range(repeats + 1):
            gc.collect()
            row = {}
            start = time.perf_counter()
            profile = flyby.run(**inputs, output_dir=root / f"run-{i}")
            row["including_reports"] = time.perf_counter() - start
            gc.collect()
            start = time.perf_counter()
            analysis = flyby.run(**inputs)
            row["analysis"] = time.perf_counter() - start
            if not analysis.clonality or not profile.clonality:
                raise RuntimeError("Benchmark requires eligible variants and identifiable CN purity")
            if check_targets and len(profile.mutations) < 40_000:
                raise RuntimeError("Performance targets require at least 40,000 merged mutations")
            if analysis.clonality.variants != profile.clonality.variants:
                raise RuntimeError("Inconsistent fits with and without output")
            runs.append(row)
            if not i:
                print(
                    "cold with reports",
                    round(row["including_reports"], 4),
                    "backend",
                    profile.clonality.backend_used,
                    "variants",
                    len(profile.mutations),
                    "fit",
                    len(profile.clonality.variants),
                    "health",
                    profile.clonality.fit_health,
                    flush=True,
                )
            del analysis
            if i < repeats:
                del profile
    # Disable both the compiled backend and the batched AD parser for the oracle.
    with patch.object(variants, "_SIMPLE_AD", re.compile(r"(?!)")):
        ref = flyby.run(**inputs, backend="numpy", output_dir=root / "reference")
    for field in ("converged", "iterations", "fit_health", "active_clusters"):
        if getattr(ref.clonality, field) != getattr(profile.clonality, field):
            raise RuntimeError(f"Fit mismatch in {field}")
    if not np.isclose(ref.clonality.elbo, profile.clonality.elbo, atol=1e-4, rtol=1e-10):
        raise RuntimeError("ELBO mismatch against NumPy")
    if ref.mutations != profile.mutations or ref.clonality.variants != profile.clonality.variants:
        raise RuntimeError("Variation in mutation data or posterior output against NumPy")

    def schema(directory):
        headers = {}
        for path in directory.iterdir():
            if path.is_file():
                headers[path.name] = None
                if path.suffix == ".tsv":
                    with path.open() as stream:
                        headers[path.name] = stream.readline().rstrip()
        return headers

    if schema(root / "reference") != schema(root / "run-0"):
        raise RuntimeError("Report schema differs from NumPy")
    print(
        "warm seconds",
        json.dumps(
            {
                key: {
                    "median": round(statistics.median(values), 5),
                    "min": round(min(values), 5),
                    "max": round(max(values), 5),
                }
                for key in row
                if (values := [r[key] for r in runs[1:]])
            },
            indent=2,
        ),
    )
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("peak MiB including validation", round(rss / (2**20 if sys.platform == "darwin" else 1024), 1))
    return {stage: statistics.median(r[stage] for r in runs[1:]) for stage in ("analysis", "including_reports")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--variants", type=int, default=42426)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--check-targets", action="store_true", help="Require <1s analysis and <2s with reports")
    args = parser.parse_args()
    if args.check_targets and (args.repeats < 5 or (not args.inputs and args.variants < 40000)):
        parser.error("Use at least 40,000 variants and five warm repeats for the performance targets")
    if min(args.variants, args.repeats) < 1:
        parser.error("variants and repeats must be positive")
    print(
        platform.platform(),
        platform.machine(),
        platform.python_version(),
        "cpus",
        os.cpu_count(),
        "flyby",
        flyby.__version__,
        "numpy",
        np.__version__,
    )
    try:
        print("parakeet", version("parakeet"))
    except PackageNotFoundError:
        pass
    print(
        {
            key: os.getenv(key)
            for key in ("OMP_NUM_THREADS", "PARAKEET_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS")
        }
    )
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        medians = measure(
            local_inputs(args.inputs) if args.inputs else fixture(root, args.variants),
            root,
            args.repeats,
            check_targets=args.check_targets,
        )
        if args.check_targets and (medians["analysis"] >= 1 or medians["including_reports"] >= 2):
            raise SystemExit("Performance target missed. See stage medians above.")
