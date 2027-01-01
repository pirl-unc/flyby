"""Opt-in ranking of alternative HLA-I sets from a single alignment."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterable
from functools import lru_cache
from pathlib import Path

from .common import open_text, validate_build
from .hla import fetch_imgt_hla_fasta, hla_region, iter_bam_region_sequences
from .hla_ranking import Ranking
from .hla_typing import infer_hla_candidates, load_hla_panel

GENES = ("HLA-A", "HLA-B", "HLA-C")
MODEL = "flyby-sets-v1"


@lru_cache(maxsize=4)
def _digest(path: Path, identity: tuple[int, ...]) -> str:
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def stratum(locus: dict) -> str | None:
    """Predefined strata for exact-set reliability on short genomic exomes."""
    if locus["status"] not in ("pair", "single") or locus["gap"] is None:
        return None
    if locus["status"] == "single" or locus["evidence_tie"] or locus["gap"] < 0.01:
        return "limited"
    return "separated"


def calibrate(report: dict, table: dict) -> None:
    if (
        report["assay"] != "wes"
        or report["platform"] != "short"
        or table.get("schema") != "flyby-reliability-v1"
        or table.get("method") != report["method"]
    ):
        raise ValueError("Calibration requires the same short-read WES model, build and reference")
    for locus in report["loci"].values():
        key = stratum(locus)
        if key is None:
            continue
        row = table["bins"][key]
        n, correct = row["total"], row["correct"]
        if type(n) is not int or type(correct) is not int or not 0 <= correct <= n:
            raise ValueError("Invalid calibration counts")
        if n >= 10:
            locus["confidence"] = dict(stratum=key, total=n, correct=correct, estimated_exact=(correct + 1) / (n + 2))


def rank_hla(
    bam: str | Path,
    *,
    assay: str,
    platform: str,
    genome_build: str = "GRCh38",
    hla_fasta: str | Path | None = None,
    reference_filename: str | Path | None = None,
    limit: int = 5,
    rescue: bool = False,
    calibration: str | Path | None = None,
    genes: Iterable[str] = GENES,
) -> dict:
    """Rank independent blind alternatives. Keep fallback and singleton evidence explicit."""
    validate_build(genome_build)
    if assay not in ("wes", "wgs", "rna") or platform not in ("short", "hifi", "ont", "other"):
        raise ValueError("Expected wes, wgs or rna and short, hifi, ont or other")
    if rescue and (assay, platform) != ("wes", "short"):
        raise ValueError("The experimental support rule applies to short-read exomes only")
    genes = tuple(genes)
    if not genes or len(set(genes)) != len(genes) or not set(genes) <= set(GENES):
        raise ValueError("Choose distinct HLA-A, HLA-B or HLA-C loci")
    path = Path(hla_fasta or fetch_imgt_hla_fasta(genomic=assay != "rna")).resolve()
    stat = path.stat()
    digest = _digest(path, (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns))
    panel = load_hla_panel(path)
    method = dict(model=MODEL, build=genome_build, sha256=digest, rescue=rescue)
    loci = {}
    for gene in genes:
        ranking = Ranking(limit=limit)
        choices = {name: seq for name, seq in panel.items() if name.startswith(gene + "*")}
        if not choices:
            raise ValueError(f"Missing {gene} reference sequences")
        seqs = iter_bam_region_sequences(
            bam,
            hla_region(gene, genome_build),
            gene=gene,
            reference_filename=reference_filename,
            link_mates=assay == "wes",
        )
        calls = infer_hla_candidates(
            seqs,
            choices,
            genomic=assay != "rna",
            rna=assay == "rna",
            wes=assay == "wes",
            ranking=ranking,
            rescue=rescue,
        )
        loci[gene] = ranking.finish(calls)
    report = dict(schema="flyby-hla-ranking-v1", method=method, assay=assay, platform=platform, loci=loci)
    if calibration is not None:
        with open_text(calibration) as src:
            table = json.load(src)
        if not isinstance(table, dict):
            raise ValueError("Expected a calibration table")
        calibrate(report, table)
    return report
