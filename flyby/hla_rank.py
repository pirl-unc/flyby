"""Opt-in ranking of alternative HLA-I sets from a single alignment."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Callable, Iterable
from functools import lru_cache, partial
from pathlib import Path

from . import library_cache
from .common import open_text, validate_build
from .console import silent
from .hla import fetch_imgt_hla_fasta, hla_region, iter_bam_region_sequences, iter_molecule_sequences
from .hla_index import indexed_locus
from .hla_pairs import FragmentEvidence
from .hla_ranking import Ranking, ont_extension
from .hla_realign import MAX_PAIRS, recheck
from .hla_typing import infer_hla_candidates, load_hla_panel
from .libraries import RNA_ASSAYS, assay_name, technology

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
    hla_cache: str | Path | None = None,
    reference_filename: str | Path | None = None,
    limit: int = 5,
    rescue: bool = False,
    realign: bool = False,
    extend_ont: bool = False,
    calibration: str | Path | None = None,
    genes: Iterable[str] = GENES,
    progress: Callable[[str], None] = silent,
    _library_cache: str | Path | None = None,
    _evidence: dict[str, FragmentEvidence] | None = None,
) -> dict:
    """Rank independent blind alternatives. Keep fallback and singleton evidence explicit."""
    validate_build(genome_build)
    assay = assay_name(assay)
    rna = assay in RNA_ASSAYS
    assay = assay.lower()
    platform = technology(platform, strict=True)
    if rescue and (assay, platform) != ("wes", "short"):
        raise ValueError("The experimental support rule applies to short-read exomes only")
    genes = tuple(genes)
    if not genes or len(set(genes)) != len(genes) or not set(genes) <= set(GENES):
        raise ValueError("Choose distinct HLA-A, HLA-B or HLA-C loci")
    if realign and (platform != "short" or rna or "HLA-B" not in genes or rescue or calibration):
        raise ValueError("Realignment requires short-read WES or WGS HLA-B without rescue or calibration")
    if extend_ont and (assay, platform) != ("wgs", "ont"):
        raise ValueError("The ONT extension requires ONT WGS")
    if not 1 <= limit <= 25:
        raise ValueError("Expected 1 to 25 ranked genotype sets")
    progress("Preparing HLA reference")
    path = Path(hla_fasta or fetch_imgt_hla_fasta(genomic=not rna)).resolve()
    stat = path.stat()
    digest = _digest(path, (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns))
    cache = Path(hla_cache).resolve() if hla_cache is not None else None
    if calibration is not None:
        _library_cache = None
    if _library_cache and not cache:
        cache = Path(_library_cache).resolve() / "indexes"
    entry = library_cache.entry(
        _library_cache,
        bam,
        reference_filename,
        assay,
        genome_build,
        "hla",
        digest,
        platform,
        limit,
        genes,
        rescue,
        realign,
        extend_ont,
    )
    if entry and cache and (saved := library_cache.load(entry)):
        if _evidence is not None:
            for gene in genes:
                index = indexed_locus(cache, path, digest, gene)
                _evidence[gene] = library_cache.unpack(saved["fragments"][gene], index, rna)
        return saved["ranking"]
    if entry and _evidence is None:
        _evidence = {}
    panel = {} if cache else load_hla_panel(path)
    method = dict(model=MODEL, build=genome_build, sha256=digest, rescue=rescue)
    loci = {}
    for index_number, gene in enumerate(genes, 1):
        progress(f"Ranking {gene}  {index_number}/{len(genes)}")
        check = realign and gene == "HLA-B"
        # Inspect one extra pair for truncation and two rejected pairs for ONT ties.
        internal_limit = MAX_PAIRS + 1 if check else 2 if extend_ont else 1
        ranking = Ranking(limit=max(limit, internal_limit))
        index = indexed_locus(cache, path, digest, gene) if cache else None
        choices = (
            index.references if index else {name: seq for name, seq in panel.items() if name.startswith(gene + "*")}
        )
        if not choices:
            raise ValueError(f"Missing {gene} reference sequences")
        region = hla_region(gene, genome_build)
        stats = {}
        if assay == "scrna":
            sequences = partial(
                iter_molecule_sequences, bam, region, gene=gene, reference_filename=reference_filename, stats=stats
            )
        else:
            sequences = partial(
                iter_bam_region_sequences,
                bam,
                region,
                gene=gene,
                reference_filename=reference_filename,
                link_mates=assay == "wes",
            )
        calls = infer_hla_candidates(
            sequences(),
            index or choices,
            genomic=not rna,
            rna=rna,
            wes=assay == "wes",
            ranking=ranking,
            rescue=rescue,
            _evidence=_evidence,
        )
        locus = ranking.finish(calls)
        if stats:
            locus["molecule_counts"] = stats
        if check:
            progress("Checking HLA-B realignment criteria")
            # The second iterator is lazy. Only close calls reopen this region.
            locus["realignment"] = recheck(
                locus, ranking.templates, choices, sequences(), challenger=ranking.challenger, wes=assay == "wes"
            )
        if extend_ont:
            proposed = ont_extension(locus)
            locus["ont_extension"] = dict(calls=proposed, changed=proposed != locus["calls"])
        if ranking.limit > limit:
            for field in ("alternatives", "screened"):
                if field in locus:
                    locus[field] = locus[field][:limit]
        loci[gene] = locus
    report = dict(schema="flyby-hla-ranking-v1", method=method, assay=assay, platform=platform, loci=loci)
    if entry and _evidence is not None:
        fragments = {g: library_cache.pack(_evidence[g]) for g in genes}
        library_cache.save(entry, dict(ranking=report, fragments=fragments))
    if calibration is not None:
        with open_text(calibration) as src:
            table = json.load(src)
        if not isinstance(table, dict):
            raise ValueError("Expected a calibration table")
        calibrate(report, table)
    return report
