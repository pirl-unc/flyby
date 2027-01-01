"""Blind class I comparisons. Generate inputs and calls separately from scoring."""

import argparse
import csv
import inspect
import json
import math
import statistics
import sys
import time
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import datacache

from benchmarks.donors import GENES, TYPES
from benchmarks.hla_assays import load_truth, prepare, validate
from flyby.hla import fetch_imgt_hla_fasta, normalize_allele
from flyby.hla_typing import hla_from_alignments
from flyby.version import __version__


def cohort(split, assay):
    matched = split == "matched"
    name = "hla_assays.tsv" if matched else "hla_exomes.tsv"
    with Path(__file__).with_name(name).open() as stream:
        rows = [
            r
            for r in csv.DictReader(stream, delimiter="\t")
            if r["assay"] == assay and r["donor"] != "HG002" and (matched or r["split"] == split)
        ]
    if not rows or len({r["donor"] for r in rows}) != len(rows):
        raise ValueError("Expected a nonempty cohort with one library per donor")
    return rows


def write_fastq(bam, path):
    """All eligible reads, unpaired. Always restore original sequencing orientation."""
    import pysam

    count = 0
    with pysam.AlignmentFile(bam) as src, path.open("x") as out:
        for record in src:
            if record.flag & 0xF04 or not record.query_sequence:
                continue
            seq = record.get_forward_sequence()
            quality = record.qual
            if quality is None:
                raise ValueError(f"Missing base qualities in {bam}")
            if record.is_reverse:
                quality = quality[::-1]
            count += 1
            out.write(f"@r{count}\n{seq}\n+\n{quality}\n")
    return count


def slot(gene, names):
    options = set()
    for name in names:
        allele, locus = normalize_allele(name)
        if locus != gene:
            raise ValueError(f"Unexpected {name} at {gene}")
        options.add(allele)
    return options


def parse_calls(caller, path):
    """One list of alternative sets per gene. Never promote a secondary guess."""
    groups = {g: [] for g in GENES}
    with path.open() as src:
        if caller == "flyby":
            for allele in json.load(src)["calls"]:
                name, gene = normalize_allele(allele)
                groups[gene].append({name})
        elif caller == "t1k":
            seen = set()
            for row in csv.reader(src, delimiter="\t"):
                gene = row[0]
                if gene not in groups:
                    continue
                if gene in seen:
                    raise ValueError(f"Duplicate gene {gene}")
                seen.add(gene)
                for pos in (2, 5):
                    quality = float(row[pos + 2])
                    if not math.isfinite(quality):
                        raise ValueError("Invalid quality")
                    if row[pos] != "." and quality > 0:
                        groups[gene].append(slot(gene, row[pos].split(",")))
            if not seen:
                raise ValueError("No class I rows")
        elif caller == "optitype":
            row = next(csv.DictReader(src, delimiter="\t"))
            for gene in GENES:
                for n in (1, 2):
                    value = row[gene[-1] + str(n)]
                    if value and value != ".":
                        groups[gene].append(slot(gene, [value]))
        else:
            raise ValueError(caller)
    if any(len(groups[g]) > 2 for g in groups):
        raise ValueError("More than two primary names at one locus")
    return groups


def metrics(slots, truth):
    resolved = {next(iter(s)) for s in slots if len(s) == 1}
    ambiguous = any(len(s) > 1 for s in slots)
    return Counter(
        loci=1,
        expected=len(truth),
        called=len(resolved),
        matched=len(resolved & truth),
        exact=int(not ambiguous and resolved == truth),
        compatible=int(any(set(pair) == truth for pair in product(*slots))),
        empty=int(not slots),
        ambiguous=int(ambiguous),
        singleton_at_heterozygote=int(len(truth) == 2 and len(slots) == 1 and not ambiguous),
    )


def evaluate(rows, labels, directory, caller):
    total = defaultdict(Counter)
    times = []
    for row in rows:
        d, a = row["donor"], row["assay"]
        truth = labels[d]
        if not all(truth.get(g) for g in GENES):
            raise ValueError(f"Unresolved independent label for {d}")
        path = directory / (d + "-" + a + (".json" if caller == "flyby" else ".tsv"))
        try:
            calls = parse_calls(caller, path)
            if caller == "flyby":
                seconds = float(json.loads(path.read_text())["seconds"])
                if not math.isfinite(seconds) or seconds < 0:
                    raise ValueError("Invalid runtime")
                times.append(seconds)
        except (OSError, ValueError, KeyError, IndexError, StopIteration, TypeError) as exc:
            # Keep the entire denominator and make the run fail after writing the summary.
            print(f"Failed {path.name}: {exc}", file=sys.stderr)
            total["all"]["failures"] += 1
            calls = {g: [] for g in GENES}
        exact = 0
        for gene in GENES:
            stats = metrics(calls[gene], truth[gene])
            total[gene].update(stats)
            total["all"].update(stats)
            exact += stats["exact"]
        total["all"]["complete"] += int(exact == len(GENES))
        total["all"]["donors"] += 1
    if times:
        total["all"]["median_seconds"] = round(statistics.median(times), 4)
    return dict(total)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["prepare", "extract", "call", "score"])
    p.add_argument("data", type=Path)
    p.add_argument("directory", type=Path, nargs="?")
    p.add_argument("--split", choices=["matched", "evaluation", "challenge"], default="matched")
    p.add_argument("--assay", choices=["wes", "wgs", "rna"], default="wes")
    p.add_argument("--caller", choices=["flyby", "t1k", "optitype"], default="flyby")
    p.add_argument("--reference", type=Path)
    args = p.parse_args()
    if args.action != "score" and args.caller != "flyby":
        p.error("--caller selects the external format for score only")
    rows = cohort(args.split, args.assay)
    data, dest = args.data, args.directory
    rna = args.assay == "rna"
    panel = data / ("hla_nuc.fasta" if rna else "hla_gen.fasta")
    if args.action == "prepare":
        data.mkdir(exist_ok=True, parents=True)
        if not (data / "truth.tsv").exists():
            datacache.fetch_file(TYPES, destination=str(data / "truth.tsv"))
        if not panel.exists():
            panel.symlink_to(fetch_imgt_hla_fasta("3650", genomic=not rna).resolve())
    elif dest is None:
        p.error("Provide the separate calls or FASTQ directory")
    elif args.action == "score":
        report = evaluate(rows, load_truth(data / "truth.tsv"), dest, args.caller)
        print(json.dumps(report, sort_keys=True))
        return int(bool(report["all"]["failures"]))
    else:
        dest.mkdir(parents=True, exist_ok=True)
    for row in rows:
        name = row["donor"] + "-" + args.assay
        path = data / (name + ".bam")
        if args.action == "prepare":
            prepare(path, row, args.reference)
            continue
        validate(path, row)
        if args.action == "extract":
            print(name, write_fastq(path, dest / (name + ".fq")), flush=True)
            continue
        start = time.perf_counter()
        options = {"wes": row["assay"] == "wes"} if "wes" in inspect.signature(hla_from_alignments).parameters else {}
        _, calls, notes, _ = hla_from_alignments(
            {"rna" if rna else "normal": path},
            (),
            None,
            fasta=panel,
            genome_build=row["build"],
            backend="numpy",
            **options,
        )
        if any("reference unavailable" in note for note in notes):
            raise RuntimeError(notes)
        payload = dict(version=__version__, calls=sorted(calls), seconds=time.perf_counter() - start, notes=notes)
        with (dest / (name + ".json")).open("x") as out:
            json.dump(payload, out)
        print(name, round(payload["seconds"], 3), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
