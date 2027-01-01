"""Compare blind class I typing across matched libraries and HG002. No network during scoring."""

import argparse
import csv
import inspect
import statistics
import subprocess
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

import datacache

from benchmarks.donors import GENES, GEUVADIS, TYPES, resolved_pair, score
from flyby.hla import fetch_imgt_hla_fasta, hla_region
from flyby.hla_typing import hla_from_alignments, load_hla_panel
from flyby.version import __version__

# Independent amplicon report, sample 24385-HG002. See docs/hla-assays.md.
HG002 = ("01:01", "26:01", "35:08", "38:01", "04:01", "12:03")


def load_truth(path):
    """Repeated donors can have separate records for class I and class II."""
    labels = {}
    with path.open() as handle:
        for donor, _, *fields in csv.reader(handle, delimiter=" "):
            row = labels.setdefault(donor, dict.fromkeys(GENES))
            for i, gene in enumerate(GENES):
                pair = resolved_pair(gene, fields[2 * i : 2 * i + 2])
                if not pair:
                    continue
                if row[gene] and row[gene] != pair:
                    raise ValueError(f"Conflicting resolved labels for {donor} {gene}")
                row[gene] = pair
    labels["HG002"] = {g: resolved_pair(g, HG002[2 * i : 2 * i + 2]) for i, g in enumerate(GENES)}
    return labels


def validate(path, row):
    import pysam

    size = 171115067 if row["build"] == "GRCh37" else 170805979
    with pysam.AlignmentFile(path) as src:
        if not src.has_index() or src.mapped != int(row["mapped"]):
            raise ValueError(f"Missing index or unexpected mapped count at {path}")
        if row.get("split") == "vienna":
            groups = src.header.to_dict().get("RG", [])
            if not groups or any(g.get("SM") != row["donor"] or g.get("PL") != "ONT" for g in groups):
                raise ValueError(f"Check the Vienna sample and platform at {path}")
        chrom = "chr6" if "chr6" in src.references else "6"
        if src.get_reference_length(chrom) != size:
            raise ValueError(f"Unexpected assembly at {path}")


def prepare(path, row, reference):
    """Retrieve indexed intervals only. Reject incomplete transfers before installing the slice."""
    if path.exists():
        validate(path, row)
        return
    rna = row["assay"] == "rna"
    wgs = row["assay"] == "wgs"
    vienna = row.get("split") == "vienna"
    if (wgs or vienna) and reference is None:
        raise ValueError("Supply the GRCh38 CRAM reference with --reference")
    host = "giab" if row["donor"] == "HG002" else "1000genomes"
    if row.get("split") == "long":
        host = "1000g-ont"
    url = (GEUVADIS if rna else f"https://{host}.s3.amazonaws.com/") + row["source"]
    if vienna:
        url = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1KG_ONT_VIENNA/hg38/" + row["source"]
    opts = ["-T", str(reference.resolve())] if wgs or vienna else []
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        dest = Path(tmp).resolve() / path.name
        # A BED file avoids treating colons inside HLA contig names as coordinates.
        header = subprocess.check_output(["samtools", "view", "-H", url], cwd=tmp, text=True)
        contigs = {}
        for line in header.splitlines():
            if line.startswith("@SQ\t"):
                tags = dict(field.split(":", 1) for field in line.split("\t")[1:])
                contigs[tags["SN"]] = int(tags["LN"])
        chrom = "chr6" if "chr6" in contigs else "6"
        with (dest.parent / "loci.bed").open("w") as out:
            for gene in GENES:
                interval = hla_region(gene, row["build"]).split(":")[1]
                start, end = map(int, interval.split("-"))
                print(chrom, start - 1, end, sep="\t", file=out)
            if wgs:
                for name, length in contigs.items():
                    if name.startswith(tuple(g + "*" for g in GENES)):
                        print(name, 0, length, sep="\t", file=out)
        subprocess.run(
            ["samtools", "view", *opts, "-M", "-L", "loci.bed", "--no-PG", "-b", "-o", str(dest), url],
            cwd=tmp,
            check=True,
        )
        subprocess.run(["samtools", "quickcheck", str(dest)], check=True)
        subprocess.run(["samtools", "index", str(dest)], check=True)
        validate(dest, row)
        dest.replace(path)
        Path(str(dest) + ".bai").replace(str(path) + ".bai")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--reference", type=Path, help="GRCh38 full analysis set plus decoy HLA for CRAM extraction")
    args = parser.parse_args()
    root = args.directory
    root.mkdir(parents=True, exist_ok=True)
    with Path(__file__).with_suffix(".tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    truth = root / "truth.tsv"
    panels = {rna: root / ("hla_nuc.fasta" if rna else "hla_gen.fasta") for rna in [False, True]}
    if args.prepare:
        if not truth.exists():
            datacache.fetch_file(TYPES, destination=str(truth))
        for rna, path in panels.items():
            if not path.exists():
                path.symlink_to(fetch_imgt_hla_fasta("3650", genomic=not rna).resolve())
        for row in rows:
            prepare(root / f"{row['donor']}-{row['assay']}.bam", row, args.reference)
        return
    labels = load_truth(truth)
    totals = defaultdict(Counter)
    timings = defaultdict(list)
    print("flyby", __version__, flush=True)
    for path in panels.values():
        load_hla_panel(path)
    for row in rows:
        donor, assay = row["donor"], row["assay"]
        key = f"HG002-{assay}" if donor == "HG002" else assay
        path = root / f"{donor}-{assay}.bam"
        validate(path, row)
        rna = assay == "rna"
        t = time.perf_counter()
        options = {"wes": row["assay"] == "wes"} if "wes" in inspect.signature(hla_from_alignments).parameters else {}
        _, calls, warnings, _ = hla_from_alignments(
            {"rna" if rna else "normal": path},
            (),
            None,
            fasta=panels[rna],
            genome_build=row["build"],
            backend="numpy",
            **options,
        )
        elapsed = time.perf_counter() - t
        if any("reference unavailable" in w for w in warnings):
            raise RuntimeError(warnings)
        expected = labels[donor]
        if not all(expected.values()):
            raise ValueError(f"Unresolved two-field labels for {donor}")
        counts = Counter()
        for gene, metrics in score(calls, expected):
            counts.update(metrics)
            totals[(key, gene)].update(metrics)
        counts["complete"] = int(counts["exact_sets"] == 3)
        totals[(key, "all")].update(counts)
        timings[key].append(elapsed)
        print(donor, key, round(elapsed, 4), dict(counts), flush=True)
    for (key, gene), counts in sorted(totals.items()):
        print("summary", key, gene, dict(counts))
    for key, values in timings.items():
        print("time", key, len(values), round(statistics.median(values), 4))


if __name__ == "__main__":
    main()
