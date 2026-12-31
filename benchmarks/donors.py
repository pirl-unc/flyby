"""Compare blind GRCh37 RNA class I calls against independent 1000 Genomes DNA typing."""

import argparse
import csv
import re
import subprocess
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

import datacache

from flyby.hla import fetch_imgt_hla_fasta, hla_region, normalize_allele
from flyby.hla_typing import hla_from_alignments, load_hla_panel

GEUVADIS = "https://ftp.ebi.ac.uk/biostudies/fire/E-GEUV-/001/E-GEUV-1/Files/"
TYPES = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/working/20140725_hla_genotypes/20140702_hla_diversity.txt"
CIWD = (
    "https://raw.githubusercontent.com/nmdp-bioinformatics/CIWD/3c12d4f884219ba6fb77b93a43b65492e3a6ee35/ciwd.3.0.0.csv"
)
GENES = ("HLA-A", "HLA-B", "HLA-C")


def resolved_pair(gene, values):
    """Do not credit a prediction for matching one of several possible two-field answers."""
    if len(values) != 2:
        return None
    alleles = set()
    for value in values:
        alternatives = value.split("/")
        if not all(re.fullmatch(r"\d{2,3}:\d{2,3}(:\d{2,3})*", a) for a in alternatives):
            return None
        groups = {":".join(a.split(":")[:2]) for a in alternatives}
        if len(groups) != 1:
            return None
        alleles.add(normalize_allele(f"{gene}*{groups.pop()}")[0])
    return frozenset(alleles)


def cohort(manifest, typing):
    paths = {}
    for row in sorted(csv.DictReader(manifest, delimiter="\t"), key=lambda r: r["Files"]):
        path = row["Files"]
        if re.fullmatch(r"E-GEUV-1/processed/(?:NA|HG)\d+\.[\w.]+\.bam", path):
            paths.setdefault(Path(path).name.split(".")[0], path)
    strata = defaultdict(dict)
    for donor, group, *fields in csv.reader(typing, delimiter=" "):
        if donor not in paths or group not in ("CEPH", "YRI"):
            continue
        pairs = {g: resolved_pair(g, fields[2 * i : 2 * i + 2]) for i, g in enumerate(GENES)}
        if all(pairs.values()):
            strata[group][donor] = paths[donor], pairs
    rows = []
    for group in ("CEPH", "YRI"):
        if len(strata[group]) < 16:
            raise ValueError(f"Incomplete metadata for {group}")
        for i, donor in enumerate(sorted(strata[group])[:16]):
            rows.append((i, group, donor, *strata[group][donor]))
    if len({r[2] for r in rows}) != len(rows):
        raise ValueError("Repeated donor")
    return sorted(rows)


def common_panel(fasta, catalog, output):
    """Build a sensitivity control with one worldwide catalog, independent of the donors."""
    with catalog.open() as stream:
        names = {
            normalize_allele(r["ALLELE"])[0]
            for r in csv.DictReader(stream)
            if r["TOTAL"] == "C" and re.fullmatch(r"[ABC]\*\d+:\d+", r["ALLELE"])
        }
    references = load_hla_panel(fasta)
    with output.open("w") as dest:
        for name, seq in references.items():
            if normalize_allele(name)[0] in names:
                print(">" + name, seq, sep="\n", file=dest)


def check_slice(bam, expected):
    import pysam

    with pysam.AlignmentFile(str(bam), "rb") as source:
        if source.get_reference_length("chr6") != 171115067 or source.mapped != expected:
            raise ValueError(f"Unexpected build or mapped read count for {bam}. Check the indexed slice.")


def extract(directory, donor, source, expected):
    """Use indexed HTTP reads. Never treat an interrupted transfer as a no-call."""
    bam = directory / f"{donor}.bam"
    if not bam.exists() or not Path(str(bam) + ".bai").exists():
        regions = sorted(hla_region(g, "GRCh37") for g in GENES)
        with tempfile.TemporaryDirectory(dir=directory) as tmp:
            dest = Path(tmp).absolute() / bam.name
            subprocess.run(
                ["samtools", "view", "-M", "--no-PG", "-b", "-o", dest, GEUVADIS + source, *regions],
                cwd=tmp,
                check=True,
            )
            subprocess.run(["samtools", "quickcheck", dest], check=True)
            subprocess.run(["samtools", "index", dest], check=True)
            check_slice(dest, expected)
            dest.replace(bam)
            Path(str(dest) + ".bai").replace(str(bam) + ".bai")
    return bam


def score(candidates, expected):
    """Distinct reporting alleles per locus. A singleton never establishes homozygosity."""
    for gene in GENES:
        called = {a for a in candidates if a.startswith(gene + "*")}
        truth = expected[gene]
        yield (
            gene,
            Counter(
                loci=1,
                exact_sets=int(called == truth),
                matched=len(called & truth),
                called=len(called),
                expected=len(truth),
                no_calls=int(not called),
                partial=int(len(called) == 1 and len(truth) == 2),
            ),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--split", choices=["development", "held-out"], required=True)
    parser.add_argument("--prepare", action="store_true", help="Cache public inputs only. Analysis is offline.")
    parser.add_argument("--common", action="store_true", help="Use the restricted worldwide CIWD panel")
    args = parser.parse_args()
    root = args.directory
    root.mkdir(parents=True, exist_ok=True)
    manifest = root / "geu.tsv"
    typing = root / "truth.tsv"
    if args.prepare:
        for path, url in ((manifest, GEUVADIS + "processed-data_filelist.tsv"), (typing, TYPES)):
            datacache.fetch_file(url, destination=str(path))
    fasta = fetch_imgt_hla_fasta("3650") if args.prepare else root / "hla_nuc.fasta"
    if args.prepare and not (root / "hla_nuc.fasta").exists():
        (root / "hla_nuc.fasta").symlink_to(fasta.resolve())
    if args.common:
        if args.prepare:
            catalog = root / "ciwd.csv"
            datacache.fetch_file(CIWD, destination=str(catalog))
            common_panel(fasta, catalog, root / "common.fa")
        fasta = root / "common.fa"
    panel = set() if args.prepare else {normalize_allele(a)[0] for a in load_hla_panel(fasta)}
    with manifest.open() as m, typing.open() as t:
        selected = cohort(m, t)
    with Path(__file__).with_name("geuvadis.tsv").open() as stream:
        counts_by_file = {row["file"]: int(row["mapped"]) for row in csv.DictReader(stream, delimiter="\t")}
    if [Path(source).name for _, _, _, source, _ in selected] != list(counts_by_file):
        raise ValueError("GEUVADIS cohort differs from the recorded manifest")
    totals = defaultdict(Counter)
    for i, group, donor, source, expected in selected:
        if (args.split == "development") != (i < 4):
            continue
        mapped = counts_by_file[Path(source).name]
        if args.prepare:
            extract(root, donor, source, mapped)
        check_slice(root / f"{donor}.bam", mapped)
        if args.prepare:
            continue
        start = time.perf_counter()
        _, candidates, warnings, backend = hla_from_alignments(
            {"rna": root / f"{donor}.bam"}, (), None, fasta=fasta, genome_build="GRCh37", backend="auto"
        )
        if any("reference unavailable" in w for w in warnings):
            raise RuntimeError(warnings)
        exact = True
        for gene, counts in score(candidates, expected):
            counts["outside_panel"] = len(expected[gene] - panel)
            totals[group].update(counts)
            totals[gene].update(counts)
            totals["all"].update(counts)
            exact &= bool(counts["exact_sets"])
        totals["all"].update(donors=1, complete=int(exact))
        print(donor, group, sorted(candidates), backend, round(time.perf_counter() - start, 3), flush=True)
    for name, summary in totals.items():
        print(name, dict(summary))


if __name__ == "__main__":
    main()
