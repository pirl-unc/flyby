"""Deterministic cross-assay challenges against simulated ground truth.

Install the BAM, RNA and single-cell extras. All inputs are generated locally.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import tempfile
from pathlib import Path

import numpy as np
import pysam
from scipy.sparse import coo_matrix

import flyby as f
from flyby import references
from flyby.hla import count_allele_reads_from_sequences
from flyby.reads import alignment_depth, candidate_cell_snvs


def dna(seed):
    rng = np.random.default_rng(seed)
    p = (0.2, 0.4, 0.65, 0.9)[seed % 4]
    truth = [(1, 1)] * 6 + [(1, 0), (2, 0), (2, 1), (3, 1)]
    bins = []
    variants = []
    for c, (major, minor) in enumerate(truth, 1):
        mix = 2 * (1 - p) + p * (major + minor)
        for i in range(45):
            bins.append(
                f.DepthBin(
                    str(c),
                    1000 * i,
                    1000 * (i + 1),
                    30 * mix / 2 * rng.lognormal(0, 0.025),
                    30.0,
                    minor_baf=float(np.clip((1 - p + p * minor) / mix + rng.normal(0, 0.004), 0, 0.5)),
                )
            )
        for j in range(36):
            fraction = 0.35 if j % 3 == 0 else 1.0
            variants.append(
                f.Variant(
                    str(c),
                    j + 1,
                    "G",
                    "T",
                    125,
                    int(rng.binomial(125, p * fraction / mix)),
                    normal_depth=100,
                    normal_alt=0,
                )
            )
    baseline = f.run(depth_bins=bins, variants=variants, backend="numpy", num_restarts=2)
    automatic = f.run(depth_bins=bins[::-1], variants=variants, backend="auto", num_restarts=2)

    def states(x):
        return sorted((s.chrom, s.start, s.end, s.cn_major, s.cn_minor) for s in x.cn.segments)

    expected = sorted((f"chr{i}", 0, 45000, major, minor) for i, (major, minor) in enumerate(truth, 1))
    assert states(baseline) == states(automatic) == expected
    assert abs(baseline.purity.estimate - p) <= 0.03
    assert baseline.purity.estimate == automatic.purity.estimate
    for x in (baseline, automatic):
        assert x.clonality is not None
        assert len({v.mutation_id for v in x.clonality.variants}) == len(x.clonality.variants)
        assert all(0 <= v.cellular_prevalence <= 1 for v in x.clonality.variants)

    def ccf(profile):
        return {row.mutation_id: row.cellular_prevalence for row in profile.clonality.variants}

    measured, accelerated = ccf(baseline), ccf(automatic)
    assert measured.keys() == accelerated.keys() and len(measured) >= 300
    assert max(abs(value - accelerated[key]) for key, value in measured.items()) < 0.001
    errors = [
        abs(measured[v.mutation_id] - (0.35 if (v.pos - 1) % 3 == 0 else 1))
        for v in variants
        if v.mutation_id in measured
    ]
    mae = float(np.mean(errors))
    assert mae < 0.20
    return dict(purity=p, error=abs(baseline.purity.estimate - p), ccf_mae=mae, fitted=len(errors))


def cells(seed):
    rng = np.random.default_rng(seed)
    names = [f"c{i}" for i in range(20)]
    genes = ["B2M", "TAP1", *[f"G{i}" for i in range(118)]]
    pos = {g: ("1", i + 1) for i, g in enumerate(genes)}
    groups = np.repeat(["t", "n"], 10)
    x = rng.poisson(50, (20, 120))
    x[:10, :60] *= 4
    x[:10, 60:] //= 4
    v = {c: {"m": (10, int(i < 6) * 4)} for i, c in enumerate(names)}
    h = {c: {"B*08:01": int(i < 10) + 1, "B*40:02": 3} for i, c in enumerate(names)}

    def profile(counts, order):
        data = f.CellData(counts, [names[i] for i in order], genes, groups[order], pos)
        a = f.profile_cells(data, reference_cluster="n", variants=v, hla=h, known_sites=["m"])
        assert a.candidate == "t" and a.summary()["candidate_cell_fraction"] == 0.5
        assert len(a.windows) == 8 and len(a.alleles) == 4
        assert f.profile_cells(data, reference_cluster="n").candidate == "t"
        assert (
            next(row for row in a.alleles if row["cluster"] == "t" and row["allele"] == "HLA-B*08:01")["fraction"]
            == 0.4
        )
        return a

    dense = profile(x, np.arange(20))
    order = rng.permutation(20)
    sparse = profile(coo_matrix(x[order]), order)
    assert sparse.expression == dense.expression
    assert sparse.variants == dense.variants
    assert sparse.alleles == dense.alleles
    assert sparse.windows == dense.windows


def rna():
    g, x, _ = references._background()
    errors = []
    for i in range(11):
        y = x @ np.array([i / 10, 1 - i / 10])
        vals = references.background_fractions(dict(zip(g, y, strict=True)), None, set(), 200)
        errors.append(abs(vals["background_fractions"]["immune"] - i / 10))
        assert vals["residual_fraction"] < 1e-5
    genes, codes, base, centers = references._cohorts()
    eligible = hits = 0
    for i, code in enumerate(codes):
        v = np.exp2(centers[:, i] + base) - 1
        row = references.compare_cohorts({g: float(q) for g, q in zip(genes, v, strict=True) if np.isfinite(q)})
        if row["matches"]:
            eligible += 1
            hits += row["matches"][0]["cohort"] == code
    assert max(errors) < 1e-6
    assert hits == eligible == len(codes) > 0
    print(f"RNA reference self-check: {hits} cohort profiles and {len(errors)} mixtures")


def reads(root, seed):
    rng = np.random.default_rng(seed)
    path = root / "reads.bam"
    # Exercise successive pileup windows, including a gap between loci.
    stride = 1050
    cov = np.zeros(25 * stride, dtype=int)
    snvs = []
    truth = {}
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": len(cov)}]}
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as bam:
        for i in range(25):
            pos = i * stride + 45
            v = f.Variant("1", pos, "A", "T")
            snvs.append(v)
            d = t = 0
            for j in range(25):
                r = pysam.AlignedSegment()
                r.query_name = f"r{i}_{j}"
                r.set_tag("CB", f"cell{j % 12}")
                r.set_tag("UB", f"umi{j}")
                r.reference_id = 0
                r.reference_start = i * stride
                alt = rng.random() < 0.4
                r.query_sequence = "A" * 44 + ("T" if alt else "A") + "A" * 55
                r.cigarstring = "100M"
                r.mapping_quality = 60
                r.query_qualities = [35] * 100
                r.flag = int(rng.choice([0, 0, 0, 0, 256, 512, 1024, 2048]))
                if r.flag == 0:
                    d += 1
                    t += int(alt)
                    cov[i * stride : i * stride + 100] += 1
                bam.write(r)
            truth[v.mutation_id] = (d, t)
    pysam.index(str(path))
    ref = root / "ref.fa"
    ref.write_text(">1\n" + "A" * len(cov) + "\n")
    pysam.faidx(str(ref))
    cram = root / "reads.cram"
    with (
        pysam.AlignmentFile(str(path), "rb") as src,
        pysam.AlignmentFile(str(cram), "wc", template=src, reference_filename=str(ref)) as dst,
    ):
        for record in src:
            dst.write(record)
    pysam.index(str(cram))
    expected = {
        ("chr1", start, min(start + 53, len(cov))): float(cov[start : start + 53].mean())
        for start in range(0, len(cov), 53)
    }
    for source in (path, cram):
        assert f.pileup_counts(source, snvs, reference_filename=ref)["bulk"] == truth
        assert alignment_depth(source, bin_size=53, reference_filename=ref) == expected
    cells = {f"cell{j}" for j in range(12)}
    (root / "barcodes.txt").write_text("\n".join(sorted(cells)) + "\n")
    candidates = candidate_cell_snvs(path, ref, cells)
    assert candidates and candidates == candidate_cell_snvs(cram, ref, cells)
    marker = "".join(rng.choice(list("ACGT"), 80))
    rev = marker.translate(str.maketrans("ACTG", "TGAC"))[::-1]
    (root / "marker.fa").write_text(">spike\n" + marker + "\n")
    seqs = [marker, rev, "A" * 80] * 10
    with gzip.open(root / "qc.fq.gz", "wt") as handle:
        handle.write("".join(f"@{i}\n{s}\n+\n{'I' * 80}\n" for i, s in enumerate(seqs)))
    assert f.read_qc(root / "qc.fq.gz", contaminant_fasta=root / "marker.fa")["nonhuman_reads"] == 20


def hla(seed):
    """Two distinct coding templates for the same family plus an unrelated partner."""
    rng = np.random.default_rng(seed)
    first, partner = ("".join(rng.choice(list("ACGT"), 780)) for _ in range(2))
    first = first[:300] + "CTG" + first[303:]
    expressed = first[:300] + "T" + first[301:]
    panel = {"B*08:01:01": first, "B*08:01:04": expressed, "B*40:02:01": partner}
    reads = [expressed] * 9 + [partner] * 5
    reads[::2] = [s.translate(str.maketrans("ACGT", "TGCA"))[::-1] for s in reads[::2]]
    rng.shuffle(reads)
    selected = {"HLA-B*08:01": expressed, "HLA-B*40:02": partner}
    assert f.infer_hla_candidates(reads, panel) == selected
    assert f.infer_hla_candidates(reads[::-1], dict(reversed(panel.items()))) == selected
    for backend in ("numpy", "auto"):
        calls, _ = count_allele_reads_from_sequences(reads, panel, backend=backend)
        assert calls == {"HLA-B*08:01": 9, "HLA-B*40:02": 5}


def reject_nonfinite(value):
    raise ValueError(f"Non-finite JSON value {value}")


def integration(root, seed):
    rng = np.random.default_rng(seed)
    a, b = "HLA-B*08:01", "HLA-B*40:02"
    n = int(rng.integers(2, 100))
    settings = dict(
        typed_alleles=[a, b],
        hla_dna_counts={a: n, b: 100 - n},
        normal_hla_dna_counts={a: n, b: 100 - n},
        hla_rna_counts={a: 75, b: 25},
        expression_tpm={"HLA-B": 400, "B2M": 100},
        rna_mode="markers",
    )
    v = [f.Variant("1", i + 1, "A", "T", 100, 25, normal_depth=100, normal_alt=0) for i in range(32)]
    f.screen(**settings, output_yaml=root / "s.yaml.gz")
    sv = root / "sv.vcf"
    sv.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\tnormal\n"
        "1\t55\t.\tC\tT\t.\tPASS\t.\tAD\t60,40\t100,0\n"
        f"1\t80\tx\tC\t<DEL>\t.\tPASS\tEND=200;VAF=0.9\tAD\t{100 - n},{n}\t100,0\n"
    )
    direct = f.run(**settings, variants=v, sv_vcf=sv, output_dir=root / "profile")
    staged = f.run(screen_result=f.load_screen_yaml(root / "s.yaml.gz"), variants=v, sv_vcf=sv)
    assert direct.purity == staged.purity and direct.purity.estimate == 0.5
    assert direct.hla_immune.alleles == staged.hla_immune.alleles
    assert all(x.status != "lost_dna" for x in direct.hla_immune.alleles)
    assert [x.rna_fraction for x in direct.hla_immune.alleles] == [0.75, 0.25]
    assert direct.annotated_svs == staged.annotated_svs
    (annotation,) = direct.annotated_svs
    assert annotation.event.sv_id == "x" and annotation.event.vaf == n / 100
    results = root / "profile"
    reports = {p.name: json.loads(p.read_text(), parse_constant=reject_nonfinite) for p in results.glob("*.json")}
    calls = reports["mhc_allele_status.json"]["alleles"]
    assert {row["allele"]: row["bulk_rna_allele_ratio"] for row in calls} == {a: 0.75, b: 0.25}
    assert all(row["status"] != "lost" for row in calls)
    with (results / "mutations.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == len(v) and {row["mutation_id"] for row in rows} == {m.mutation_id for m in v}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds", type=int, default=12)
    args = parser.parse_args()
    if args.seeds < 1 or not __debug__:
        parser.error("Use a positive seed count with Python assertions enabled")
    rna()
    for seed in range(args.seeds):
        print("seed", seed, flush=True)
        print("DNA", dna(seed), flush=True)
        cells(seed)
        hla(seed)
        with tempfile.TemporaryDirectory() as d:
            reads(Path(d), seed)
            integration(Path(d), seed)
    print(f"Passed all {args.seeds} simulated cross-assay runs")


if __name__ == "__main__":
    main()
