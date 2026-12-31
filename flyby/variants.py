"""Read one record per somatic ALT and keep measurements separate from interpretation."""

from __future__ import annotations

import math
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import replace
from pathlib import Path

import numpy as np

from .cn import canonical_chrom, extract_vcf_ad_vaf, resolve_tumor_sample_column
from .common import open_text, parse_info_map
from .loci import GeneIntervals, gene_loci
from .models import Variant as Variant

TRUNCATING = frozenset(
    {
        "transcript_ablation",
        "frameshift_deletion",
        "frameshift_insertion",
        "exon_loss_variant",
        "feature_truncation",
        "initiator_codon_variant",
        "stop_lost",
        "frameshift_variant",
        "stop_gained",
        "splice_acceptor_variant",
        "splice_donor_variant",
        "start_lost",
        "nonsense_mutation",
        "frame_shift_del",
        "frame_shift_ins",
    }
)


def allele_counts(
    fmt: list[str], sample: str, index: int, n_alts: int = 1
) -> tuple[int | None, int | None, float | None]:
    """Count every observed allele in the denominator, including other ALTs."""
    fields = sample.split(":")
    ref, alt, frac = extract_vcf_ad_vaf(fmt, fields, index)
    depth = ref + alt if ref is not None and alt is not None else None
    if "AD" in fmt and fmt.index("AD") < len(fields):
        raw = fields[fmt.index("AD")].split(",")
        if any(part.startswith("-") for part in raw):
            raise ValueError("Invalid negative VCF allele depth")
        incomplete = len(raw) <= n_alts or any(part in ("", ".") for part in raw)
        if incomplete and len(raw) > 1:
            # REF + this ALT alone undercounts a multiallelic locus.
            dp = fields[fmt.index("DP")] if "DP" in fmt and fmt.index("DP") < len(fields) else ""
            if dp.isdigit() and len(raw) > index and raw[index].isdigit():
                depth, alt = int(dp), int(raw[index])
                if sum(int(v) for v in raw if v.isdigit()) > depth:
                    raise ValueError("Partial VCF allele counts exceed DP")
                frac = alt / depth if depth else None
            else:
                without_ad = ["." if key == "AD" else key for key in fmt]
                return allele_counts(without_ad, sample, index, n_alts)
        elif len(raw) > index and all(x.isdigit() for x in raw):
            depth, alt = sum(map(int, raw)), int(raw[index])
            frac = alt / depth if depth else None
    if frac is not None and not 0 <= frac <= 1:
        raise ValueError(f"Invalid VCF allele fraction {frac}")
    if depth is not None and (alt is None or not 0 <= alt <= depth):
        raise ValueError("Invalid VCF allele depths")
    return depth, alt, frac


def paired_depths(fields: Mapping[str, str], prefix: str) -> tuple[int | None, int | None, float | None]:
    """Read ONT paired biallelic counts when both samples share a FORMAT column.

    Some exports zero the REF entry of AD/NAD. Trust the supplied total only
    when the observed ALT count and reported AF independently agree with it.
    """
    values = [fields.get(prefix + name, ".") for name in ("DP", "AD", "AF")]
    dp, ad, af = values
    if dp.isdigit() and int(dp) and "," in ad and af not in ("", "."):
        alt = ad.split(",")[1]
        if alt.isdigit() and int(alt) <= int(dp) and abs(int(alt) / int(dp) - float(af)) <= 0.001:
            return int(dp), int(alt), int(alt) / int(dp)
    return allele_counts(["DP", "AD", "AF"], ":".join(values), 1)


def annotated_effects(
    info: Mapping[str, str],
    alt: str,
    csq_fields: list[str],
    *,
    multiallelic: bool,
    ref: str = "",
    index: int = 1,
    alts: Sequence[str] = (),
) -> tuple[tuple[str, str], ...]:
    """Accept allele-matched SnpEff ANN, declared VEP CSQ or biallelic GENE/EFFECT fields."""

    def minimal(allele: str) -> str:
        r, a = ref.upper(), allele.upper()
        while r and a and r[0] == a[0]:
            r, a = r[1:], a[1:]
        while r and a and r[-1] == a[-1]:
            r, a = r[:-1], a[:-1]
        return a or "-"

    result: set[tuple[str, str]] = set()
    for key, fields in (("ANN", ["Allele", "Consequence", "IMPACT", "SYMBOL"]), ("CSQ", csq_fields)):
        if key not in info or not fields:
            continue
        for text in info[key].split(","):
            row = dict(zip(fields, text.split("|"), strict=False))
            if multiallelic:
                token = row.get("Allele", "").upper()
                if row.get("ALLELE_NUM", "").isdigit():
                    if int(row["ALLELE_NUM"]) != index:
                        continue
                elif token != alt.upper() and (
                    key != "CSQ" or token != minimal(alt) or sum(minimal(a) == token for a in alts) != 1
                ):
                    continue
            gene = row.get("SYMBOL", "").upper()
            if gene:
                result.update((gene, name.lower()) for name in row.get("Consequence", "").split("&") if name)
    gene = info.get("GENE") or info.get("SYMBOL")
    if gene and not multiallelic:
        result.add((gene.upper(), (info.get("EFFECT") or info.get("Consequence") or "overlap").lower()))
    return tuple(sorted(result))


# Only dispatch unannotated, one-sample SNVs with two complete AD counts.
# Each accepted field is validated before np.fromstring (which can truncate on bad input).
_SIMPLE_AD = re.compile(
    r"([^\t\r\n]+)\t([0-9]+)\t[^\t]*\t([ACGT])\t([ACGT])\t[^\t]*\t(?:PASS|\.)\t\.\t"
    r"(?P<gt>GT:)?(?P<gq>GQ:)?(?P<dp>DP:)?AD(?P<vaf>:VAF:PL)?\t"
    r"(?(gt)[^:\t\r\n]*:)(?(gq)[0-9.]+:)(?(dp)[0-9]+:)"
    r"(?P<ad>[0-9]{1,15},[0-9]{1,15})(?(vaf):(?:0(?:\.[0-9]+)?|1(?:\.0+)?|\.):[^:\t\r\n]*)\r?\n?"
)


def _ad_batch(rows: list[tuple[str, str, str, str, str]], coding: bool) -> Iterable[Variant]:
    counts = np.fromstring(",".join(row[4] for row in rows), sep=",", dtype=np.int64).reshape(-1, 2)
    depths = counts.sum(axis=1).tolist()
    for (chrom, pos, ref, alt, _), depth, support in zip(rows, depths, counts[:, 1].tolist(), strict=True):
        yield Variant(chrom, int(pos), ref, alt, depth, support, coding=coding)


def read_variants(
    path: str | Path,
    *,
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
    coding: bool = False,
    shared_rna_sample: str | None = None,
) -> Iterable[Variant]:
    """Stream passing ALTs. In a shared DNA/RNA VCF require tumor-specific evidence for each ALT."""
    tumor = normal = None
    csq: list[str] = []
    names: list[str] = []
    pending: list[tuple[str, str, str, str, str]] = []
    header = False
    with open_text(path) as f:
        for line in f:
            if len(names) == 1 and shared_rna_sample is None:
                match = _SIMPLE_AD.fullmatch(line)
                if match and not line.startswith("#") and match[3] != match[4] and match["ad"].strip("0,"):
                    pending.append((match[1], match[2], match[3], match[4], match["ad"]))
                    if len(pending) == 4096:
                        yield from _ad_batch(pending, coding)
                        pending.clear()
                    continue
            if pending:
                yield from _ad_batch(pending, coding)
                pending.clear()
            if line.startswith("##INFO=<ID=CSQ,") and "Format:" in line:
                csq = line.split("Format:", 1)[1].split('"')[0].strip().split("|")
            if line.startswith("#CHROM"):
                header = True
                names = line.rstrip("\r\n").split("\t")[9:]
                if len(set(names)) != len(names):
                    raise ValueError("Duplicate sample names in VCF header")
                if not names and (normal_sample or tumor_sample or shared_rna_sample):
                    raise ValueError("No samples in sites-only VCF")
                if names:
                    tumor = resolve_tumor_sample_column(names, tumor_sample=tumor_sample, normal_sample=normal_sample)
                    if normal_sample:
                        normal = names.index(normal_sample)
                    else:
                        controls = [
                            i
                            for i, name in enumerate(names)
                            if i != tumor and any(label in name.lower() for label in ("normal", "blood", "germline"))
                        ]
                        if len(controls) == 1:
                            normal = controls[0]
                    if normal == tumor:
                        raise ValueError("Tumor and normal samples must differ")
                    if shared_rna_sample is not None:
                        if shared_rna_sample not in names:
                            raise ValueError(
                                f"Missing VCF sample {shared_rna_sample!r}. Available samples: {', '.join(names)}"
                            )
                        if names.index(shared_rna_sample) in (tumor, normal):
                            raise ValueError("Select distinct tumor, normal and RNA sample columns in the shared VCF")
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\r\n").split("\t")
            if not header or len(cols) < 8:
                raise ValueError(f"Expected a VCF with #CHROM header and eight columns in {path}")
            if names and len(cols) != 9 + len(names):
                raise ValueError(f"VCF sample count differs from header in {path}")
            chrom, pos, _, ref, alts, _, filt, raw = cols[:8]
            if filt not in {"PASS", "."}:
                continue
            info = parse_info_map(raw)
            fmt = cols[8].split(":") if len(cols) > 8 else []
            called = set()
            if shared_rna_sample is not None and tumor is not None and "GT" in fmt:
                sample = cols[9 + tumor].split(":")
                gt_index = fmt.index("GT")
                if gt_index < len(sample):
                    called = set(re.split(r"[/|]", sample[gt_index])) - {".", ""}
            alternatives = alts.split(",")
            for i, alt in enumerate(alternatives, 1):
                if ref.upper() == alt.upper() or not re.fullmatch("[ACGTN]+", alt, re.I):
                    continue
                if len(names) == 1 and "," not in alts and {"NDP", "NAD", "NAF", "DP", "AD", "AF"} <= set(fmt):
                    fields = dict(zip(fmt, cols[9].split(":"), strict=False))
                    d, a, v = paired_depths(fields, "")
                    nd, na, _ = paired_depths(fields, "N")
                else:
                    d, a, v = (
                        allele_counts(fmt, cols[9 + tumor], i, len(alternatives))
                        if tumor is not None
                        else (None, None, None)
                    )
                    nd, na, _ = (
                        allele_counts(fmt, cols[9 + normal], i, len(alternatives))
                        if normal is not None
                        else (None, None, None)
                    )
                if shared_rna_sample is not None:
                    # PASS describes the union of samples. Keep unmeasured genotype calls,
                    # but never promote an RNA observation to a somatic DNA event.
                    if called and str(i) not in called:
                        continue
                    if a == 0 or v == 0 or (not called and not (a or v)):
                        continue
                if v is None and tumor is None:
                    # INFO/AF can be a population frequency. Only use explicitly labelled tumor fractions.
                    fracs = info.get("TUMOR_VAF", info.get("VAF", "")).split(",")
                    if len(fracs) >= i and fracs[i - 1] not in ("", "."):
                        v = float(fracs[i - 1])
                        if not math.isfinite(v) or not 0 <= v <= 1:
                            raise ValueError("Invalid tumor VAF")
                effects = annotated_effects(
                    info, alt, csq, multiallelic="," in alts, ref=ref, index=i, alts=alternatives
                )
                coding_terms = {
                    "missense_variant",
                    "synonymous_variant",
                    "coding_sequence_variant",
                    "inframe_insertion",
                    "inframe_deletion",
                    "stop_lost",
                    "protein_altering_variant",
                    "start_retained_variant",
                    "stop_retained_variant",
                }
                yield Variant(
                    canonical_chrom(chrom),
                    int(pos),
                    ref,
                    alt,
                    d,
                    a,
                    v,
                    nd,
                    na,
                    coding or any(e in TRUNCATING or e in coding_terms for _, e in effects),
                    effects,
                )
        if not header:
            raise ValueError(f"Missing #CHROM header in {path}")
        if pending:
            yield from _ad_batch(pending, coding)


def merge_variants(records: Iterable[Variant]) -> tuple[Variant, ...]:
    """Merge coding annotations with measurements from the same genomic allele."""
    unique: dict[str, Variant] = {}
    # Only index competing measurements when a locus actually repeats.
    depths: dict[tuple[str, str, int], int] = {}
    fractions: dict[tuple[str, int | None, int | None], float] = {}
    for v in records:
        key = v.mutation_id
        prior = unique.get(key)
        if prior:
            # Equal records add no observations. Multiple effects still need the
            # normal sorted union, even when both inputs list them identically.
            if len(v.effects) <= 1 and prior == v:
                continue
            # A deeper winning record must not hide conflicting shallower duplicates.
            for row in (prior, v):
                for assay, depth, alt in (
                    ("tumor", row.depth, row.alt_count),
                    ("normal", row.normal_depth, row.normal_alt),
                    ("RNA", row.rna_depth, row.rna_alt),
                ):
                    if depth is not None and alt is not None and depths.setdefault((key, assay, depth), alt) != alt:
                        raise ValueError(
                            f"Conflicting {assay} ALT counts for {key} at depth {depth}. Resolve duplicate records."
                        )
                if row.vaf is not None and fractions.setdefault((key, row.depth, row.alt_count), row.vaf) != row.vaf:
                    raise ValueError(f"Conflicting tumor fractions for {key}. Resolve duplicate records.")
            normal = max((prior, v), key=lambda x: (x.normal_alt is not None, x.normal_depth or 0))
            rna = max((prior, v), key=lambda x: (x.rna_alt is not None, x.rna_depth or 0))
            # Preserve a measured pair together. A deeper annotation-only row
            # must not replace counts, or replace a measured fraction with None.
            base = max((prior, v), key=lambda x: (x.vaf is not None, x.alt_count is not None, x.depth or 0))
            v = replace(
                base,
                coding=prior.coding or v.coding,
                effects=tuple(sorted(set(prior.effects + v.effects))),
                normal_depth=normal.normal_depth,
                normal_alt=normal.normal_alt,
                rna_depth=rna.rna_depth,
                rna_alt=rna.rna_alt,
            )
        unique[key] = v
    return tuple(unique.values())


def variants_by_gene(
    variants: Sequence[Variant], genome_build: str, gene_intervals: GeneIntervals | None = None
) -> dict[str, dict[str, set[str]]]:
    """Link each variant to all overlapping loci. Overlap alone says nothing about impact."""
    loci = gene_loci(genome_build, gene_intervals)
    grouped: dict[str, list[tuple[str, int, int]]] = {}
    for gene, (chrom, start, end) in loci.items():
        grouped.setdefault(chrom, []).append((gene, start, end))
    out: dict[str, dict[str, set[str]]] = {}
    for v in variants:
        for gene, start, end in grouped.get(v.chrom, ()):
            if v.pos <= end and v.pos + len(v.ref) - 1 >= start:
                out.setdefault(gene, {}).setdefault(v.mutation_id, set())
        for gene, effect in v.effects:
            out.setdefault(gene, {}).setdefault(v.mutation_id, set()).add(effect)
    return out
