"""Human-readable overview and stable, machine-readable results for one specimen."""

from __future__ import annotations

import csv
import json
from collections.abc import Iterable
from itertools import chain
from pathlib import Path
from typing import Any

from .clonality import write_clonality_tsv
from .cn import write_cn_segments_tsv
from .common import dump_yaml
from .evidence import MUTATION_COLUMNS, mutation_rows
from .hla import reconcile_rna_counts, write_mhc_allele_status_json
from .models import TumorProfile
from .sv import write_sv_annotations_tsv
from .version import __version__


def purity_evidence(profile: TumorProfile) -> dict[str, Any]:
    """Write the Magnetar specimen contract without conflating RNA and DNA fractions."""
    estimates = []

    def add(method: str, assay: str, qty: str, units: str, point: float, bounds: tuple[float, float] | None) -> None:
        uncertainty: dict[str, Any] = {"status": "point_only_unquantified"}
        if bounds:
            uncertainty = {
                "status": "interval",
                "lower": bounds[0],
                "upper": bounds[1],
                "interval_type": "uncalibrated_heuristic",
                "is_calibrated_ci": False,
            }
        mixture = method == "flyby_hpa_mixture"
        estimates.append(
            {
                "estimate_id": f"{profile.sample_id}.flyby.{method}",
                "specimen": {
                    "specimen_id": profile.sample_id,
                    "patient_id": profile.patient_id,
                    "preservation": profile.preservation,
                },
                "assay": assay,
                "modality": assay[:3],
                "quantity": qty,
                "units": units,
                "point_estimate": point,
                "uncertainty": uncertainty,
                "method": {"name": method, "version": __version__},
                "qc": {
                    "status": "fail"
                    if any("Opposite homozygotes" in w for w in profile.warnings)
                    else "warn"
                    if profile.warnings or mixture
                    else "pass",
                    **(
                        {
                            "flags": ["low_confidence", "synthetic_mixture_reference"],
                            "caveats": [
                                "Assumes solid tumor and immune/stromal RNA only. "
                                "Library effects and other normal tissues can bias this estimate."
                            ],
                        }
                        if mixture
                        else {}
                    ),
                },
            }
        )

    p = profile.purity
    if p.estimate is not None:
        add(
            p.method,
            "dna_targeted_panel" if profile.assay == "panel" else f"dna_{profile.assay}",
            "dna_tumor_cell_fraction",
            "fraction_of_cells",
            p.estimate,
            (p.lower, p.upper) if p.lower is not None and p.upper is not None else None,
        )
    rna = profile.rna_context
    if rna and rna.rna_purity_estimate is not None:
        add(
            "flyby_hpa_mixture" if rna.source == "flyby_hpa" else rna.source,
            "rna_bulk",
            "rna_tumor_content_estimate",
            "fraction_of_rna_reference_calibrated",
            rna.rna_purity_estimate,
            rna.purity_range,
        )
    return {
        "schema": "openvax2.purity_evidence.v1",
        "schema_version": 1,
        "specimen_id": profile.sample_id,
        "estimates": estimates,
        "notes": list(profile.warnings),
    }


def write_table(path: Path, rows: Iterable[dict[str, Any]]) -> None:
    """Stream rows without building a full second copy of the variant table."""
    it = iter(rows)
    first = next(it, None)
    if first is None:
        return
    with path.open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=list(first), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in chain((first,), it):
            writer.writerow({k: ",".join(map(str, v)) if isinstance(v, (list, tuple)) else v for k, v in row.items()})


def hla_expression(profile: TumorProfile) -> dict[str, dict[str, Any]]:
    """Separate measured gene abundance from relative support among two typed alleles."""
    measured = {g.gene: g.rna_tpm for g in profile.hla_immune.immune_genes}
    expression = profile.rna_context.gene_tpm if profile.rna_context else {}
    calls = profile.hla_immune.alleles
    conflicts = profile.qc.get("hla_rna_conflicts", [])
    genes = set(conflicts) | {"HLA-A", "HLA-B", "HLA-C"} | {a.gene for a in calls if a.rna_reads is not None}
    result = {}
    for gene in sorted(genes):
        alleles = [a for a in calls if a.gene == gene]
        counts = {a.allele: a.rna_reads for a in alleles}
        shares = {}
        if gene in conflicts:
            status = "discordant libraries"
        elif not alleles:
            status = "untyped"
        elif any(a.inferred for a in alleles):
            status = "provisional typing"
        elif len(counts) != 2:
            status = "requires two distinct alleles"
        elif any(v is None for v in counts.values()):
            status = "missing counts"
        elif any(a.rna_fraction is None for a in alleles):
            status = "insufficient reads"
        else:
            status = "measured"
            shares = {a.allele: a.rna_fraction for a in alleles if a.rna_fraction is not None}
        result[gene] = {
            "tpm": expression.get(gene, measured.get(gene)),
            "counts": counts,
            "shares": shares,
            "status": status,
        }
    return result


def _rna_tables(profile: TumorProfile) -> list[str]:
    rna = profile.rna_context
    if not rna:
        return []
    lines = []
    if rna.lineage:
        info = rna.lineage
        label = info["leading_panel"]
        if label:
            label = label.replace("_", " ").lower()
            suffix = " (limited panel coverage)" if info["status"] == "limited" else ""
            lines.extend(["", f"**Leading RNA marker panel** · {label}{suffix}."])
        elif info["status"] == "mixed":
            lines.extend(["", "**Mixed lineage signals** · No single leading panel."])
        else:
            lines.extend(["", "Lineage unresolved from the measured markers."])
        if info["evidence"]:
            lines.extend(["", "| Marker panel | Score | Supporting genes |", "|---|---:|---|"])
            seen = set()
            for row in info["evidence"]:
                if row["panel"] in seen:
                    continue
                seen.add(row["panel"])
                name = row["panel"].replace("_", " ").lower()
                lines.append(f"| {name} | {row['score']:.2f} | {', '.join(row['support'])} |")
            lines.extend(
                [
                    "",
                    "Scores are median log2(TPM + 1). Bulk marker signals can come from multiple "
                    "cell types and cannot establish tissue of origin. [Panel evidence](lineage.tsv)",
                ]
            )
        if linescores := info.get("cell_lines"):
            ranked = ", ".join(f"{r['lineage']} ({r['score']:.2f})" for r in linescores)
            lines.extend(
                [
                    "",
                    f"**Cell-line resemblance** · {ranked}. "
                    "These rankings use cultured cells. Scores are unbounded and do not establish tissue of origin. "
                    "[Supporting genes](rna_cell_lines.tsv)",
                ]
            )
        refs = info.get("references", {})
        if refs.get("matches"):
            lines.extend(
                [
                    "",
                    f"**RNA reference similarity** · {refs['status']} · {refs['compared']} cohorts compared.",
                    "",
                    "| Cohort | Similarity | Shared markers | Largest contributions |",
                    "|---|---:|---:|---|",
                ]
            )
            for match in refs["matches"]:
                lines.append(
                    f"| `{match['cohort']}` | {match['similarity']:.3f} | "
                    f"{match['shared']} | {', '.join(match['support'])} |"
                )
            lines.extend(
                [
                    "",
                    "Similarity measures shared expression patterns. It is not a probability of origin. "
                    "[Reference matches](rna_cohorts.tsv)",
                ]
            )
        elif refs.get("status") == "insufficient":
            lines.extend(["", "Too little shared marker signal to rank RNA reference cohorts."])
    return lines


def _hla_table(profile: TumorProfile) -> list[str]:
    levels = hla_expression(profile)
    libraries = profile.rna_context.hla_rna_libraries if profile.rna_context else {}
    if not libraries and not any(
        row["tpm"] is not None or any(n is not None for n in row["counts"].values()) for row in levels.values()
    ):
        return []
    lines = ["| Gene | Bulk TPM | Allele-specific RNA |", "|---|---:|---|"]
    for gene, row in levels.items():
        tpm = "unmeasured" if row["tpm"] is None else f"{row['tpm']:.5g}"
        text = row["status"]
        if row["shares"]:
            text = ", ".join(
                f"`{allele}` {share:.1%} ({row['counts'][allele]:,})" for allele, share in row["shares"].items()
            )
        lines.append(f"| {gene} | {tpm} | {text} |")
    lines.append("")
    if libraries:
        lines.extend(["[RNA counts and shares by library](hla_rna_libraries.tsv)", ""])
    if any(row["shares"] for row in levels.values()):
        lines.extend(
            [
                "Percentages use reads assigned to each typed pair. Mapping and reference bias can affect "
                "these shares. Bulk TPM covers the whole gene.",
                "",
            ]
        )
    return lines


def summary_markdown(p: TumorProfile) -> str:
    """Generate a compact summary, with the evidence limitations next to the findings."""
    inputs = set(p.metadata.get("inputs", []))
    details = [p.genome_build]
    if p.cn or p.mutations or p.relative_depth or "tumor_bam" in inputs:
        details.append(f"{p.assay.upper()} model")
    if p.preservation != "unknown":
        details.append("FFPE" if p.preservation == "ffpe" else p.preservation)
    details.append(f"Flyby {__version__}")
    r = p.rna_context
    rna_only = bool(
        r
        and not (
            p.cn
            or p.purity.estimate is not None
            or p.mutations
            or p.annotated_svs
            or p.relative_depth
            or p.cells
            or inputs & {"tumor_bam", "normal_bam", "somatic_vcf", "coding_vcf", "sv_vcf"}
            or any(a.dna_reads is not None or a.normal_dna_reads is not None for a in p.hla_immune.alleles)
        )
    )
    lines = [
        f"# Flyby · {p.patient_id} / {p.sample_id}",
        "",
        " · ".join(details),
        "",
        (
            "**RNA only** · Tumor identity and DNA copy number are unresolved."
            if rna_only
            else f"**Sample assessment**  {p.qc.get('sample_assessment', 'unassessed').replace('_', ' ')}"
        ),
        "",
        "This exploratory analysis cannot diagnose or rule out cancer.",
        "",
        "## Evidence and quality",
        "",
    ]
    if p.qc.get("signals"):
        labels = {
            "paired_somatic_snvs": "SNVs enriched in the tumor relative to the normal",
            "copy_number_or_allelic_imbalance": "copy number or allelic imbalance",
            "candidate_tumor_cluster": "a candidate tumor cell cluster",
        }
        lines.append("Observed " + ", ".join(labels.get(x, x.replace("_", " ")) for x in p.qc["signals"]) + ".")
        lines.append("")
    for name, qc in p.qc.get("read_qc", {}).items():
        hits = qc["nonhuman_reads"]
        foreign = f"{hits} candidate nonhuman reads" if hits is not None else "nonhuman sequence unassessed"
        lines.append(f"- {name} had {qc['primary_reads']:,} primary reads checked and {foreign}.")
        if qc["nonhuman_matches"]:
            lines.append("  - Marker matches · " + ", ".join(f"{k} ({n})" for k, n in qc["nonhuman_matches"].items()))
        if qc.get("unplaced_reads_checked"):
            hits = qc["unplaced_marker_matches"]
            summary = ", ".join(f"{k} ({n})" for k, n in hits.items()) or "no marker hits"
            lines.append(f"  - Separate check of {qc['unplaced_reads_checked']:,} unplaced reads · {summary}")
    if p.qc.get("leakage_sites_evaluated"):
        lines.append(
            f"- {p.qc['trace_normal_sites']} of {p.qc['leakage_sites_evaluated']} sites had "
            "two or more ALT reads in the normal at a frequency below 10%."
        )
    ratio = p.qc.get("normal_to_tumor_signal_ratio")
    if ratio is not None:
        lines.append(f"- Normal-to-tumor ALT signal ratio {ratio:.1%}. This cannot identify index hopping by itself.")
    lines.extend(f"- {warning}" for warning in p.warnings)
    if not rna_only:
        lines.extend(["", "## Purity and copy number", ""])
    if p.purity.estimate is not None:
        interval = (
            f" · model range {p.purity.lower:.0%}-{p.purity.upper:.0%}"
            if p.purity.lower is not None and p.purity.upper is not None
            else ""
        )
        lines.append(f"DNA purity **{p.purity.estimate:.0%}**{interval} ({p.purity.method.replace('_', ' ')}).")
        if interval:
            lines.append("The range is an uncalibrated sensitivity estimate.")
    elif not rna_only:
        lines.append("DNA purity unresolved.")
    if p.cn:
        c = p.cn
        lines.append(f"Sex karyotype {c.inferred_sex}. Somatic VAF anchor used · {c.somatic_vaf_anchored}.")
        lines.append(f"{len(c.segments)} segments, {sum(s.loh for s in c.segments)} with inferred LOH.")
        if c.purity_identifiable:
            lines.append(f"Mean autosomal CN {c.ploidy:.2f}. Genome doubling flag · {c.wgd}.")
        if c.depth_only_purity is not None:
            lines.append(f"Depth and allele balance alone gave {c.depth_only_purity:.0%} purity.")
        for s in sorted(c.segments, key=lambda s: -abs(s.log2_ratio))[:6]:
            if abs(s.log2_ratio) >= 0.2 or s.loh:
                lines.append(
                    f"- {s.chrom} {s.start + 1:,}-{s.end:,} · log2 ratio {s.log2_ratio:+.2f} · CN {s.cn_total}"
                    + (" · LOH" if s.loh else "")
                )
    elif p.relative_depth:
        lines.append(f"[Relative coverage](relative_depth.tsv) in {len(p.relative_depth):,} unmatched bins.")
    elif not rna_only:
        lines.append("No matched copy number profile.")
    lines.extend(["", "## Expression and composition", ""])
    if r and r.gene_tpm:
        measured = sum(g.rna_tpm is not None for g in p.hla_immune.immune_genes)
        lines.append(
            f"Bulk RNA · {len(r.gene_tpm):,} genes, including {measured} of "
            f"{len(p.hla_immune.immune_genes)} immune panel genes ({r.source})."
        )
        if r.cancer_type_hint:
            lines.append(f"Supplied cancer type {r.cancer_type_hint}.")
        if r.inferred_cancer_type and (r.source == "trufflepig" or not r.lineage):
            lines.append(f"Exploratory model hint {r.inferred_cancer_type}.")
        if r.rna_purity_estimate is not None:
            interval = ""
            if r.purity_range:
                interval = f", model range {r.purity_range[0]:.0%}-{r.purity_range[1]:.0%}"
            lines.append(
                f"RNA tumor content **{r.rna_purity_estimate:.0%}**{interval} "
                f"({r.rna_purity_confidence} confidence). This estimate depends on the assumed lineage."
            )
            if r.source == "flyby_hpa":
                lines.append(
                    "Exploratory RNA mixture estimate using solid cell lines and immune/stromal references. "
                    "The range reflects synthetic mixture errors. Normal tissue and library preparation can "
                    "bias it. Excluded from DNA purity fitting."
                )
        elif r.background_fractions:
            lines.append("Background subtraction only. Tumor RNA content remains unresolved.")
        elif r.lineage.get("references", {}).get("matches"):
            lines.append("Marker and cohort comparisons only. Tumor RNA content remains unresolved.")
        elif r.source != "trufflepig":
            lines.append("Marker scores only. RNA tumor content was not estimated.")
        if r.background_fractions:
            lines.append(
                "Background RNA fractions · " + ", ".join(f"{k} {v:.1%}" for k, v in r.background_fractions.items())
            )
        if r.residual_fraction is not None:
            lines.append(
                f"RNA remaining after background subtraction {r.residual_fraction:.1%}. "
                "The remainder can include unmodeled cell types."
            )
        if r.marker_scores:
            lines.append(
                "Mean log2(TPM + 1) marker scores · "
                + ", ".join(f"{k.replace('_', ' ')} {v:.2f}" for k, v in r.marker_scores.items())
            )
        lines.append("Bulk expression includes nonmalignant cells. Marker scores are not cell percentages.")
    else:
        lines.append("Bulk RNA expression unavailable.")
    lines.extend(_rna_tables(p))
    if r and r.variant_counts:
        lines.extend(["", f"[RNA allele counts](rna_variants.tsv) at {len(r.variant_counts):,} sites."])
        lines.append("RNA evidence alone cannot establish somatic origin.")
    if support := p.qc.get("rna_support"):
        if support["dna_sites"]:
            lines.append(
                f"RNA counts were available at {support['covered']:,} of {support['dna_sites']:,} DNA sites. "
                f"{support['with_alt']:,} had at least two ALT reads. Sites without counts remain unassessed."
            )
    if p.cells:
        sc = p.cells
        lines.append("Cell counts · " + ", ".join(f"{k} {v}" for k, v in sc.sizes.items()))
        if sc.candidate:
            frac = sum(sc.sizes[g] for g in (sc.candidates or (sc.candidate,))) / len(sc.assignments)
            lines.append(
                f"Tumor candidate **{', '.join(sc.candidates) or sc.candidate}** · {frac:.1%} of captured cells "
                f"({sc.basis.replace('_', ' ')})."
            )
        else:
            lines.append("Candidate tumor cluster unresolved.")
        links = [
            f"[{label}](cell_{key}.tsv)"
            for key, label in (
                ("expression", "Immune expression"),
                ("alleles", "HLA balance"),
                ("windows", "Relative copy shifts"),
                ("variants", "Variant enrichment"),
                ("membership", "Carrier evidence"),
            )
            if getattr(sc, key)
        ]
        if links:
            lines.extend(["", " · ".join(links)])
    lines.extend(["", "## Immune genes and HLA", ""])
    lines.extend(_hla_table(p))
    genes = p.hla_immune.immune_genes
    for title, group in [
        (
            "High within the measured panel",
            [
                f"{g.gene} ({g.rna_tpm:g} TPM)"
                for g in genes
                if g.expression == "high_in_panel" and g.rna_tpm is not None
            ],
        ),
        ("Undetected RNA", [g.gene for g in genes if g.expression == "undetected"]),
        ("Apparent homozygous deletion", [g.gene for g in genes if g.homozygous_deletion]),
        ("Predicted loss-of-function variant", [g.gene for g in genes if g.potential_loss_of_function]),
        ("Structural overlap", [g.gene for g in genes if g.disrupting_svs]),
        ("RNA-supported variant", [g.gene for g in genes if g.expressed_variants]),
    ]:
        if group:
            lines.append(f"- {title} · " + ", ".join(group))
    if not any(g.summary != "unassessed" for g in genes) and not (p.cells and p.cells.expression):
        lines.append("No gene-level evidence available.")
    if not p.hla_immune.alleles and not (p.cells and p.cells.alleles):
        lines.extend(["", "HLA alleles unresolved."])
    for a in p.hla_immune.alleles:
        status = {
            "lost_dna": "possible DNA loss",
            "silenced_rna": "relative RNA depletion",
            "intact": "support observed",
            "unassessed": "unassessed",
            "mutated_dna": "DNA mutation",
            "sv_disrupted_dna": "structural disruption",
        }.get(a.status, a.status.replace("_", " "))
        detail = " · " + a.evidence_note.replace("_", " ") if a.evidence_note else ""
        if a.rna_reads is not None:
            detail += f" · {a.rna_reads:,} RNA reads"
        lines.append(f"- `{a.allele}` · {status}{detail}")
    if not rna_only:
        lines.extend(["", "## Somatic variants", ""])
    if p.mutations or inputs & {"somatic_vcf", "coding_vcf", "variants"}:
        lines.append(f"{len(p.mutations):,} passing small variants.")
    elif not rna_only:
        lines.append("Small variant calls unavailable.")
    if p.annotated_svs or inputs & {"sv_vcf", "sv_events"}:
        lines.append(f"{len(p.annotated_svs):,} supported structural variants.")
    if p.clonality:
        cfit = p.clonality
        lines.append(
            f"{len({v.mutation_id for v in cfit.variants}):,} variants "
            f"in {cfit.active_clusters} CCF clusters using {cfit.backend_used}."
        )
        for sample, cluster in sorted({(v.sample_id, v.cluster_id) for v in cfit.variants}):
            group = [v for v in cfit.variants if v.sample_id == sample and v.cluster_id == cluster]
            lines.append(
                f"- {sample} · Cluster {cluster} · {len(group):,} variants · CCF {group[0].cellular_prevalence:.0%}"
            )
    if p.mutations:
        lines.append("")
        lines.append("See [all mutations](mutations.tsv) for counts, assumptions and reasons for missing estimates.")
    lines.extend(
        ["", "[Immune genes](immune_genes.tsv) · [Quality checks](qc.json) · [Full profile](tumor_state.yaml)"]
    )
    links = ["purity_evidence.json", "mhc_allele_status.json"]
    if p.cn:
        links.append("cn_segments.tsv")
    if p.clonality:
        links.append("clonality.tsv")
    if p.relative_depth:
        links.append("relative_depth.tsv")
    if p.annotated_svs:
        links.append("sv_annotations.tsv")
    if p.hla_immune.alleles:
        links.append("hla.tsv")
    if p.cells:
        links.append("cells.tsv")
        links.extend(
            f"cell_{k}.tsv"
            for k in ("expression", "alleles", "windows", "variants", "markers", "membership")
            if getattr(p.cells, k)
        )
    lines.extend(["", " · ".join(f"[{name}]({name})" for name in links)])
    return "\n".join(lines) + "\n"


def write_profile(p: TumorProfile, output_dir: str | Path) -> Path:
    """Write a single specimen. Prevent leftover tables from a different run."""
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    if any(root.iterdir()):
        raise ValueError(f"Use an empty output directory to avoid mixing runs: {root}")
    if p.cn:
        write_cn_segments_tsv(p.cn, root / "cn_segments.tsv")
    if p.clonality:
        write_clonality_tsv(p.clonality, root / "clonality.tsv")
    if p.annotated_svs:
        write_sv_annotations_tsv(p.annotated_svs, root / "sv_annotations.tsv")
    write_mhc_allele_status_json(p.hla_immune, root / "mhc_allele_status.json")
    if p.rna_context and p.rna_context.hla_rna_libraries:
        minimum = p.metadata.get("settings", {}).get("min_allele_reads", 20)
        _, rows, _ = reconcile_rna_counts(
            p.rna_context.hla_rna_libraries, minimum, typed_alleles=[a.allele for a in p.hla_immune.alleles]
        )
        write_table(root / "hla_rna_libraries.tsv", rows)
    if p.rna_context and p.rna_context.lineage:
        write_table(root / "lineage.tsv", p.rna_context.lineage["evidence"])
        write_table(root / "rna_cell_lines.tsv", p.rna_context.lineage.get("cell_lines", ()))
        write_table(root / "rna_cohorts.tsv", p.rna_context.lineage.get("references", {}).get("matches", ()))
    if p.mutations:
        with (root / "mutations.tsv").open("w", newline="", encoding="utf8") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(MUTATION_COLUMNS)
            writer.writerows(mutation_rows(p))
    if p.rna_context and p.rna_context.variant_counts:
        dna = {v.mutation_id for v in p.mutations}
        write_table(
            root / "rna_variants.tsv",
            (
                {"mutation_id": site, "rna_depth": depth, "rna_alt": alt, "in_dna_calls": site in dna}
                for site, (depth, alt) in p.rna_context.variant_counts.items()
            ),
        )
    write_table(root / "relative_depth.tsv", p.relative_depth)
    write_table(root / "immune_genes.tsv", (g.to_dict() for g in p.hla_immune.immune_genes))
    write_table(root / "hla.tsv", (a.to_dict() for a in p.hla_immune.alleles))
    if p.cells:
        sc = p.cells
        for key in ("expression", "alleles", "windows", "variants", "markers", "membership"):
            write_table(root / f"cell_{key}.tsv", getattr(sc, key))
        write_table(root / "cells.tsv", ({"cell": k, "cluster": v} for k, v in sc.assignments.items()))
    for filename, payload in (
        ("qc.json", {**p.qc, "warnings": p.warnings}),
        ("purity_evidence.json", purity_evidence(p)),
    ):
        (root / filename).write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf8")
    (root / "tumor_state.yaml").write_text(dump_yaml(p.to_dict()), encoding="utf8")
    (root / "summary.md").write_text(summary_markdown(p), encoding="utf8")
    return root
