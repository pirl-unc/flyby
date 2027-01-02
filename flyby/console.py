"""Plain terminal output. Leave structured output and progress on separate streams."""

from __future__ import annotations

import sys
from time import monotonic


def silent(message: str) -> None:
    """Library calls produce no output unless a progress callback is supplied."""


class Progress:
    """Write elapsed time and actual work stages, without sample identifiers."""

    def __init__(self, enabled: bool | None):
        self.start = monotonic()
        self.enabled = sys.stderr.isatty() if enabled is None else enabled

    def __call__(self, message: str) -> None:
        if self.enabled:
            minutes, seconds = divmod(int(monotonic() - self.start), 60)
            print(f"[{minutes:02}:{seconds:02}] {message}", file=sys.stderr, flush=True)


def _table(rows):
    widths = [max(map(len, col)) for col in zip(*rows, strict=True)]
    return ["  ".join(s.ljust(w) for s, w in zip(row, widths, strict=True)).rstrip() for row in rows]


def _somatic_summary(result):
    somatic = result["somatic"]
    lines = ["", f"Somatic markers   {len(somatic['markers'])}   {somatic['status'].replace('_', ' ')}"]
    for comparison in somatic.get("visit_comparisons", [])[:8]:
        a, b = comparison["days"]
        for row in comparison["comparisons"][:8]:
            metrics = []
            if sv := row.get("breakpoints"):
                metrics.append(f"Shared breakpoint coordinates {sv['shared_exact']}")
            if cn := row.get("copy_number"):
                metrics.append(f"{cn['allele_specific_changed_bp']}/{cn['compared_bp']} bp with different CN")
            if expr := row.get("expression"):
                metrics.append(f"Genes compared {expr['shared_genes']}")
            lines.append(f"d{a} to d{b}   " + "   ".join(metrics))
    pairs = somatic.get("tumor_dna_pairs", [])
    if not pairs:
        return lines
    days = {v["id"]: v["day"] for v in result["visits"]}
    samples = {s["id"]: days[s["visit"]] for s in result["specimens"]}
    order = {r["id"]: (samples[r["specimen"]], i) for i, r in enumerate(result["runs"], 1)}

    def label(key):
        day, index = order[key]
        return f"#{index} d{day}"

    rows = [("First", "Second", "Both", "First only", "Second only", "Unclear", "Neither", "Excluded")]
    for pair in pairs[:8]:
        a, b = pair["left"], pair["right"]
        x, y = pair["left_only"], pair["right_only"]
        if order[b] < order[a]:
            a, b, x, y = b, a, y, x
        rows.append(
            (
                label(a),
                label(b),
                str(pair["shared"]),
                str(x),
                str(y),
                str(pair["inconclusive_other"]),
                str(pair["neither_supported"]),
                str(pair["excluded_normal"]),
            )
        )
    lines.extend(["Tumor DNA by library number and collection day", *_table(rows)])
    if len(pairs) > 8:
        lines.append(f"Showing 8 of {len(pairs)} comparisons.")
    limited = sum(len(p.get("purity_limited_markers", [])) for p in pairs)
    if limited:
        lines.append(f"Unclear after checking purity, depth and copy number   {limited}")
    lines.append("Only = support in one run and a well-covered zero in the other.")
    lines.append("Excluded = inadequate or conflicting normal evidence.")
    return lines


def _hla_table(report, *, joint):
    if not report["loci"]:
        return []
    rows = [("Locus", "Reported names", "Decision", "Review")]
    notes = []
    for gene, row in report["loci"].items():
        status = row["status"]
        calls = row["calls"]
        if joint:
            review = gene in report["review_loci"]
        else:
            from .hla_rank import stratum

            review = stratum(row) != "separated"
            if counts := row.get("molecule_counts"):
                notes.append(
                    f"{gene}   {counts['molecules']} molecules, "
                    f"{counts['tagged']}/{counts['alignments']} alignments tagged"
                )
            if status == "pair" and review:
                notes.append(f"{gene}   tied or poorly separated alternatives")
            if row.get("review_reasons"):
                review = True
            if row.get("ont_extension", {}).get("changed"):
                review = True
                notes.append(f"{gene}   ONT extension suggests {' / '.join(row['ont_extension']['calls'])}")
            if row.get("realignment", {}).get("status") == "revised":
                review = True
                notes.append(f"{gene}   recheck suggests {' / '.join(row['realignment']['calls'])}")
        names = " / ".join(a.removeprefix(gene + "*") for a in calls)
        rows.append((gene, names or "-", status.replace("_", " "), "yes" if review else "-"))
        if joint and (confidence := row.get("confidence")):
            notes.append(f"{gene}   {confidence['correct']}/{confidence['total']} exact in calibration group")
        if reasons := row.get("review_reasons"):
            labels = {
                "competing_model_weight": "competing genotypes",
                "library_sensitive": "changes when a library is omitted",
                "no_independent_pair": "no library independently called this pair",
                "unconfirmed_partner": "second allele unconfirmed",
                "replicated_allele": "kept allele supported by multiple libraries",
                "independent_pair_agreement": "kept pair called by individual libraries",
                "replicated_normal_pair": "kept pair confirmed by normal DNA",
                "unranked_normal": "partial normal call confirmed by RNA",
                "rna_expression_suffix": "RNA alone suggested an expression suffix",
                "rna_unconfirmed_change": "no ranked RNA confirmation of the new pair",
                "partial_dna_only": "retained partial DNA evidence",
                "library_evidence_tie": "tied sequence evidence in normal DNA",
                "unexplained_fragments": "many fragments support neither allele",
                "shallow_ont_conflict": "shallow ONT conflicts with replicated DNA",
                "reference_sensitive": "sequence evidence alone poorly separates this pair",
                "prior_reversal": "reference credit changed the leader",
            }
            notes.append(f"{gene}   " + ", ".join(labels.get(reason, reason.replace("_", " ")) for reason in reasons))
    lines = _table(rows)
    if notes:
        from textwrap import wrap

        lines.append("")
        for note in notes:
            lines.extend(wrap(note, width=78, subsequent_indent="        "))
    lines.extend(["", "Provisional calls. One name does not establish homozygosity."])
    return lines


def summary(command: str, result: dict) -> str:
    if command == "rank-hla":
        assay = "scRNA" if result["assay"] == "scrna" else result["assay"].upper()
        lines = [
            f"HLA ranking   {assay}   {result['platform']} reads",
            "",
            *_hla_table(result, joint=False),
        ]
        if result["assay"] == "scrna":
            lines.insert(1, "One alignment per cell and UMI per locus. Requires CB and UB tags.")
    elif command == "patient":
        qc = "review required" if result["review_required"] else "passed"
        labels = {"match": "Matched", "conflict": "Conflicts", "review": "Review", "insufficient": "Insufficient"}
        counts = "   ".join(f"{labels.get(k, k)} {n}" for k, n in sorted(result["status_counts"].items()))
        lines = [
            f"Specimens   {len(result['specimens'])}   Libraries   {len(result['runs'])}",
            f"Identity   {qc}   {counts or 'no comparisons'}",
        ]
        if any(r.get("assay") == "scRNA" and not r.get("covered_sites") for r in result["runs"]):
            lines.append("No covered scRNA markers in at least one run. Check CB and UB tags and panel overlap.")
        if result["review_required"]:
            if any("dna_mixture_signal" in pair["flags"] for pair in result["pairs"]):
                lines.append("Possible DNA mixture. Review the per-pair mixture estimates.")
            else:
                lines.append("Check the pairwise evidence before combining runs.")
        if subset := result.get("verified_subset"):
            lines.append(f"Using {len(subset['included'])} verified libraries. Excluded {len(subset['excluded'])}.")
        if joint := result.get("joint_hla"):
            label = "shared" if joint.get("model") else "consensus"
            status = joint["status"].replace("_", " ")
            if not joint["loci"]:
                lines.append(f"Joint HLA   {status}")
            else:
                lines.extend(
                    [
                        "",
                        f"Joint HLA   {label}   Replicates excluded   {len(joint['excluded_replicates'])}",
                        "",
                        *_hla_table(joint, joint=True),
                    ]
                )
        if result.get("somatic"):
            lines.extend(_somatic_summary(result))
    else:
        purity = result["purity"]
        lines = [
            "Specimen   " + result["assessment"].replace("_", " "),
            f"Mutations   {result['n_mutations']}   Copy number segments   {result['n_segments']}",
            f"RNA genes   {result['rna_genes']}   HLA names   {result['n_hla_alleles']}",
            "Purity   " + ("unresolved" if purity is None else f"{purity:.1%}"),
            f"Results   {result['output_dir']}",
        ]
    return "\n".join(lines) + "\n"
