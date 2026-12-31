"""Broad WGS copy-number <-> structural variant reconciliation (LINX-style).

Pairs somatic SV breakends against genome-wide copy-number segments to compute
flanking ``delta_cn``, Junction Copy Number (``JCN``), SV cellular fraction,
unmated breakend arm-CN resolution, complex-event clustering (chromothripsis /
BFB candidates), and focal immune-escape or HLA-locus structural disruption.
"""

from __future__ import annotations

import re
from collections import defaultdict
from collections.abc import Mapping, Sequence
from pathlib import Path

import mhcgnomes

from .cn import canonical_chrom, lookup_segment, normal_cn_for_interval, resolve_tumor_sample_column
from .common import MAX_NORMAL_VAF, open_text, parse_info_map
from .loci import GRCH37_IMMUNE_LOCI, GRCH38_IMMUNE_LOCI, gene_loci
from .models import AnnotatedSv, CopyNumberResult, SvEvent


def is_mhc_gene_symbol(symbol: str) -> bool:
    """Return True when ``symbol`` parses as a known MHC gene via ``mhcgnomes``."""
    parsed = mhcgnomes.parse(symbol, raise_on_error=False)
    return isinstance(parsed, mhcgnomes.Gene)


def _is_hla_locus(symbol: str) -> bool:
    # APM genes like B2M parse as MHC genes but are not human HLA loci.
    if symbol in GRCH38_IMMUNE_LOCI or symbol in GRCH37_IMMUNE_LOCI:
        return symbol.startswith("HLA-")
    return is_mhc_gene_symbol(symbol)


_BND_MATE_RE = re.compile(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]")


def _sv_counts(fields: Mapping[str, str]) -> tuple[int | None, float | None]:
    """Sum pair and split support for Manta, fall back to AD or DR/DV."""
    if fields.get("AD", "").isdigit() and fields.get("DP", "").isdigit():
        alt, depth = int(fields["AD"]), int(fields["DP"])
        if depth > 0 and alt <= depth:
            return alt, alt / depth
    pairs = []
    for name in ("PR", "SR", "AD"):
        values = fields.get(name, "").split(",")
        if name == "AD" and not pairs and len(values) > 2 and all(x.isdigit() for x in values):
            total = sum(map(int, values))
            return (int(values[1]), int(values[1]) / total) if total else (None, None)
        if len(values) == 2 and all(x.isdigit() for x in values):
            if name == "AD" and pairs:
                break
            pairs.append((int(values[0]), int(values[1])))
    if not pairs and all(fields.get(key, "").isdigit() for key in ("DR", "DV")):
        pairs = [(int(fields["DR"]), int(fields["DV"]))]
    if pairs:
        alt = sum(a for _, a in pairs)
        total = sum(r + a for r, a in pairs)
        return (alt, alt / total) if total else (None, None)
    support = next((int(fields[k]) for k in ("DV", "SR", "PR") if fields.get(k, "").isdigit()), None)
    return support, None


def parse_sv_vcf(
    vcf_path: str | Path,
    *,
    min_support: int = 2,
    pass_only: bool = True,
    tumor_sample: str | None = None,
    normal_sample: str | None = None,
) -> tuple[SvEvent, ...]:
    """Parse somatic structural variants from Severus, Manta, Delly, Sniffles2, or minisv VCFs."""
    path = Path(vcf_path)
    normal_col = None
    hdr: list[str] = []
    tumor_col = 0
    events: list[SvEvent] = []
    unnamed: dict[str, int] = defaultdict(int)

    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                hdr = line.rstrip("\r\n").split("\t")
                if len(hdr) >= 10:
                    names = hdr[9:]
                    if len(set(names)) != len(names):
                        raise ValueError("Duplicate sample names in SV VCF header")
                    tumor_col = resolve_tumor_sample_column(
                        names, tumor_sample=tumor_sample, normal_sample=normal_sample
                    )
                    if normal_sample:
                        normal_col = names.index(normal_sample)
                        if normal_col == tumor_col:
                            raise ValueError("Tumor and normal samples must differ")
                    else:
                        controls = [
                            i
                            for i, name in enumerate(names)
                            if i != tumor_col and any(k in name.lower() for k in ("normal", "blood", "germline"))
                        ]
                        if len(controls) > 1:
                            raise ValueError("Ambiguous SV VCF controls. Specify normal_sample or --normal-sample.")
                        normal_col = controls[0] if controls else None
                elif tumor_sample or normal_sample:
                    raise ValueError("No samples in SV VCF")
                continue
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\r\n").split("\t")
            if not hdr or len(cols) < 8 or len(cols) != len(hdr):
                raise ValueError(f"Expected SV VCF records matching the #CHROM header in {path}")
            chrom1_raw, pos1_s, sv_id, _ref, alt, _qual, filt, info_s = cols[:8]
            if pass_only and filt not in ("PASS", "."):
                continue
            info = parse_info_map(info_s)
            chrom1 = canonical_chrom(chrom1_raw)
            pos1 = int(pos1_s)
            svtype = info.get("SVTYPE", "").upper()
            if svtype == ".":
                svtype = ""
            # Mixed call sets may include SNVs, non-variant blocks and spanning
            # deletion placeholders. None describes a new structural junction.
            if alt.upper() in {".", "*", "<NON_REF>", "<*>", _ref.upper()} and not svtype:
                continue
            if "," in alt:
                if not svtype and all(
                    a in {"*", "<NON_REF>", "<*>"} or (a.isalpha() and len(a) == len(_ref)) for a in alt.split(",")
                ):
                    continue
                raise ValueError(f"Split multiallelic SVs before profiling ({chrom1}:{pos1})")
            if not svtype:
                if alt.startswith("<") and alt.endswith(">"):
                    svtype = alt[1:-1].split(":", 1)[0].upper()
                elif "[" in alt or "]" in alt:
                    svtype = "BND"
                elif alt.startswith(".") or alt.endswith("."):
                    svtype = "SGL"
                elif alt.isalpha() and len(alt) != len(_ref):
                    svtype = "INS" if len(alt) > len(_ref) else "DEL"
                else:
                    continue

            chrom2 = canonical_chrom(info["CHR2"]) if "CHR2" in info else chrom1
            pos2 = int(info["END"]) if "END" in info else pos1
            if "END" not in info and svtype == "DEL" and alt.isalpha():
                pos2 += len(_ref) - len(alt)
            is_unmated = svtype == "SGL"

            mate_match = _BND_MATE_RE.search(alt)
            if mate_match:
                chrom2 = canonical_chrom(mate_match.group(1))
                pos2 = int(mate_match.group(2))
            elif svtype == "BND" and "CHR2" not in info and "END" not in info:
                is_unmated = True

            if min(pos1, pos2) < 1:
                raise ValueError(f"Expected positive SV positions for {sv_id}")

            support = 0
            vaf: float | None = None
            haplotype: str | None = info.get("HP") or info.get("PHASE")
            if "SUPPORT" in info:
                try:
                    support = int(info["SUPPORT"])
                except ValueError:
                    support = 0
            if "VAF" in info:
                try:
                    vaf = float(info["VAF"].split(",")[0])
                except ValueError:
                    vaf = None

            fmap: dict[str, str] = {}
            if len(cols) >= 10:
                fmt = cols[8].split(":")
                svals = cols[9 + tumor_col].split(":")
                fmap = dict(zip(fmt, svals, strict=False))
                if "HP" in fmap and fmap["HP"] not in ("", "."):
                    haplotype = fmap["HP"]
                measured, frac = _sv_counts(fmap)
                if measured is not None:
                    support = measured
                elif fmap.get("DP") == "0" or fmap.get("AD") == "0,0":
                    support = 0
                elif len(hdr) > 10 and fmap.get("GT") in {"0/0", "0|0", "0", "./.", ".|.", "."}:
                    # Site-wide SUPPORT can come entirely from another sample.
                    support = 0
                # FORMAT is specimen-specific. INFO may describe a pooled cohort.
                if fmap.get("VAF") not in (None, "", "."):
                    vaf = float(fmap["VAF"].split(",")[0])
                elif frac is not None:
                    vaf = frac
                elif len(hdr) > 10:
                    vaf = None
            normal_alt = normal_vaf = None
            if len(cols) >= 10 and {"NAD", "NDP"} <= fmap.keys():
                normal_alt, normal_vaf = _sv_counts({"AD": fmap["NAD"], "DP": fmap["NDP"]})
            if normal_col is not None and len(cols) > 9 + normal_col:
                control = dict(zip(cols[8].split(":"), cols[9 + normal_col].split(":"), strict=False))
                normal_alt, normal_vaf = _sv_counts(control)
                if normal_vaf is None and control.get("VAF") not in (None, "", "."):
                    normal_vaf = float(control["VAF"].split(",")[0])
            if vaf is not None and not 0 <= vaf <= 1:
                raise ValueError(f"Invalid SV VAF for {sv_id}")
            if normal_vaf is not None and not 0 <= normal_vaf <= 1:
                raise ValueError(f"Invalid normal SV VAF for {sv_id}")
            if support < min_support:
                continue
            if sv_id == ".":
                stem = f"{svtype}_{chrom1}_{pos1}_{chrom2}_{pos2}"
                unnamed[stem] += 1
                sv_id = stem if unnamed[stem] == 1 else f"{stem}_{unnamed[stem]}"
            events.append(
                SvEvent(
                    sv_id=sv_id,
                    chrom1=chrom1,
                    pos1=pos1,
                    chrom2=chrom2,
                    pos2=pos2,
                    svtype=svtype,
                    vaf=round(vaf, 4) if vaf is not None else None,
                    support_reads=support,
                    haplotype=haplotype,
                    is_unmated=is_unmated,
                    normal_support=normal_alt,
                    normal_vaf=normal_vaf,
                    mate_id=info.get("MATEID") if svtype == "BND" else None,
                )
            )
    if not hdr:
        raise ValueError(f"Missing #CHROM header in {path}")
    return tuple(events)


def extract_sv_breakpoints(events: Sequence[SvEvent]) -> dict[str, list[int]]:
    """Collect per-chromosome SV breakpoint coordinates for CN segmentation hints."""
    out: dict[str, list[int]] = defaultdict(list)
    for ev in events:
        if (ev.normal_vaf or 0) >= MAX_NORMAL_VAF:
            continue
        out[canonical_chrom(ev.chrom1)].append(ev.pos1)
        if not ev.is_unmated and (ev.chrom2 != ev.chrom1 or abs(ev.pos2 - ev.pos1) >= 1000):
            out[canonical_chrom(ev.chrom2)].append(ev.pos2)
    return {k: sorted(set(v)) for k, v in out.items()}


def annotate_svs(
    events: Sequence[SvEvent],
    cn_result: CopyNumberResult | None = None,
    *,
    genome_build: str = "GRCh38",
    gene_intervals: Mapping[str, tuple[str, int, int]] | None = None,
    purity: float | None = None,
    flank_bp: int = 250_000,
    cluster_window_bp: int = 5_000_000,
    output_tsv: str | Path | None = None,
) -> tuple[AnnotatedSv, ...]:
    """Reconcile somatic SVs against broad WGS copy number and immune/HLA gene loci.

    Computes left/right flanking CN, ``delta_cn``, Junction Copy Number (``JCN``),
    SV CCF, CN-change consistency, complex-event clusters (chromothripsis / BFB
    candidates), and focal immune-escape/HLA gene disruptions.
    """
    loci = gene_loci(genome_build, gene_intervals)
    if purity is not None and not 0 < purity <= 1:
        raise ValueError("Expected purity in (0, 1]")

    segments = cn_result.segments if cn_result else ()
    # Cluster either breakend. An event contributes only one vote to a
    # local group even when both ends lie within the same window.
    by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for idx, ev in enumerate(events):
        if (ev.normal_vaf or 0) >= MAX_NORMAL_VAF:
            continue
        by_chrom[canonical_chrom(ev.chrom1)].append((ev.pos1, idx))
        if not ev.is_unmated:
            by_chrom[canonical_chrom(ev.chrom2)].append((ev.pos2, idx))

    # Retain each breakend for annotation, but a reciprocal VCF mate pair
    # represents one junction. Never collapse unlinked events by proximity.
    by_id = {ev.sv_id: i for i, ev in enumerate(events) if ev.svtype == "BND" and ev.mate_id}
    junctions = list(range(len(events)))
    for i, ev in enumerate(events):
        if ev.svtype != "BND" or not ev.mate_id:
            continue
        mate = by_id.get(ev.mate_id)
        if mate is not None and events[mate].mate_id == ev.sv_id:
            junctions[i] = min(i, mate)

    cluster_labels: dict[int, tuple[str, str]] = {}
    strength: dict[int, tuple[bool, int]] = {}
    for chrom, ends in sorted(by_chrom.items()):
        groups: list[list[tuple[int, int]]] = []
        for pos, idx in sorted(ends):
            if not groups or pos - groups[-1][0][0] > cluster_window_bp:
                groups.append([])
            groups[-1].append((pos, idx))
        for number, group in enumerate(groups, 1):
            members = {i for _, i in group}
            n_junctions = len({junctions[i] for i in members})
            if n_junctions < 4:
                continue
            lo, hi = group[0][0], group[-1][0]
            states = {
                seg.cn_total
                for seg in segments
                if canonical_chrom(seg.chrom) == chrom and seg.start < hi and seg.end >= lo
            }
            # Inversions or opposing DEL/DUP orientations plus a local
            # copy-number change are required for this exploratory flag.
            kinds = {events[i].svtype for i in members}
            complex_cn = ("INV" in kinds or {"DEL", "DUP"} <= kinds) and len(states) > 1
            label = "chromothripsis_candidate" if complex_cn else "clustered_breakpoints"
            rank = (complex_cn, n_junctions)
            for i in members:
                if i not in strength or rank > strength[i]:
                    strength[i] = rank
                    cluster_labels[i] = (f"CL_{chrom}_{number}", label)

    if purity is None:
        purity = cn_result.purity if cn_result and cn_result.purity_identifiable else None
    annotated: list[AnnotatedSv] = []

    for idx, ev in enumerate(events):
        c1 = canonical_chrom(ev.chrom1)
        left_seg = lookup_segment(segments, c1, max(0, ev.pos1 - flank_bp), max(1, ev.pos1 - 1))
        right_seg = lookup_segment(segments, c1, ev.pos1, ev.pos1 + flank_bp)

        left_cn = float(left_seg.cn_total) if left_seg is not None else None
        right_cn = float(right_seg.cn_total) if right_seg is not None else None
        delta_cn = round(right_cn - left_cn, 3) if (left_cn is not None and right_cn is not None) else None

        local_cn = (
            max(left_cn, right_cn)
            if (left_cn is not None and right_cn is not None)
            else (left_cn if left_cn is not None else (right_cn if right_cn is not None else None))
        )
        jcn: float | None = None
        sv_ccf: float | None = None
        # A shared event VAF is a pooled observation across both breakends.
        sex = cn_result.inferred_sex if cn_result else "unknown"
        n1 = normal_cn_for_interval(c1, ev.pos1 - 1, ev.pos1, sex, genome_build)
        denominators = []
        mate_cn = None
        if purity is not None and local_cn is not None:
            denominators.append((1 - purity) * n1 + purity * local_cn)
        if not ev.is_unmated and (ev.chrom2, ev.pos2) != (ev.chrom1, ev.pos1):
            mate = [
                lookup_segment(segments, ev.chrom2, max(0, ev.pos2 - flank_bp), ev.pos2),
                lookup_segment(segments, ev.chrom2, ev.pos2, ev.pos2 + flank_bp),
            ]
            mate_cn = max((seg.cn_total for seg in mate if seg is not None), default=None)
            if mate_cn is not None and purity is not None:
                n2 = normal_cn_for_interval(ev.chrom2, ev.pos2 - 1, ev.pos2, sex, genome_build)
                denominators.append((1 - purity) * n2 + purity * mate_cn)
        if ev.vaf is not None and purity and denominators and (ev.normal_vaf or 0) < MAX_NORMAL_VAF:
            jcn_val = ev.vaf * sum(denominators) / len(denominators) / purity
            jcn = round(max(0.0, jcn_val), 3)
            denom = max(1.0, abs(delta_cn)) if (delta_cn is not None and abs(delta_cn) >= 0.5) else 1.0
            sv_ccf = round(min(1.0, max(0.0, jcn / denom)), 4)

        cn_consistent: bool | None = None
        if delta_cn is not None:
            if ev.svtype == "DEL":
                # Focal deletions smaller than segment resolution show delta_cn == 0 (expected);
                # large deletions drop CN across breakend 1.
                is_focal = ev.chrom1 == ev.chrom2 and abs(ev.pos2 - ev.pos1) < flank_bp
                cn_consistent = True if is_focal else (delta_cn <= -0.5)
            elif ev.svtype == "DUP":
                is_focal = ev.chrom1 == ev.chrom2 and abs(ev.pos2 - ev.pos1) < flank_bp
                cn_consistent = True if is_focal else (delta_cn >= 0.5)
            elif ev.svtype in ("BND", "SGL", "TRA"):
                cn_consistent = abs(delta_cn) >= 0.5 or not ev.is_unmated
            elif ev.svtype == "INV":
                cn_consistent = True

        cluster_id: str | None = None
        event_class = "simple"
        if idx in cluster_labels:
            cluster_id, event_class = cluster_labels[idx]
        elif ev.is_unmated:
            event_class = (
                "unmated_breakend_cn_step" if (delta_cn is not None and abs(delta_cn) >= 0.5) else "unmated_breakend"
            )
        elif ev.svtype == "INV" and delta_cn is not None and abs(delta_cn) >= 2.0:
            event_class = "bfb_candidate"
        elif ev.svtype in ("BND", "TRA") and ev.chrom1 != ev.chrom2:
            event_class = "interchromosomal_translocation"

        # Check gene / HLA / immune-escape overlap (both interval span for intrachromosomal SVs and breakends).
        hit_genes: list[str] = []
        same_chrom = canonical_chrom(ev.chrom1) == canonical_chrom(ev.chrom2)
        span_lo = min(ev.pos1, ev.pos2) if same_chrom else ev.pos1
        span_hi = max(ev.pos1, ev.pos2) if same_chrom else ev.pos1 + 1

        for gene, (gc, gs, ge) in loci.items():
            if same_chrom and ev.svtype in ("DEL", "DUP", "INV"):
                if gc == c1 and span_lo <= ge and span_hi >= gs:
                    hit_genes.append(gene)
            else:
                if (gc == c1 and gs <= ev.pos1 <= ge) or (gc == canonical_chrom(ev.chrom2) and gs <= ev.pos2 <= ge):
                    hit_genes.append(gene)

        hit_genes_sorted = tuple(sorted(set(hit_genes)))
        immune_impact: str | None = None
        if hit_genes_sorted:
            if any(_is_hla_locus(g) for g in hit_genes_sorted):
                immune_impact = f"hla_locus_disruption:{','.join(hit_genes_sorted)}"
            elif "CD274" in hit_genes_sorted or "PDCD1LG2" in hit_genes_sorted:
                immune_impact = f"checkpoint_sv:{','.join(hit_genes_sorted)}"
            else:
                immune_impact = f"immune_locus_{ev.svtype.lower()}:{','.join(hit_genes_sorted)}"

        annotated.append(
            AnnotatedSv(
                event=ev,
                mate_cn=mate_cn,
                left_cn=left_cn,
                right_cn=right_cn,
                delta_cn=delta_cn,
                junction_copy_number=jcn,
                sv_ccf=sv_ccf,
                cn_consistent=cn_consistent,
                event_class=event_class,
                cluster_id=cluster_id,
                affected_genes=hit_genes_sorted,
                immune_impact=immune_impact,
            )
        )

    out_tuple = tuple(annotated)
    if output_tsv is not None:
        write_sv_annotations_tsv(out_tuple, output_tsv)
    return out_tuple


def write_sv_annotations_tsv(annotated: Sequence[AnnotatedSv], path: str | Path) -> Path:
    """Write WGS CN-reconciled structural variants to TSV."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "sv_id\tchrom1\tpos1\tchrom2\tpos2\tsvtype\tvaf\tsupport_reads\t"
        "left_cn\tright_cn\tdelta_cn\tjcn\tsv_ccf\tevent_class\tcluster_id\taffected_genes\timmune_impact\tcn_consistent\thaplotype\tis_unmated\tnormal_support\tnormal_vaf\tmate_cn"
    ]
    for a in annotated:
        ev = a.event
        lines.append(
            f"{ev.sv_id}\t{ev.chrom1}\t{ev.pos1}\t{ev.chrom2}\t{ev.pos2}\t{ev.svtype}\t"
            f"{'' if ev.vaf is None else f'{ev.vaf:.4f}'}\t{ev.support_reads}\t"
            f"{'' if a.left_cn is None else f'{a.left_cn:.2f}'}\t"
            f"{'' if a.right_cn is None else f'{a.right_cn:.2f}'}\t"
            f"{'' if a.delta_cn is None else f'{a.delta_cn:.2f}'}\t"
            f"{'' if a.junction_copy_number is None else f'{a.junction_copy_number:.3f}'}\t"
            f"{'' if a.sv_ccf is None else f'{a.sv_ccf:.4f}'}\t"
            f"{a.event_class}\t{a.cluster_id or ''}\t{','.join(a.affected_genes)}\t{a.immune_impact or ''}"
            + "".join(
                "\t" + ("" if value is None else str(value))
                for value in (a.cn_consistent, ev.haplotype, ev.is_unmated, ev.normal_support, ev.normal_vaf, a.mate_cn)
            )
        )
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out
