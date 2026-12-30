"""Broad WGS copy-number <-> structural variant reconciliation (LINX-style).

Pairs somatic SV breakends against genome-wide copy-number segments to compute
flanking ``delta_cn``, Junction Copy Number (``JCN``), SV cellular fraction,
unmated breakend arm-CN resolution, complex-event clustering (chromothripsis /
BFB candidates), and focal immune-escape or HLA-locus structural disruption.
"""

from __future__ import annotations

import gzip
import re
from collections import defaultdict
from collections.abc import Mapping, Sequence
from pathlib import Path

import mhcgnomes

from .cn import canonical_chrom, lookup_segment, resolve_tumor_sample_column
from .models import AnnotatedSv, CopyNumberResult, SvEvent


def is_mhc_gene_symbol(symbol: str) -> bool:
    """Return True when ``symbol`` parses as a known MHC gene via ``mhcgnomes``."""
    parsed = mhcgnomes.parse(symbol, raise_on_error=False)
    return isinstance(parsed, mhcgnomes.Gene)


_BND_MATE_RE = re.compile(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]")

# Canonical GRCh38 coordinates for MHC, APM, IFN-gamma, and tumor-intrinsic immune-exclusion loci.
GRCH38_IMMUNE_LOCI: dict[str, tuple[str, int, int]] = {
    "HLA-A": ("chr6", 29_941_260, 29_945_884),
    "HLA-B": ("chr6", 31_353_872, 31_357_187),
    "HLA-C": ("chr6", 31_268_749, 31_272_130),
    "HLA-DPA1": ("chr6", 33_064_569, 33_080_775),
    "HLA-DPB1": ("chr6", 33_075_990, 33_089_696),
    "HLA-DQA1": ("chr6", 32_637_406, 32_654_846),
    "HLA-DQB1": ("chr6", 32_659_467, 32_666_657),
    "HLA-DRA": ("chr6", 32_439_878, 32_445_046),
    "HLA-DRB1": ("chr6", 32_578_769, 32_589_848),
    "TAP1": ("chr6", 32_845_209, 32_853_976),
    "TAP2": ("chr6", 32_821_833, 32_838_770),
    "TAPBP": ("chr6", 33_299_695, 33_314_574),
    "PSMB8": ("chr6", 32_840_717, 32_844_136),
    "PSMB9": ("chr6", 32_854_194, 32_859_851),
    "PSMB10": ("chr16", 66_933_614, 66_936_410),
    "B2M": ("chr15", 44_711_477, 44_718_877),
    "NLRC5": ("chr16", 56_989_455, 57_083_531),
    "CIITA": ("chr16", 10_877_199, 10_924_976),
    "ERAP1": ("chr5", 96_760_810, 96_808_155),
    "ERAP2": ("chr5", 96_875_984, 96_919_703),
    "CALR": ("chr19", 12_938_578, 12_944_489),
    "JAK1": ("chr1", 64_833_223, 65_067_754),
    "JAK2": ("chr9", 4_985_033, 5_128_183),
    "IFNGR1": ("chr6", 137_197_484, 137_219_449),
    "IFNGR2": ("chr21", 33_403_464, 33_442_670),
    "STAT1": ("chr2", 190_968_989, 191_014_250),
    "IRF1": ("chr5", 132_481_609, 132_490_776),
    "FAS": ("chr10", 88_990_531, 89_017_059),
    "CASP8": ("chr2", 201_233_443, 201_287_711),
    "CD58": ("chr1", 116_513_918, 116_570_443),
    "CD274": ("chr9", 5_450_503, 5_470_567),
    "PDCD1LG2": ("chr9", 5_510_545, 5_571_254),
    "PTEN": ("chr10", 87_863_113, 87_971_930),
    "STK11": ("chr19", 1_205_778, 1_228_431),
    "KEAP1": ("chr19", 10_486_125, 10_503_556),
    "CDKN2A": ("chr9", 21_967_751, 21_995_324),
}

GRCH37_IMMUNE_LOCI: dict[str, tuple[str, int, int]] = {
    "HLA-A": ("chr6", 29_910_247, 29_913_661),
    "HLA-B": ("chr6", 31_321_649, 31_324_989),
    "HLA-C": ("chr6", 31_236_526, 31_239_913),
    "TAP1": ("chr6", 32_812_986, 32_821_755),
    "TAP2": ("chr6", 32_789_610, 32_806_547),
    "TAPBP": ("chr6", 33_267_472, 33_282_351),
    "B2M": ("chr15", 45_003_675, 45_011_075),
    "NLRC5": ("chr16", 57_023_368, 57_117_444),
    "CIITA": ("chr16", 10_971_055, 11_018_840),
    "JAK1": ("chr1", 65_298_906, 65_533_437),
    "JAK2": ("chr9", 4_985_033, 5_128_183),
    "CD274": ("chr9", 5_450_503, 5_470_567),
    "PDCD1LG2": ("chr9", 5_510_545, 5_571_254),
    "PTEN": ("chr10", 89_623_195, 89_728_532),
    "STK11": ("chr19", 1_205_798, 1_228_434),
    "KEAP1": ("chr19", 10_596_796, 10_614_417),
    "CDKN2A": ("chr9", 21_967_751, 21_994_490),
}


def parse_info_map(info_str: str) -> dict[str, str]:
    """Parse a VCF INFO column into a key-value dict."""
    out: dict[str, str] = {}
    if not info_str or info_str == ".":
        return out
    for token in info_str.split(";"):
        if "=" in token:
            k, v = token.split("=", 1)
            out[k] = v
        elif token:
            out[token] = "true"
    return out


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
    opener = gzip.open if path.suffix == ".gz" else open
    tumor_col = 0
    events: list[SvEvent] = []

    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                hdr = line.rstrip("\r\n").split("\t")
                if len(hdr) >= 10:
                    tumor_col = resolve_tumor_sample_column(
                        hdr[9:], tumor_sample=tumor_sample, normal_sample=normal_sample
                    )
                continue
            if line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            chrom1_raw, pos1_s, sv_id, _ref, alt, _qual, filt, info_s = cols[:8]
            if pass_only and filt not in ("PASS", "."):
                continue
            info = parse_info_map(info_s)
            chrom1 = canonical_chrom(chrom1_raw)
            pos1 = int(pos1_s)
            svtype = info.get("SVTYPE", "").upper()
            if not svtype:
                if alt.startswith("<") and alt.endswith(">"):
                    svtype = alt[1:-1].split(":", 1)[0].upper()
                elif "[" in alt or "]" in alt:
                    svtype = "BND"
                else:
                    svtype = "INS" if len(alt) > len(_ref) else "DEL"

            chrom2 = canonical_chrom(info["CHR2"]) if "CHR2" in info else chrom1
            pos2 = int(info["END"]) if "END" in info else pos1
            is_unmated = svtype == "SGL"

            mate_match = _BND_MATE_RE.search(alt)
            if mate_match:
                chrom2 = canonical_chrom(mate_match.group(1))
                pos2 = int(mate_match.group(2))
            elif svtype == "BND" and "CHR2" not in info and "END" not in info:
                is_unmated = True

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

            if len(cols) >= 10:
                fmt = cols[8].split(":")
                svals = cols[9 + tumor_col].split(":")
                fmap = dict(zip(fmt, svals, strict=False))
                if "HP" in fmap and fmap["HP"] not in ("", "."):
                    haplotype = fmap["HP"]
                if vaf is None and "VAF" in fmap and fmap["VAF"] not in ("", "."):
                    try:
                        vaf = float(fmap["VAF"].split(",")[0])
                    except ValueError:
                        pass
                for sup_key in ("DV", "SR", "PR", "AD"):
                    if sup_key in fmap and fmap[sup_key] not in ("", "."):
                        parts = fmap[sup_key].split(",")
                        try:
                            val = int(parts[-1])
                            support = max(support, val)
                        except ValueError:
                            pass
                if vaf is None and "DR" in fmap and "DV" in fmap:
                    try:
                        dr, dv = int(fmap["DR"]), int(fmap["DV"])
                        if dr + dv > 0:
                            vaf = dv / (dr + dv)
                            support = max(support, dv)
                    except ValueError:
                        pass

            if support < min_support:
                continue
            events.append(
                SvEvent(
                    sv_id=sv_id if sv_id != "." else f"{svtype}_{chrom1}_{pos1}",
                    chrom1=chrom1,
                    pos1=pos1,
                    chrom2=chrom2,
                    pos2=pos2,
                    svtype=svtype,
                    vaf=round(vaf, 4) if vaf is not None else None,
                    support_reads=support,
                    haplotype=haplotype,
                    is_unmated=is_unmated,
                )
            )
    return tuple(events)


def extract_sv_breakpoints(events: Sequence[SvEvent]) -> dict[str, list[int]]:
    """Collect per-chromosome SV breakpoint coordinates for CN segmentation hints."""
    out: dict[str, list[int]] = defaultdict(list)
    for ev in events:
        out[canonical_chrom(ev.chrom1)].append(ev.pos1)
        if not ev.is_unmated and (ev.chrom2 != ev.chrom1 or abs(ev.pos2 - ev.pos1) >= 1000):
            out[canonical_chrom(ev.chrom2)].append(ev.pos2)
    return {k: sorted(set(v)) for k, v in out.items()}


def annotate_svs(
    events: Sequence[SvEvent],
    cn_result: CopyNumberResult,
    *,
    genome_build: str = "GRCh38",
    gene_intervals: Mapping[str, tuple[str, int, int]] | None = None,
    flank_bp: int = 250_000,
    cluster_window_bp: int = 5_000_000,
    output_tsv: str | Path | None = None,
) -> tuple[AnnotatedSv, ...]:
    """Reconcile somatic SVs against broad WGS copy number and immune/HLA gene loci.

    Computes left/right flanking CN, ``delta_cn``, Junction Copy Number (``JCN``),
    SV CCF, CN-change consistency, complex-event clusters (chromothripsis / BFB
    candidates), and focal immune-escape/HLA gene disruptions.
    """
    loci = dict(GRCH38_IMMUNE_LOCI if genome_build.upper().startswith("GRCH38") else GRCH37_IMMUNE_LOCI)
    if gene_intervals:
        for gene, (c, s, e) in gene_intervals.items():
            loci[gene] = (canonical_chrom(c), int(s), int(e))

    # Group events per chromosome to identify high-density complex clusters.
    by_chrom: dict[str, list[int]] = defaultdict(list)
    for idx, ev in enumerate(events):
        by_chrom[canonical_chrom(ev.chrom1)].append(idx)

    cluster_labels: dict[int, tuple[str, str]] = {}
    cluster_num = 0
    for chrom, indices in by_chrom.items():
        sorted_idx = sorted(indices, key=lambda i: events[i].pos1)
        run: list[int] = []
        for i in sorted_idx:
            if not run or events[i].pos1 - events[run[-1]].pos1 <= cluster_window_bp:
                run.append(i)
            else:
                if len(run) >= 4:
                    cluster_num += 1
                    cid = f"CL_{chrom}_{cluster_num}"
                    for r_i in run:
                        cluster_labels[r_i] = (cid, "chromothripsis_candidate")
                run = [i]
        if len(run) >= 4:
            cluster_num += 1
            cid = f"CL_{chrom}_{cluster_num}"
            for r_i in run:
                cluster_labels[r_i] = (cid, "chromothripsis_candidate")

    purity = max(cn_result.purity, 1e-4)
    annotated: list[AnnotatedSv] = []

    for idx, ev in enumerate(events):
        c1 = canonical_chrom(ev.chrom1)
        left_seg = lookup_segment(cn_result.segments, c1, max(0, ev.pos1 - flank_bp), max(1, ev.pos1 - 1))
        right_seg = lookup_segment(cn_result.segments, c1, ev.pos1, ev.pos1 + flank_bp)

        left_cn = float(left_seg.cn_total) if left_seg is not None else None
        right_cn = float(right_seg.cn_total) if right_seg is not None else None
        delta_cn = round(right_cn - left_cn, 3) if (left_cn is not None and right_cn is not None) else None

        local_cn = (
            max(left_cn, right_cn)
            if (left_cn is not None and right_cn is not None)
            else (left_cn if left_cn is not None else (right_cn if right_cn is not None else cn_result.ploidy))
        )
        jcn: float | None = None
        sv_ccf: float | None = None
        if ev.vaf is not None:
            jcn_val = ev.vaf * (2.0 * (1.0 - purity) + purity * local_cn) / purity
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
            if same_chrom and ev.svtype in ("DEL", "DUP", "INV") and (span_hi - span_lo) <= 10_000_000:
                if gc == c1 and span_lo <= ge and span_hi >= gs:
                    hit_genes.append(gene)
            else:
                if (gc == c1 and gs <= ev.pos1 <= ge) or (gc == canonical_chrom(ev.chrom2) and gs <= ev.pos2 <= ge):
                    hit_genes.append(gene)

        hit_genes_sorted = tuple(sorted(set(hit_genes)))
        immune_impact: str | None = None
        if hit_genes_sorted:
            if any(is_mhc_gene_symbol(g) for g in hit_genes_sorted):
                immune_impact = f"hla_locus_disruption:{','.join(hit_genes_sorted)}"
            elif "CD274" in hit_genes_sorted or "PDCD1LG2" in hit_genes_sorted:
                immune_impact = f"checkpoint_sv:{','.join(hit_genes_sorted)}"
            else:
                immune_impact = f"immune_locus_{ev.svtype.lower()}:{','.join(hit_genes_sorted)}"

        annotated.append(
            AnnotatedSv(
                event=ev,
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
        "left_cn\tright_cn\tdelta_cn\tjcn\tsv_ccf\tevent_class\tcluster_id\taffected_genes\timmune_impact"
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
        )
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out
