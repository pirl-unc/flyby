"""Lightweight Step 1 RNA deconvolution and immune-activity context.

Runs independently of somatic variant calling (can execute in parallel with Step 1
DNA screening). Delegates numeric purity & cancer-lineage deconvolution to
``trufflepig.tumor_purity`` and curated TME/APM marker sets to ``pirlygenes`` when
installed — intentionally omitting plotting, PDF rendering, and therapy recommendations.
"""

from __future__ import annotations

import csv
import importlib
import math
import statistics
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from .hla import count_allele_reads_from_bam
from .models import RnaContextResult

# Compact built-in fallback marker panels used only when pirlygenes is not installed.
FALLBACK_LINEAGE_PANELS: dict[str, tuple[str, ...]] = {
    "SKCM": ("MLANA", "PMEL", "TYR", "SOX10", "MITF", "DCT"),
    "LUAD": ("NKX2-1", "NAPSA", "SFTPB", "SFTPC", "SCGB1A1"),
    "LUSC": ("TP63", "KRT5", "KRT6A", "SOX2", "DSG3"),
    "COAD": ("CDX2", "GPA33", "KRT20", "LGALS4"),
    "BRCA": ("ESR1", "GATA3", "FOXA1", "PGR", "TRPS1"),
    "PRAD": ("KLK3", "KLK2", "AR", "NKX3-1", "FOLH1"),
    "LIHC": ("ALB", "APOB", "HP", "SERPINA1", "FGA"),
    "KIRC": ("CA9", "PAX8", "NDUFA4L2", "SLC6A3"),
    "PAAD": ("MUC1", "KRT19", "CEACAM5", "TFF1"),
    "GBM": ("GFAP", "OLIG2", "SOX2", "BCAN", "AQP4"),
}

FALLBACK_IMMUNE_MARKERS: tuple[str, ...] = ("PTPRC", "CD3D", "CD3E", "CD8A", "GZMA", "PRF1", "MS4A1", "CD68")
FALLBACK_STROMAL_MARKERS: tuple[str, ...] = ("COL1A1", "COL1A2", "FAP", "ACTA2", "PDGFRB")
FALLBACK_APM_MARKERS: tuple[str, ...] = ("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "PSMB8", "PSMB9", "NLRC5")


def load_expression_tpm(path: str | Path) -> dict[str, float]:
    """Load a gene expression TSV/CSV into ``GENE_SYMBOL -> TPM``."""
    p = Path(path)
    out: dict[str, float] = {}
    with p.open("r", encoding="utf-8", errors="replace") as fh:
        first = fh.readline()
        if not first:
            return out
        delim = "\t" if "\t" in first else ","
        header = [c.strip().lower() for c in next(csv.reader([first], delimiter=delim))]
        sym_idx = next((i for i, c in enumerate(header) if c in ("gene_symbol", "gene_name", "symbol", "gene")), 0)
        tpm_idx = next((i for i, c in enumerate(header) if c in ("tpm", "expression", "fpkm")), len(header) - 1)
        for row in csv.reader(fh, delimiter=delim):
            if len(row) <= max(sym_idx, tpm_idx):
                continue
            sym = row[sym_idx].strip().upper()
            if not sym:
                continue
            try:
                val = float(row[tpm_idx])
            except ValueError:
                continue
            if math.isfinite(val) and val >= 0.0:
                out[sym] = max(out.get(sym, 0.0), val)
    return out


def panel_log2_score(tpm: Mapping[str, float], genes: Sequence[str]) -> float | None:
    """Compute mean ``log2(TPM + 1)`` across genes present in ``tpm``."""
    vals = [math.log2(max(0.0, float(tpm[g])) + 1.0) for g in genes if g in tpm]
    if not vals:
        return None
    return round(statistics.fmean(vals), 4)


def run_trufflepig_purity_only(
    tpm: Mapping[str, float],
    *,
    cancer_type_hint: str | None = None,
) -> tuple[str | None, float | None, str]:
    """Call only ``trufflepig.tumor_purity.estimate_tumor_purity`` without plotting or reports."""
    if len(tpm) < 200:
        return None, None, "builtin"
    try:
        pd = importlib.import_module("pandas")
        tp_pur = importlib.import_module("trufflepig.tumor_purity")
    except Exception:
        return None, None, "builtin"

    try:
        df = pd.DataFrame({"gene_symbol": list(tpm.keys()), "TPM": [float(v) for v in tpm.values()]})
        res: Any = tp_pur.estimate_tumor_purity(df, cancer_type=cancer_type_hint, include_decomposition=True)
        inferred_ct: str | None = cancer_type_hint
        purity_est: float | None = None
        if isinstance(res, Mapping):
            raw_p = res.get("overall_estimate") or res.get("purity") or res.get("estimate")
            if raw_p is not None and math.isfinite(float(raw_p)):
                purity_est = round(min(1.0, max(0.01, float(raw_p))), 4)
            ct = res.get("cancer_type")
            if isinstance(ct, str) and ct.strip():
                inferred_ct = ct.strip().upper()
        elif hasattr(res, "overall_estimate"):
            raw_p = getattr(res, "overall_estimate", None)
            if raw_p is not None and math.isfinite(float(raw_p)):
                purity_est = round(min(1.0, max(0.01, float(raw_p))), 4)
        return inferred_ct, purity_est, "trufflepig_purity"
    except Exception:
        return None, None, "builtin"


def contextualize_rna(
    expression_tpm: Mapping[str, float] | str | Path,
    *,
    rna_bam: str | Path | None = None,
    allele_sequences: Mapping[str, str] | None = None,
    cancer_type_hint: str | None = None,
    genome_build: str = "GRCh38",
    backend: str = "auto",
) -> RnaContextResult:
    """Compute lightweight Step 1 RNA deconvolution, purity prior, TME/APM scores, and HLA RNA counts.

    Parameters
    ----------
    expression_tpm
        Gene-level ``symbol -> TPM`` mapping or path to a TSV/CSV expression table.
    rna_bam
        Optional aligned tumor RNA BAM for allele-specific HLA 21-mer read counting.
    allele_sequences
        Optional ``allele -> reference_sequence`` mapping for HLA RNA read counting.
    cancer_type_hint
        Optional TCGA cancer code hint (e.g., ``"SKCM"``, ``"LUAD"``).

    Returns
    -------
    RnaContextResult
        Lineage, RNA purity prior, TME/stromal/APM scores, and optional HLA RNA allele counts.
    """
    raw_map = load_expression_tpm(expression_tpm) if isinstance(expression_tpm, (str, Path)) else expression_tpm
    tpm = {k.upper(): float(v) for k, v in raw_map.items()}

    # Load curated TME and APM markers from pirlygenes when available.
    immune_markers: list[str] = list(FALLBACK_IMMUNE_MARKERS)
    stromal_markers: list[str] = list(FALLBACK_STROMAL_MARKERS)
    apm_markers: list[str] = list(FALLBACK_APM_MARKERS)
    source = "builtin"

    try:
        pg = importlib.import_module("pirlygenes")
        tme_df = pg.tme_markers_df()
        tme_imm = sorted(
            {
                str(s).upper()
                for s, ct in zip(tme_df["Symbol"], tme_df["Cell_Type"], strict=False)
                if "fibroblast" not in str(ct).lower() and "endothelial" not in str(ct).lower()
            }
        )
        tme_str = sorted(
            {
                str(s).upper()
                for s, ct in zip(tme_df["Symbol"], tme_df["Cell_Type"], strict=False)
                if "fibroblast" in str(ct).lower() or "endothelial" in str(ct).lower()
            }
        )
        if tme_imm:
            immune_markers = tme_imm
        if tme_str:
            stromal_markers = tme_str
        pg_apm = sorted(str(s).upper() for s in pg.gene_set_symbols("MHC1_presentation"))
        if pg_apm:
            apm_markers = pg_apm
        source = "pirlygenes"
    except Exception:
        pass

    immune_score = panel_log2_score(tpm, immune_markers)
    stromal_score = panel_log2_score(tpm, stromal_markers)
    apm_score = panel_log2_score(tpm, apm_markers)

    # Try trufflepig's numeric purity estimator first; fall back to marker-panel scoring.
    inferred_ct, purity_est, tp_source = run_trufflepig_purity_only(tpm, cancer_type_hint=cancer_type_hint)
    if tp_source == "trufflepig_purity":
        source = tp_source

    if inferred_ct is None:
        best_ct: str | None = None
        best_score = -1.0
        for code, panel in FALLBACK_LINEAGE_PANELS.items():
            sc = panel_log2_score(tpm, panel)
            if sc is not None and sc > best_score:
                best_score = sc
                best_ct = code
        if best_ct is not None and best_score >= 2.0:
            inferred_ct = best_ct

    is_cell_line: bool | None = None
    if immune_score is not None and stromal_score is not None:
        is_cell_line = bool(immune_score < 1.5 and stromal_score < 1.5)

    purity_conf = "low"
    if purity_est is not None:
        purity_conf = "medium"
    elif immune_score is not None and stromal_score is not None:
        # Lightweight TME-absence purity prior (strictly secondary to Step 2 DNA CN/VAF).
        tme_load = 0.5 * (immune_score + stromal_score)
        purity_est = round(min(0.98, max(0.15, 1.0 - 0.08 * tme_load)), 4)
        purity_conf = "medium" if is_cell_line else "low"

    hla_rna_counts: dict[str, int] = {}
    if rna_bam is not None and allele_sequences:
        hla_rna_counts, _ = count_allele_reads_from_bam(
            rna_bam,
            allele_sequences,
            genome_build=genome_build,
            backend=backend,
        )

    keep_genes = sorted(
        set(apm_markers) | {"B2M", "NLRC5", "CIITA", "CD274", "PDCD1LG2", "JAK1", "JAK2", "PTEN", "CDKN2A"}
    )
    retained_tpm = {g: round(tpm[g], 3) for g in keep_genes if g in tpm}

    return RnaContextResult(
        inferred_cancer_type=inferred_ct,
        rna_purity_estimate=purity_est,
        rna_purity_confidence=purity_conf,
        is_cell_line_like=is_cell_line,
        immune_infiltration_score=immune_score,
        stromal_score=stromal_score,
        apm_expression_score=apm_score,
        gene_tpm=retained_tpm,
        hla_rna_counts=hla_rna_counts,
        donor_concordance=None,
        source=source,
    )
