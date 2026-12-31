"""Bulk RNA marker panels, cohort similarities and background expression.

Default analysis is offline. Only explicit Trufflepig mode imports its reference model.
"""

from __future__ import annotations

import csv
import importlib
import math
import re
import statistics
from collections.abc import Mapping, Sequence
from dataclasses import replace
from functools import lru_cache
from pathlib import Path
from typing import Any

from .common import open_text, validate_build
from .hla import count_allele_reads_from_bam, curated_immune_escape_genes
from .models import ImmuneGeneDisruption, Purity, RnaContextResult
from .references import _families, background_fractions, cell_line_matches, compare_cohorts, rna_content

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


_ENSEMBL = re.compile(r"ENSG[0-9]+(?:\.[0-9]+)?")
_SYMBOL_COLUMNS = ("gene_symbol", "gene_name", "symbol", "gene")
_ID_COLUMNS = ("gene_id", "ensembl_gene_id", "ensembl_id")


@lru_cache(maxsize=1)
def _gene_symbols() -> dict[str, str]:
    """Use Pirlygenes' offline index without loading a whole expression cohort."""
    try:
        pg = importlib.import_module("pirlygenes.load_dataset")
        frame = pg.get_data("ensembl-gene-index").dropna(subset=["ensembl_gene_id", "symbol"])
    except (ImportError, KeyError, ValueError, OSError):
        # Mixed tables still have useful explicit symbols in a base installation.
        return {}
    return dict(zip(frame["ensembl_gene_id"], frame["symbol"].str.upper(), strict=True))


def validated_tpm(values: Mapping[str, float]) -> dict[str, float]:
    """Resolve gene IDs and use the same duplicate and validity rules for tables and mappings."""
    tpm: dict[str, float] = {}
    for key, value in values.items():
        name = key.strip().upper()
        if not name:
            raise ValueError("Expected a gene symbol or Ensembl gene ID")
        if _ENSEMBL.fullmatch(name):
            name = name.partition(".")[0]
            name = _gene_symbols().get(name, name)
        v = float(value)
        if not math.isfinite(v) or v < 0:
            raise ValueError(f"Invalid TPM for {name}. Expected a finite nonnegative number.")
        tpm[name] = max(tpm.get(name, 0.0), v)
    if not tpm:
        raise ValueError("No gene-level TPM measurements found")
    if all(_ENSEMBL.fullmatch(g) for g in tpm):
        if not _gene_symbols():
            raise ValueError("Install 'flyby[rna]' to resolve Ensembl IDs or supply a gene_symbol column.")
        raise ValueError("No Ensembl IDs matched the human gene index. Supply gene symbols.")
    return tpm


def load_expression_tpm(path: str | Path) -> dict[str, float]:
    """Load gene-level TPM, preferring an explicit symbol over an Ensembl ID."""
    out: dict[str, float] = {}
    with open_text(path) as fh:
        first = next((line for line in fh if line.strip()), "")
        if not first:
            raise ValueError("Empty expression table")
        delim = "\t" if "\t" in first else ","
        header = [c.strip().lower() for c in next(csv.reader([first.lstrip("\ufeff")], delimiter=delim))]
        keys = [header.index(c) for c in (*_SYMBOL_COLUMNS, *_ID_COLUMNS) if c in header]
        # Kallisto gene_abundance.tsv uses this specific layout. Never substitute raw counts.
        if "tpm" in header:
            column = "tpm"
        elif {"abundance", "counts", "length"}.issubset(header):
            column = "abundance"
        else:
            raise ValueError("Expected gene-level TPM or Kallisto gene abundance with counts and length")
        if not keys:
            raise ValueError("Expected a gene_symbol or Ensembl gene_id column alongside TPM")
        if header.count(column) != 1:
            raise ValueError("Expected a single TPM column for one specimen")
        tpm_idx = header.index(column)
        sample_idx = next((i for i, name in enumerate(header) if name in {"sample", "sample_id"}), None)
        sample = None
        for n, row in enumerate(csv.reader(fh, delimiter=delim), 2):
            if not any(v.strip() for v in row):
                continue
            if len(row) <= max(tpm_idx, *keys, sample_idx or 0):
                raise ValueError(f"Incomplete expression row {n}")
            if sample_idx is not None:
                if sample is not None and sample != row[sample_idx].strip():
                    raise ValueError("Multiple samples in expression table. Provide one specimen at a time.")
                sample = row[sample_idx].strip()
            names = [row[i].strip().upper() for i in keys if row[i].strip() not in ("", ".", "-")]
            if not names:
                continue
            name = names[0]
            if name.startswith("ENST") and name[4:].partition(".")[0].isdigit():
                raise ValueError("Aggregate transcript expression to gene-level TPM before running Flyby")
            try:
                val = float(row[tpm_idx])
            except ValueError as exc:
                raise ValueError(f"Invalid TPM for {name} at row {n}") from exc
            if not math.isfinite(val) or val < 0:
                raise ValueError(f"Invalid TPM for {name} at row {n}")
            out[name] = max(out.get(name, 0.0), val)
    return validated_tpm(out)


def panel_log2_score(tpm: Mapping[str, float], genes: Sequence[str]) -> float | None:
    """Compute mean ``log2(TPM + 1)`` across genes present in ``tpm``."""
    vals = [math.log2(max(0.0, float(tpm[g])) + 1.0) for g in genes if g in tpm]
    if not vals:
        return None
    return round(statistics.fmean(vals), 4)


def _trufflepig(tpm: Mapping[str, float], cancer_type: str | None, min_genes: int = 200) -> dict[str, Any]:
    """Use Trufflepig's symbol-space decomposition and reference-calibrated purity independently."""
    decomp = importlib.import_module("trufflepig.expression_decomposition")
    common = importlib.import_module("trufflepig.common")
    by_symbol = {}
    for gid, symbol in common.ensembl_id_to_symbol_map().items():
        by_symbol.setdefault(symbol.upper(), (gid, symbol))
    rows = [(*by_symbol[g], v) for g, v in tpm.items() if g in by_symbol]
    if len(rows) < min_genes:
        return {"warnings": ("Too few genes matched Trufflepig's reference to estimate RNA content.",)}
    pd = importlib.import_module("pandas")
    tp = importlib.import_module("trufflepig.tumor_purity")
    clean = importlib.import_module("trufflepig.clean_tpm")
    df = pd.DataFrame(rows, columns=["gene_id", "gene_name", "TPM"])
    df = clean.normalize_to_reference_space(df, value_cols=["TPM"], label_col="gene_name", id_col="gene_id")
    normalized = common.build_sample_tpm_by_symbol(df)
    result = decomp.decompose_expression(normalized, cancer=cancer_type)
    model = result["purity"]
    fractions = {str(k): float(v) for k, v in model.get("subtracted_fractions", {}).items() if v is not None}
    residual = model.get("residual_fraction")
    if any(not 0 <= v <= 1 for v in fractions.values()) or (residual is not None and not 0 <= residual <= 1):
        raise ValueError("Invalid reference decomposition fractions")
    out: dict[str, Any] = {
        "background_fractions": fractions,
        "residual_fraction": float(residual) if residual is not None else None,
        "warnings": tuple(model.get("consistency_flags", ())),
    }
    try:
        res = tp.estimate_tumor_purity(df, cancer_type=cancer_type, include_decomposition=False)
    except (ValueError, KeyError, IndexError, RuntimeError) as exc:
        out["warnings"] += (f"RNA purity unavailable ({exc})",)
        return out
    if res.get("overall_estimate") is not None and 0 < float(res["overall_estimate"]) <= 1:
        out["estimate"] = float(res["overall_estimate"])
        out["type"] = res.get("cancer_type")
        if res.get("overall_lower") is not None and res.get("overall_upper") is not None:
            lo, hi = float(res["overall_lower"]), float(res["overall_upper"])
            if 0 <= lo <= out["estimate"] <= hi <= 1:
                out["purity_range"] = (lo, hi)
        if residual is not None and abs(residual - out["estimate"]) > 0.25:
            out["warnings"] += (
                "RNA content and the unsubtracted RNA fraction differ by over 25 percentage points. "
                "Check the lineage assumption and background model.",
            )
    return out


def marker_panels() -> dict[str, list[str]]:
    """Get the same markers for bulk RNA and cluster comparisons."""
    try:
        pg = importlib.import_module("pirlygenes.load_dataset")
        frame = pg.get_data("tme-markers")
    except (ImportError, OSError, KeyError):
        return {"immune": list(FALLBACK_IMMUNE_MARKERS), "fibroblast": list(FALLBACK_STROMAL_MARKERS)}
    return {str(cell): sorted(set(rows["Symbol"].str.upper())) for cell, rows in frame.groupby("Cell_Type")}


# Marker names describe the observed biology. Keep project codes only as legacy hints.
_BUILTIN_LABELS = {
    "SKCM": "MELANOCYTIC",
    "LUAD": "PULMONARY",
    "LUSC": "SQUAMOUS_PROGRAM",
    "COAD": "INTESTINAL",
    "BRCA": "MAMMARY",
    "PRAD": "PROSTATE",
    "LIHC": "HEPATIC",
    "KIRC": "RENAL",
    "PAAD": "DUCTAL",
    "GBM": "NEURAL_GLIAL",
}


def _legacy_marker_hint(source: str, lead: str, families: list[str]) -> str | None:
    """Restrict project codes to a single compatible marker panel, never a shared program."""
    if len(families) != 1:
        return None
    family = families[0]
    if source == "builtin":
        return next((code for code, label in _BUILTIN_LABELS.items() if label == lead and code != "LUSC"), None)
    if family == lead == "MELANOCYTIC":
        return "SKCM"
    if lead == "EPITHELIAL":
        code = {"PROSTATE": "PRAD", "CRC": "COAD"}.get(family, family)
        if code in FALLBACK_LINEAGE_PANELS and code != "LUSC":
            return code
    return None


@lru_cache(maxsize=1)
def _lineage_panels():
    """Load small marker sets only. Keep shared programs separate from organ-specific markers."""
    try:
        pg = importlib.import_module("pirlygenes.load_dataset")
        compartments = pg.get_data("cancer-compartment-panels")
        programs = pg.get_data("cancer-supertype-panels")
        families = pg.get_data("cancer-family-panels")
    except (ImportError, KeyError, OSError):
        return "builtin", [
            ("family", _BUILTIN_LABELS[code], genes, (), ()) for code, genes in FALLBACK_LINEAGE_PANELS.items()
        ]
    panels = []
    for kind, frame, label in (
        ("compartment", compartments, "Compartment"),
        ("program", programs, "Supertype"),
    ):
        for name, group in frame.groupby(label):
            panels.append((kind, str(name), tuple(group["Symbol"].str.upper()), (), ()))
    for name, rows in families.groupby("Family"):
        symbols = rows["Symbol"].str.upper()
        roles = rows["role"]
        panels.append(
            (
                "family",
                str(name),
                tuple(symbols[roles != "negative"]),
                tuple(symbols[roles == "anchor"]),
                tuple(symbols[roles == "negative"]),
            )
        )
    return "pirlygenes", panels


def _lineage(tpm: Mapping[str, float]) -> dict[str, Any]:
    source, panels = _lineage_panels()
    # Avoid interpreting a flat, high expression background as multiple lineages.
    floor = max(2.0, 4 * statistics.median(tpm.values())) if len(tpm) >= 200 else 2.0
    evidence: list[dict[str, Any]] = []
    for kind, name, genes, anchors, negative in panels:
        observed = [g for g in genes if g in tpm]
        if len(observed) < 3:
            continue
        active = sorted((g for g in observed if tpm[g] >= floor), key=lambda g: (-tpm[g], g))
        if len(active) < 3 or 2 * len(active) < len(observed):
            continue
        # Generic keratins or infiltrating cells alone must not pick a specific primary site.
        if kind == "family" and source == "pirlygenes":
            contrary = max(floor, statistics.median(tpm[g] for g in observed))
            if len(set(active).intersection(anchors)) < 2 or any(tpm.get(g, 0) >= contrary for g in negative):
                continue
        evidence.append(
            {
                "kind": kind,
                "panel": name,
                "score": round(statistics.median(math.log2(1 + tpm[g]) for g in observed), 3),
                "measured": len(observed),
                "panel_size": len(genes),
                "support": active,
            }
        )
    evidence.sort(key=lambda x: (-x["score"], x["panel"]))
    broad = [e for e in evidence if e["kind"] == ("compartment" if source == "pirlygenes" else "family")]
    status = "unresolved"
    lead = None
    hint = None
    if broad:
        if len(broad) >= 2 and broad[0]["score"] - broad[1]["score"] < 1:
            status = "mixed"
        else:
            status = "supported" if len(tpm) >= 200 else "limited"
            lead = broad[0]["panel"]
            hint = _legacy_marker_hint(source, lead, [e["panel"] for e in evidence if e["kind"] == "family"])
    return {
        "source": source,
        "status": status,
        "leading_panel": lead,
        "type_hint": hint,
        "threshold_tpm": floor,
        "evidence": evidence,
    }


def estimate_lineage(expression_tpm: Mapping[str, float] | str | Path) -> dict[str, Any]:
    """Screen bulk expression for coherent marker programs without a purity fit or a cancer-type hint."""
    tpm = (
        load_expression_tpm(expression_tpm)
        if isinstance(expression_tpm, (str, Path))
        else validated_tpm(expression_tpm)
    )
    return _rank_lineage(tpm) if len(tpm) >= 200 else _lineage(tpm)


def _rank_lineage(tpm: Mapping[str, float]) -> dict[str, Any]:
    lineage = _lineage(tpm)
    try:
        lineage["references"] = compare_cohorts(tpm)
        if lines := cell_line_matches(tpm):
            lineage["cell_lines"] = lines
    except (ImportError, KeyError, OSError, ValueError) as exc:
        lineage["references"] = {"status": "unavailable", "reason": str(exc), "matches": []}
    return lineage


def decompose_rna(tpm: Mapping[str, float], cancer_type: str | None, min_genes: int = 200) -> dict[str, Any]:
    """Rank local cohort profiles and subtract background once, independently of cohort count."""
    lineage = _rank_lineage(tpm)
    refs = lineage.get("references", {})
    hint = cancer_type
    if not hint and refs.get("status") == "leading":
        hint = refs["matches"][0]["cohort"]
    # A strong immune or stromal program could itself be malignant.
    broad = [e for e in lineage["evidence"] if e["kind"] == "compartment"]
    compartments = {e["panel"] for e in broad if broad[0]["score"] - e["score"] < 1}
    try:
        details = background_fractions(tpm, hint, compartments, min_genes)
        # The model assumes a solid tumor and immune/stromal backgrounds. A
        # marker score or an unassigned RNA fraction cannot establish that.
        if hint and hint.upper() in _families() and len(details["background_fractions"]) == 2 and refs.get("matches"):
            details.update(rna_content(tpm))
    except (ValueError, KeyError, OSError) as exc:
        details = {"warnings": (f"Background RNA unresolved ({exc}).",)}
    if refs.get("status") == "unavailable":
        details["warnings"] = (*details.get("warnings", ()), f"Cohort ranking unavailable ({refs['reason']}).")
    details["lineage"] = lineage
    return details


def contextualize_rna(
    expression_tpm: Mapping[str, float] | str | Path,
    *,
    rna_bam: str | Path | None = None,
    min_genes: int = 200,
    rna_mode: str = "auto",
    cell_line_cutoff: float = 1.5,
    reference_filename: str | Path | None = None,
    allele_sequences: Mapping[str, str] | None = None,
    cancer_type_hint: str | None = None,
    genome_build: str = "GRCh38",
    backend: str = "auto",
) -> RnaContextResult:
    """Compute lightweight RNA deconvolution, purity prior, TME/APM scores, and HLA RNA counts.

    Parameters
    ----------
    expression_tpm
        Gene-level ``symbol -> TPM`` mapping or path to a TSV/CSV expression table.
    rna_mode
        "auto" uses local reference data, "markers" skips it, and "trufflepig" requests the external model.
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
    validate_build(genome_build)
    if rna_mode not in {"auto", "markers", "trufflepig"}:
        raise ValueError("Expected RNA mode auto, markers or trufflepig")
    if min_genes < 1:
        raise ValueError("Expected a positive minimum gene count")
    tpm = (
        load_expression_tpm(expression_tpm)
        if isinstance(expression_tpm, (str, Path))
        else validated_tpm(expression_tpm)
    )
    panels = marker_panels()
    scores = {cell: score for cell, markers in panels.items() if (score := panel_log2_score(tpm, markers)) is not None}
    stromal = {cell for cell in panels if cell.lower().startswith(("fibroblast", "endothelial", "stromal", "pericyte"))}
    immune_markers = sorted({g for cell, genes in panels.items() if cell not in stromal for g in genes})
    stromal_markers = sorted({g for cell, genes in panels.items() if cell in stromal for g in genes})
    curated = curated_immune_escape_genes()
    apm_markers = [g for g, c in curated.items() if c == "mhc1_apm"]
    source = "builtin" if "immune" in panels else "pirlygenes"
    immune_score = panel_log2_score(tpm, immune_markers)
    stromal_score = panel_log2_score(tpm, stromal_markers)
    apm_score = panel_log2_score(tpm, apm_markers)

    details: dict[str, Any] = {}
    if not any(tpm.values()):
        details["warnings"] = ("All supplied expression values are zero. Check quantification and coverage.",)
    elif rna_mode != "markers" and len(tpm) >= min_genes:
        try:
            if rna_mode == "trufflepig":
                details = _trufflepig(tpm, cancer_type_hint, min_genes)
                if "background_fractions" in details:
                    source = "trufflepig"
            else:
                details = decompose_rna(tpm, cancer_type_hint, min_genes)
                if "background_fractions" in details:
                    source = "flyby_hpa"
        except ImportError:
            extra = "trufflepig" if rna_mode == "trufflepig" else "rna"
            details["warnings"] = (f"Using marker scores only. Install 'flyby[{extra}]' for RNA decomposition.",)
        except (ValueError, KeyError, IndexError, RuntimeError, OSError) as exc:
            details["warnings"] = (f"RNA decomposition unavailable ({exc}). Reporting marker scores only.",)
    lineage = details.get("lineage") or _lineage(tpm)
    # A supplied type conditions the reference model. It must never become independent evidence.
    inferred_ct = details.get("type") if not cancer_type_hint else None
    purity_est = details.get("estimate")
    if source != "trufflepig" and not cancer_type_hint:
        refs = lineage.get("references", {})
        if refs.get("status") == "leading" and lineage["status"] != "mixed":
            inferred_ct = refs["matches"][0]["cohort"]
        elif not refs.get("matches"):
            inferred_ct = lineage.get("type_hint")

    if not any(g in tpm for g in curated):
        details["warnings"] = (
            *details.get("warnings", ()),
            "No immune panel genes matched. Check gene identifiers and use gene-level TPM.",
        )

    is_cell_line: bool | None = None
    if any(tpm.values()) and immune_score is not None and stromal_score is not None:
        is_cell_line = bool(immune_score < cell_line_cutoff and stromal_score < cell_line_cutoff)

    purity_conf = "low"
    if source == "trufflepig" and purity_est is not None and not details.get("warnings"):
        bounds = details.get("purity_range")
        if not bounds:
            purity_conf = "medium"
        elif bounds[1] - bounds[0] <= 0.15:
            purity_conf = "high"
        elif bounds[1] - bounds[0] <= 0.35:
            purity_conf = "medium"
    if unmapped := sum(bool(_ENSEMBL.fullmatch(g)) for g in tpm):
        note = f"{unmapped:,} unmapped Ensembl IDs retained by ID and excluded from marker scores."
        if not _gene_symbols():
            note += " Install 'flyby[rna]' to enable the gene index."
        details["warnings"] = (*details.get("warnings", ()), note)
    hla_rna_counts: dict[str, int] = {}
    if rna_bam is not None and not allele_sequences:
        raise ValueError("Supply allele_sequences with contextualize_rna or use flyby.run for automatic HLA search")
    if rna_bam is not None and allele_sequences:
        hla_rna_counts, _ = count_allele_reads_from_bam(
            rna_bam,
            allele_sequences,
            genome_build=genome_build,
            backend=backend,
            reference_filename=reference_filename,
        )

    return RnaContextResult(
        inferred_cancer_type=inferred_ct,
        lineage=lineage,
        analysis_mode=rna_mode,
        analysis_min_genes=min_genes,
        analysis_cell_line_cutoff=cell_line_cutoff,
        rna_purity_estimate=purity_est,
        rna_purity_confidence=purity_conf,
        is_cell_line_like=is_cell_line,
        immune_infiltration_score=immune_score,
        stromal_score=stromal_score,
        apm_expression_score=apm_score,
        gene_tpm=tpm,
        hla_rna_counts=hla_rna_counts,
        cancer_type_hint=cancer_type_hint,
        source=source,
        marker_scores=scores,
        background_fractions=details.get("background_fractions", {}),
        residual_fraction=details.get("residual_fraction"),
        purity_range=details.get("purity_range"),
        warnings=details.get("warnings", ()),
    )


def expression_sensitivity(
    genes: Sequence[ImmuneGeneDisruption],
    background: Mapping[str, float],
    purity: Purity,
    rna: RnaContextResult | None,
    *,
    cluster_folds: Mapping[str, float] | None = None,
) -> tuple[ImmuneGeneDisruption, ...]:
    """Compare dosage and expression under an explicit background-mixture assumption.

    DNA scenarios assume equal RNA yield per cell. Keep them separate from the
    reference-based RNA estimate and observed cluster fold changes.
    """
    result = []
    for gene in genes:
        ref = background.get(gene.gene)
        if ref is not None and not (math.isfinite(ref) and ref >= 0):
            raise ValueError("Background TPM must be finite and nonnegative")

        def residual(f: float | None) -> float | None:
            if not f or gene.rna_tpm is None or ref is None:
                return None
            return round(max(0.0, (gene.rna_tpm - (1 - f) * ref) / f), 4)

        ratio = None
        if gene.cn_total is not None and purity.estimate:
            ratio = round(1 + purity.estimate * (gene.cn_total / 2 - 1), 4)
        result.append(
            replace(
                gene,
                background_tpm=ref,
                tumor_tpm_rna_model=residual(rna.rna_purity_estimate if rna else None),
                tumor_tpm_equal_yield=residual(purity.estimate),
                tpm_at_lower_purity=residual(purity.lower),
                tpm_at_upper_purity=residual(purity.upper),
                expected_bulk_dna_ratio=ratio,
                tumor_cluster_log2_fold=(cluster_folds or {}).get(gene.gene),
            )
        )
    return tuple(result)
