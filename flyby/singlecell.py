"""Cluster pseudobulk, allele counts and variant enrichment for cell-barcoded evidence."""

from __future__ import annotations

import csv
import importlib
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from .cn import canonical_chrom
from .common import open_text, read_count
from .hla import curated_immune_escape_genes, normalize_allele
from .models import CellData as CellData
from .models import CellProfile as CellProfile
from .variants import Variant

CellCounts = Mapping[str, Mapping[str, tuple[int, int]]]


def load_cells(path: str | Path, *, layer: str | None = None, cluster_col: str | None = None) -> CellData:
    """Read TSV (cell, cluster, genes...) or AnnData with raw counts in X."""
    if str(path).lower().endswith(".h5ad"):
        data = importlib.import_module("anndata").read_h5ad(path)
        if (layer and layer not in data.layers) or (cluster_col and cluster_col not in data.obs):
            raise ValueError("Unknown H5AD layer or cluster column")
        column = cluster_col or next((k for k in ("cluster", "leiden", "louvain") if k in data.obs), None)
        if column and data.obs[column].isna().any():
            raise ValueError("Missing cluster labels in H5AD")
        clusters = list(map(str, data.obs[column])) if column else []
        x = data.layers[layer] if layer else data.X
        if x is None:
            raise ValueError("Missing cell counts matrix")
        values = np.asarray(getattr(x, "data", x) if not isinstance(x, np.ndarray) else x)
        if np.any(values != np.floor(values)):
            raise ValueError("Expected raw integer counts. Select a raw H5AD layer.")
        loci = None
        if {"chrom", "start"} <= set(data.var):
            loci = {
                str(g).upper(): (canonical_chrom(str(c)), int(p))
                for g, c, p in zip(data.var_names, data.var["chrom"], data.var["start"], strict=True)
                if all(str(item).lower() not in {"nan", "<na>", "none", ""} for item in (c, p))
            }
        return CellData(x, list(map(str, data.obs_names)), list(map(str, data.var_names)), clusters, loci)
    with open_text(path) as f:
        rows = csv.reader(f, delimiter="\t")
        header = next((r for r in rows if r), [])
        if header[:2] != ["cell", cluster_col or "cluster"] or len(header) < 3 or layer:
            raise ValueError("Expected cell, cluster and gene columns")
        values = [r for r in rows if any(v.strip() for v in r)]
        if not values or any(len(r) != len(header) or not r[0] for r in values):
            raise ValueError("Expected nonempty rectangular cell table with cell IDs")
    return CellData(
        np.asarray([r[2:] for r in values], dtype=float),
        [r[0] for r in values],
        header[2:],
        [r[1] for r in values] if any(r[1] for r in values) else [],
    )


def load_cell_evidence(path: str | Path) -> tuple[dict[str, dict[str, tuple[int, int]]], dict[str, dict[str, int]]]:
    """Read per-cell variant and HLA counts. Require explicit coverage for non-carriers."""
    variants: dict[str, dict[str, tuple[int, int]]] = defaultdict(dict)
    hla: dict[str, dict[str, int]] = defaultdict(dict)
    with open_text(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        columns = set(reader.fieldnames or ())
        if "cell" not in columns or not ({"mutation_id", "allele"} & columns):
            raise ValueError("Cell evidence requires cell and mutation_id or allele columns")
        for row in reader:
            if not row.get("cell") or (row.get("mutation_id") and row.get("allele")):
                raise ValueError("Provide a cell and exactly one mutation_id or allele per row")
            cell = row["cell"]
            if row.get("mutation_id"):
                key = row["mutation_id"]
                if not row.get("depth") or not row.get("alt_count"):
                    raise ValueError("Variant evidence requires depth and alt_count")
                if key.count(":") == 3:
                    chrom, pos, ref, alt = key.split(":")
                    key = Variant(chrom, int(pos), ref, alt).mutation_id
                if not 0 <= int(row["alt_count"]) <= int(row["depth"]):
                    raise ValueError("Expected 0 <= alt_count <= depth")
                if key in variants[cell]:
                    raise ValueError("Duplicate cell/variant")
                variants[cell][key] = (int(row["depth"]), int(row["alt_count"]))
            elif row.get("allele"):
                if not row.get("count") or int(row["count"]) < 0:
                    raise ValueError("HLA evidence requires a nonnegative count")
                allele = normalize_allele(row["allele"])[0]
                if allele in hla[cell]:
                    raise ValueError("Duplicate cell/allele")
                hla[cell][allele] = int(row["count"])
            else:
                raise ValueError("Expected mutation_id or allele")
    return dict(variants), dict(hla)


def split_cells(counts: Any, totals: np.ndarray) -> np.ndarray:
    """Exploratory two-group split using 128 variable expressed genes and deterministic two-means."""
    top = np.argsort(np.asarray(counts.sum(axis=0)).ravel())[-1024:]
    x = counts[:, top]
    if hasattr(x, "toarray"):
        x = x.toarray()
    x = np.log1p(1e4 * x / totals[:, None])
    x = x[:, np.argsort(x.var(axis=0))[-128:]]
    x -= x.mean(axis=0)
    seed = np.argmax((x * x).sum(axis=1))
    left = x[seed]
    right = x[np.argmax(((x - left) ** 2).sum(axis=1))]
    labels = np.zeros(len(x), dtype=bool)
    for _ in range(20):
        new = ((x - left) ** 2).sum(axis=1) < ((x - right) ** 2).sum(axis=1)
        if not new.any() or new.all() or np.array_equal(labels, new):
            break
        labels = new
        left, right = x[new].mean(axis=0), x[~new].mean(axis=0)
    return np.where(labels, "group_1", "group_2")


def cluster_variants(assignments: Mapping[str, str], counts: CellCounts) -> list[dict[str, Any]]:
    """Compare alternate-positive cells among covered cells, retaining inside and outside denominators."""
    per: dict[str, Counter[str]] = defaultdict(Counter)
    alt: dict[str, Counter[str]] = defaultdict(Counter)
    for cell, sites in counts.items():
        for key, (depth, hits) in sites.items():
            if not 0 <= hits <= depth:
                raise ValueError(f"Invalid counts for {cell} {key}")
            if depth:
                per[key][assignments[cell]] += 1
                alt[key][assignments[cell]] += int(hits > 0)
    rows = []
    for site, covered in sorted(per.items()):
        total = covered.total()
        positive = alt[site].total()
        for group, n in sorted(covered.items()):
            pos = alt[site][group]
            outside = total - n
            other = positive - pos
            enriched = pos >= 3 and outside >= 3 and pos / n >= 0.3 and other / outside <= 0.1
            rows.append(
                dict(
                    cluster=group,
                    mutation_id=site,
                    covered=n,
                    positive=pos,
                    other_covered=outside,
                    other_positive=other,
                    enriched=enriched,
                )
            )
    return rows


def profile_cells(
    data: CellData,
    *,
    variants: CellCounts | None = None,
    hla: Mapping[str, Mapping[str, int]] | None = None,
    tumor_cluster: str | None = None,
    reference_cluster: str | None = None,
    known_sites: Sequence[str] = (),
    window_genes: int = 30,
    min_alt: int = 1,
    min_vaf: float = 0.1,
) -> CellProfile:
    """Compare measured clusters. Infer broad relative RNA shifts, never absolute DNA copy numbers."""
    if min_alt < 1 or not 0 <= min_vaf <= 1:
        raise ValueError("Expected positive minimum ALT and a fraction in [0,1]")
    if hasattr(data.counts, "tocsr"):
        data = replace(data, counts=data.counts.tocsr())
    counts = data.counts
    genes = [g.upper() for g in data.genes]
    cells = list(data.cells)
    if not cells or not genes or counts.shape != (len(cells), len(genes)) or window_genes < 3:
        raise ValueError("Expected cell-by-gene counts and windows of at least three genes")
    if len(set(genes)) != len(genes) or len(set(cells)) != len(cells):
        raise ValueError("Expected unique cells and gene symbols")
    values = counts if isinstance(counts, np.ndarray) else counts.data
    totals = np.asarray(counts.sum(axis=1)).ravel()
    if not np.all(np.isfinite(values)) or np.any(values < 0) or np.any(totals <= 0):
        raise ValueError("Expected nonnegative counts and nonempty cells")
    labels = np.asarray(data.clusters, dtype=str) if len(data.clusters) else split_cells(counts, totals)
    assignments = dict(zip(cells, labels.tolist(), strict=True))
    sizes = dict(Counter(assignments.values()))
    if "" in sizes or any(c is not None and c not in sizes for c in (tumor_cluster, reference_cluster)):
        raise ValueError("Invalid or unknown cluster label")
    if tumor_cluster and tumor_cluster == reference_cluster:
        raise ValueError("Tumor and reference must differ")

    def filtered_counts(depth: int, alt: int) -> tuple[int, int]:
        d, h = read_count(depth, "cell depth"), read_count(alt, "cell ALT count")
        if h > d:
            raise ValueError("Invalid counts for cell: ALT count exceeds depth")
        return d, h if h >= min_alt and h >= d * min_vaf else 0

    variants = {
        cell: {key: filtered_counts(d, h) for key, (d, h) in obs.items()} for cell, obs in (variants or {}).items()
    }
    if (set(variants) | set(hla or {})) - set(cells):
        raise ValueError("Unmatched cell barcodes")
    rows = cluster_variants(assignments, variants)
    candidate = tumor_cluster
    basis = "specified" if candidate else "unresolved"
    known = set(known_sites)
    candidates = (candidate,) if candidate else ()
    if not candidate:
        support = Counter(
            r["cluster"]
            for r in rows
            if r["enriched"] and r["mutation_id"] in known and r["cluster"] != reference_cluster
        )
        if support:
            candidates = tuple(sorted(support, key=lambda g: (-support[g], g)))
            candidate = candidates[0]
            basis = "enriched_somatic_sites"
    indices = {gene: i for i, gene in enumerate(genes)}
    immune = sorted(set(curated_immune_escape_genes()) & set(genes))
    bulk = {}
    for group in sorted(sizes):
        raw = np.asarray(counts[labels == group].sum(axis=0)).ravel()
        bulk[group] = 1e6 * raw / raw.sum()
    positions: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for gene, (chrom, start) in (data.positions or {}).items():
        if gene.upper() in indices:
            positions[canonical_chrom(chrom)].append((start, indices[gene.upper()]))
    expression = []
    windows = []
    markers = []
    for group, avg in bulk.items():
        rest = [
            v
            for k, v in bulk.items()
            if k != group and (not reference_cluster or group == reference_cluster or k == reference_cluster)
        ]
        other = np.mean(rest, axis=0) if rest else None
        fold = np.log2((avg + 1) / (other + 1)) if other is not None else None
        for gene in immune:
            i = indices[gene]
            expression.append(
                dict(
                    cluster=group,
                    gene=gene,
                    cpm=round(float(avg[i]), 4),
                    log2_fold=round(float(fold[i]), 4) if fold is not None else None,
                )
            )
        if fold is None or other is None:
            continue
        for i in np.argsort(-fold)[:25]:
            if fold[i] > 0:
                markers.append(dict(cluster=group, gene=genes[i], log2_fold=round(float(fold[i]), 4)))
        for chrom, entries in sorted(positions.items()):
            expressed = sorted((p, i) for p, i in entries if avg[i] + other[i] >= 1)
            for offset in range(0, len(expressed) - window_genes + 1, window_genes):
                block = expressed[offset : offset + window_genes]
                score = float(np.median(fold[[i for _, i in block]]))
                windows.append(
                    dict(
                        cluster=group,
                        chrom=chrom,
                        start=block[0][0],
                        end=block[-1][0],
                        genes=len(block),
                        median_log2_fold=round(score, 4),
                    )
                )
    possible = []
    if reference_cluster:
        # A control and opposing broad shifts are required for expression-only nomination.
        for group in sizes:
            shifts = [float(r["median_log2_fold"]) for r in windows if r["cluster"] == group]
            if (
                group != reference_cluster
                and sizes[group] >= 5
                and sizes[reference_cluster] >= 5
                and sum(x > 0.5 for x in shifts) >= 2
                and sum(x < -0.5 for x in shifts) >= 2
            ):
                possible.append(group)
        if possible and not candidate:
            candidates = tuple(sorted(possible))
            candidate = candidates[0]
            basis = "broad_expression_shifts"
    totals_by_gene: Counter[tuple[str, str]] = Counter()
    by_allele: Counter[tuple[str, str, str]] = Counter()
    for cell, alleles in (hla or {}).items():
        for allele, n in alleles.items():
            n = read_count(n, "cell HLA count")
            name, gene = normalize_allele(allele)
            totals_by_gene[assignments[cell], gene] += n
            by_allele[assignments[cell], gene, name] += n
    allele_rows = []
    for (group, gene, name), n in sorted(by_allele.items()):
        denom = totals_by_gene[group, gene]
        measured = sum(g == group and locus == gene for g, locus, _ in by_allele)
        allele_rows.append(
            dict(
                cluster=group,
                gene=gene,
                allele=name,
                count=n,
                total=denom,
                fraction=round(n / denom, 4) if denom and measured == 2 else None,
            )
        )
    result = CellProfile(
        candidate,
        basis,
        sizes,
        assignments,
        expression,
        allele_rows,
        windows,
        rows,
        markers,
        candidates,
        tuple(sorted(possible)),
    )
    if variants:
        result = replace(result, membership=refine_membership(data, result, variants, known))
    return result


def refine_membership(
    data: CellData, profile: CellProfile, variants: CellCounts, known: set[str]
) -> list[dict[str, Any]]:
    """Grow an exploratory carrier set with independent expression and covered variant support.

    Cluster labels remain fixed so no candidate can inflate its own cluster enrichment.
    """
    group = profile.candidate
    if group is None:
        return []
    ids = list(data.cells)
    groups = set(profile.candidates or (group,))
    inside = {c for c, g in profile.assignments.items() if g in groups}
    anchors = {
        r["mutation_id"]
        for r in profile.variants
        if r["cluster"] in groups and r["enriched"] and r["mutation_id"] in known
    }

    def carriers(sites: set[str]) -> set[str]:
        return {c for c, obs in variants.items() if any(k in sites and alt for k, (_, alt) in obs.items())}

    if not anchors:
        return []
    seeds = carriers(anchors) & inside
    if len(seeds) < 3 or len(ids) - len(inside) < 3:
        return []
    reference = np.asarray([c not in inside for c in ids], dtype=np.bool_)
    x = data.counts
    total = np.asarray(x.sum(axis=1)).ravel()
    rounds = {c: 0 for c in seeds}
    evidence = set(anchors)
    scores = np.zeros(len(ids))
    for step in range(1, 4):
        train = np.asarray([c in rounds for c in ids], dtype=np.bool_)
        pos = np.asarray(x[train].sum(axis=0)).ravel() / total[train].sum()
        neg = np.asarray(x[reference].sum(axis=0)).ravel() / total[reference].sum()
        top = np.argsort(neg - pos)[:25]
        top = top[pos[top] > 2 * neg[top]]
        if not len(top):
            if step == 1:
                return []
            break
        scores = np.asarray(x[:, top].sum(axis=1)).ravel() / total
        threshold = (float(np.median(scores[train])) + float(np.median(scores[reference]))) / 2
        if threshold <= np.median(scores[reference]):
            break
        # Recruit sites only if already seen in at least three seed cells and enriched vs covered controls.
        candidates = {r["mutation_id"] for r in profile.variants if r["cluster"] in groups and r["enriched"]}
        supported = Counter(k for c in seeds for k, (_, alt) in variants.get(c, {}).items() if alt)
        evidence.update(k for k in candidates if supported[k] >= 3)
        positives = carriers(evidence)
        extra = {
            c
            for c, score in zip(ids, scores, strict=True)
            if c in positives and c in inside and c not in rounds and score >= threshold
        }
        if not extra:
            break
        rounds.update(dict.fromkeys(extra, step))
    return [
        dict(
            cell=c,
            cluster=profile.assignments[c],
            seed_or_recruitment_round=rounds.get(c),
            marker_fraction=round(float(score), 5),
            supporting_sites=sum(k in evidence and alt > 0 for k, (_, alt) in variants.get(c, {}).items()),
        )
        for c, score in zip(ids, scores, strict=True)
    ]
