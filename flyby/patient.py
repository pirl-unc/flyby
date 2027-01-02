"""Compare libraries within a declared patient without pooling their measurements."""

from __future__ import annotations

import hashlib
import json
from collections import Counter
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from multiprocessing import get_context
from pathlib import Path
from time import monotonic
from typing import Any, Literal

import numpy as np
import yaml

from . import library_cache
from .common import open_text, validate_build
from .console import silent
from .fingerprint import BATCH, compare_panel, fingerprint, load_panel
from .libraries import RNA_ASSAYS, assay_name, technology
from .mixture import screen_pair
from .version import __version__


def _text(row: dict, field: str) -> str:
    value = row.get(field)
    if not isinstance(value, str) or not value.strip() or value.strip() != value:
        raise ValueError(f"Expected nonempty text for {field}")
    return value


def _index(data: dict, name: str) -> dict[str, dict]:
    rows = data.get(name)
    if not isinstance(rows, list) or not rows:
        raise ValueError(f"Expected a nonempty list of {name}")
    index = {}
    for row in rows:
        if not isinstance(row, dict):
            raise ValueError(f"Invalid row in {name}")
        key = _text(row, "id")
        if key in index:
            raise ValueError(f"Duplicate id in {name}: {key}")
        index[key] = row
    return index


def _normal_links(data, specimens, runs, included):
    """Restrict user-declared links to the selected time window. They confer no approval."""
    links = data.get("normal_candidates", [])
    if not isinstance(links, list):
        raise ValueError("Expected a list of normal candidates")
    active = {runs[key]["specimen"] for key in included}
    seen = set()
    selected = []
    for row in links:
        if not isinstance(row, dict):
            raise ValueError("Invalid normal candidate")
        tumor = _text(row, "tumor")
        if tumor in seen or tumor not in specimens or specimens[tumor]["role"] != "tumor":
            raise ValueError(f"Invalid or repeated tumor link {tumor}")
        seen.add(tumor)
        link: dict[str, Any] = {"tumor": tumor}
        for field in ("inherited_genotype", "paired_depth_candidates", "paired_depth_runs"):
            if field not in row:
                continue
            keys = row[field]
            if not isinstance(keys, list) or not all(isinstance(x, str) for x in keys) or len(set(keys)) != len(keys):
                raise ValueError(f"Expected unique ids in {field}")
            if field == "paired_depth_runs":
                if any(x not in runs or runs[x]["specimen"] != tumor or runs[x]["assay"] in RNA_ASSAYS for x in keys):
                    raise ValueError(f"Invalid tumor DNA run for {tumor}")
                link[field] = [x for x in keys if x in included]
            else:
                if any(x not in specimens or specimens[x]["role"] != "normal" for x in keys):
                    raise ValueError(f"Invalid normal specimen for {tumor}")
                link[field] = [x for x in keys if x in active]
        if tumor in active:
            selected.append(link)
    return selected


def _compact(data):
    """Expand the short sample list once, then use the same validation and cutoff as v1."""

    def check(row, allowed):
        extra = set(row).difference(allowed)
        if extra:
            raise ValueError(f"Unexpected patient field {next(iter(extra))!r}")

    check(data, {"samples", "patient_id", "build", "reference_filename"})
    build = _text(data, "build")
    if "reference_filename" in data:
        _text(data, "reference_filename")
    visits, specimens, runs = {}, [], []
    for key, sample in _index(data, "samples").items():
        check(sample, {"id", "role", "day", "source", "lesion", "runs"})
        day = sample.get("day", 0)
        if type(day) is not int:
            raise ValueError("Expected an integer day")
        visit = f"day_{day}"
        visits[visit] = dict(id=visit, day=day)
        specimens.append(dict(visit=visit, **{k: v for k, v in sample.items() if k not in ("runs", "day")}))
        for run in _index(sample, "runs").values():
            check(
                run,
                {
                    "id",
                    "assay",
                    "platform",
                    "path",
                    "extraction",
                    "capture",
                    "purity",
                    "available_day",
                    "somatic_vcf",
                    "somatic_available_day",
                    "purity_available_day",
                    "cn_segments",
                    "cn_available_day",
                    "sv_vcf",
                    "sv_available_day",
                    "expression_tpm",
                    "expression_available_day",
                    "reference_filename",
                },
            )
            row = dict(run, specimen=key, build=build)
            if "reference_filename" in data:
                row.setdefault("reference_filename", data["reference_filename"])
            runs.append(row)
    return dict(
        patient_id=data.get("patient_id"),
        visits=sorted(visits.values(), key=lambda v: v["day"]),
        specimens=specimens,
        runs=runs,
    )


def _manifest(path: Path, as_of_day: int | None) -> dict:
    with open_text(path) as stream:
        data = yaml.safe_load(stream)
    compact = isinstance(data, dict) and "samples" in data
    if compact:
        data = _compact(data)
    elif not isinstance(data, dict) or data.get("schema") != "flyby-patient-v1":
        raise ValueError("Expected schema flyby-patient-v1")
    patient = _text(data, "patient_id")
    visits, specimens, runs = (_index(data, group) for group in ("visits", "specimens", "runs"))
    if as_of_day is not None and type(as_of_day) is not int:
        raise ValueError("Expected an integer day")
    for visit in visits.values():
        if type(visit.get("day")) is not int:
            raise ValueError("Each visit requires an integer day")
    for sample in specimens.values():
        if _text(sample, "visit") not in visits or sample.get("role") not in ("tumor", "normal"):
            raise ValueError(f"Invalid visit or role for {sample['id']}")
        for field in ("source", "lesion"):
            if field in sample:
                _text(sample, field)
    included = {}
    parents = {}
    for key, run in runs.items():
        for field in ("specimen", "assay", "platform", "build", "path"):
            _text(run, field)
        run["assay"] = assay_name(run["assay"])
        technology(run["platform"])
        for field in ("aliquot", "extraction", "library"):
            if not compact or field in run:
                _text(run, field)
        for field in ("reference_filename", "capture"):
            if field in run:
                _text(run, field)
        sample = specimens.get(run["specimen"])
        if sample is None:
            raise ValueError(f"Invalid specimen or assay for {key}")
        validate_build(run["build"])
        if "purity" in run:
            purity = run["purity"]
            if sample["role"] != "tumor" or run["assay"] in RNA_ASSAYS:
                raise ValueError(f"Supply purity only on tumor DNA runs: {key}")
            if type(purity) not in (float, int) or not 0 < purity <= 1:
                raise ValueError(f"Expected purity as a fraction in (0, 1] for {key}")
        day = visits[sample["visit"]]["day"]
        available = run.get("available_day", day)
        if type(available) is not int or available < day:
            raise ValueError(f"Invalid available_day for {key}")
        for field, date in (
            ("cn_segments", "cn_available_day"),
            ("sv_vcf", "sv_available_day"),
            ("expression_tpm", "expression_available_day"),
            ("purity", "purity_available_day"),
        ):
            if field not in run and date not in run:
                continue
            if field != "purity":
                _text(run, field)
            if sample["role"] != "tumor" or (field == "expression_tpm") != (run["assay"] in RNA_ASSAYS):
                raise ValueError(f"Unexpected {field} for run {key}")
            reported = run.get(date, available)
            if field not in run or type(reported) is not int or reported < available:
                raise ValueError(f"Invalid {date} for {key}")
            if as_of_day is not None and reported > as_of_day:
                run.pop(field)
                run.pop(date, None)
        if "somatic_vcf" in run or "somatic_available_day" in run:
            _text(run, "somatic_vcf")
            if sample["role"] != "tumor" or run["assay"] in RNA_ASSAYS:
                raise ValueError(f"Somatic markers require a tumor DNA run: {key}")
            reported = run.get("somatic_available_day", available)
            if type(reported) is not int or reported < available:
                raise ValueError(f"Invalid somatic_available_day for {key}")
            if as_of_day is not None and reported > as_of_day:
                run.pop("somatic_vcf")
                run.pop("somatic_available_day", None)
        for field, parent in (
            ("aliquot", ("specimen",)),
            ("extraction", ("specimen", "aliquot")),
            ("library", ("extraction", "assay", "capture")),
        ):
            if field not in run:
                continue
            expected = tuple(run.get(p) for p in parent)
            if parents.setdefault((field, run[field]), expected) != expected:
                raise ValueError(f"Inconsistent {field} {run[field]}")
        if as_of_day is None or available <= as_of_day:
            included[key] = run
    if not included:
        raise ValueError("No runs available for the selected day")
    if len({run["build"] for run in included.values()}) != 1:
        raise ValueError("Use one genome build per patient comparison")
    active = {run["specimen"] for run in included.values()}
    used = {specimens[x]["visit"] for x in active}
    return dict(
        patient_id=patient,
        as_of_day=as_of_day,
        visits=[dict(id=k, day=v["day"]) for k, v in visits.items() if k in used],
        specimens=[
            {f: s[f] for f in ("id", "role", "visit", "source", "lesion") if f in s}
            for k, s in specimens.items()
            if k in active
        ],
        runs=included,
        declared_normal_candidates=_normal_links(data, specimens, runs, included),
    )


def _marker_updates(progress, index, total, markers):
    """Report real marker counts on long scans without printing one line per seek."""
    last = monotonic()

    def update(completed):
        nonlocal last
        now = monotonic()
        if now - last >= 5:
            progress(f"  Library {index}/{total}  {completed}/{markers} markers checked")
            last = now

    return update


def _fingerprints(runs, root, reference_filename, sites, build, progress, pool, directory, panel_key):
    seen = set()
    evidence = {}
    summaries = []
    for index, (key, run) in enumerate(runs.items(), 1):
        progress(f"Fingerprinting library {index}/{len(runs)}  {run['assay']}  {len(sites)} markers")
        alignment = root / run["path"]
        stat = alignment.stat()
        inode = (stat.st_dev, stat.st_ino)
        if inode in seen:
            raise ValueError(f"Repeated alignment file for run {key}")
        seen.add(inode)
        ref = Path(reference_filename) if reference_filename else None
        if "reference_filename" in run:
            ref = root / run["reference_filename"]
        update = _marker_updates(progress, index, len(runs), len(sites)) if progress is not silent else None
        path = library_cache.entry(directory, alignment, ref, run["assay"], build, "fingerprint", panel_key)
        saved = library_cache.load(path)
        if saved is None:
            counts = fingerprint(alignment, sites, build, ref, update, pool, run["assay"] == "scRNA")
            if path:
                library_cache.save(path, counts.tolist())
        else:
            progress("  Reused fingerprint")
            counts = np.asarray(saved, dtype=np.int64)
        evidence[key] = counts
        record = {
            f: run[f]
            for f in (
                "id",
                "specimen",
                "aliquot",
                "extraction",
                "library",
                "assay",
                "platform",
                "build",
                "capture",
                "purity",
                "available_day",
            )
            if f in run
        }
        if run["assay"] == "scRNA":
            record["count_unit"] = "cell_umi"
        summaries.append(dict(**record, covered_sites=int((counts[:, 0] >= 8).sum())))
    return summaries, evidence


def _verified(runs, pairs):
    """Exclude only isolated runs without a match. Never infer transitive matches."""
    if any(p["status"] not in ("match", "insufficient") for p in pairs):
        return {}
    matched = {p[side] for p in pairs if p["status"] == "match" for side in ("left", "right")}
    if any(p["status"] != "match" and {p["left"], p["right"]} <= matched for p in pairs):
        return {}
    return {k: v for k, v in runs.items() if k in matched}


def profile_patient(
    manifest: str | Path,
    sites_vcf: str | Path,
    *,
    max_sites: int = 1000,
    workers: int = 1,
    reference_filename: str | Path | None = None,
    as_of_day: int | None = None,
    joint_hla: bool | Literal["consensus", "shared"] = False,
    track_somatic: bool = False,
    joint_calibration: str | Path | None = None,
    verified_subset: bool = False,
    evidence_cache: str | Path | None = None,
    hla_cache: str | Path | None = None,
    realign: bool = False,
    genomic_hla_fasta: str | Path | None = None,
    coding_hla_fasta: str | Path | None = None,
    progress: Callable[[str], None] = silent,
) -> dict:
    """Screen each run pair for compatible genetic origin. Return JSON-ready summaries only."""
    if evidence_cache is not None:
        evidence_cache = Path(evidence_cache).resolve()
        if hla_cache is not None and evidence_cache == Path(hla_cache).resolve():
            raise ValueError("Keep sensitive library evidence separate from the reference index")
    if type(workers) is not int or workers < 1:
        raise ValueError("Expected a positive number of workers")
    if not isinstance(joint_hla, bool) and joint_hla not in ("consensus", "shared"):
        raise ValueError("Expected consensus or shared joint HLA mode")
    if joint_calibration is not None and joint_hla != "shared":
        raise ValueError("Joint calibration requires --joint-hla shared")
    if not joint_hla and (genomic_hla_fasta or coding_hla_fasta or hla_cache or realign):
        raise ValueError("Use joint HLA typing with HLA references, caching or realignment")
    progress("Checking manifest and fingerprint panel")
    root = Path(manifest).parent
    report = _manifest(Path(manifest), as_of_day)
    runs = report.pop("runs")
    build = next(iter(runs.values()))["build"]
    sites, af = load_panel(sites_vcf, build, max_sites)
    digest = hashlib.sha256()
    for site, freq in zip(sites, af, strict=True):
        digest.update(f"{site.mutation_id}\t{float(freq):.17g}\n".encode())
    roles = {s["id"]: s["role"] for s in report["specimens"]}
    # A single pool serves all libraries. The calling process owns progress,
    # comparisons and report ordering. Small panels stay in-process.
    readers = min(workers, len(sites) // BATCH)
    if readers > 1:
        progress(f"Using {readers} readers for {len(sites)} markers per library")
    with (
        ProcessPoolExecutor(max_workers=readers, mp_context=get_context("spawn")) if readers > 1 else nullcontext()
    ) as pool:
        summaries, evidence = _fingerprints(
            runs, root, reference_filename, sites, build, progress, pool, evidence_cache, digest.hexdigest()
        )
    imbalanced = {k: roles[r["specimen"]] == "tumor" or r["assay"] in RNA_ASSAYS for k, r in runs.items()}
    pairs = []
    progress(f"Checking identity and mixtures across {len(runs) * (len(runs) - 1) // 2} library pairs")
    for left, right, stats in compare_panel(sites, af, evidence, imbalanced):
        dependency = next(
            (
                f
                for f in ("library", "extraction", "aliquot", "specimen")
                if f in runs[left] and runs[left][f] == runs[right].get(f)
            ),
            None,
        )
        pair: dict = dict(left=left, right=right, shared_material=dependency, **stats)
        pair["mixtures"] = screen_pair(pair, runs, roles, evidence, sites, af)
        if any(x["status"] in ("possible_mixture", "at_upper_limit", "trace_mixture") for x in pair["mixtures"]):
            pair["flags"].append("dna_mixture_signal")
            pair["status"] = "review"
        pairs.append(pair)
    statuses = Counter(p["status"] for p in pairs)
    result = dict(
        schema="flyby-patient-qc-v1",
        flyby_version=__version__,
        **report,
        panel=dict(build=build, sites=len(sites), sha256=digest.hexdigest()),
        runs=summaries,
        pairs=pairs,
        status_counts=dict(statuses),
        review_required=not pairs or statuses["match"] != len(pairs),
    )
    scope = result
    if verified_subset and result["review_required"]:
        subset = _verified(runs, pairs)
        if subset:
            result["verified_subset"] = dict(included=list(subset), excluded=[k for k in runs if k not in subset])
            runs = subset
            scope = dict(result, runs=[r for r in summaries if r["id"] in runs], review_required=False)
            progress(f"Using {len(runs)} verified libraries. Other libraries still require review.")
    if scope["review_required"]:
        progress("Identity review required. Joint analyses are blocked.")
    elif not result["review_required"]:
        progress("Identity checks passed")
    if track_somatic:
        from .trajectories import track_markers

        if not scope["review_required"]:
            progress("Checking somatic markers across visits")
        result["somatic"] = track_markers(scope, runs, root, reference_filename, evidence_cache)
    if joint_hla:
        from .hla_joint import joint_hla as type_joint

        result["joint_hla"] = type_joint(
            scope,
            runs,
            root,
            reference_filename,
            genomic_hla_fasta,
            coding_hla_fasta,
            hla_cache=hla_cache,
            evidence_cache=evidence_cache,
            realign=realign,
            shared=joint_hla == "shared",
            progress=progress,
        )
        joint = result["joint_hla"]
        if joint_calibration is not None and joint["status"] == "provisional":
            from .reliability import calibrate_joint

            with open_text(joint_calibration) as src:
                calibrate_joint(result, json.load(src))
        if joint["status"] == "no_normal_dna":
            progress("Skipping joint HLA. No normal DNA available.")
        elif joint["loci"]:
            progress(f"HLA review requested at {len(joint['review_loci'])}/{len(joint['loci'])} loci")
    return result
