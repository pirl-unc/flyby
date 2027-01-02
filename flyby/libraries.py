"""Shared vocabulary for sequencing libraries. Keep CLI help lightweight."""

from __future__ import annotations

import re

ASSAYS = ("wes", "wgs", "rna", "scrna")
RNA_ASSAYS = ("RNA", "scRNA")


def assay_name(value: str) -> str:
    """Return a manifest assay without losing the single-cell distinction."""
    if not isinstance(value, str):
        raise ValueError("Expected an assay name")
    key = value.lower().replace("-", "")
    if key in ("rnaseq", "scrnaseq"):
        key = key[:-3]
    if key not in ASSAYS:
        raise ValueError("Expected assay WES, WGS, RNA or scRNA")
    return "scRNA" if key == "scrna" else key.upper()


def technology(value: str, *, strict: bool = False) -> str:
    """Normalize platform labels. A vendor alone cannot certify HiFi reads."""
    if not isinstance(value, str):
        raise ValueError("Expected a platform name")
    name = value.lower()
    tokens = set(re.findall("[a-z]+", name))
    matches = set()
    if tokens.intersection({"ont", "nanopore"}) or "nanopore" in name:
        matches.add("ont")
    if tokens.intersection({"illumina", "ilmn", "short"}):
        matches.add("short")
    if tokens.intersection({"hifi", "ccs"}) or "hifi" in name:
        matches.add("hifi")
    elif tokens.intersection({"pacbio", "kinnex", "isoseq"}):
        matches.add("other")
    if len(matches) > 1:
        raise ValueError("Multiple read technologies in one run")
    if strict and not matches and name != "other":
        raise ValueError("Expected Illumina, ONT, PacBio, short, hifi or other")
    return next(iter(matches), "other")


def molecule_key(read) -> tuple[str, str] | None:
    """Use corrected cell and molecule tags. Never mix untagged reads into UMI counts."""
    if not read.has_tag("CB") or not read.has_tag("UB"):
        return None
    cell, umi = read.get_tag("CB"), read.get_tag("UB")
    if not all(isinstance(x, str) and x.strip() and x not in ("-", "*") for x in (cell, umi)):
        return None
    return cell, umi
