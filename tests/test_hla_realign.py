import csv
import json
import random
from pathlib import Path

import numpy as np
import pytest

from benchmarks.hla_realign import records, score
from flyby import rank_hla
from flyby.hla_pairs import _families
from flyby.hla_realign import _distance, _losses, recheck


def test_new_exomes_exclude_earlier_families_and_donors():
    new = records()
    donors = {r["donor"] for r in new}
    families = {r["family"] for r in new}
    assert len(new) == len(donors) == len(families) == 55
    assert all(r["assay"] == "wes" and r["build"] == "GRCh37" and int(r["mapped"]) > 0 for r in new)
    assert donors.isdisjoint(r["donor"] for r in records(development=True))
    for name in ("hla_validation", "hla_exomes", "hla_b"):
        with Path(f"benchmarks/{name}.tsv").open() as stream:
            assert families.isdisjoint(r["family"] for r in csv.DictReader(stream, delimiter="\t"))
    for name in ("hla_assays", "geuvadis"):
        text = Path(f"benchmarks/{name}.tsv").read_text()
        assert not any(d in text for d in donors)


def test_cached_families_depend_on_reference_content():
    panel = (("HLA-B*07:02:01", "acgt"), ("HLA-B*07:02:02", "ACGT"), ("HLA-B*08:01", "ACGT"))
    names, credit = _families(panel)
    assert names.tolist() == ["HLA-B*07:02", "HLA-B*07:02", "HLA-B*08:01"]
    assert not names.flags.writeable and not credit.flags.writeable
    np.testing.assert_array_equal(credit, [0, 0, 0])
    changed = (("HLA-B*07:02:01", "TAAA"), *panel[1:])
    np.testing.assert_array_equal(_families(changed)[1], [1, 1, 1])
    np.testing.assert_array_equal(_families(panel)[1], [0, 0, 0])


def test_seeded_infix_matches_full_edlib_for_indels_strands_and_repeats():
    align = pytest.importorskip("edlib").align
    rng = random.Random(392)
    complement = str.maketrans("ACGT", "TGCA")
    for n in (35, 50, 76, 151):
        for edits in range(6):
            target = "".join(rng.choices("ACGT", k=450))
            for start in (0, 111, len(target) - n):
                query = target[start : start + n]
                for _ in range(edits):
                    j = rng.randrange(len(query))
                    query = query[:j] + rng.choice(["", "T", "GT"]) + query[j + 1 :]
                rc = query.translate(complement)[::-1]
                expected = min(4, *(align(q, target, mode="HW")["editDistance"] for q in [query, rc]))
                for q in (query, rc):
                    assert _distance(q, target, align) == expected
    assert _distance("A" * 35 + "T", "A" * 200, align) == 1


def test_recheck_uses_whole_fragments_and_never_overwrites_the_baseline():
    pytest.importorskip("edlib")
    rng = random.Random(11)
    a, b, c, d = ("".join(rng.choices("ACGT", k=50)) for _ in range(4))
    panel = dict(ab=a + b, cd=c + d, ad=a + d, cb=c + b)
    templates = [("ad", "cb"), ("ab", "cd")]
    pairs = [(panel[x], panel[y]) for x, y in templates]
    assert _losses([a, b, c, d], pairs) == (0, [0, 0])
    fragment = a + "N" + b
    assert _losses([fragment, "N" * 50, a[:20]], pairs) == (1, [2, 0])
    rows = [dict(alleles=list(t), score=1.0 - i * 0.002) for i, t in enumerate(templates)]
    locus = dict(status="pair", alternatives=rows, calls=rows[0]["alleles"])
    check = recheck(locus, templates, panel, [fragment, c + "N" + d])
    assert check["status"] == "revised" and check["calls"] == ["ab", "cd"]
    assert locus["calls"] == ["ad", "cb"]
    assert recheck(locus, templates, panel, [a, c])["status"] == "inconclusive"


def test_recheck_skips_distant_or_too_many_pairs_without_reading():
    def unavailable():
        raise AssertionError("unnecessary alignment pass")
        yield ""

    row = dict(score=1, alleles=["a", "b"])
    for rows in ([row, dict(row, score=0.8)], [row] * 11, [row, dict(row, alleles=["a"])]):
        locus = dict(status="pair", calls=["a", "b"], alternatives=rows)
        assert recheck(locus, [], {}, unavailable())["status"] == "skipped"
    for kwargs in (
        dict(assay="rna"),
        dict(platform="ont"),
        dict(rescue=True),
        dict(calibration="bad"),
        dict(genes=["HLA-C"]),
    ):
        with pytest.raises(ValueError, match="Realignment"):
            rank_hla("missing.bam", **dict(dict(assay="wes", platform="short", realign=True), **kwargs))


def test_benchmark_keeps_unresolved_ties_in_denominator(tmp_path):
    method = json.loads(Path("benchmarks/hla_wes_grch37.json").read_text())["method"]
    samples = [dict(donor=d) for d in "xy"]
    labels = {d: {"HLA-B": {"a"}} for d in "xy"}
    for d, status in zip("xy", ["inconclusive", "revised"], strict=True):
        locus = dict(status="tied", calls=["a"], realignment=dict(status=status, calls=["a", "b"]), confidence=None)
        report = dict(method=method, assay="wes", platform="short", seconds=1, loci={"HLA-B": locus})
        (tmp_path / f"{d}.json").write_text(json.dumps(report))
    labels["y"]["HLA-B"].add("b")
    stats = score(samples, labels, tmp_path)["counts"]
    assert stats["donors"] == 2 and stats["ties"] == 1
    assert stats["realigned"] == stats["gains"] == 1 and not stats["baseline"]


def test_ont_extension_checks_strength_and_ties():
    from flyby.hla_ranking import ont_extension

    best = dict(alleles=["a", "b"], score=1.2, fragments=22, word_gain=55, reciprocal_gain=2.1)
    locus = dict(
        status="single", calls=["a"], alternatives=[dict(score=1)], screened=[best], best_singleton_fragments=20
    )
    assert ont_extension(locus) == ["a", "b"]
    for change in [dict(reciprocal_gain=1.99), dict(fragments=21), dict(word_gain=49), dict(alleles=["b", "c"])]:
        assert ont_extension(dict(locus, screened=[dict(best, **change)])) == ["a"]
    assert ont_extension(dict(locus, screened=[best, dict(best, alleles=["a", "d"])])) == ["a"]
    assert ont_extension(dict(locus, status="tied")) == ["a"]
    with pytest.raises(ValueError, match="ONT WGS"):
        rank_hla("missing.bam", assay="rna", platform="ont", extend_ont=True)


def test_ont_cohorts_separate_exome_overlap():
    from benchmarks.hla_ont import matched
    from benchmarks.hla_validation import rows

    earlier = {r["family"] for r in rows() if r["split"] != "vienna"}
    fresh = {r["family"] for r in rows() if r["split"] == "vienna"}
    pairs = list(matched())
    assert len(fresh) == 45 and len(pairs) == 82
    assert all(a["donor"] == b["donor"] and a["assay"] == "ont" and b["assay"] == "wes" for a, b in pairs)
    assert fresh.isdisjoint(earlier)
    assert fresh.isdisjoint(a["family"] for a, _ in pairs)
    assert fresh.isdisjoint(r["family"] for r in records())


def test_joint_singleton_requires_consistent_independent_normal_dna_and_review():
    from flyby.hla_joint import _combine, _decide
    from flyby.hla_rank import GENES

    runs = dict(
        o=dict(specimen="n", extraction="o", role="normal", assay="WGS", covered_sites=300, platform="ONT"),
        w=dict(specimen="n", extraction="w", role="normal", assay="WES", covered_sites=150, platform="Illumina"),
    )
    singleton = dict(
        calls=["a"],
        status="single",
        best_singleton_fragments=15,
        alternatives=[dict(alleles=["a"], score=1.2, evidence_score=1.1)],
        screened=[dict(alleles=["a", "b"], score=1.4, fragments=17.5, word_gain=100, reciprocal_gain=3)],
    )
    pair = dict(
        calls=["a", "b"],
        status="pair",
        gap=0.1,
        evidence_tie=False,
        alternatives=[dict(alleles=["a", "b"], score=1.3, evidence_score=1.2)],
    )
    loci = dict(o=singleton, w=pair)
    result = _combine(runs, {k: dict(loci=dict.fromkeys(GENES, v)) for k, v in loci.items()})
    assert set(result["review_loci"]) == set(GENES)
    decision = result["loci"]["HLA-B"]
    assert decision["calls"] == ["a", "b"] and decision["basis"] == "ont_wes_extension"
    assert decision["confirming_normals"] == ["w"] and decision["normal_calls"] == ["a"]
    assert decision["leave_one_out"]["w"]["calls"] == ["a"]
    for key, changes in [
        ("w", dict(role="tumor")),
        ("w", dict(extraction="o")),
        ("o", dict(platform="IonTorrent")),
        ("o", dict(platform="HiFi")),
        ("w", dict(assay="RNA")),
        ("w", dict(platform="other")),
    ]:
        altered = {**runs, key: dict(runs[key], **changes)}
        assert not _decide(altered, loci)["changed"]
    more = dict(runs, r=dict(runs["w"], role="tumor", assay="RNA", extraction="r"))
    assert not _decide(more, dict(loci, r=dict(singleton, calls=["c"])))["changed"]
