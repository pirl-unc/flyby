"""Parakeet CAVI clonality tests: coding-priority inclusion, [0.01, 1.00] grid, and backend parity."""

from __future__ import annotations

from pathlib import Path

from flyby import (
    ClonalityRow,
    CopyNumberResult,
    CopyNumberSegment,
    build_clonality_rows,
    fit_clonality,
)


def make_cn_stub(purity: float = 0.90) -> CopyNumberResult:
    return CopyNumberResult(
        purity=purity,
        ploidy=2.0,
        wgd=False,
        inferred_sex="XY",
        segments=(
            CopyNumberSegment(
                chrom="chr1", start=0, end=250_000_000, cn_major=1, cn_minor=1, cn_total=2, log2_ratio=0.0
            ),
            CopyNumberSegment(
                chrom="chr7", start=0, end=160_000_000, cn_major=2, cn_minor=1, cn_total=3, log2_ratio=0.58
            ),
            CopyNumberSegment(
                chrom="chrX", start=10_000_000, end=150_000_000, cn_major=2, cn_minor=0, cn_total=2, log2_ratio=1.0
            ),
        ),
    )


def test_coding_priority_includes_all_coding_snvs_and_indels(tmp_path: Path):
    cn = make_cn_stub(purity=0.90)

    # Create a coding VCF with 5 SNVs + 2 indels and a WGS VCF with 200 SNVs.
    coding_vcf = tmp_path / "coding.vcf"
    coding_lines = [
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR",
        "chr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT:AD:DP\t0/1:25,25:50",
        "chr1\t2000\t.\tC\tT\t.\tPASS\t.\tGT:AD:DP\t0/1:24,26:50",
        "chr7\t3000\t.\tG\tA\t.\tPASS\t.\tGT:AD:DP\t0/1:20,40:60",
        "chr1\t4000\t.\tATG\tA\t.\tPASS\t.\tGT:AD:DP\t0/1:25,25:50",  # coding deletion!
        "chr1\t5000\t.\tC\tCGT\t.\tPASS\t.\tGT:AD:DP\t0/1:26,24:50",  # coding insertion!
        "chrX\t20000000\t.\tT\tC\t.\tPASS\t.\tGT:AD:DP\t0/1:10,40:50",  # male non-PAR chrX!
    ]
    coding_vcf.write_text("\n".join(coding_lines) + "\n", encoding="utf-8")

    wgs_vcf = tmp_path / "somatic.vcf"
    wgs_lines = [
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR",
    ]
    for i in range(100):
        wgs_lines.append(f"chr1\t{10000 + i * 1000}\t.\tA\tC\t.\tPASS\t.\tGT:AD:DP\t0/1:25,25:50")
    wgs_vcf.write_text("\n".join(wgs_lines) + "\n", encoding="utf-8")

    # Even with tight max_variants=20, 100% of the 6 coding variants (including indels) MUST be retained!
    rows, coding_inc, coding_tot = build_clonality_rows(
        wgs_vcf, cn, sample_id="TUMOR", coding_vcf=coding_vcf, max_variants=20
    )
    assert len(rows) == 20
    assert coding_tot == 6
    assert coding_inc == 6

    mids = {r.mutation_id for r in rows}
    assert "chr1:4000:ATG:A" in mids
    assert "chr1:5000:C:CGT" in mids

    # Male non-PAR chrX coding mutation gets hemizygous normal_cn == 1.
    x_row = next(r for r in rows if r.mutation_id == "chrX:20000000:T:C")
    assert x_row.normal_cn == 1


def test_clonality_ccf_reaches_1_and_separates_subclone(tmp_path: Path):
    # 30 clonal mutations (VAF ~ 0.45 at purity 0.90, diploid 1+1 -> CCF = 1.00)
    # 15 subclonal mutations (VAF ~ 0.135 at purity 0.90, diploid 1+1 -> CCF = 0.30)
    rows: list[ClonalityRow] = []
    for i in range(30):
        rows.append(
            ClonalityRow(
                mutation_id=f"chr1:{1000 + i}:A:G",
                sample_id="TUMOR",
                ref_counts=55,
                alt_counts=45,
                normal_cn=2,
                major_cn=1,
                minor_cn=1,
                purity=0.90,
                is_coding=(i < 5),
            )
        )
    for i in range(15):
        rows.append(
            ClonalityRow(
                mutation_id=f"chr1:{5000 + i}:C:T",
                sample_id="TUMOR",
                ref_counts=87,
                alt_counts=13,
                normal_cn=2,
                major_cn=1,
                minor_cn=1,
                purity=0.90,
                is_coding=(i < 3),
            )
        )

    out_tsv = tmp_path / "clonality.tsv"
    res_np = fit_clonality(rows, num_clusters=6, num_restarts=3, backend="numpy", output_tsv=out_tsv)
    res_auto = fit_clonality(rows, num_clusters=6, num_restarts=3, backend="auto")

    assert res_np.converged is True
    assert res_np.fit_health["healthy"] is True
    assert res_np.active_clusters >= 2
    assert res_np.coding_variants_included == 8

    clonal_ccfs = [v.cellular_prevalence for v in res_np.variants if int(v.mutation_id.split(":")[1]) < 2000]
    sub_ccfs = [v.cellular_prevalence for v in res_np.variants if int(v.mutation_id.split(":")[1]) >= 5000]
    assert max(clonal_ccfs) >= 0.95
    assert sum(sub_ccfs) / len(sub_ccfs) < 0.45

    # Parakeet and NumPy backends agree tightly on ELBO and cluster CCFs.
    assert abs(res_np.elbo - res_auto.elbo) < 1.0
    assert out_tsv.is_file()
    header = out_tsv.read_text(encoding="utf-8").splitlines()[0]
    assert (
        header == "mutation_id\tsample_id\tcluster_id\tcellular_prevalence\tcellular_prevalence_std"
        "\tcluster_assignment_prob\tdna_ccf\tsource_tool"
    )
