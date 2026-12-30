"""Optional end-to-end HLA smoke test against a local IPD-IMGT/HLA release 3650 FASTA."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

from flyby import load_hla_panel, run
from flyby.sv import GRCH38_IMMUNE_LOCI

EXPECTED = ["HLA-A*01:01", "HLA-A*02:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:02"]


def check(fasta: str) -> None:
    refs = load_hla_panel(fasta, EXPECTED)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr6", "LN": 170000000}]}
    with TemporaryDirectory() as directory:
        path = Path(directory) / "synthetic.bam"
        with pysam.AlignmentFile(str(path), "wb", header=header) as out:
            for name in sorted(EXPECTED, key=lambda a: GRCH38_IMMUNE_LOCI[a[:5]][1]):
                for j in range(5):
                    for i in range(0, len(refs[name]) - 30, 30):
                        read = pysam.AlignedSegment()
                        read.query_name = f"{name}-{i}-{j}"
                        read.query_sequence = refs[name][i : i + 100]
                        read.query_qualities = [35] * len(read.query_sequence)
                        read.reference_id = 0
                        read.reference_start = GRCH38_IMMUNE_LOCI[name[:5]][1]
                        read.mapping_quality = 50
                        read.cigarstring = f"{len(read.query_sequence)}M"
                        out.write(read)
        pysam.index(str(path))
        profile = run(rna_bam=path, hla_fasta=fasta, output_dir=Path(directory) / "profile")
        calls = profile.hla_immune.alleles
        print([(a.allele, a.rna_reads, a.status) for a in calls])
        assert sorted(a.allele for a in calls) == sorted(EXPECTED)
        assert all(a.inferred and a.status == "unassessed" for a in calls)


if __name__ == "__main__":
    check(sys.argv[1])
