"""One-based inclusive immune loci on primary chromosomes."""

from collections.abc import Mapping
from pathlib import Path

from .cn import canonical_chrom
from .common import open_text, validate_build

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
    "VSIR": ("chr10", 73507316, 73533255),  # Ensembl 75 C10orf54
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


# Additional loci from Ensembl 75, GRCh37 primary assembly.
GRCH37_IMMUNE_LOCI.update(
    {
        "ADORA2A": ("chr22", 24_813_847, 24_838_328),
        "ADORA2B": ("chr17", 15_848_231, 15_879_060),
        "APLNR": ("chr11", 57_001_051, 57_004_709),
        "BTLA": ("chr3", 112_182_815, 112_218_408),
        "CALR": ("chr19", 13_049_392, 13_055_303),
        "CANX": ("chr5", 179_105_629, 179_157_926),
        "CASP8": ("chr2", 202_098_166, 202_152_434),
        "CD58": ("chr1", 117_057_157, 117_113_661),
        "CD74": ("chr5", 149_781_200, 149_792_492),
        "CTLA4": ("chr2", 204_732_509, 204_738_683),
        "ERAP1": ("chr5", 96_096_521, 96_143_803),
        "ERAP2": ("chr5", 96_211_643, 96_255_420),
        "FAS": ("chr10", 90_750_414, 90_775_542),
        "HAVCR2": ("chr5", 156_512_843, 156_569_880),
        "HLA-DPA1": ("chr6", 33_032_346, 33_048_552),
        "HLA-DPB1": ("chr6", 33_043_703, 33_054_978),
        "HLA-DQA1": ("chr6", 32_595_956, 32_614_839),
        "HLA-DQB1": ("chr6", 32_627_244, 32_636_160),
        "HLA-DRA": ("chr6", 32_407_619, 32_412_823),
        "HLA-DRB1": ("chr6", 32_546_546, 32_557_625),
        "HLA-E": ("chr6", 30_457_244, 30_461_982),
        "ICOS": ("chr2", 204_801_471, 204_826_300),
        "IDO1": ("chr8", 39_759_794, 39_785_963),
        "IFNAR1": ("chr21", 34_696_734, 34_732_168),
        "IFNAR2": ("chr21", 34_602_206, 34_637_980),
        "IFNGR1": ("chr6", 137_518_621, 137_540_586),
        "IFNGR2": ("chr21", 34_775_202, 34_851_655),
        "IRF1": ("chr5", 131_817_301, 131_826_490),
        "LAG3": ("chr12", 6_881_678, 6_887_621),
        "PDCD1": ("chr2", 242_792_033, 242_801_060),
        "PDIA3": ("chr15", 44_038_590, 44_065_477),
        "PSMB10": ("chr16", 67_968_405, 67_970_990),
        "PSMB8": ("chr6", 32_808_494, 32_812_480),
        "PSMB9": ("chr6", 32_811_913, 32_827_362),
        "SERPINB9": ("chr6", 2_887_500, 2_903_514),
        "SIGLEC7": ("chr19", 51_645_556, 51_656_783),
        "SOCS1": ("chr16", 11_348_262, 11_350_036),
        "SOCS3": ("chr17", 76_352_864, 76_356_158),
        "STAT1": ("chr2", 191_829_084, 191_885_686),
        "STAT2": ("chr12", 56_735_381, 56_753_939),
        "STAT3": ("chr17", 40_465_342, 40_540_586),
        "TAPBPL": ("chr12", 6_560_856, 6_575_683),
        "TNFRSF18": ("chr1", 1_138_888, 1_142_071),
        "TNFRSF4": ("chr1", 1_146_706, 1_149_518),
        "TNFSF4": ("chr1", 173_152_873, 173_176_452),
    }
)
# Additional loci from Ensembl 115, GRCh38 primary assembly.
GRCH38_IMMUNE_LOCI.update(
    {
        "ADORA2A": ("chr22", 24_417_879, 24_443_177),
        "ADORA2B": ("chr17", 15_945_130, 15_975_746),
        "APLNR": ("chr11", 57_233_577, 57_237_250),
        "BTLA": ("chr3", 112_461_067, 112_499_668),
        "CANX": ("chr5", 179_678_628, 179_731_641),
        "CD74": ("chr5", 150_401_637, 150_412_969),
        "CTLA4": ("chr2", 203_853_888, 203_873_965),
        "HAVCR2": ("chr5", 157_085_422, 157_142_869),
        "HLA-E": ("chr6", 30_489_503, 30_494_205),
        "ICOS": ("chr2", 203_936_763, 203_961_577),
        "IDO1": ("chr8", 39_902_275, 39_928_790),
        "IFNAR1": ("chr21", 33_324_387, 33_359_864),
        "IFNAR2": ("chr21", 33_205_282, 33_265_675),
        "LAG3": ("chr12", 6_772_360, 6_778_455),
        "PDCD1": ("chr2", 241_849_884, 241_858_894),
        "PDIA3": ("chr15", 43_746_394, 43_773_279),
        "SERPINB9": ("chr6", 2_887_169, 2_903_309),
        "SIGLEC7": ("chr19", 51_142_288, 51_153_658),
        "SOCS1": ("chr16", 11_249_101, 11_256_556),
        "SOCS3": ("chr17", 78_356_778, 78_360_930),
        "STAT2": ("chr12", 56_341_597, 56_360_274),
        "STAT3": ("chr17", 42_313_324, 42_388_568),
        "TAPBPL": ("chr12", 6_451_690, 6_466_517),
        "TNFRSF18": ("chr1", 1_203_508, 1_206_592),
        "TNFRSF4": ("chr1", 1_211_326, 1_214_153),
        "TNFSF4": ("chr1", 173_162_645, 173_477_583),
        "VSIR": ("chr10", 71_747_556, 71_773_608),
    }
)
GeneIntervals = Mapping[str, tuple[str, int, int]]


def gene_loci(build: str, custom: GeneIntervals | None = None) -> dict[str, tuple[str, int, int]]:
    result = dict(GRCH38_IMMUNE_LOCI if validate_build(build) == "GRCh38" else GRCH37_IMMUNE_LOCI)
    for name, (chrom, start, end) in (custom or {}).items():
        if start < 1 or end < start or not name or not chrom:
            raise ValueError(f"Invalid one-based gene interval for {name}")
        result[name.upper()] = (canonical_chrom(chrom), start, end)
    return result


def read_gene_bed(path: str | Path) -> dict[str, tuple[str, int, int]]:
    """One BED4 span per gene. Convert BED to inclusive coordinates once."""
    out = {}
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            chrom, start, end, gene, *_ = line.split()
            gene = gene.upper()
            if gene in out or int(start) < 0 or int(end) <= int(start):
                raise ValueError(f"Duplicate or invalid gene span: {gene}")
            out[gene] = (canonical_chrom(chrom), int(start) + 1, int(end))
    return out
