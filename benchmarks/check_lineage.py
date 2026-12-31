"""Compare the fixed tumor-cohort retrieval rule against public cell-line labels."""

import argparse
from collections import Counter
from pathlib import Path

from build_rna import models

from flyby.references import _cohorts, compare_cohorts

# Predefined broad tissue groupings. Unmapped predictions count as misses.
CODES = {
    "Lung": "LUAD LUSC SCLC NET_LUNG NEC_LUNG_LARGECELL",
    "Breast": "BRCA",
    "Lymphoid": "BL B_ALL T_ALL CLL CTCL DLBC FL HCL HL MCL MM",
    "Myeloid": "CML LAML MDS MPN",
    "Esophagus/Stomach": "ESCA STAD",
    "Bowel": "COAD READ NET_RECTAL",
    "Ovary/Fallopian Tube": "OV",
    "CNS/Brain": "ATRT CRANIO DIPG EPN GBM LGG MBL MENINGIOMA",
    "Skin": "SKCM BCC cSCC NEC_MERKEL",
    "Head and Neck": "ACINIC ADCC HNSC NPC",
    "Bladder/Urinary Tract": "BLCA",
    "Pancreas": "PAAD NET_PANCREAS",
    "Kidney": "KICH KIRC KIRP WILMS",
    "Uterus": "UCS UCEC",
    "Liver": "LIHC HEPB",
    "Peripheral Nervous System": "NBL",
    "Bone": "SARC_EWS SARC_OS SARC_CHON SARC_CHOR",
    "Soft Tissue": "SARC",
    "Thyroid": "THCA MTC",
    "Cervix": "CESC",
    "Prostate": "PRAD",
    "Pleura": "MESO",
    "Biliary Tract": "CHOL GBC",
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("sources", type=Path)
    parser.add_argument("registry", type=Path)
    parser.add_argument("--marker-table", type=Path)
    args = parser.parse_args()
    genes, codes, _, _ = _cohorts()
    tissue = {}
    for code in codes:
        matches = [
            (len(prefix), label)
            for label, group in CODES.items()
            for prefix in group.split()
            if code == prefix or code.startswith(prefix + "_")
        ]
        tissue[code] = max(matches)[1] if matches else None
    meta, data = models(args.sources, args.registry, set(genes), args.marker_table)
    total, hit, top5 = Counter(), Counter(), Counter()
    for line, label in meta.oncotree_lineage.items():
        if label not in CODES:
            continue
        result = compare_cohorts(data.loc[line, genes].to_dict())
        labels = [tissue[m["cohort"]] for m in result["matches"]]
        group = result["status"]
        total[group] += 1
        hit[group] += int(label in labels[:1])
        top5[group] += int(label in labels)
    for status in sorted(total):
        print(status, total[status], hit[status], top5[status])


if __name__ == "__main__":
    main()
