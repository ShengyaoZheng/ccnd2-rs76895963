#!/usr/bin/env python3
import argparse
import math
import os

import pandas as pd
import pysam

ENDPOINTS = [
    ("E4_ACROMEG", "Acromegaly / pituitary gigantism"),
    ("E4_HYPERPRO", "Hyperprolactinaemia"),
    ("E4_HYPERPIT", "Hyperfunction of pituitary"),
    ("CD2_BENIGN_PITUITARY_CRANIPHAR", "Benign pituitary neoplasm (index)"),
    ("CD2_BENIGN_ENDOCRINE_OTH", "Other benign endocrine neoplasm"),
    ("N14_AMENORRHEAPRIM", "Amenorrhoea"),
    ("E4_HYPERPARA", "Hyperparathyroidism"),
    ("E4_PARATHYRO", "Disorders of parathyroid gland"),
    ("M13_OSTEOPOROSIS", "Osteoporosis"),
    ("E4_ENDOGLAND", "Other endocrine gland disorders"),
    ("E4_HYPOPIT", "Hypopituitarism*"),
    ("E4_HYPOPARA", "Hypoparathyroidism"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    man = pd.read_csv(a.manifest, sep="\t").set_index("phenocode")
    rows = []
    for i, (ep, label) in enumerate(ENDPOINTS):
        path = os.path.join(a.release, f"finngen_R12_{ep}.gz")
        tb = pysam.TabixFile(path)
        got = None
        for line in tb.fetch("12", 4275677, 4275678):
            p = line.rstrip("\n").split("\t")
            if int(p[1]) == 4275678 and p[3].upper() == "G" and p[2].upper() == "T":
                got = p
                break
        tb.close()
        if got is None:
            raise RuntimeError(f"rs76895963 G allele not found in {ep}")
        bo, seo, pv = float(got[8]), float(got[9]), float(got[6])
        nc = int(man.loc[ep, "num_cases"])
        nk = int(man.loc[ep, "num_controls"])
        rows.append(dict(endpoint=ep, label=label, order=i + 1, cases=nc, controls=nk,
                         beta_allele=bo, se_allele=seo, OR=math.exp(bo),
                         OR_lo=math.exp(bo - 1.959963984540054 * seo),
                         OR_hi=math.exp(bo + 1.959963984540054 * seo), P=pv,
                         sig=(i < 10)))
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)
    print("wrote", a.out, len(rows), "endpoints")


if __name__ == "__main__":
    main()
