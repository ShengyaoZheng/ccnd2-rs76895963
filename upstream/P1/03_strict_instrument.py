#!/usr/bin/env python3
import argparse
import os

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pqtl", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = pd.read_csv(a.pqtl, sep="\t")
    d["F"] = (d.Beta / d.SE) ** 2
    d["MAF"] = np.minimum(d.ImpMAF, 1 - d.ImpMAF)
    s = d[(d.Pval < 5e-8) & (d.MAF >= 0.01)].sort_values("Pval")
    out = s[["Name", "rsids", "Chrom", "Pos", "effectAllele", "otherAllele",
             "ImpMAF", "MAF", "Beta", "SE", "Pval", "F", "N"]].copy()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False)
    print(out.to_string())


if __name__ == "__main__":
    main()