#!/usr/bin/env python3
import argparse
import os

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    cols = ["oid", "symbol", "pheno", "k", "k_inst", "beta", "se", "p", "Q", "Qdf", "Qp", "sign_conc"]
    scan = pd.read_csv(args.scan, sep="\t", usecols=cols + ["q_glob", "q_prot", "q_pheno"],
                       dtype={"oid": "str", "symbol": "str", "pheno": "str"})
    x = scan[(scan["oid"] == "OID31316") & (scan["q_glob"] < 0.05)].copy()
    x["ci_low"] = x["beta"] - 1.959963984540054 * x["se"]
    x["ci_high"] = x["beta"] + 1.959963984540054 * x["se"]
    man = pd.read_csv(args.manifest, sep="\t", usecols=["phenocode", "phenotype", "num_cases", "num_controls"])
    x = x.merge(man, left_on="pheno", right_on="phenocode", how="left").drop(columns=["phenocode"])
    x["inst_chrom"] = 12
    x["inst_pos"] = 4275678
    x["inst_rsid"] = "rs76895963"
    x["cases"] = x["num_cases"]
    x["ctrls"] = x["num_controls"]
    x["cases_man"] = x["num_cases"]
    keep = ["oid", "symbol", "pheno", "k", "k_inst", "beta", "se", "p", "Q", "Qdf", "Qp", "sign_conc",
            "q_glob", "q_prot", "q_pheno", "ci_low", "ci_high", "inst_chrom", "inst_pos", "inst_rsid",
            "phenotype", "num_cases", "num_controls", "cases_man", "cases", "ctrls"]
    x = x[keep]
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    x.to_csv(args.out, sep="\t", index=False)
    print("rows", len(x), "q_glob<0.05", (x["q_glob"] < 0.05).sum())


if __name__ == "__main__":
    main()