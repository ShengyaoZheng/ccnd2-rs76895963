#!/usr/bin/env python3
import argparse
import os

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan", required=True)
    ap.add_argument("--hits", required=True)
    ap.add_argument("--instruments", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--coloc", required=True)
    ap.add_argument("--endpoints", required=True)
    ap.add_argument("--esm2", required=True)
    args = ap.parse_args()

    scan_meta = pd.read_csv(args.scan, sep="\t", usecols=["oid", "pheno"])
    n_tests = len(scan_meta)
    n_prot_scan = int(scan_meta.oid.nunique())
    n_ep_scan = int(scan_meta.pheno.nunique())
    del scan_meta
    ins = pd.read_csv(args.instruments, sep="\t")
    inst = ins[(ins.palindromic == 0) & (ins.F >= 10)]
    man = pd.read_csv(args.manifest, sep="\t")
    hits = pd.read_csv(args.hits, sep="\t")
    coloc = pd.read_csv(args.coloc, sep="\t")
    ep44 = pd.read_csv(args.endpoints, sep="\t")

    mhc = (hits.inst_chrom.astype(int) == 6) & (hits.inst_pos >= 25000000) & (hits.inst_pos <= 34000000)
    nonmhc = hits[~mhc]
    nonmhc_man = nonmhc[nonmhc.pheno.isin(set(man.phenocode))]
    n_coloc_ok = int((coloc.H4 >= 0.8).sum())

    assert len(inst) == 1736
    assert n_tests == 4074493 and n_prot_scan == 1637 and n_ep_scan == 2489
    assert len(hits) == 4880
    assert int((~mhc).sum()) == 3172
    assert len(nonmhc_man) == 3163
    assert len(coloc) == 3163
    assert n_coloc_ok == 1296
    assert set(nonmhc_man.apply(lambda r: f"{r.oid}__{r.pheno}", axis=1)) == set(coloc.pair)
    assert len(ep44) == 44 and int((ep44.k_inst == 1).sum()) >= 1
    assert int((ep44.num_cases.isna() | ep44.num_controls.isna()).sum()) == 1

    kv = [
        ("candidate_nonpal_proteins", int(len(inst))),
        ("proteins_in_scan", n_prot_scan),
        ("endpoints_scanned", n_ep_scan),
        ("tests_total", int(n_tests)),
        ("hits_qglob_005", int(len(hits))),
        ("mhc_range_chr6_start", 25000000),
        ("mhc_range_chr6_end", 34000000),
        ("hits_nonmhc", int((~mhc).sum())),
        ("nonmhc_hits_without_manifest_cases", int(len(nonmhc) - len(nonmhc_man))),
        ("coloc_pairs_tested", int(len(coloc))),
        ("coloc_pairs_h4_ge_080", n_coloc_ok),
        ("ccnd2_endpoints_q05", int(len(ep44))),
        ("ccnd2_coloc_pairs", int(ep44.num_cases.notna().sum())),
    ]
    pd.DataFrame(kv, columns=["metric", "value"]).to_csv(os.path.join(args.esm2, "derived_data", "scan_design_summary.tsv"), sep="\t", index=False)
    coloc_out = coloc[["pair", "nsnps", "H3", "H4", "top_pos", "top_rsid"]].copy()
    coloc_out.to_csv(os.path.join(args.esm2, "derived_data", "phenome_coloc_summary.tsv"), sep="\t", index=False)
    print("scan design summary and phenome coloc summary written")


if __name__ == "__main__":
    main()
