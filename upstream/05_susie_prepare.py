#!/usr/bin/env python3
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ld_1000g as L

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def align_to_ea(ea, oa, ref, alt):
    ea, oa, ref, alt = str(ea).upper(), str(oa).upper(), str(ref).upper(), str(alt).upper()
    if {ea, oa} == {"A", "T"} or {ea, oa} == {"C", "G"}:
        return 0
    if alt == ea and ref == oa:
        return 1
    if ref == ea and alt == oa:
        return -1
    cea, coa = COMP.get(ea, ""), COMP.get(oa, "")
    if alt == cea and ref == coa:
        return 1
    if ref == cea and alt == coa:
        return -1
    return 0


def prepare_pair(oid, symbol, pheno, root, win, outdir):
    meta_p = os.path.join(outdir, f"{oid}__{pheno}.meta.tsv")
    r_p = os.path.join(outdir, f"{oid}__{pheno}.R.bin")
    d = pd.read_csv(os.path.join(root, "coloc", "input", f"{oid}__{pheno}.tsv"), sep="\t")
    d = d[d["rsid"].astype(str).str.match(r"^rs\d+$")].drop_duplicates("rsid").reset_index(drop=True)
    chrom = str(win.loc[oid, "chrom"])
    ids = d["rsid"].astype(str).tolist()
    lr = L.lift_region(chrom, int(d["pos"].min()), int(d["pos"].max()), flank=15000)
    if lr is None:
        return "liftover_failed"
    _, s37, e37 = lr
    reg = L.fetch_region_hg19(chrom, s37, e37, keep_ids=set(ids))
    present = [rs for rs in ids if rs in reg]
    if len(present) < 50:
        return f"too_few_ld_variants={len(present)}"
    rows, kept_dos = [], []
    for rs in present:
        row = d.loc[d["rsid"] == rs].iloc[0]
        _, ref, alt, dos = reg[rs]
        sg = align_to_ea(row["ea"], row["oa"], ref, alt)
        if sg == 0:
            continue
        dos_ea = np.where(dos < 0, -1.0, np.where(sg == 1, dos, 2.0 - dos))
        valid = dos_ea >= 0
        af = dos_ea[valid].mean() / 2.0
        if af <= 0.01 or af >= 0.99:
            continue
        z_exp = float(row["beta"]) / float(row["se"])
        z_out = float(row["bo"]) / float(row["seo"])
        if not (np.isfinite(z_exp) and np.isfinite(z_out)):
            continue
        kept_dos.append(dos_ea)
        rows.append({"rsid": rs, "pos": int(row["pos"]), "ea": row["ea"], "oa": row["oa"],
                     "z_exp": z_exp, "z_out": z_out, "n1": float(row["n1"]), "n2": float(row["n2"]),
                     "beta_out": float(row["bo"]), "se_out": float(row["seo"])})
    if len(rows) < 50:
        return f"too_few_aligned={len(rows)}"
    m_out = pd.DataFrame(rows)
    R = L.ld_matrix(np.vstack(kept_dos)).astype(np.float32)
    os.makedirs(outdir, exist_ok=True)
    m_out.to_csv(meta_p, sep="\t", index=False)
    R.tofile(r_p)
    return f"ok n={len(m_out)}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    win = pd.read_csv(a.windows, sep="\t").set_index("oid")
    pairs = pd.read_csv(a.pairs, sep="\t")
    for r in pairs.itertuples(index=False):
        print(r.oid, r.symbol, r.pheno, prepare_pair(r.oid, r.symbol, r.pheno, a.root, win, a.outdir), flush=True)


if __name__ == "__main__":
    main()
