#!/usr/bin/env python3
import argparse
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd
import pysam

ACGT = set("ACGT")
COLS_OUT = ["pos", "snp", "rsid", "ea", "oa", "beta", "se", "maf", "n1", "bo", "seo", "af_alt", "n2", "s2"]
NMAP = {}


def prep_oid(task):
    oid, symbol, lo, hi, pairs, cis_dir = task
    try:
        x = pd.read_csv(f"{cis_dir}/{oid}_{symbol}.tsv", sep="\t",
                        usecols=["Chrom", "Pos", "rsids", "effectAllele", "otherAllele", "Beta", "Pval", "SE", "N", "ImpMAF"])
    except Exception as e:
        return [(oid, symbol, p, 0, f"cis_read_err:{repr(e)[:80]}") for p in pairs]
    x = x[x["effectAllele"].isin(ACGT) & x["otherAllele"].isin(ACGT)]
    x = x[x["effectAllele"] != x["otherAllele"]]
    x["Pos"] = pd.to_numeric(x["Pos"], errors="coerce")
    x = x[x["Pos"].between(lo, hi)].copy()
    x = x.sort_values("Pval", kind="mergesort").drop_duplicates("Pos", keep="first")
    x = x.sort_values("Pos").reset_index(drop=True)
    x["maf"] = pd.to_numeric(x["ImpMAF"], errors="coerce")
    x = x[(x["maf"] >= 0.01) & (x["maf"] <= 0.5)].copy()
    for c in ["Beta", "SE", "N"]:
        x[c] = pd.to_numeric(x[c], errors="coerce")
    x = x[np.isfinite(x["Beta"]) & (x["SE"] > 0) & np.isfinite(x["SE"]) & np.isfinite(x["N"])].copy()
    x["chrom_s"] = x["Chrom"].astype(str).str.replace("chr", "", regex=False)
    x = x[["chrom_s", "Pos", "rsids", "effectAllele", "otherAllele", "Beta", "SE", "maf", "N"]]
    x.columns = ["chrom_s", "pos", "rsid1", "ea", "oa", "beta", "se", "maf", "n1"]
    out_log = []
    if len(x) < 100:
        return [(oid, symbol, p, 0, "exposure_lt100") for p in pairs]
    for pheno in pairs:
        try:
            tb = pysam.TabixFile(REL + f"/finngen_R12_{pheno}.gz")
        except Exception as e:
            out_log.append((oid, symbol, pheno, 0, f"tabix_open_err:{repr(e)[:60]}"))
            continue
        rows = []
        try:
            for c, grp in x.groupby("chrom_s"):
                for line in tb.fetch(c, max(0, int(grp["pos"].min()) - 1), int(grp["pos"].max())):
                    q = line.split("\t")
                    if len(q) < 11:
                        continue
                    try:
                        rows.append((q[0].replace("chr", ""), int(q[1]), q[2].upper(), q[3].upper(),
                                     float(q[8]), float(q[9]), float(q[10])))
                    except ValueError:
                        continue
        except Exception as e:
            tb.close()
            out_log.append((oid, symbol, pheno, 0, f"tabix_fetch_err:{repr(e)[:60]}"))
            continue
        tb.close()
        if not rows:
            out_log.append((oid, symbol, pheno, 0, "outcome_empty"))
            continue
        o = pd.DataFrame(rows, columns=["chrom_s", "pos", "ref", "alt", "bo", "seo", "af_alt"])
        o = o[o["ref"].isin(ACGT) & o["alt"].isin(ACGT) & (o["ref"] != o["alt"])]
        o = o[np.isfinite(o["bo"]) & (o["seo"] > 0) & np.isfinite(o["seo"])]
        o = o[(o["af_alt"] > 0.01) & (o["af_alt"] < 0.99)]
        o = o.drop_duplicates(["chrom_s", "pos"], keep="first")
        m = x.merge(o, on=["chrom_s", "pos"], how="inner")
        if len(m) == 0:
            out_log.append((oid, symbol, pheno, 0, "no_shared_snp"))
            continue
        same = (m["alt"] == m["ea"]) & (m["ref"] == m["oa"])
        flip = (m["ref"] == m["ea"]) & (m["alt"] == m["oa"])
        m = m[same | flip].copy()
        m["bo_al"] = np.where(same[same | flip], m["bo"], -m["bo"])
        m = m.sort_values("pos").reset_index(drop=True)
        if len(m) < 100:
            out_log.append((oid, symbol, pheno, len(m), "lt100"))
            continue
        out = pd.DataFrame({
            "pos": m["pos"].astype(int), "snp": m["rsid1"].fillna("").astype(str),
            "rsid": m["rsid1"].fillna("").astype(str), "ea": m["ea"], "oa": m["oa"],
            "beta": m["beta"], "se": m["se"], "maf": m["maf"], "n1": m["n1"].astype("int64"),
            "bo": m["bo_al"], "seo": m["seo"], "af_alt": m["af_alt"],
            "n2": int(NMAP[pheno][0]), "s2": round(float(NMAP[pheno][1]), 6)})[COLS_OUT]
        out.to_csv(f"{ROOT}/coloc/input/{oid}__{pheno}.tsv", sep="\t", index=False)
        out_log.append((oid, symbol, pheno, len(m), "ok"))
    return out_log


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--cis", required=True)
    ap.add_argument("--release", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    ROOT, REL = os.path.abspath(a.root), os.path.abspath(a.release)
    os.makedirs(ROOT + "/coloc/input", exist_ok=True)
    hits = pd.read_csv(ROOT + "/res/hits_qglob005.tsv", sep="\t")
    hits["inst_pos"] = pd.to_numeric(hits["inst_pos"], errors="coerce")
    sp = hits[~((hits["inst_chrom"].astype(str) == "6") & hits["inst_pos"].between(25e6, 34e6))].copy()
    man = pd.read_csv(a.manifest, sep="\t")
    NMAP.update({r.phenocode: (int(r.num_cases) + int(r.num_controls), int(r.num_cases) / (int(r.num_cases) + int(r.num_controls)))
                 for r in man.itertuples(index=False)})
    win = pd.read_csv(a.windows, sep="\t").set_index("oid")
    sp = sp[sp["pheno"].isin(NMAP)].copy()
    sp["lo"] = sp["oid"].map(win["lo"].astype(int))
    sp["hi"] = sp["oid"].map(win["hi"].astype(int))
    sp["symbol_w"] = sp["oid"].map(win["symbol"])
    tasks = []
    for oid, g in sp.groupby("oid"):
        phens = [p for p in g["pheno"].tolist() if not os.path.exists(f"{ROOT}/coloc/input/{oid}__{p}.tsv")]
        if phens:
            tasks.append((oid, g["symbol_w"].iloc[0], int(g["lo"].iloc[0]), int(g["hi"].iloc[0]), phens, os.path.abspath(a.cis)))
    with Pool(a.threads) as pool:
        with open(ROOT + "/coloc/prep_log.tsv", "w") as log:
            log.write("oid\tsymbol\tpheno\tn_snps\tstatus\n")
            for res in pool.imap_unordered(prep_oid, tasks, chunksize=4):
                for row in res:
                    log.write("\t".join(map(str, row)) + "\n")
                    log.flush()