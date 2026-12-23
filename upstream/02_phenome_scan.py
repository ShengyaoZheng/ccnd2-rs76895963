#!/usr/bin/env python3
import argparse
import glob
import gzip
import math
import os
from collections import defaultdict
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import chi2

COLS = ["oid", "symbol", "pheno", "k", "k_inst", "beta", "se", "p", "Q", "Qdf", "Qp", "sign_conc"]


def load_instruments(path):
    inst = [r for r in pd.read_csv(path, sep="\t", dtype=str).to_dict("records")
            if r["palindromic"] == "0" and float(r["F"]) >= 10]
    by_pos = defaultdict(list)
    for r in inst:
        r["beta"] = float(r["beta"])
        r["se"] = float(r["se"])
        r["chrom"] = str(r["chrom"]).replace("chr", "")
        r["pos"] = int(r["pos"])
        by_pos[(r["chrom"], r["pos"])].append(r)
    k_inst = defaultdict(int)
    for r in inst:
        k_inst[r["oid"] + "|" + r["symbol"]] += 1
    return inst, by_pos, k_inst


def one_pheno(args):
    fpath, out_path, by_pos, k_inst = args
    ep = os.path.basename(fpath)[:-len(".tsv.gz")]
    acc = defaultdict(list)
    with gzip.open(fpath, "rt") as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            recs = by_pos.get((p[1], int(p[2])))
            if not recs:
                continue
            ref = p[3].upper()
            alt = p[4].upper()
            try:
                bo = float(p[5])
                seo = float(p[6])
            except ValueError:
                continue
            if not (math.isfinite(bo) and math.isfinite(seo)) or seo <= 0:
                continue
            for r in recs:
                ea = r["ea"].upper()
                oa = r["oa"].upper()
                if alt == ea and ref == oa:
                    bo_s = bo
                elif ref == ea and alt == oa:
                    bo_s = -bo
                else:
                    continue
                acc[r["oid"] + "|" + r["symbol"]].append((r["beta"], r["se"], bo_s, seo))
    dedup = {}
    for prot, rows in acc.items():
        by_pair = {}
        for row in rows:
            key = (row[0], row[1], row[2], row[3])
            by_pair[key] = row
        dedup[prot] = list(by_pair.values())
    acc = dedup
    with open(out_path, "w") as out:
        out.write("\t".join(COLS) + "\n")
        for prot, rows in acc.items():
            ws = [(be ** 2) / (seo ** 2) for be, _, _, seo in rows]
            ratios = [bo / be for be, _, bo, _ in rows]
            sw = sum(ws)
            if sw <= 0:
                continue
            b = sum(w * r for w, r in zip(ws, ratios)) / sw
            se = sw ** -0.5
            z = b / se
            pv = math.erfc(abs(z) / math.sqrt(2))
            k = len(rows)
            qval = sum(w * (r - b) ** 2 for w, r in zip(ws, ratios))
            qp = float(chi2.sf(qval, k - 1)) if k > 1 else float("nan")
            same = sum(1 for r in ratios if (r > 0) == (b > 0))
            oid, sym = prot.split("|")
            out.write("\t".join(map(str, [oid, sym, ep, k, k_inst[prot], round(b, 6), round(se, 6),
                                          repr(pv), round(qval, 3), k - 1, qp, round(same / k, 3)])) + "\n")
    return ep


def bh(p):
    p = np.asarray(p, dtype=float)
    n = p.size
    q = np.empty(n)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.minimum(1.0, ranked)
    return q


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--instruments", required=True)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()
    root = os.path.abspath(args.root)
    inst, by_pos, k_inst = load_instruments(args.instruments)
    partdir = os.path.join(root, "res", "parts")
    os.makedirs(partdir, exist_ok=True)
    files = sorted(glob.glob(os.path.join(root, "outcome", "*.tsv.gz")))
    tasks = [(f, os.path.join(partdir, os.path.basename(f).replace(".tsv.gz", ".tsv")), by_pos, k_inst)
             for f in files]
    with Pool(args.threads) as pool:
        for _ in pool.imap_unordered(one_pheno, tasks, chunksize=4):
            pass
    dfs = [pd.read_csv(os.path.join(partdir, f), sep="\t",
                       dtype={"oid": "str", "symbol": "str", "pheno": "str"})
           for f in sorted(os.listdir(partdir))]
    df = pd.concat(dfs, ignore_index=True)
    df["q_glob"] = bh(df["p"].values)
    df["q_prot"] = df.groupby("oid", sort=False)["p"].transform(lambda x: pd.Series(bh(x.values), index=x.index))
    df["q_pheno"] = df.groupby("pheno", sort=False)["p"].transform(lambda x: pd.Series(bh(x.values), index=x.index))
    df = df.sort_values("p")
    out = os.path.join(root, "res", "mr_scan_finngen.tsv.gz")
    df.to_csv(out, sep="\t", index=False, compression="gzip")
    hits = df[df["q_glob"] < 0.05].copy()
    hits["ci_low"] = hits["beta"] - 1.959963984540054 * hits["se"]
    hits["ci_high"] = hits["beta"] + 1.959963984540054 * hits["se"]
    imap = {r["oid"]: r for r in inst}
    hits["inst_chrom"] = hits["oid"].map(lambda o: imap[o]["chrom"])
    hits["inst_pos"] = hits["oid"].map(lambda o: imap[o]["pos"])
    hits["inst_rsid"] = hits["oid"].map(lambda o: imap[o]["rsid"])
    hits.to_csv(os.path.join(root, "res", "hits_qglob005.tsv"), sep="\t", index=False)
    print("tests", len(df), "proteins", df["oid"].nunique(), "phenos", df["pheno"].nunique(), flush=True)
    print("q_glob<0.05", len(hits), flush=True)


if __name__ == "__main__":
    main()