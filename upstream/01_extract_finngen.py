#!/usr/bin/env python3
import argparse
import csv
import glob
import gzip
import os
from collections import defaultdict
from multiprocessing import Pool

import pysam

POS_BY_CHR = None
OUTDIR = None


def init_worker(pos_by_chr, outdir):
    global POS_BY_CHR, OUTDIR
    POS_BY_CHR = pos_by_chr
    OUTDIR = outdir


def one_file(fname):
    ep = os.path.basename(fname)[len("finngen_R12_"):-len(".gz")]
    outp = os.path.join(OUTDIR, ep + ".tsv.gz")
    tb = pysam.TabixFile(fname)
    rows = []
    for c, ps in POS_BY_CHR.items():
        for pos in ps:
            try:
                it = tb.fetch(c, pos - 1, pos)
            except (ValueError, KeyError):
                continue
            for line in it:
                p = line.rstrip("\n").split("\t")
                if int(p[1]) != pos:
                    continue
                rows.append((p[4], c, p[1], p[2], p[3], p[8], p[9], p[6], p[10]))
    tb.close()
    with gzip.open(outp, "wt") as fh:
        fh.write("rsid\tchr\tpos\tref\talt\tbeta\tse\tp\taf_alt\n")
        for x in rows:
            fh.write("\t".join(x) + "\n")
    return ep, len(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", required=True)
    ap.add_argument("--instruments", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    with open(a.instruments) as fh:
        inst = [r for r in csv.DictReader(fh, delimiter="\t")
                if r["palindromic"] == "0" and float(r["F"]) >= 10]
    pos_by_chr = defaultdict(list)
    for r in inst:
        pos_by_chr[str(r["chrom"]).replace("chr", "")].append(int(r["pos"]))
    pos_by_chr = {k: sorted(set(v)) for k, v in pos_by_chr.items()}
    files = sorted(f for f in glob.glob(os.path.join(a.release, "finngen_R12_*.gz"))
                   if not f.endswith(".tbi"))
    with Pool(a.threads, initializer=init_worker, initargs=(pos_by_chr, a.outdir)) as pool:
        done = 0
        for _, _ in pool.imap_unordered(one_file, files, chunksize=4):
            done += 1
            if done % 200 == 0:
                print(f"{done}/{len(files)}", flush=True)
    print("extracted", done, "endpoints", flush=True)


if __name__ == "__main__":
    main()
