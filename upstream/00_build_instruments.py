#!/usr/bin/env python3
import argparse
import csv
import os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cis-dir", required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    p_thresh, cluster, maf_min = 5e-8, 1_000_000, 0.01
    out_rows = []
    with open(args.windows) as fh:
        for w in csv.DictReader(fh, delimiter="\t"):
            oid, sym = w["oid"], w["symbol"]
            f = os.path.join(args.cis_dir, f"{oid}_{sym}.tsv")
            if not os.path.exists(f):
                continue
            sig = []
            with open(f) as inp:
                hdr = inp.readline().rstrip("\n").split("\t")
                ix = {h: i for i, h in enumerate(hdr)}
                for line in inp:
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 12:
                        continue
                    try:
                        pv = float(p[ix["Pval"]])
                        beta = float(p[ix["Beta"]])
                        se = float(p[ix["SE"]])
                        maf = float(p[ix["ImpMAF"]])
                        pos = int(p[ix["Pos"]])
                    except ValueError:
                        continue
                    if pv >= p_thresh or maf < maf_min or se <= 0:
                        continue
                    ea, oa = p[ix["effectAllele"]].strip(), p[ix["otherAllele"]].strip()
                    rs_list = [x for x in p[ix["rsids"]].strip().split(",") if x.startswith("rs")]
                    if not rs_list or len(ea) != 1 or len(oa) != 1 or ea == oa:
                        continue
                    sig.append(dict(chrom=p[ix["Chrom"]], pos=pos, rsid=rs_list[0], ea=ea, oa=oa,
                                    beta=beta, se=se, p=pv, maf=maf,
                                    n=float(p[ix["N"]]) if p[ix["N"]] not in (".", "") else float("nan")))
            sig.sort(key=lambda x: x["pos"])
            clusters = []
            for s in sig:
                if clusters and s["pos"] - clusters[-1][-1]["pos"] < cluster:
                    clusters[-1].append(s)
                else:
                    clusters.append([s])
            for s in (min(c, key=lambda x: x["p"]) for c in clusters):
                out_rows.append(dict(oid=oid, symbol=sym, chrom=s["chrom"].replace("chr", ""), pos=s["pos"],
                                     rsid=s["rsid"], ea=s["ea"], oa=s["oa"], beta=s["beta"], se=s["se"],
                                     p=s["p"], maf=s["maf"], n=s["n"], F=round((s["beta"] / s["se"]) ** 2, 1),
                                     palindromic=int((s["ea"] + s["oa"]).upper() in ("AT", "TA", "CG", "GC"))))
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fields = ["oid", "symbol", "chrom", "pos", "rsid", "ea", "oa", "beta", "se", "p", "maf", "n", "F", "palindromic"]
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    print("lead instruments written:", len(out_rows))


if __name__ == "__main__":
    main()
