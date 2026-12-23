import os

import numpy as np
import pysam
from pyliftover import LiftOver

REF = os.environ.get("LD_REF_DIR", "ref")
S3 = "https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
CHAIN = os.path.join(REF, "GRCh38_to_GRCh37.chain.gz")
PANEL = os.path.join(REF, "1000G_phase3.panel")
_lo = None
_tb = {}
_eur_idx = {}


def liftover():
    global _lo
    if _lo is None:
        _lo = LiftOver(CHAIN)
    return _lo


def eur_samples():
    import pandas as pd
    p = pd.read_csv(PANEL, sep="\t")
    return set(p.loc[p["super_pop"] == "EUR", "sample"].astype(str))


def get_tb(chrom):
    chrom = str(chrom).replace("chr", "")
    if chrom not in _tb:
        tb = pysam.TabixFile(S3 % chrom)
        hdr = list(tb.header)
        ch = [h for h in hdr if h.startswith("#CHROM")][0].rstrip("\n").split("\t")
        samples = ch[9:]
        eur = eur_samples()
        _eur_idx[chrom] = [i for i, s in enumerate(samples) if s in eur]
        _tb[chrom] = tb
    return _tb[chrom], _eur_idx[chrom]


def parse_gt_field(gt):
    if gt in ("0|0", "0/0"):
        return 0
    if gt in ("0|1", "1|0", "0/1", "1/0"):
        return 1
    if gt in ("1|1", "1/1"):
        return 2
    return -1


def fetch_region_hg19(chrom, start37, end37, keep_ids=None):
    tb, eidx = get_tb(chrom)
    c = str(chrom).replace("chr", "")
    out = {}
    try:
        it = tb.fetch(c, max(0, start37 - 1), end37)
    except Exception:
        return out
    for line in it:
        f = line.rstrip("\n").split("\t")
        rid = f[2]
        if rid in (".", "") or (keep_ids is not None and rid not in keep_ids):
            continue
        gts = f[9:]
        dos = np.empty(len(eidx), dtype=np.int8)
        for k, ei in enumerate(eidx):
            gt = gts[ei]
            p = gt.find(":")
            if p >= 0:
                gt = gt[:p]
            dos[k] = parse_gt_field(gt)
        out[rid] = (int(f[1]), f[3].upper(), f[4].upper(), dos)
    return out


def lift_region(chrom, start38, end38, flank=50000):
    lo = liftover()
    c = str(chrom).replace("chr", "")
    def conv(p):
        r = lo.convert_coordinate("chr" + c, int(p), "-")
        if r:
            return r[0][0].replace("chr", ""), r[0][1]
        return None, None
    cs, s = conv(start38)
    ce, e = conv(end38)
    if s is None and e is None:
        for f in np.linspace(0, 1, 20):
            cc, pp = conv(int(start38 + f * (end38 - start38)))
            if pp is not None:
                s, cs = pp, cc
                break
        if s is None:
            return None
        e = s + (end38 - start38) + 2 * flank
    elif s is None:
        s, cs = e - (end38 - start38) - 2 * flank, ce
    elif e is None:
        e = s + (end38 - start38) + 2 * flank
    return (cs or c), max(0, int(s) - flank), int(e) + flank


def ld_matrix(X):
    Xf = X.astype(np.float64)
    for i in range(Xf.shape[0]):
        m = Xf[i] < 0
        if m.any():
            Xf[i, m] = Xf[i, ~m].mean() if (~m).any() else 0.0
    Xc = Xf - Xf.mean(axis=1, keepdims=True)
    sd = Xc.std(axis=1)
    sd[sd == 0] = 1.0
    Z = Xc / sd[:, None]
    R = (Z @ Z.T) / Xf.shape[1]
    np.fill_diagonal(R, 1.0)
    return R