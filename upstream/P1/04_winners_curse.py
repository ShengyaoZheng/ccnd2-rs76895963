#!/usr/bin/env python3
import argparse
import pandas as pd
from scipy import stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pqtl", required=True)
    ap.add_argument("--lead-pos", type=int, default=4275678)
    ap.add_argument("--p-select", type=float, default=5e-8)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = pd.read_csv(a.pqtl, sep="\t")
    lead = d[d.Pos == a.lead_pos].sort_values("Pval").iloc[0]
    z_obs = abs(float(lead.Beta) / float(lead.SE))
    c = float(stats.norm.isf(a.p_select / 2.0))
    rows = []
    for z0 in [5.6, 6.0, 7.0, 8.0, z_obs]:
        arg = c - z0
        ez = z0 + stats.norm.pdf(arg) / stats.norm.sf(arg)
        rows.append(dict(z_true=z0, E_z_given_selection=ez, inflation_pct=(ez - z0) / z0 * 100.0,
                         z_obs=z_obs, p_select_two_sided=a.p_select, z_cutoff=c))
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)
    print("winners curse lead inflation_pct:", rows[-1]["inflation_pct"])


if __name__ == "__main__":
    main()
