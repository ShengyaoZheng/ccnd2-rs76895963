#!/usr/bin/env python3
import argparse
import gzip
import math
import os

import numpy as np
import openpyxl
import pandas as pd
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

TITLE = "Pleiotropic trade-off at rs76895963: a low-frequency CCND2 cis-variant associated with lower type 2 diabetes risk and higher pituitary neoplasia risk"
BE = 0.1929


def clean_val(v):
    if v is None:
        return None
    if isinstance(v, (float, np.floating)):
        return None if np.isnan(v) else float(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.bool_,)):
        return bool(v)
    return v


def write_sheet(wb, name, df):
    ws = wb.create_sheet(name)
    ws.append(list(df.columns))
    for row in df.itertuples(index=False):
        ws.append([clean_val(v) for v in row])
    hfill = PatternFill(start_color="EAEAEA", end_color="EAEAEA", fill_type="solid")
    for cell in ws[1]:
        cell.font = Font(name="Calibri", size=10, bold=True, color="000000")
        cell.fill = hfill
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.font = Font(name="Calibri", size=10, color="000000")
    ws.freeze_panes = "A2"
    for j, col in enumerate(df.columns, 1):
        vals = [str(col)] + [str(x) for x in df.iloc[:, j - 1].head(80).tolist() if x is not None]
        width = min(max(12, max(len(s) for s in vals) + 2), 48)
        ws.column_dimensions[get_column_letter(j)].width = width
    return ws


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--esm2", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ddir = os.path.join(a.esm2, "derived_data")
    rdir = os.path.join(a.esm2, "results")

    cnt = pd.read_csv(os.path.join(ddir, "ccnd2_all_endpoints_counts.tsv"), sep="\t")
    cnt = cnt.sort_values("beta").reset_index(drop=True)
    quant_set = ("BMI_IRN", "WEIGHT_IRN", "HEIGHT_IRN")
    is_q = cnt["pheno"].isin(quant_set)
    ba = cnt["beta"] * BE
    sea = cnt["se"] * BE
    clo = cnt["ci_low"] * BE
    chi = cnt["ci_high"] * BE
    s1 = pd.DataFrame({
        "endpoint_id": cnt["pheno"],
        "endpoint_name": ["Dental pulpitis (primary care)" if p == "K11_PULPITIS_1_ONLYAVO" else n
                          for p, n in zip(cnt["pheno"], cnt["phenotype"])],
        "cases": cnt["num_cases"],
        "controls": cnt["num_controls"],
        "effect_scale": ["SD of IRN trait per rs76895963-G allele" if q else "log OR per rs76895963-G allele" for q in is_q],
        "beta_per_allele": ba,
        "SE_per_allele": sea,
        "CI_low_per_allele": clo,
        "CI_high_per_allele": chi,
        "P": cnt["p"],
        "q_global": cnt["q_glob"],
        "OR_per_allele": [None if q else v for q, v in zip(is_q, np.exp(ba))],
        "OR_lo_per_allele": [None if q else v for q, v in zip(is_q, np.exp(clo))],
        "OR_hi_per_allele": [None if q else v for q, v in zip(is_q, np.exp(chi))],
        "beta_per_SD_CCND2": cnt["beta"],
        "data_note": [("Case/control counts not present in the FinnGen R12 manifest; beta and CI are from FinnGen R12 summary statistics and phenotype label was verified against Risteys R12."
                       if p == "K11_PULPITIS_1_ONLYAVO" else
                       ("Quantitative trait (inverse-rank normalised): effect is in SD units per rs76895963-G allele and OR columns are left blank; sample size N is listed in cases and controls is 0 per FinnGen manifest."
                        if p in quant_set else ""))
                      for p in cnt["pheno"]],
    })
    s1["data_note"] = [x if x else None for x in s1["data_note"]]

    uk = pd.read_csv(os.path.join(ddir, "external_replication_panukb.tsv"), sep="\t")
    srcs = set(uk["source_file"] + ".tsv.bgz")
    fmap = dict(zip(uk["source_file"] + ".tsv.bgz", uk["phenotype_key"]))
    ncases, nctrls = {}, {}
    with gzip.open(os.path.join(ddir, "panukb_phenotype_manifest.tsv.bgz"), "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            fn = p[ix["filename"]]
            if fn in srcs:
                ncases[fmap[fn]] = int(p[ix["n_cases_EUR"]])
                nk = p[ix["n_controls_EUR"]]
                nctrls[fmap[fn]] = None if nk == "NA" else int(nk)
    uk["cases_EUR"] = [ncases.get(k) for k in uk["phenotype_key"]]
    uk["controls_EUR"] = [nctrls.get(k) for k in uk["phenotype_key"]]

    meta = pd.read_csv(os.path.join(rdir, "meta_replication.tsv"), sep="\t")
    extra_rows = []
    for _, r in meta.iloc[:3].iterrows():
        pk = {"FinnGen R12": "FinnGen_R12", "Pan-UKB phecode 227.3": "PanUKB_check", "Fixed-effect pool": "Pooled_FinnGen_PanUKB"}[r["cohort"]]
        if pk == "PanUKB_check":
            continue
        extra_rows.append(dict(phenotype_key=pk, description="Benign pituitary neoplasm (FinnGen R12)" if pk == "FinnGen_R12" else "Benign pituitary neoplasm (fixed-effect pooled)",
                               trait_type="FinnGen R12 cohort" if pk == "FinnGen_R12" else "fixed-effect meta-analysis",
                               source_file="FinnGen R12 CD2_BENIGN_PITUITARY_CRANIPHAR" if pk == "FinnGen_R12" else "FinnGen R12 + Pan-UKB phecode 227.3",
                               effect_allele="G", other_allele="T", beta_EUR=r["beta"], se_EUR=r["se"],
                               neglog10_pval_EUR=-math.log10(r["P"]), pval_EUR=r["P"],
                               OR_EUR=r["OR"], OR_l95=r["OR_l95"], OR_u95=r["OR_u95"],
                               low_confidence_EUR=False, cases_EUR=1893 if pk == "FinnGen_R12" else 2289,
                               controls_EUR=498455 if pk == "FinnGen_R12" else 917080))
    uk_out = uk.drop(columns=["low_confidence_EUR"])
    uk_out["low_confidence_EUR"] = False
    extra_df = pd.DataFrame(extra_rows)[list(uk_out.columns)]
    s2 = pd.concat([uk_out, extra_df], ignore_index=True)

    s3 = pd.read_csv(os.path.join(rdir, "mr_external_results.tsv"), sep="\t")
    s4 = pd.read_csv(os.path.join(rdir, "eqtl_sdY_sensitivity.tsv"), sep="\t")

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "README"
    readme_rows = [
        ("Online Resource 1 (ESM_1.xlsx)", None),
        ("Article title", TITLE),
        ("Journal", "Human Genetics"),
        ("Author", "Shengyao Zheng (sole author and corresponding author)"),
        ("Affiliation", "School of Public Health, Anhui Medical University, Hefei, Anhui 230032, China"),
        ("Corresponding e-mail", "15357702870@163.com"),
        ("ORCID", "0009-0003-0271-2909"),
        (None, None),
                ("Table S1", "All 44 phenome-wide significant FinnGen R12 endpoints for the CCND2 instrument (rs76895963; global q < 0.05). Primary estimates are per rs76895963-G allele: beta_per_allele, SE_per_allele, CI_low_per_allele and CI_high_per_allele are log OR per allele for binary endpoints and SD of the inverse-rank-normalised trait per allele for quantitative endpoints (column effect_scale states which). OR_per_allele, OR_lo_per_allele and OR_hi_per_allele are odds ratios (exp of beta and CI) given only for binary endpoints and left blank for quantitative traits (BMI_IRN, WEIGHT_IRN, HEIGHT_IRN). beta_per_SD_CCND2 is the single-instrument Wald ratio slope scaled per 1-SD pQTL association (beta_per_allele divided by the pQTL effect of 0.1929 SD per rs76895963-G allele); it is a scaled ratio estimate, not an established protein-mediated causal effect. Endpoints are ordered by beta_per_SD_CCND2 from most protective to most risk-increasing. For quantitative traits the FinnGen manifest reports sample size N in num_cases and 0 in num_controls (shown as cases = N, controls = 0). K11_PULPITIS_1_ONLYAVO has no case/control counts in the FinnGen R12 manifest (cells left blank). Statistics: single-variant Wald ratio with rs76895963 as the cis-pQTL instrument (UKB-PPP, n = 46,215); no hypothesis test beyond the reported Wald P value."),
        ("Table S2", "External replication of rs76895963-G in Pan-UKB (GRCh37 chr12:4,384,844, effect allele G, other allele T): the first 11 rows are Pan-UKB EUR estimates for the primary and secondary phenotypes (case and control counts from the Pan-UKB phenotype manifest; controls cells blank for continuous traits), and the last two rows give the FinnGen R12 index estimate and the fixed-effect inverse-variance meta-analysis of log ORs combining FinnGen R12 and Pan-UKB phecode 227.3. Columns named *_EUR hold beta, SE, P and OR for every row. Pan-UKB shares UK Biobank participants with the UKB-PPP pQTL exposure sample, so it is external to FinnGen but not independent of the exposure dataset."),
        ("Table S3", "External two-sample Mendelian randomisation of T2D (DIAGRAM 2018), height and BMI (GIANT 2018) on FinnGen R12 pituitary neoplasm (1,893 cases, 498,455 controls) after excluding variants within ±1 Mb of rs76895963 (chr12:3,275,678–5,275,678, GRCh38) from all exposure sets. beta and se are per-variant Wald-ratio MR estimates: log OR per log-odds unit of T2D liability for T2D and log OR per SD of liability for height and BMI. Rows give fixed-effect IVW, multiplicative random-effects IVW, weighted median, MR-Egger slope and MR-Egger intercept (for the intercept row, beta, se and pval refer to the intercept). Q, Q_df, Q_p and I2 refer to the IVW heterogeneity statistics and egg_intercept_p is the MR-Egger intercept P value (repeated across rows of the same exposure). Weighted-median SEs use 1,000 bootstrap draws with random seed 2026."),
        ("Table S4", "Sensitivity of pituitary eQTL coloc.abf to the expression phenotype standard deviation sdY. GTEx expression phenotypes are inverse-normal transformed (unit variance), which motivates the primary sdY = 1 setting; because the coloc.abf quantitative-effect prior standard deviation scales as 0.15 * sdY, PP.H4 also depends on sdY. Rows give PP_H4 and PP_H3 for all three pairings (pituitary eQTL vs plasma pQTL, FinnGen R12 T2D and FinnGen R12 pituitary neoplasm), three priors (p12 = 1e-6, 1e-5, 1e-4; p1 = p2 = 1e-4; 2,595 variants) and five sdY settings (estimated by coloc's sdY.est giving sdY_value about 0.468, or fixed at 0.6, 0.75, 0.85 and 1). Susie-based colocalisation (coloc.susie) uses z-scores and LD rather than sdY and is therefore invariant to these settings."),
        (None, None),
        ("Generated by", "ESM_2/upstream/09_build_esm1_tables.py from ESM_2/derived_data/ and ESM_2/results/"),
    ]
    for r in readme_rows:
        ws.append(list(r))
    for row in ws.iter_rows():
        for cell in row:
            cell.font = Font(name="Calibri", size=10, bold=(cell.row == 1 or str(cell.value or "").startswith("Table S")), color="000000")
            cell.alignment = openpyxl.styles.Alignment(wrap_text=True, vertical="top")
    ws.column_dimensions["A"].width = 20
    ws.column_dimensions["B"].width = 110

    write_sheet(wb, "Table S1", s1)
    write_sheet(wb, "Table S2", s2)
    write_sheet(wb, "Table S3", s3)
    write_sheet(wb, "Table S4", s4)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    wb.save(a.out)
    print("saved ESM_1.xlsx:", a.out, "rows:", len(s1), len(s2), len(s3), len(s4))


if __name__ == "__main__":
    main()
