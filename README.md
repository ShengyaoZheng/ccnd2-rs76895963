# Online Resource 2: Reproducibility and Code Package

- **Article title:** Pleiotropic trade-off at rs76895963: a low-frequency CCND2 cis-variant associated with lower type 2 diabetes risk and higher pituitary neoplasia risk
- **Journal name:** Human Genetics
- **Author names:** Shengyao Zheng (sole author)
- **Affiliation and e-mail address of the corresponding author:** School of Public Health, Anhui Medical University, Hefei, Anhui 230032, China; 15357702870@163.com
- **ORCID:** 0009-0003-0271-2909

## Contents

This package reproduces the colocalisation, LD-regularised SuSiE fine-mapping, strict cis-instrument test, winner's-curse calculation, external two-sample Mendelian randomisation (MR), FinnGen–Pan-UKB replication meta-analysis, all seven main figures and Online Resource 1 (`ESM_1.xlsx`) directly from bundled derived summary tables, including coloc.abf sdY sensitivity for pituitary eQTL (written to `results/eqtl_sdY_sensitivity.tsv` and exported as Table S4 in `ESM_1.xlsx`).

- `run_all.sh`: one-command offline entry point.
- `upstream/P1/`: core statistical analyses that read bundled inputs (`01_coloc_abf.R`, `02_susie_coloc.R`, `03_strict_instrument.py`, `04_winners_curse.py`, `05_eqtl_sdY_sensitivity.R`).
- `R/`: external MR harmonisation (`00_external_mr_harmonise.R`), external MR (`01_external_mr.R`), replication meta-analysis (`02_replication_meta.R`), figure scripts (`fig1.R`–`fig7.R`), plotting palette/theme/helpers (`00_palette.R`–`04_connect.R`) and numeric cross-checks (`03_verify_numbers.R`).
- `upstream/`: numbered scripts (`00`–`10`) used to derive the bundled inputs from raw public releases; scripts `00`–`03`, `05`, `07` and `08` require external raw FinnGen/1000 Genomes/GTEx files or internet access and are not part of the offline `run_all.sh` chain. `09_build_esm1_tables.py` runs offline inside `run_all.sh`. `upstream/inputs/` holds frozen SNP lists and LD matrices used for LD calculation; `upstream/README.md` gives full provenance, and `upstream/full_scan_repro.log` records a prior full raw-to-scan reproduction (all 2,489 outcome files and the 4,074,493-row scan table matched character-for-character and bit-for-bit).
- `derived_data/`: bundled summary statistics, external MR harmonised/reference tables, CCND2 canonical gene-model coordinates and frozen endocrine summary inputs. The reference table `derived_data/mr_external_reference.tsv` is used by `R/03_verify_numbers.R` to assert that recomputed MR estimates match within 1e-12.
- `results/` and `reproduced_figures/`: outputs produced by `run_all.sh` (results tables, `ESM_1.xlsx`, run logs and reproduced figures in EPS, TIFF and preview PNG).

## Reproducibility instructions

Requirements: R 4.6.2 (packages coloc 5.2.3, susieR 0.14.2, TwoSampleMR 0.7.14, data.table, ggplot2 4.0.4, cowplot 1.2.0, ggforce 0.6.0, ragg) and Python 3.12 (numpy, pandas, scipy, openpyxl).

```bash
RSCRIPT=/path/to/Rscript PYTHON=/path/to/python3 bash run_all.sh
```

Runtime is approximately 5–6 minutes on a standard CPU machine (LD-regularised SuSiE and 1,000-bootstrap weighted-median MR dominate). Bootstrap random seed is fixed to 2026. The pipeline enforces SuSiE convergence (`estimate_residual_variance = FALSE`, LD regularisation via `estimate_s_rss`, `max_iter = 1000` with a single 5,000-iteration retry before stopping on failure) and runs 15 strict numeric assertions (15 PASS lines followed by all numeric checks passed) in `R/03_verify_numbers.R`, writing results to `results/logs/verify_numbers.log` and ending with `all numeric checks passed`.

## Methods alignment notes

- `coloc.abf` uses explicit priors `p1 = 1e-4`, `p2 = 1e-4` and `p12` in `{1e-6, 1e-5, 1e-4}` with `sdY = 1` for standardised quantitative phenotypes (inverse-normal transformed to unit variance in UKB-PPP and GTEx). Because coloc.abf prior width scales with `sdY`, `05_eqtl_sdY_sensitivity.R` additionally computes PP.H4 across coloc's estimated `sdY` and fixed `sdY` values of 0.6, 0.75, 0.85 and 1 (Table S4); `coloc.susie` uses z-scores and LD and is invariant to `sdY`.
- SuSiE uses regularised external 1000 Genomes EUR LD (`estimate_s_rss` regularisation) and pairs are summarised by maximum `PP.H4.abf` (`which.max`).
- External MR aligns outcome allele frequencies to the exposure effect allele before palindromic filtering (palindromic variants retained only if `|EAF_exposure - EAF_outcome_aligned| <= 0.2`), retains 268, 3,266 and 930 instruments after harmonisation for T2D, height and BMI and excludes all instruments within ±1 Mb of rs76895963 on explicit GRCh38 coordinates (leaving k = 264, 3,260 and 930 respectively), and fits IVW (fixed and multiplicative random effects), weighted median and MR-Egger via TwoSampleMR.

## Integrity check

Verify file integrity with `sha256sum -c CHECKSUMS.txt` (run from the package root; checksums cover all scripts, inputs and README files).
