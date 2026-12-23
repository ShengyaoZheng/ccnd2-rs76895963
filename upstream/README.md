# Upstream scripts and bundled inputs

- **Article title:** Pleiotropic trade-off at rs76895963: a low-frequency CCND2 cis-variant associated with lower type 2 diabetes risk and higher pituitary neoplasia risk
- **Journal name:** Human Genetics
- **Author:** Shengyao Zheng, School of Public Health, Anhui Medical University, Hefei, Anhui 230032, China; 15357702870@163.com

## Role of scripts

The offline `run_all.sh` at the package root runs the `P1/` core analyses plus external MR, meta-analysis, figures, numeric verification and Online Resource 1 assembly from bundled inputs (`derived_data/` and `upstream/inputs/`). The numbered scripts here record the upstream derivation from public raw releases:

- `00_build_instruments.py`: select lead cis-pQTL variants within ±500 kb windows using single-linkage position clustering (successive gaps < 1 Mb), MAF ≥ 0.01, P < 5 × 10⁻⁸ and biallelic rsID criteria; outputs candidate lead table `inputs/instruments.tsv` (2,044 lead assays across Olink protein assays, 1,736 non-palindromic F ≥ 10).
- `01_extract_finngen.py`: extract non-palindromic (F ≥ 10) instrument positions from all 2,489 FinnGen release 12 `.gz` endpoint files via tabix (`outcome/*.tsv.gz`).
- `02_phenome_scan.py`: run single-variant ratio meta-analysis and global/protein/endpoint Benjamini–Hochberg adjustment across the 2,489 extracted endpoint files. Matching to FinnGen positions and forward-strand alleles retains 1,637 protein assays across all 2,489 endpoints (4,074,493 tests; 99 of the 1,736 candidate non-palindromic lead positions are absent from the FinnGen R12 variant set). Running from raw files takes about 50 minutes on 4 CPUs. Full output verification is documented in `full_scan_repro.log`.
- `03_coloc_prepare.py`: prepare shared cis-window tables for phenome-wide colocalisation.
- `04_coloc_abf.R`: batch `coloc.abf` (p1 = p2 = 1e-4, sdY = 1 for standardised quantitative traits) over non-MHC protein–endpoint pairs with manifest case counts (3,163 pairs; frozen summary in `derived_data/phenome_coloc_summary.tsv`).
- `05_susie_prepare.py`: build EA-aligned 1000 Genomes EUR dosage correlation matrices into `inputs/susie/` (requires 1000 Genomes VCFs and external tools listed inside the script).
- `06_susie_coloc.R`: batch LD-regularised SuSiE colocalisation across screening pairs using `estimate_s_rss`, convergence enforcement and `estimate_residual_variance = FALSE`.
- `07_build_endocrine_axis.py`: derive the 12-row endocrine axis summary (`derived_data/endocrine_axis_summary.tsv`).
- `08_build_endpoint_table.py`: derive the 44 CCND2 endpoint rows from the scan result merged with the official FinnGen R12 manifest (`derived_data/ccnd2_all_endpoints_counts.tsv`; 43 of 44 have manifest case counts, `K11_PULPITIS_1_ONLYAVO` has none).
- `09_build_esm1_tables.py`: build Online Resource 1 (`ESM_1.xlsx`; runs offline inside `run_all.sh`).
- `10_build_scan_summary.py`: compute the scan design counters (`derived_data/scan_design_summary.tsv`) and phenome colocalisation summary (`derived_data/phenome_coloc_summary.tsv`) with internal consistency assertions from full scan outputs (so Fig. 1 reads all counters from data tables rather than hard-coded strings).

## Core offline scripts in `P1/`

- `01_coloc_abf.R`: recomputes all reported CCND2 cis colocalisation priors and pituitary eQTL `coloc.abf` analyses (`sdY = 1`).
- `02_susie_coloc.R`: recomputes all reported LD-regularised SuSiE fits and `coloc.susie` tables and PIP tables (`estimate_s_rss`, `estimate_residual_variance = FALSE`, convergence enforced, pair chosen by `which.max(PP.H4.abf)`).
- `03_strict_instrument.py`: verifies uniqueness of rs76895963 as the sole CCND2 cis instrument under MAF ≥ 0.01.
- `04_winners_curse.py`: computes conditional winner's-curse z-score inflation at the two-sided P = 5e-8 threshold (|Z| > 5.45131).
