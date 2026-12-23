#!/usr/bin/env bash
set -euo pipefail
DIR=$(cd "$(dirname "$0")" && pwd)
RFUN=${RSCRIPT:-Rscript}
PYFUN=${PYTHON:-python3}
mkdir -p "$DIR/results" "$DIR/results/logs"
"$RFUN" "$DIR/upstream/P1/01_coloc_abf.R" "$DIR" > "$DIR/results/logs/coloc_abf.log" 2>&1
"$RFUN" "$DIR/upstream/P1/05_eqtl_sdY_sensitivity.R" "$DIR" > "$DIR/results/logs/eqtl_sdy_sensitivity.log" 2>&1
"$RFUN" "$DIR/upstream/P1/02_susie_coloc.R" "$DIR" > "$DIR/results/logs/susie_coloc.log" 2>&1
"$PYFUN" "$DIR/upstream/P1/03_strict_instrument.py" --pqtl "$DIR/derived_data/OID31316_CCND2.tsv" --out "$DIR/results/ccnd2_strict_instruments.tsv" > "$DIR/results/logs/strict_instrument.log" 2>&1
"$PYFUN" "$DIR/upstream/P1/04_winners_curse.py" --pqtl "$DIR/derived_data/OID31316_CCND2.tsv" --out "$DIR/results/winners_curse.tsv" > "$DIR/results/logs/winners_curse.log" 2>&1
"$RFUN" "$DIR/R/00_external_mr_harmonise.R" > "$DIR/results/logs/external_harmonise.log" 2>&1
"$RFUN" "$DIR/R/01_external_mr.R" > "$DIR/results/logs/external_mr.log" 2>&1
"$RFUN" "$DIR/R/02_replication_meta.R" > "$DIR/results/logs/meta.log" 2>&1
for i in 1 2 3 4 5 6 7; do
  "$RFUN" "$DIR/R/fig${i}.R" > "$DIR/results/logs/fig${i}.log" 2>&1
done
"$RFUN" "$DIR/R/03_verify_numbers.R" > "$DIR/results/logs/verify_numbers.log" 2>&1
"$PYFUN" "$DIR/upstream/09_build_esm1_tables.py" --esm2 "$DIR" --out "$DIR/results/ESM_1.xlsx" > "$DIR/results/logs/esm1.log" 2>&1
echo "ALL RUN_ALL STEPS COMPLETED"
