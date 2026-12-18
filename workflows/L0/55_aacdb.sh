#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 55. AACDB — download protein_table.txt, load table aacdb
# Pipeline: src/pipelines/antibody/db/aacdb.py
# Requires: nothing
# Usage:    bash workflows/L0/55_aacdb.sh
# ---------------------------------------------------------------------------
# fail fast
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

# phase 1 -- download raw data (wget -c skips completed files)
RAWDATA_DIR="/home/yuan/omics/rawdata"
SOURCE="AACDB"
OUTDIR="${RAWDATA_DIR}/${SOURCE}/"
mkdir -p "${OUTDIR}"
wget -c "https://i.uestc.edu.cn/AACDB/data_zip/protein_table.txt" -P "${OUTDIR}"

# phase 2 -- load table aacdb (reads ${OUTDIR}/protein_table.txt)
echo "Try to load data of database AACDB"
${APP} aacdb