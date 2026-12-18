#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 40. ABSD — download raw ABS files, load tables, map proseq ids
# Pipeline: src/pipelines/antibody/absd/
# Requires: nothing (downloads raw data itself)
# Next:     workflows/L2/80_ab_align.sh
# Usage:    bash workflows/L1/40_absd.sh
# ---------------------------------------------------------------------------
# fail fast
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

# phase 1 -- download raw data
${APP} download_absd

# phase 2 -- load table absd
${APP} absd

# phase 3 -- load records and sources (independent: run in parallel)
echo "Try to put data of database ABSD into database"
parallel -j8 ${APP} absd_record ::: {1..57}
parallel -j8 ${APP} absd_source ::: {1..57}

# phase 4 -- parse seq_id in proseq_* tables
${APP} absd_proseq

