#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 60. SAbDab — download summary files, load tables sabdab, sabdab_chain
# Pipeline: src/pipelines/antibody/db/
# Requires: nothing (sabdab downloads the summary files itself)
# Usage:    bash workflows/L0/60_sabdab.sh
# ---------------------------------------------------------------------------
# fail fast
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

# phase 1 -- download summary files + load table sabdab
echo "Try to load data of database SAbDab"
${APP} sabdab

# phase 2 -- parse summaries per chain (require table sabdab)
${APP} sabdab_chain
