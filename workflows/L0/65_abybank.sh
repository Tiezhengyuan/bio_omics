#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 65. abYbank — pull records from abYbank, load table abybank
# Pipeline: src/pipelines/antibody/db/abybank.py
# Requires: nothing (abybank pulls records from the web itself)
# Usage:    bash workflows/L0/65_abybank.sh
# ---------------------------------------------------------------------------
# fail fast
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

echo "Try to load data of database abYbank"
${APP} abybank