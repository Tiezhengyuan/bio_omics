#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 70. Antibody V/D/J-region alignment + labeling of PDB chains
# Pipeline: src/pipelines/antibody/align/
# Requires: workflows/L1/20_pdb_chain.sh (table pdb_faa, meta_pdb.pdb_group)
#           workflows/L0/50_imgt.sh      (igblastp/blastp V/D/J reference databases)
# Usage:    bash workflows/L2/70_pdb_align.sh
# ---------------------------------------------------------------------------
# fail fast
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

echo "PDB antibody V/D/J-region alignments and labeling (COMPLEX2)"
# range covers meta_pdb.pdb_group max (0..258); each step skips already-processed entries
parallel -j8 ${APP} align_vdj ::: {0..258}
parallel -j8 ${APP} align_vfrag ::: {0..258}
parallel -j8 ${APP} align_vregion ::: {0..258}
parallel -j8 ${APP} align_dregion ::: {0..258}
parallel -j8 ${APP} align_jregion ::: {0..258}
parallel -j8 ${APP} label_antibody ::: {0..258}
