#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 90. Epitope virtual mapping onto PDB chains and UniProt proteins
# Pipeline: src/pipelines/antigen/
# Requires: workflows/20_pdb_chain.sh (view_pdb_chain; pdb_group max = 241)
#           workflows/30_uniprot.sh
# Usage:    bash workflows/90_epitope.sh
# ---------------------------------------------------------------------------
# fail fast
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

parallel -j8 ${APP} pdb_epi ::: {0..241}
parallel -j8 ${APP} uniprot_epi ::: {0..241}