#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 90. Epitope virtual mapping onto PDB chains and UniProt proteins
# Pipeline: src/pipelines/antigen/
# Requires: workflows/L1/20_pdb_chain.sh (view_pdb_chain; pdb_group max = 241)
#           workflows/L1/30_uniprot.sh
# Usage:    bash workflows/L2/90_epitope.sh
# ---------------------------------------------------------------------------
# fail fast
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

echo "Epitope mapping onto PDB chains (pdb_epi) and UniProt proteins (uniprot_epi)"
# pdb_epi partitions by meta_pdb.pdb_group; uniprot_epi partitions by
# uniprot_proseq.seq_id ranges (chunk 10_000) -- {0..241} covers both
# (pdb_group max = 241, proseq seq_id max ~1.55M)
parallel -j8 ${APP} pdb_epi ::: {0..241}
parallel -j8 ${APP} uniprot_epi ::: {0..241}