#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 30. UniProt — download swiss-prot, load tables/annotations, blastp align
# Pipeline: src/pipelines/uniprot/
# Requires: workflows/L1/20_pdb_chain.sh (meta_blastp5 aligns PDB chains)
# Next:     workflows/L2/90_epitope.sh
# Usage:    bash workflows/L1/30_uniprot.sh
# ---------------------------------------------------------------------------
# fail fast; pipefail makes pipelines abort on any failing stage
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

# wait for background jobs; return non-zero if ANY of them failed
# (plain 'wait P1 P2 P3' only propagates the status of the last pid)
wait_jobs() {
    local fail=0 pid
    for pid in "$@"; do
        wait "$pid" || fail=1
    done
    return $fail
}

# phase 1 -- download uniprot_sprot raw data
${APP} download_uniprot

# phase 2 -- load table uniprot_acc
${APP} uniprot

# phase 3 -- load annotations (independent: run in parallel)
${APP} uniprot_keyword &
P1=$!
${APP} uniprot_dbxrefs &
P2=$!
${APP} uniprot_feature &
P3=$!
wait_jobs $P1 $P2 $P3

# phase 4 -- load sequences to proseq_400, proseq_1000 or proseq_long
echo 'load sequence to proseq_400, proseq_1000 or proseq_long'
${APP} uniprot_proseq

# phase 5 -- build blastp database
${APP} uniprot_align_db

# ---- optional: alphafold predictions ----
# ${APP} uniprot_af
# RMSD between chain pdb and uniprot prediction by alphafold
# parallel -j8 ${APP} uniprot_af_rmsd ::: {0..241}
# pLDDT of alphafold modelling
# ${APP} uniprot_alphafold_plddt

# phase 6 -- align PDB chains against uniprot references (requires 20_pdb_chain)
echo "Align against reference of uniprot using blastp"
parallel -j8 ${APP} meta_blastp5 ::: {0..241}
parallel -j8 ${APP} align_uniprot ::: {0..241}
