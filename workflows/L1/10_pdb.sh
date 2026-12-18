#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 10. PDB — download raw structures, load pdb/meta_pdb, annotations, B-factor
# Pipeline: src/pipelines/pdb/
# Requires: nothing (downloads raw PDB itself; needs ~500GB free space)
# Next:     workflows/L1/20_pdb_chain.sh
# Usage:    bash workflows/L1/10_pdb.sh
# ---------------------------------------------------------------------------
# fail fast; pipefail makes 'wget | gunzip | tar' style pipelines abort on any stage
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

# phase 1 -- download raw PDB (and mmCIF optionally)
echo "Download PDB data to the local..."
${APP} download_pdb
# ${APP} download_cif

# phase 2 -- load core tables
echo "Push PDB to table pdb"
${APP} pdb

echo "Detect pdb/cif file path into table meta_pdb"
${APP} meta_pdb

# phase 3 -- annotations (require meta_pdb)
echo "Retrieve annotations of compounds, method, and keywords..."
parallel -j8 ${APP} pdb_compound ::: {0..258}
parallel -j8 ${APP} pdb_method ::: {0..258}
parallel -j8 ${APP} pdb_keyword ::: {0..258}

echo "Download original proseq in fasta from PDB..."
parallel -j8 ${APP} pdb_protein ::: {0..258}

# phase 4 -- B-factor (require meta_pdb)
echo "Retrieve B-factor..."
parallel -j8 ${APP} meta_bfactor ::: {0..258}
parallel -j8 ${APP} pdb_bfactor ::: {0..258}
