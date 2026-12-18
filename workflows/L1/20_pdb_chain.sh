#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 20. PDB chains — split structures into chains, export chain sequences
# Pipeline: src/pipelines/pdb/
# Requires: workflows/L1/10_pdb.sh       (tables pdb, meta_pdb + raw structures)
# Next:     workflows/L1/30_uniprot.sh, workflows/L2/70_pdb_align.sh,
#           workflows/L2/90_epitope.sh
# Usage:    bash workflows/L1/20_pdb_chain.sh
# ---------------------------------------------------------------------------
# fail fast
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

# phase 1 -- identify chains (require table pdb)
parallel -j8 ${APP} pdb_chainid ::: {0..241}

# phase 2 -- chain sequences
# retrieve sequences by chain (require pdb_chainid)
parallel -j8 ${APP} pdb_chain_seq ::: {0..241}
# deduplicate chain sequences
${APP} unique_chain_seq

# phase 3 -- export
# export sequences in faa
parallel -j8 ${APP} pdb_faa ::: {0..241}
# parse pdb_chain_seq.chain_seq with pro_seq.seq_id
${APP} pdb_proseq

# phase 4 -- annotate chain type (require meta_pdb)
parallel -j8 ${APP} pdb_chain_type ::: {0..241}

# phase 5 -- retrieve pdb files by chain (need pdb_chain_seq and pdb_chainid)
parallel -j8 ${APP} chain_pdb ::: {0..241}
