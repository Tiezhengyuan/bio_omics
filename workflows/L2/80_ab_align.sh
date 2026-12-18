#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 80. Antibody sequence alignments: blastp + igblastp of ABSD / IMGT-INN seqs
# Pipeline: src/pipelines/antibody/ab/
# Requires: workflows/L1/40_absd.sh      (view_proseq source 'ABSD')
#           workflows/L0/50_imgt.sh      (view_proseq source 'IMGT-INN' + reference
#                                     databases for igblastp/blastp)
# Usage:    bash workflows/L2/80_ab_align.sh
# ---------------------------------------------------------------------------
# fail fast
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"

echo "Sequence alignments: Blastp + IgBlastp"
# ab_vdj covers the full view_proseq; region steps cover the smaller subsets
parallel -j8 ${APP} ab_vdj ::: {0..400}
parallel -j8 ${APP} ab_vfrag ::: {0..360}
parallel -j8 ${APP} ab_vregion ::: {0..360}
parallel -j8 ${APP} ab_dregion ::: {0..360}
parallel -j8 ${APP} ab_jregion ::: {0..360}
