#!/usr/bin/bash
# ---------------------------------------------------------------------------
# 50. IMGT — raw downloads, INN, GENE-DB, igblast/blastp reference databases
# Pipeline: src/pipelines/antibody/imgt/
# Requires: nothing (downloads raw IMGT data itself)
# Next:     workflows/L2/70_pdb_align.sh, workflows/L2/80_ab_align.sh
# Usage:    bash workflows/L0/50_imgt.sh
# ---------------------------------------------------------------------------
# fail fast; pipefail makes 'wget | gunzip | tar' abort on any failing stage
set -eo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
APP="uv --directory ${REPO_DIR} run bomics"
IMGT="https://www.imgt.org/download"
RAWDATA_DIR="/home/yuan/omics/rawdata"
SOURCE="IMGT"

# wait for background jobs; return non-zero if ANY of them failed
# (plain 'wait P1 P2 ...' only propagates the status of the last pid)
wait_jobs() {
    local fail=0 pid
    for pid in "$@"; do
        wait "$pid" || fail=1
    done
    return $fail
}

# ---------------------------------------------------------------------------
# phase 1 -- download raw data (wget -c skips completed files)
# ---------------------------------------------------------------------------

# V-QUEST reference directory (used by imgt_vquest_ref)
DB="V-QUEST"
OUTDIR="${RAWDATA_DIR}/${SOURCE}/${DB}/"
mkdir -p "${OUTDIR}"
wget -c "${IMGT}/${DB}/IMGT_V-QUEST_reference_directory.zip" -P "${OUTDIR}" && \
    unzip -o "${OUTDIR}/IMGT_V-QUEST_reference_directory.zip" -d "${OUTDIR}"

# 3Dstructure-DB (IMGT3DFlatFiles used by inn) + pMHContactFiles
DB="3Dstructure-DB"
OUTDIR="${RAWDATA_DIR}/${SOURCE}/${DB}/"
mkdir -p "${OUTDIR}"
files=(
    "${IMGT}/${DB}/IMGT3DNumComp.tgz"
    "${IMGT}/${DB}/IMGT3DFlatFiles.tgz"
    "${IMGT}/${DB}/pMHContactFiles.tgz"
)
# stream straight into tar; -c (continue) is meaningless with -O- (stdout)
for url in "${files[@]}"; do
    wget -qO- "${url}" | gunzip | tar xvf - -C "${OUTDIR}/"
done

# GENE-DB (used by imgt_genelist, imgt_gene, imgt_geneseq, imgt_collect)
DB="GENE-DB"
OUTDIR="${RAWDATA_DIR}/${SOURCE}/${DB}/"
mkdir -p "${OUTDIR}"
files=(
    "${IMGT}/${DB}/IMGTGENEDB-GeneList"
    "${IMGT}/${DB}/IMGTGENEDB-ReferenceSequences.fasta-AA-WithGaps-F%2BORF%2BinframeP"
    "${IMGT}/${DB}/IMGTGENEDB-ReferenceSequences.fasta-AA-WithoutGaps-F%2BORF%2BinframeP"
    "${IMGT}/${DB}/IMGTGENEDB-ReferenceSequences.fasta-nt-WithGaps-F%2BORF%2BinframeP"
    "${IMGT}/${DB}/IMGTGENEDB-ReferenceSequences.fasta-nt-WithoutGaps-F%2BORF%2BallP"
    "${IMGT}/${DB}/IMGTGENEDB-ReferenceSequences.fasta-nt-WithoutGaps-F%2BORF%2BinframeP"
)
# NOTE: wget saves percent-encoded names decoded (%2B -> +), so the files on
# disk match the IMGTGENEDB-ReferenceSequences.fasta-*-F+ORF+inframeP names
# opened by src/bioomics/antibody/imgt_genedb.py
for URL in "${files[@]}"; do
    wget -c "$URL" -P "${OUTDIR}/"
done

# ---------------------------------------------------------------------------
# phase 2 -- load IMGT/INN (parsed from 3Dstructure-DB flat files)
# ---------------------------------------------------------------------------
echo 'Data from IMGT/INN...'
${APP} inn
${APP} inn_seq

# identify INN sequences (independent: run in parallel)
${APP} inn_region &
P1=$!
${APP} inn_cdomain &
P2=$!
${APP} inn_vdomain &
P3=$!
${APP} inn_cdr &
P4=$!
wait_jobs $P1 $P2 $P3 $P4

# ---------------------------------------------------------------------------
# phase 3 -- load IMGT/GENE-DB (independent: run in parallel)
# ---------------------------------------------------------------------------
${APP} imgt_genelist &
P1=$!
${APP} imgt_gene &
P2=$!
${APP} imgt_geneseq &
P3=$!
wait_jobs $P1 $P2 $P3

# ---------------------------------------------------------------------------
# phase 4 -- build igblast/blastp reference databases (require phase 1 + 3)
# ---------------------------------------------------------------------------
${APP} imgt_vquest_ref &
P1=$!
${APP} imgt_collect &
P2=$!
wait_jobs $P1 $P2

# ---- optional ----
# multiple alignment with IMGT germline
# parallel -j4 ${APP} imgt_msa ::: {0..237}

