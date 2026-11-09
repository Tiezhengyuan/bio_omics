#! /usr/bin/bash
# env-abomics ; bash bin/3_pdb_align.sh
APP="uv --directory=/home/yuan/bio/antibody_omics run abomics"

echo "PDB antibody V/D/J-region alignments and labeling (COMPLEX2)"
# range covers meta_pdb.pdb_group max (0..258); each step skips already-processed entries
parallel -j8 ${APP} align_vdj ::: {0..258}
parallel -j8 ${APP} align_vfrag ::: {0..258}
parallel -j8 ${APP} align_vregion ::: {0..258}
parallel -j8 ${APP} align_dregion ::: {0..258}
parallel -j8 ${APP} align_jregion ::: {0..258}
parallel -j8 ${APP} label_antibody ::: {0..258}
