#! /usr/bin/bash
APP="uv --directory=/home/yuan/bio/antibody_omics run abomics"

echo "PDB antibody V/D/J-region alignments and labeling (COMPLEX2)"
parallel -j8 ${APP} align_vdj ::: {0..241}
parallel -j8 ${APP} align_vfrag ::: {0..241}
parallel -j8 ${APP} align_vregion ::: {0..241}
parallel -j8 ${APP} align_dregion ::: {0..241}
parallel -j8 ${APP} align_jregion ::: {0..241}
parallel -j8 ${APP} label_antibody ::: {0..241}
