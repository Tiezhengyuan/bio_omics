#! /usr/bin/bash
APP="uv --directory=/home/yuan/bio/antibody_omics run abomics"

# epitope virtual mapping (view_pdb_chain.pdb_group max = 241)
parallel -j8 ${APP} pdb_epi ::: {0..241}
parallel -j8 ${APP} uniprot_epi ::: {0..241}