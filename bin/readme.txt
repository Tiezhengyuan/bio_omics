bio-omics pipeline scripts
CLI: uv run bomics <command>  (entry points in pyproject.toml; `abomics` kept as alias)

############### data flow
# 0. download raw data (IMGT, AACDB, SAbDab, AbYbank, PDB, UniProt)
bash bin/0_download.sh

# 1-3. pdb: retrieve, split chains, annotate by antibody alignment
bash bin/1_pdb.sh
bash bin/2_pdb_chain.sh
bash bin/3_pdb_align.sh

# 4. uniprot: retrieve, annotate, blastp against pdb chains
bash bin/4_uniprot.sh

# 5a-5c. antibody: load ABSD, IMGT/INN + GENE-DB, other databases
bash bin/5a_ab_absd.sh
bash bin/5b_ab_imgt.sh
bash bin/5c_ab_other.sh

# 6. antibody sequence alignments (blastp + igblastp)
bash bin/6_ab_align.sh

# 7. epitope virtual mapping onto pdb chains / uniprot
bash bin/7_epitope.sh

############### utilities
bash bin/clean.sh         # remove empty dirs
bash bin/backup.sh mysql  # mysqldump COMPLEX2
bash bin/archived.sh      # archived legacy pipelines
bash bin/archived_ab.sh   # archived antibody pipelines

############### setup
see install_mysql.md, migrate_mysql.txt, install_env_simulate.txt, requirements.txt
