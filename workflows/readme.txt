bio-omics pipeline scripts
CLI: uv run bomics <command>  (entry points in pyproject.toml; `abomics` kept as alias)

The number prefix is the global execution order: a script only depends on
scripts with smaller numbers. Every script header states its Requires / Next
dependencies and the src/pipelines module it drives. The L0/L1/L2
sub-directories are a coarse grouping; within and across layers, always run
in numbered order and follow each script's Requires header.

############### layout
workflows/L0/       layer 0: 50_imgt, 55_aacdb, 60_sabdab, 65_abybank
workflows/L1/       layer 1: 10_pdb, 20_pdb_chain, 30_uniprot, 40_absd
workflows/L2/       layer 2: 70_pdb_align, 80_ab_align, 90_epitope
workflows/archived/ legacy pipelines (do not run)
tool/               utilities: alias.sh, backup.sh, clean.sh, test_env.py,
                    install_mysql.md, migrate_mysql.txt, install_env_simulate.txt,
                    requirements.txt

############### dependency graph  (a --> b means "a is required by b")
# 10_pdb --> 20_pdb_chain --+--> 30_uniprot --+--> 90_epitope
#            |              |                 |
#            +--------------+-----------------+
# 50_imgt --+--> 70_pdb_align <-- 20_pdb_chain
#           |
#           +--> 80_ab_align <-- 40_absd
# 55_aacdb, 60_sabdab, 65_abybank: no prerequisites (antibody databases)

############### data flow (run in numbered order)

# --- pdb ---
bash workflows/L1/10_pdb.sh        # 10. download raw -> pdb/meta_pdb -> compound/method/keyword -> protein -> bfactor
bash workflows/L1/20_pdb_chain.sh  # 20. chainid -> chain_seq -> unique -> faa -> proseq -> type (requires 10)

# --- uniprot ---
bash workflows/L1/30_uniprot.sh    # 30. download -> load -> annotations -> proseq -> blastdb -> blastp align (requires 20)

# --- antibody: one database per script ---
bash workflows/L1/40_absd.sh       # 40. ABSD: download -> load -> record/source -> proseq
bash workflows/L0/50_imgt.sh       # 50. IMGT: raw download -> INN -> GENE-DB -> igblast/blastp references
bash workflows/L0/55_aacdb.sh      # 55. AACDB: download protein_table -> load
bash workflows/L0/60_sabdab.sh     # 60. SAbDab: download summaries -> sabdab -> sabdab_chain
bash workflows/L0/65_abybank.sh    # 65. abYbank: pull records -> load

# --- antibody: alignments (need the databases above) ---
bash workflows/L2/70_pdb_align.sh  # 70. antibody numbering of PDB chains (requires 20, 50)
bash workflows/L2/80_ab_align.sh   # 80. ABSD/IMGT-INN sequence alignments (requires 40, 50)

# --- antigen ---
bash workflows/L2/90_epitope.sh    # 90. epitope mapping on pdb chains / uniprot (requires 20, 30)
                                   #     pdb_epi partitions by pdb_group; uniprot_epi by
                                   #     uniprot_proseq.seq_id ranges (chunk 10_000)

############### utilities
bash tool/clean.sh                 # remove empty dirs under the output tree
bash tool/backup.sh mysql          # mysqldump COMPLEX2 + rsync (also: output-pdb, output-predict)
source tool/alias.sh               # aliases docker-db / db / bomics (add to ~/.bashrc)

############### setup
see tool/install_mysql.md, tool/migrate_mysql.txt, tool/install_env_simulate.txt,
tool/requirements.txt
