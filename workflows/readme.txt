bio-omics pipeline scripts
CLI: uv run bomics <command>  (entry points in pyproject.toml; `abomics` kept as alias)

The number prefix is the global execution order: a script only depends on
scripts with smaller numbers. Every script header states its Requires / Next
dependencies and the src/pipelines module it drives.

############### layout
workflows/          numbered pipeline scripts, flat (global execution order)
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
bash workflows/10_pdb.sh          # 10. download raw -> pdb/meta_pdb -> compound/method/keyword -> protein -> bfactor
bash workflows/20_pdb_chain.sh    # 20. chainid -> chain_seq -> unique -> faa -> proseq -> type (requires 10)

# --- uniprot ---
bash workflows/30_uniprot.sh      # 30. download -> load -> annotations -> proseq -> blastdb -> blastp align (requires 20)

# --- antibody: one database per script ---
bash workflows/40_absd.sh         # 40. ABSD: download -> load -> record/source -> proseq
bash workflows/50_imgt.sh         # 50. IMGT: raw download -> INN -> GENE-DB -> igblast/blastp references
bash workflows/55_aacdb.sh        # 55. AACDB: download protein_table -> load
bash workflows/60_sabdab.sh       # 60. SAbDab: download summaries -> sabdab -> sabdab_chain
bash workflows/65_abybank.sh      # 65. abYbank: pull records -> load

# --- antibody: alignments (need the databases above) ---
bash workflows/70_pdb_align.sh    # 70. antibody numbering of PDB chains (requires 20, 50)
bash workflows/80_ab_align.sh     # 80. ABSD/IMGT-INN sequence alignments (requires 40, 50)

# --- antigen ---
bash workflows/90_epitope.sh      # 90. epitope mapping on pdb chains / uniprot (requires 20, 30)

############### utilities
bash tool/clean.sh                 # remove empty dirs under the output tree
bash tool/backup.sh mysql          # mysqldump COMPLEX2 + rsync (also: output-pdb, output-predict)
source tool/alias.sh               # aliases docker-db / db / bomics (add to ~/.bashrc)

############### setup
see tool/install_mysql.md, tool/migrate_mysql.txt, tool/install_env_simulate.txt,
tool/requirements.txt
