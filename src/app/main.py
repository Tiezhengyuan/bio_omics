#! /usr/bin/python
'''
CLI command pool: maps a command name to the module executed via `python -m`.
entry points (pyproject.toml): bomics / abomics -> app.main:main
example:
    - uv run bomics pdb
    - parallel -j8 uv run bomics pdb_chainid ::: {0..241}
'''
import sys
import subprocess

pool = {
    # ------------------------------------------------------------------ pdb
    'download_pdb': 'pdb.download_pdb',
    'download_cif': 'pdb.download_cif',
    'pdb': 'pdb.pdb',
    'meta_pdb': 'pdb.meta_pdb',
    'pdb_compound': 'pdb.pdb_compound',
    'pdb_method': 'pdb.pdb_method',
    'pdb_keyword': 'pdb.pdb_keyword',
    'pdb_chainid': 'pdb.pdb_chainid',
    'pdb_protein': 'pdb.pdb_protein',
    # pdb analysis
    'meta_bfactor': 'pdb.meta_bfactor',
    'pdb_bfactor': 'pdb.pdb_bfactor',
    # pdb chains
    'pdb_chain_seq': 'pdb.pdb_chain_seq',
    'unique_chain_seq': 'pdb.unique_chain_seq',
    'pdb_faa': 'pdb.pdb_faa',
    'pdb_chain_type': 'pdb.pdb_chain_type',
    'pdb_proseq': 'pdb.pdb_proseq',
    'chain_pdb': 'pdb.chain_pdb',

    # -------------------------------------------------------------- uniprot
    'download_uniprot': 'uniprot.download_uniprot',
    'uniprot': 'uniprot.uniprot',
    'uniprot_keyword': 'uniprot.uniprot_keyword',
    'uniprot_dbxrefs': 'uniprot.uniprot_dbxrefs',
    'uniprot_feature': 'uniprot.uniprot_feature',
    'uniprot_proseq': 'uniprot.uniprot_proseq',
    'uniprot_align_db': 'uniprot.uniprot_align_db',
    'uniprot_af': 'uniprot.uniprot_af',
    'uniprot_af_rmsd': 'uniprot.uniprot_af_rmsd',
    'meta_blastp5': 'uniprot.meta_blastp5',
    'align_uniprot': 'uniprot.align_uniprot',

    # ------------------------------------------------- antibody: ABSD (merged from antibody_omics)
    'download_absd': 'antibody.absd.download_absd',
    'absd': 'antibody.absd.absd',
    'absd_record': 'antibody.absd.absd_record',
    'absd_source': 'antibody.absd.absd_source',
    'absd_proseq': 'antibody.absd.absd_proseq',

    # ------------------------------------------------- antibody: IMGT
    'inn': 'antibody.imgt.inn',
    'inn_seq': 'antibody.imgt.inn_seq',
    'inn_region': 'antibody.imgt.inn_region',
    'inn_cdomain': 'antibody.imgt.inn_cdomain',
    'inn_vdomain': 'antibody.imgt.inn_vdomain',
    'inn_cdr': 'antibody.imgt.inn_cdr',
    'imgt_genelist': 'antibody.imgt.imgt_genelist',
    'imgt_gene': 'antibody.imgt.imgt_gene',
    'imgt_geneseq': 'antibody.imgt.imgt_geneseq',
    'imgt_vquest_ref': 'antibody.imgt.imgt_vquest_ref',
    'imgt_collect': 'antibody.imgt.imgt_collect',

    # ------------------------------------------------- antibody: other databases
    'aacdb': 'antibody.db.aacdb',
    'sabdab': 'antibody.db.sabdab',
    'sabdab_chain': 'antibody.db.sabdab_chain',
    'abybank': 'antibody.db.abybank',

    # ------------------------------------------------- antibody: numbering of PDB chains
    'align_vdj': 'antibody.align.align_vdj',
    'align_vfrag': 'antibody.align.align_vfrag',
    'align_vregion': 'antibody.align.align_vregion',
    'align_dregion': 'antibody.align.align_dregion',
    'align_jregion': 'antibody.align.align_jregion',
    'label_antibody': 'antibody.align.label_antibody',
    # 'anarci': 'antibody.immune.anarci',

    # ------------------------------------------------- antibody: sequences (ABSD, IMGT-INN)
    'ab_vdj': 'antibody.ab.ab_vdj',
    'ab_vfrag': 'antibody.ab.ab_vfrag',
    'ab_vregion': 'antibody.ab.ab_vregion',
    'ab_dregion': 'antibody.ab.ab_dregion',
    'ab_jregion': 'antibody.ab.ab_jregion',

    # ------------------------------------------------- antibody: contacts of antibody complexes
    'collect_distance': 'antibody.contact.collect_distance',

    # ------------------------------------------------- antigen: epitope
    'pdb_epi': 'antigen.pdb_epi',
    'uniprot_epi': 'antigen.uniprot_epi',

    # features moved to sibling projects:
    #   dynamics / predict / design -> ~/bio/structure_profiling, ~/bio/denovo_design
    #   collect_ab_distance -> ~/bio/complex_contacts

    # ----------------------------------------------------------------- utils
    'qc': 'clean.qc',
    'clean_empty': 'clean.clean_empty',
    'clean_files': 'clean.clean_files',
    'clean_predict': 'clean.clean_predict',
    'move': 'clean.move',
    'test': 'test',
    'test_ab': 'test_ab',
}


def main():
    # build cmd
    name = sys.argv[1] if len(sys.argv) > 1 else None

    cmd = ['python', '-m']
    path_prefix = 'src.pipelines.'
    if name in pool:
        cmd.append(path_prefix + pool[name])
    else:
        print("\nError: The argument <command> is not defined.\n")
        print("Usage: uv run bomics <command> [args]\n")
        sys.exit(1)

    # pass arguments
    args = sys.argv[2:] if len(sys.argv) > 2 else []
    cmd += args
    print(f"Run python script: {cmd}")

    # run
    result = subprocess.run(cmd)
    # propagate the exit status of the pipeline module:
    # workflows/*.sh rely on it (set -e / parallel / wait detect failures)
    sys.exit(result.returncode)


if __name__ == "__main__":
    main()