#! /usr/bin/python
import sys
import subprocess

pool = {
    #pdb
    'download_pdb': 'pdb.download_pdb',
    'download_cif': 'pdb.download_cif',
    'pdb': 'pdb.pdb',
    'meta_pdb': 'pdb.meta_pdb',
    'pdb_compound': 'pdb.pdb_compound',
    'pdb_method': 'pdb.pdb_method',
    'pdb_keyword': 'pdb.pdb_keyword',
    'pdb_chainid': 'pdb.pdb_chainid',
    'pdb_protein': 'pdb.pdb_protein',
    # pdb-analysis
    'meta_bfactor': 'pdb.meta_bfactor',
    'pdb_bfactor': 'pdb.pdb_bfactor',

    # pdb-chain
    'pdb_chain_seq': 'pdb.pdb_chain_seq',
    'unique_chain_seq': 'pdb.unique_chain_seq',
    'pdb_faa': 'pdb.pdb_faa',
    'pdb_chain_type': 'pdb.pdb_chain_type',
    'pdb_proseq': 'pdb.pdb_proseq',
    'chain_pdb': 'pdb.chain_pdb',

    # uniprot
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

    # antibody: ABSD (merged from antibody_omics)
    'download_absd': 'ABSD.download_absd',
    'absd': 'ABSD.absd',
    'absd_record': 'ABSD.absd_record',
    'absd_source': 'ABSD.absd_source',
    'absd_proseq': 'ABSD.absd_proseq',

    # antibody: IMGT
    'inn': 'IMGT.inn',
    'inn_seq': 'IMGT.inn_seq',
    'inn_region': 'IMGT.inn_region',
    'inn_cdomain': 'IMGT.inn_cdomain',
    'inn_vdomain': 'IMGT.inn_vdomain',
    'inn_cdr': 'IMGT.inn_cdr',
    'imgt_genelist': 'IMGT.imgt_genelist',
    'imgt_gene': 'IMGT.imgt_gene',
    'imgt_geneseq': 'IMGT.imgt_geneseq',
    'imgt_vquest_ref': 'IMGT.imgt_vquest_ref',
    'imgt_collect': 'IMGT.imgt_collect',

    # antibody: other database
    'aacdb': 'other.aacdb',
    'sabdab': 'other.sabdab',
    'sabdab_chain': 'other.sabdab_chain',
    'abybank': 'other.abybank',

    # antibody numbering of PDB chains
    'align_vdj': 'align.align_vdj',
    'align_vfrag': 'align.align_vfrag',
    'align_vregion': 'align.align_vregion',
    'align_dregion': 'align.align_dregion',
    'align_jregion': 'align.align_jregion',
    'label_antibody': 'align.label_antibody',
    # 'anarci': 'immune.anarci',

    # antibody sequences (ABSD, IMGT-INN)
    'ab_vdj': 'Ab.ab_vdj',
    'ab_vfrag': 'Ab.ab_vfrag',
    'ab_vregion': 'Ab.ab_vregion',
    'ab_dregion': 'Ab.ab_dregion',
    'ab_jregion': 'Ab.ab_jregion',

    # antibody epitope
    'pdb_epi': 'epitope.pdb_epi',
    'uniprot_epi': 'epitope.uniprot_epi',

    # collect contacts of antibody complexes
    'collect_distance': 'collect.collect_distance',

    # dynamics: equal_seq_rmsd moved to structure_profiling:
    #   see ~/bio/structure_profiling/src/pipelines/dynamics/equal_seq_rmsd.py
    #   run: sp equal_seq_rmsd (see ~/bio/structure_profiling/bin/5_qc.sh)

    # predict: af_params, af_msa, af_pred, af_summary, af_plddt, af_rmsd,
    # af_tmalign moved to structure_profiling:
    #   see ~/bio/structure_profiling/bin/6_predict.sh


    # design: predict_summary, predict_plddt, predict_contacts, dist_cdr
    # predict_dist / predict_sasa moved to denovo_design:
    #   see ~/bio/denovo_design/pipelines/

    # collect_ab_distance moved to complex_contacts:
    #   see ~/bio/complex_contacts/src/pipelines/collect_ab_distance.py

    #other
    'clean_empty': 'clean.clean_empty',
    'clean_predict': 'clean.clean_predict',
    'move': 'clean.move',
    'test': 'test',
    'test_ab': 'test_ab',
}

def main():
    # build cmd
    name = sys.argv[1] if len(sys.argv) > 1 else None


    cmd = ['python', '-m',]
    path_prefix = 'src.pipelines.'
    if name in pool:
        cmd.append(path_prefix + pool[name])
    else:
        print("\nError: The argument <module_name> is not defined.\n")
        print("Usage: python app.py <module_name> [pdb_group]\n")
        sys.exit(1)

    # pass arguments
    args = sys.argv[2:] if len(sys.argv) > 2 else []
    cmd += args
    print(f"Run python script: {cmd}")

    # run
    subprocess.run(cmd)

if __name__ == "__main__":
    main()