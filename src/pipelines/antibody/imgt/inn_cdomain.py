'''
example: 
    - bomics inn_cdomain
functions:
    - download data from IMGT
    - put data to table inn_cdomain
'''
from src.common.ab_helper import *
from bioomics.antibody import PullData

def build(data_iter, meta):
    for inn_data in data_iter:
        for chain in inn_data.get('chains', []):
            for domain in chain.get('c_domain', []):
                rec = (
                    chain['chain_id'],
                    domain.get("IMGT domain description"),
                    ','.join(domain.get("IMGT gene and allele", [])),
                    domain.get('seq'),
                    domain.get('seq_align'),
                )
                yield rec
                meta['records'] += 1


if __name__ == "__main__":
    params.update({
        'chunk_size': 50,
        'table_name': 'inn_cdomain',
        'table_cols': ['chain_id', 'domain_name', 'gene_allele', 'seq', 'seq_align',],
    })
    
    # empty table
    DeleteComplex(params['verbose']).empty_table(params['table_name'])
    
    # pull records from IMGT
    data_iter = PullData(params['imgt_dir'], meta).flat_inn()
    record_iter = build(data_iter, meta)

    # insertion
    bc = BuildComplex(params['verbose'], params['chunk_size'])
    bc.insert_batch_records(record_iter, params['table_name'], params['table_cols'])
    
    footer(meta)