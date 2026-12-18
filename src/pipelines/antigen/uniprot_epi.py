'''
requirements:
    - workflows/L1/30_uniprot.sh (tables uniprot, uniprot_proseq)
    - epitope predictor projects ready (epi_ann_dir / epi_rnn_dir / epi_esm_dir in .env)
example: 
    - parallel -j8 bomics uniprot_epi ::: {0..241}
    - bomics uniprot_epi 0
partition:
    - by uniprot_proseq.seq_id ranges: chunk_size * group_no (like antibody/ab/ab_vdj),
      NOT pdb_group; {0..241} x chunk_size 10_000 covers the current max seq_id 1,549,471
functions:
    - epitope mapping of uniprot-sprot proteins (full-length uniprot.pro_seq)
    - per-protein fasta written into output_protein_dir, predictors ANN/RNN/ESM
    - records go to table uniprot_epi (uniprot_acc, predictor, relative_outdir)
'''
import json
from bioomics.helper import *
from bioomics import ProcessFasta
from bioomics.antigen import EpitopeMapping

def seq_id_range(params):
    min_id = int(params['chunk_size']) * int(params['group_no'])
    max_id = min_id + int(params['chunk_size'])
    return min_id, max_id

@header
def validate_dir_row(params, meta):
    group_no = params['group_no']
    table_name = params['table_name']
    col_name = 'relative_outdir'
    min_id, max_id = seq_id_range(params)
    # scan no existing files
    print(f"Scan {table_name}.{col_name}, group={group_no}.", end=' ')
    query = f"""
        SELECT S.{col_name}
        FROM {table_name}  S
        LEFT JOIN uniprot_proseq UP ON S.uniprot_acc = UP.uniprot_acc
        WHERE UP.seq_id >= {min_id} AND UP.seq_id < {max_id}
    ;"""
    rows = QueryComplex(params['verbose']).list_data(query)
    del_pool = []
    for row in rows:
        _dir = params['output_protein_dir'] / row[col_name]
        if not _dir.is_dir():
            del_pool.append(row[col_name])
    
    # delete rows
    DeleteComplex(params['verbose']).remove_null_rows(table_name, col_name, del_pool)

def retrieve(params, meta):
    min_id, max_id = seq_id_range(params)
    table_name = params['table_name']
    predictor = params['predictor']
    query = f"""
        WITH tmp AS (
            SELECT uniprot_acc FROM {table_name}
            WHERE predictor = '{predictor}'
        )
        SELECT U.uniprot_acc, U.pro_seq AS seq
        FROM uniprot_proseq UP
        LEFT JOIN uniprot U ON UP.uniprot_acc = U.uniprot_acc
        WHERE UP.seq_id >= {min_id} AND UP.seq_id < {max_id}
            AND U.pro_len >= 20
            AND U.pro_seq IS NOT NULL
            AND NOT EXISTS (
                SELECT 1 FROM tmp t
                WHERE U.uniprot_acc = t.uniprot_acc
            )
    ;"""
    rows = QueryComplex(params['verbose']).list_data(query)
    meta[f"{predictor}_rows"] = len(rows)
    print(f"Retrieve {len(rows)} rows")
    return rows

def run(rows, params, meta):
    em = EpitopeMapping(params)
    for row in rows:
        acc = row['uniprot_acc']
        # output
        endpoint = Path(params['table_name']) / acc[:2] / acc
        output_dir = params['output_protein_dir'] / endpoint
        output_dir.mkdir(parents=True, exist_ok=True)
        
        # prepare query fasta
        faa_name = f"{acc}.faa"
        faa_file = output_dir / faa_name
        if params['overwrite'] or not faa_file.is_file():
            ProcessFasta(faa_file).one_seq(row['seq'], acc)
        
        # build settings
        json_file = output_dir / 'settings.json'
        if params['verbose'] or not json_file.is_file():
            settings = {
                "output_dir": str(output_dir),
                'query_fasta': str(faa_file),
                'chain_name': acc,
                'sizes': params['sizes'],
            }
            with open(json_file, 'w') as f:
                json.dump(settings, f, indent=4)
        
        #prediction
        done_txt = output_dir / params['predictor'] / 'DONE.txt'
        if not done_txt.exists():
            res = em.predict(json_file)
            if res == 0:
                meta[f"{params['predictor']}_good"] += 1
            else:
                meta[f"{params['predictor']}_fail"] += 1
        else:
            meta[f"{params['predictor']}_skip"] += 1

        # build record
        if done_txt.exists():
            relative_outdir = str(endpoint / params['predictor'])
            rec = (acc, params['predictor'], relative_outdir)
            print(f"Try to insert {rec}.")
            meta[f"{params['predictor']}_insertion"] += 1
            yield rec

if __name__ == "__main__":
    params.update({
        'overwrite': False,
        'chunk_size': 10_000,
        'epi_ann_dir': os.getenv('epi_ann_dir'),
        'epi_rnn_dir': os.getenv('epi_rnn_dir'),
        'epi_esm_dir': os.getenv('epi_esm_dir'),
        'sizes': [8, 12,],
        'table_name': 'uniprot_epi',
        'table_cols': ['uniprot_acc', 'predictor', 'relative_outdir',],
    }) 
    validate_dir_row(params, meta)
    
    for predictor in ('ANN', 'RNN', 'ESM'):
        params['predictor'] = predictor
        rows = retrieve(params, meta)
        record_iter = run(rows, params, meta)
        bc = BuildComplex(params['verbose'], params['chunk_size'])
        bc.insert_batch_records(record_iter, params['table_name'], params['table_cols'])

    footer(meta)
