#!/usr/bin/python
'''
requirements:
    - table ab_vdj
example:
    - parallel -j4 uv run bomics ab_vregion ::: {0..360}
    - uv run bomics ab_vregion 0
function:
    - parse alignments and insert data into table ab_vregion
'''

from bioomics.helper import *
from bioomics import ParseIgblast

@header
def retrieve(params, meta):
    min_id = int(params['group_no']) * int(params['chunk_size'])
    max_id = min_id + int(params['chunk_size'])
    table_name = params['table_name']
    # join on the full key (proseq_name + seq_id): seq_id alone is ambiguous
    # across the proseq_* tables unioned in view_proseq
    query = f"""
        SELECT b.proseq_name, a.query_faa, a.v_aln
        FROM ab_vdj a
        JOIN view_proseq b ON b.proseq_name = a.proseq_name
            AND b.seq_id = a.seq_id
        WHERE a.seq_id >= {min_id} AND a.seq_id < {max_id}
            AND a.v_aln IS NOT NULL
            AND NOT EXISTS (
                SELECT 1 FROM {table_name} t
                WHERE t.proseq_name = a.proseq_name
                    AND t.query_id = a.seq_id
            )
    ;"""
    rows = QueryComplex(params['verbose']).list_data(query)
    meta['rows'] = len(rows)
    for row in rows:
        row['faa_file'] = os.path.join(params['output_protein_dir'], row['query_faa'])
        row['aln_file'] = os.path.join(params['output_protein_dir'], row['v_aln'])
        if os.path.isfile(row['faa_file']) and os.path.isfile(row['aln_file']):
            yield row

def build(rows, params, meta):
    records = []
    seen = set()
    for row in rows:
        c = ParseIgblast(row['aln_file'], row['faa_file'], params['verbose'])
        for hit in c.retrieve_hits():
            item = {'proseq_name': row['proseq_name'],
                'query_id': hit['query_id'],}
            if 'allele_name' in hit:
                allele_name, specie = hit['allele_name'].split('|')
                region_names = [i.replace('-IMGT', '') for i in hit.get('region_names', [])]
                item.update({
                    'allele_name': allele_name,
                    'specie': specie,
                    'gene_name': hit['gene_name'],
                    'gene_family': hit['gene_family'],
                    'chain_type': hit['chain_type'].upper(),
                    'isotype': hit['isotype'].upper(), 
                    'evalue': float(hit['e-value']),
                    'bit_score': float(hit['bits-score']),
                    'region_names': ','.join(region_names) if region_names else None,
                })
            rec = tuple([item.get(col) for col in params['table_cols']])
            if rec not in seen:
                seen.add(rec)
                records.append(rec)
                meta['regions'] += 1
    return records
 
if __name__ == "__main__":
    params.update({
        'chunk_size': 10_000,
        'table_name': 'ab_vregion',
        'table_cols': ['proseq_name', 'query_id', 'allele_name', 'specie', \
            'gene_name', 'gene_family', 'chain_type', 'isotype', \
            'evalue', 'bit_score', 'region_names',],
    })

    # parse alignments and build records
    rows = retrieve(params, meta)
    records = build(rows, params, meta)
    if records:
        print(f"Try to insert data into {params['table_name']}...")
        bc = BuildComplex(params['verbose'])
        bc.insert_batch_records(records, params['table_name'], params['table_cols'])

    footer(meta)