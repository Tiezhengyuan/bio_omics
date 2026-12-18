'''
requirments:
    - aligner igblast is ready. 
    - aligner blastp is ready.
    - database for igblastp and blastp alignment is ready
example: current total antibody 3,507,107
    - parallel -j8 bomics ab_vdj ::: {0..400}
    - bomics ab_vdj 0
functions:
    - igblastp against IMGT v-region
    - blastp against IMGT d/j-region
    - put meta data to table ab_vdj
'''

from bioomics.helper import *
from bioomics import ProcessIgblast, ProcessBlast, ProcessFasta

@header
def retrieve(params, meta):
    min_id = int(params['chunk_size']) * int(params['group_no'])
    max_id = min_id + int(params['chunk_size'])
    table_name = params['table_name']
    # skip only rows already present under the same (proseq_name, seq_id) key;
    # a bare seq_id NOT IN() would wrongly mask sequences whose numeric id
    # collides with any other row (proseq_* tables each have their own id space)
    query = f"""
        SELECT v.proseq_name, v.seq_id, v.seq
        FROM view_proseq v
        WHERE v.seq_id >= {min_id} AND v.seq_id < {max_id}
            AND v.seq IS NOT NULL
            AND v.source IN ('ABSD', 'IMGT-INN')
            AND NOT EXISTS(
                SELECT 1 FROM {table_name} t
                WHERE t.proseq_name = v.proseq_name
                    AND t.seq_id = v.seq_id
            )
    ;"""
    rows = QueryComplex(params['verbose']).list_data(query)
    meta['rows'] = len(rows)
    return rows

def run(rows, params, meta):
    for row in rows:
        proseq_name = row['proseq_name']
        seq_id = str(row['seq_id'])
        item = {
            'proseq_name': proseq_name,
            'seq_id': seq_id,
        }

        # output
        endpoint = Path(params['table_name']) / proseq_name / seq_id[:3] / seq_id
        outdir = params['output_protein_dir'] / endpoint
        outdir.mkdir(parents=True, exist_ok=True)

        # prepare query fasta
        faa_name = f"{seq_id}.faa"
        query_fa = outdir / faa_name
        ProcessFasta(query_fa).one_seq(row['seq'], seq_id)
        item['query_faa'] = str(endpoint / faa_name)

        # v-region using igblastp
        outfmt = 3
        outfile_name = f"{seq_id}.vregion.igblastp{outfmt}"
        aln_file = outdir / outfile_name
        if params['overwrite'] or not aln_file.is_file():
            c = ProcessIgblast(params['igblast_dir'], params['verbose'])
            status = c.igblastp(query_fa, params['db_vregion'], aln_file, outfmt)
            meta[f'vregion_{status}'] += 1
        else:
            meta['vregion_skip'] += 1
        if aln_file.is_file():
            item['v_aln'] = str(endpoint / outfile_name)

        # d-region using blastp
        outfmt = 5
        outfile_name = f"{seq_id}.dregion.blastp{outfmt}"
        aln_file = outdir / outfile_name
        if params['overwrite'] or not aln_file.is_file():
            c = ProcessBlast(None, params['verbose'])
            status = c.blastp(query_fa, params['db_dregion'], aln_file, outfmt)
            meta[f'dregion_{status}'] += 1
        else:
            meta['dregion_skip'] += 1
        if aln_file.is_file():
            item['d_aln'] = str(endpoint / outfile_name)

        # j-region using blastp
        outfmt = 5
        outfile_name = f"{seq_id}.jregion.blastp{outfmt}"
        aln_file = outdir / outfile_name
        if params['overwrite'] or not aln_file.is_file():
            c = ProcessBlast(None, params['verbose'])
            status = c.blastp(query_fa, params['db_jregion'], aln_file, outfmt)
            meta[f'jregion_{status}'] += 1
        else:
            meta['jregion_skip'] += 1
        if aln_file.is_file():
            item['j_aln'] = str(endpoint / outfile_name)

        rec = [item.get(col) for col in params['table_cols']]
        yield tuple(rec)

if __name__ == "__main__":
    params.update({
        'overwrite': False,
        'chunk_size': 10_000,
        'igblast_dir': Path(os.getenv("igblast_dir")),
        'db_vregion': os.getenv("db_vregion"),
        'db_dregion': os.getenv("db_dregion"),
        'db_jregion': os.getenv("db_jregion"),
        'table_name': 'ab_vdj',
        'table_cols': ['proseq_name', 'seq_id', 'query_faa', \
            'v_aln', 'd_aln', 'j_aln',],
    }) 
    rows = retrieve(params, meta)
    # igblastp agaist IMGT V/D/J-region
    record_iter = run(rows, params, meta)

    # put meta data to table meta_pdb_igblastp
    bc = BuildComplex(params['verbose'])
    bc.insert_batch_records(record_iter, params['table_name'], params['table_cols'])

    footer(meta)
