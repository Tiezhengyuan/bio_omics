#!/usr/bin/python
'''
requirments:
    - aligner igblast is ready. 
    - aligner blastp is ready.
    - database for igblastp and blastp alignment is ready
example: 
    - parallel -j8 bomics align_vdj ::: {0..258}
    - bomics align_vdj 0
functions:
    - igblastp against IMGT v-region
    - blastp against IMGT d/j-region
    - put meta data to table align_vdj
note:
    - Execution: Step into igblastp bin, and use absolute path
    - only consider model.id==0
'''

from src.common.ab_helper import *
from bioomics import ProcessIgblast, ProcessBlast

@header
def retrieve(params, meta):
    pdb_group = params['group_no']
    table_name = params['table_name']
    query = f"""
        SELECT F.pdb_id, F.model_no, F.relative_faa
        FROM pdb_faa F
        LEFT JOIN meta_pdb P ON F.pdb_id = P.pdb_id
        WHERE P.pdb_group = {pdb_group}
            AND F.relative_faa IS NOT NULL
            AND F.model_no = 0
            AND F.pdb_id NOT IN(
                SELECT pdb_id FROM {table_name}
            )
    ;"""
    rows = QueryComplex(params['verbose']).list_data(query)
    meta['rows'] = len(rows)
    return rows

def run(rows, params, meta):
    for row in rows:
        pdb_id = row['pdb_id']
        query_fa = params['output_pdb_dir'] / row['relative_faa']
        if not os.path.isfile(query_fa):
            meta['no_query_files'] += 1
            continue

        model_no = row['model_no']
        rec = [pdb_id, model_no, None, None, None,]
        endpoint = Path(params['table_name']) / pdb_id[:2] / pdb_id
        outdir = params['output_protein_dir'] / endpoint
        outdir.mkdir(parents=True, exist_ok=True)

        # v-region using igblastp
        outfmt = 3
        outfile_name = f"{pdb_id}_{model_no}.vregion.igblastp{outfmt}"
        aln_file = outdir / outfile_name
        if params['overwrite'] or not aln_file.is_file():
            c = ProcessIgblast(params['igblast_dir'], params['verbose'])
            status = c.igblastp(query_fa, params['db_vregion'], aln_file, outfmt)
            meta[f'vregion_{status}'] += 1
        else:
            meta['vregion_skip'] += 1
        if aln_file.is_file():
            rec[2] = str(endpoint / outfile_name)

        # d-region using blastp
        outfmt = 5
        outfile_name = f"{pdb_id}_{model_no}.dregion.blastp{outfmt}"
        aln_file = outdir /outfile_name
        if params['overwrite'] or not aln_file.is_file():
            c = ProcessBlast(None, params['verbose'])
            status = c.blastp(query_fa, params['db_dregion'], aln_file, outfmt)
            meta[f'dregion_{status}'] += 1
        else:
            meta['dregion_skip'] += 1
        if aln_file.is_file():
            rec[3] = str(endpoint / outfile_name)

        # j-region using blastp
        outfmt = 5
        outfile_name = f"{pdb_id}_{model_no}.jregion.blastp{outfmt}"
        aln_file = outdir / outfile_name
        if params['overwrite'] or not aln_file.is_file():
            c = ProcessBlast(None, params['verbose'])
            status = c.blastp(query_fa, params['db_jregion'], aln_file, outfmt)
            meta[f'jregion_{status}'] += 1
        else:
            meta['jregion_skip'] += 1
        if aln_file.is_file():
            rec[4] = str(endpoint / outfile_name)

        yield tuple(rec)



if __name__ == "__main__":
    params.update({
        'overwrite': False,
        'chunk_size': 50,
        'igblast_dir': Path(os.getenv("igblast_dir")),
        'db_vregion': os.getenv("db_vregion"),
        'db_dregion': os.getenv("db_dregion"),
        'db_jregion': os.getenv("db_jregion"),
        'table_name': 'align_vdj',
        'table_cols': ['pdb_id', 'model_no', 'v_aln', 'd_aln', 'j_aln'],
    }) 
    rows = retrieve(params, meta)
    # igblastp agaist IMGT V/D/J-region
    record_iter = run(rows, params, meta)

    # put meta data to table meta_pdb_igblastp
    bc = BuildComplex(params['verbose'], params['chunk_size'])
    bc.insert_batch_records(record_iter, params['table_name'], params['table_cols'])

    footer(meta)
