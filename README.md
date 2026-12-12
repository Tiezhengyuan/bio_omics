# bio_omics
Download, retrieve and process omics data, or biological informatics data from public database

Comprehensive Databases
- NCBI: genome database

Protein
- UniProt: protein database, https://www.expasy.org/resources/uniprotkb-swiss-prot
- PDB: protein structure bank, https://www.rcsb.org/
- AlphaFold Protein Structure Database, https://alphafold.ebi.ac.uk/

RNA
- miRBase: mircoRNA database, https://www.mirbase.org/
- RNACentral: non-coding RNA squence database, https://rnacentral.org/

Antibody
- IEDB: Immune Epitope Database, https://www.iedb.org/
- IMGT: THE INTERNATIONAL IMMUNOGENETICS INFORMATION SYSTEM, https://www.imgt.org/
- ABSD: Antibody Sequence Databse, https://absd.pasteur.cloud/


See the help documents of example coding at https://www.fbridges.com/pipeline/bio_omics.

https://www.iedb.org/downloader.php?file_name=doc/epitope_full_v3.zip


## data model
ETL data processing is composed of some steps including downloads, retrieval, organization, combination, integration, enrichment, formation. This packages focus on downloads, retrieval, and combination of omics data.
It is suggested that the data model would be consistent. Data are organized by entity namely protein, or antigen. An example of data is showed as the below. Here the pair 'key' defines unique identifier of this entity. "ID" is automatically created. Retrieved data are pushed as one key-value. 
Note:
- Abundant data are possible and to be allowed.
- The key-value is defined by this corresponding database source.
- Used for Integration rather than enrichment. Therefore, data combination or aggregation is not recommended.
- Data from various source could be different or invalid. Those would be validated in the afterwards step rather than this step.
```
{
    "ID": "79541",
    "key": "H0YED9",
    "UniProt_SwissProt": {
        ....
    },
    "NCBI": {
        ....
    },
    "PDB": {
        ....
    },
    ....    
}
```


# Development

refresh install and start mysql database
```
docker compose down -v

sudo rm -rf ~/bio/mysql/*

docker compose up -d
```

# antibody_omics (merged)

Antibody sequences, labeling, numbering, etc. The former
`~/bio/antibody_omics` repository was merged into this repository
(git history preserved).

Antibody databases covered:
- IEDB, IMGT, ABSD, SABDab, AbyBank, AACDB

### usage

Run antibody pipelines with the `abomics` command (same dispatcher as `bomics`):
```
uv run abomics <pipeline name> [...]
# e.g.
uv run abomics align_vdj 0
uv run abomics imgt_genelist
```

Batch scripts are in `bin/`:
```
bash bin/0_download.sh     # IMGT/AACDB downloads
bash bin/1a_ab_absd.sh     # ABSD pipelines
bash bin/1b_ab_imgt.sh     # IMGT pipelines
bash bin/1c_ab_other.sh    # SABDab/AbyBank/AACDB pipelines
bash bin/2_ab_align.sh     # antibody numbering (igblast/align)
bash bin/3_pdb_align.sh    # PDB antibody labeling
bash bin/4_epitope.sh      # epitope mapping
```

test the antibody environment (env vars, paths, tools, database):
```
uv run test-env-ab
```

