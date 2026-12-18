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

Batch scripts are in `workflows/`, grouped into L0/L1/L2 layers (number prefix
= global execution order — see `workflows/readme.txt` for the full dependency
graph):
```
bash workflows/L1/10_pdb.sh        # PDB: download, load, annotations
bash workflows/L1/20_pdb_chain.sh  # PDB chains (requires 10)
bash workflows/L1/30_uniprot.sh    # UniProt + blastp vs PDB chains (requires 20)
bash workflows/L1/40_absd.sh       # ABSD
bash workflows/L0/50_imgt.sh       # IMGT: INN, GENE-DB, igblast references
bash workflows/L0/55_aacdb.sh      # AACDB
bash workflows/L0/60_sabdab.sh     # SAbDab
bash workflows/L0/65_abybank.sh    # abYbank
bash workflows/L2/70_pdb_align.sh  # PDB antibody labeling (requires 20, 50)
bash workflows/L2/80_ab_align.sh   # antibody alignments (requires 40, 50)
bash workflows/L2/90_epitope.sh    # epitope mapping (requires 20, 30)
```

test the environment (env vars, dependencies, cuda, database):
```
uv run test-env
```

