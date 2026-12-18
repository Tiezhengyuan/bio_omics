/*
antibody schema: IMGT, ABSD and antibody databases

antibody databases:  aacdb, abybank, sabdab -> sabdab_chain
ABSD:                absd -> absd_record -> absd_proseq
                          -> absd_source
IMGT:                inn -> inn_seq -> inn_region
                          -> inn_cdomain / inn_vdomain / inn_cdr
                     imgt_genelist / imgt_gene / imgt_geneseq
numbering of chains: align_vdj -> align_vfrag / align_vregion
                                    -> align_dregion / align_jregion
                     label_chain / label_complex
sequences:           ab_vdj -> ab_vfrag / ab_vregion
                                  -> ab_dregion / ab_jregion
*/

/* antibody databases: AACDB, AbYbank, SAbDab */
DROP TABLE IF EXISTS aacdb;
CREATE TABLE aacdb (
    pdb_id          VARCHAR(10),
    antibody_chains VARCHAR(20),
    antigen_chains  VARCHAR(20),
    antibody        VARCHAR(100),
    protein	        VARCHAR(200),
    drug	        VARCHAR(500),
    targets	        VARCHAR(200),
    method          VARCHAR(50),
    organism        VARCHAR(200),
    resolution      FLOAT,
    reference       VARCHAR(500)
);

DROP TABLE IF EXISTS abybank;
CREATE TABLE abybank (
    pdb_id          VARCHAR(10),
    chain_type      VARCHAR(20),
    chain_numbering VARCHAR(20)
);

DROP TABLE IF EXISTS sabdab;
CREATE TABLE sabdab (
    pdb_id          VARCHAR(10) PRIMARY KEY,
    summary_file    VARCHAR(200)
);

DROP TABLE IF EXISTS sabdab_chain;
CREATE TABLE sabdab_chain (
    pdb_id          VARCHAR(100),
    model           INT,
    heavy_chain     VARCHAR(20),
    light_chain     VARCHAR(20),
    antigen_chain   VARCHAR(30),
    antigen_type    VARCHAR(50),
    resolution      FLOAT
);

/* ABSD */
DROP TABLE IF EXISTS absd;
CREATE TABLE absd (
    group_no        INT AUTO_INCREMENT PRIMARY KEY,
    release_date    DATE,
    specie          VARCHAR(50),
    relative_fasta  VARCHAR(80),
    is_record       BOOLEAN,
    is_source       BOOLEAN,
    is_seq_map      BOOLEAN,
    UNIQUE(relative_fasta)
);

DROP TABLE IF EXISTS absd_record;
CREATE TABLE absd_record (
    absd_seq_id  INT AUTO_INCREMENT PRIMARY KEY,
    group_no     INT,
    record_name  VARCHAR(100),
    seq_len      INT GENERATED ALWAYS AS (LENGTH(seq)) STORED,
    seq          TEXT,
    CONSTRAINT fk_absd_record_group_no FOREIGN KEY (group_no)
        REFERENCES absd(group_no) ON DELETE CASCADE
);
CREATE INDEX index_absd_record ON absd_record(seq_len);

DROP TABLE IF EXISTS absd_source;
CREATE TABLE absd_source (
    group_no      INT,
    record_name   VARCHAR(100),
    seq_source    VARCHAR(200),
    dxref_id      VARCHAR(200),
    vgene_family  VARCHAR(20),
    source        VARCHAR(20),
    CONSTRAINT fk_absd_source_absd FOREIGN KEY (group_no)
        REFERENCES absd(group_no) ON DELETE CASCADE
);

DROP TABLE IF EXISTS absd_proseq;
CREATE TABLE absd_proseq(
    group_no      INT,
    absd_seq_id   INT,
    proseq_name   VARCHAR(20),
    seq_id        INT,
    CONSTRAINT fk_absdseq_record FOREIGN KEY (absd_seq_id)
        REFERENCES absd_record(absd_seq_id) ON DELETE CASCADE,
    CONSTRAINT fk_absdseq_absd FOREIGN KEY (group_no)
        REFERENCES absd(group_no) ON DELETE CASCADE
);

/* IMGT: INN and germline genes */
DROP TABLE IF EXISTS inn;
CREATE TABLE inn (
    inn_number              VARCHAR(50),
    cas_number              VARCHAR(100),
    common_name             VARCHAR(100),
    inn_name                VARCHAR(100),
    proposed_list           VARCHAR(50),
    recommended_list        VARCHAR(50),
    receptor_type	        VARCHAR(50),
    receptor_description    VARCHAR(100),
    species    	            VARCHAR(50),
    molecular_formula       VARCHAR(50),
    glycosylation_sites     VARCHAR(200),
    inn_file                VARCHAR(100),
    CONSTRAINT pk_inn PRIMARY KEY (inn_number)
);

DROP TABLE IF EXISTS inn_seq;
CREATE TABLE inn_seq (
    inn_number      VARCHAR(50),
    inn_chain_id    VARCHAR(50) PRIMARY KEY,
    chain_desc      VARCHAR(200),
    seq_len         INT GENERATED ALWAYS AS (LENGTH(seq)) STORED,
    seq             TEXT,
    proseq_name     VARCHAR(20),
    seq_id          INT,
    CONSTRAINT fk_innseq_inn FOREIGN KEY (inn_number)
        REFERENCES inn(inn_number) ON DELETE CASCADE
);

DROP TABLE IF EXISTS inn_region;
CREATE TABLE inn_region (
    chain_id        VARCHAR(50),
    region_name     VARCHAR(50),
    region_type     VARCHAR(50),
    start           INT,
    end             INT,
    seq             TEXT
);

DROP TABLE IF EXISTS inn_cdomain;
CREATE TABLE inn_cdomain (
    chain_id        VARCHAR(50),
    domain_name     VARCHAR(50),
    gene_allele     TEXT,
    seq             TEXT,
    seq_align       TEXT
);

DROP TABLE IF EXISTS inn_vdomain;
CREATE TABLE inn_vdomain (
    chain_id            VARCHAR(50),
    domain_name         VARCHAR(50),
    cdr_length          VARCHAR(50),
    fr_length           VARCHAR(50),
    gene_allele         TEXT,
    seq                 TEXT,
    seq_cdr             TEXT,
    seq_align           TEXT,
    seq_align_cdr       TEXT,
    seq_cdr_mask        TEXT,
    seq_align_cdr_mask  TEXT
);

DROP TABLE IF EXISTS inn_cdr;
CREATE TABLE inn_cdr (
    chain_id        VARCHAR(50),
    cdr_type        VARCHAR(50),
    seq             VARCHAR(200),
    seq_align       VARCHAR(200),
    align_start     INT,
    align_end       INT,
    align_length    INT
);

DROP TABLE IF EXISTS imgt_genelist;
CREATE TABLE imgt_genelist (
    species             VARCHAR(50),
    gene_db             VARCHAR(20),
    gene_function       VARCHAR(20),
    gene_definition     VARCHAR(200),
    number_alleles      VARCHAR(5),
    chromosome          VARCHAR(5),
    chromosomal_loc     VARCHAR(20),
    ligm_db_ref_gene    VARCHAR(100),
    ncbi_gene           VARCHAR(20),
    chain               VARCHAR(10),
    domain              VARCHAR(5)
);

DROP TABLE IF EXISTS imgt_gene;
CREATE TABLE imgt_gene (
    record_id       VARCHAR(100),
    specie          VARCHAR(100),
    isotype         VARCHAR(10),
    chain_type      VARCHAR(10),
    gene_name       VARCHAR(20),
    allele_name     VARCHAR(20),
    region_name     VARCHAR(50)
);

DROP TABLE IF EXISTS imgt_geneseq;
CREATE TABLE imgt_geneseq (
    record_id       VARCHAR(100),
    seq_type        VARCHAR(100),
    seq             TEXT
);

/* antibody numbering of PDB chains
   (populated by pipelines/antibody/align; read via views) */
DROP TABLE IF EXISTS align_vdj;
CREATE TABLE align_vdj(
    pdb_id      VARCHAR(10),
    model_no    INT,
    v_aln       VARCHAR(60),
    d_aln       VARCHAR(60),
    j_aln       VARCHAR(60),
    CONSTRAINT fk_align_vdj_pdb FOREIGN KEY (pdb_id)
        REFERENCES pdb(pdb_id) ON DELETE CASCADE
);

DROP TABLE IF EXISTS align_vfrag;
CREATE TABLE align_vfrag (
    pdb_id          VARCHAR(10),
    chain_id        VARCHAR(20),
    fragment        VARCHAR(20),
    identity        FLOAT,
    seq_from        INT,
    seq_to          INT,
    seq             TEXT,
    UNIQUE(chain_id, fragment),
    CONSTRAINT fk_vfrag_pdb FOREIGN KEY (pdb_id)
        REFERENCES pdb(pdb_id) ON DELETE CASCADE
);

DROP TABLE IF EXISTS align_vregion;
CREATE TABLE align_vregion (
    pdb_id          VARCHAR(10),
    chain_id        VARCHAR(20),
    allele_name     VARCHAR(20),
    specie          VARCHAR(40),
    gene_name       VARCHAR(20),
    gene_family     VARCHAR(20),
    chain_type      VARCHAR(10),
    isotype         VARCHAR(10),
    evalue          DOUBLE,
    bit_score       INT,
    region_names    VARCHAR(100),
    UNIQUE(chain_id),
    CONSTRAINT fk_vregion_pdb FOREIGN KEY (pdb_id)
        REFERENCES pdb(pdb_id)  ON DELETE CASCADE
);

DROP TABLE IF EXISTS align_dregion;
CREATE TABLE align_dregion (
    pdb_id      VARCHAR(10),
    chain_id        VARCHAR(20),
    query_len       INT,
    hit_id          VARCHAR(50),
    organism        VARCHAR(30),
    evalue          DOUBLE,
    bit_score       INT,
    match_seq       VARCHAR(50),
    identities      INT,
    align_len       INT,
    query_seq       VARCHAR(50),
    query_start     INT,
    query_end       INT,
    sbjct_seq       VARCHAR(50),
    sbjct_start     INT,
    sbjct_end       INT,
    CONSTRAINT fk_dregion_pdb FOREIGN KEY (pdb_id)
        REFERENCES pdb(pdb_id) ON DELETE CASCADE
);

DROP TABLE IF EXISTS align_jregion;
CREATE TABLE align_jregion (
    pdb_id      VARCHAR(10),
    chain_id        VARCHAR(20),
    query_len       INT,
    allele_name     VARCHAR(20),
    specie          VARCHAR(40),
    gene_name       VARCHAR(20),
    gene_family     VARCHAR(20),
    chain_type      VARCHAR(10),
    isotype         VARCHAR(10),
    evalue          DOUBLE,
    bit_score       INT,
    match_seq       VARCHAR(50),
    identities      INT,
    align_len       INT,
    query_seq       VARCHAR(50),
    query_start     INT,
    query_end       INT,
    sbjct_seq       VARCHAR(50),
    sbjct_start     INT,
    sbjct_end       INT,
    CONSTRAINT fk_jregion_pdb FOREIGN KEY (pdb_id)
        REFERENCES pdb(pdb_id) ON DELETE CASCADE
);

DROP TABLE IF EXISTS label_chain;
CREATE TABLE label_chain(
    pdb_id          VARCHAR(10),
    chain_id        VARCHAR(20) COLLATE utf8mb4_bin NOT NULL,
    first_chain_id  VARCHAR(20),
    chain_label     VARCHAR(20),
    category        VARCHAR(20),
    UNIQUE(chain_id, category),
    CONSTRAINT fk_label_chain_pdb FOREIGN KEY (pdb_id)
        REFERENCES pdb(pdb_id) ON DELETE CASCADE
);

DROP TABLE IF EXISTS label_complex;
CREATE TABLE label_complex(
    pdb_id          VARCHAR(10),
    model_no        INT,
    combo_id        VARCHAR(40) COLLATE utf8mb4_bin NOT NULL,
    chain_combo     VARCHAR(20),
    chain_label     VARCHAR(50),
    combo           INT,
    chain_ids       VARCHAR(100),
    category        VARCHAR(20),
    UNIQUE(combo_id, category),
    CONSTRAINT fk_label_complex_pdb FOREIGN KEY (pdb_id)
        REFERENCES pdb(pdb_id) ON DELETE CASCADE
);

/* antibody sequences: view_proseq -> ab_vdj -> ab_vfrag
                                             -> ab_vregion
                                             -> ab_dregion
                                             -> ab_jregion */
DROP TABLE IF EXISTS ab_vdj;
CREATE TABLE ab_vdj(
    proseq_name VARCHAR(10),
    seq_id      INT,
    query_faa   VARCHAR(60),
    v_aln       VARCHAR(60),
    d_aln       VARCHAR(60),
    j_aln       VARCHAR(60),
    UNIQUE(proseq_name, seq_id)
);

DROP TABLE IF EXISTS ab_vfrag;
CREATE TABLE ab_vfrag (
    proseq_name     VARCHAR(10),
    query_id        INT,
    fragment        VARCHAR(20),
    identity        FLOAT,
    seq_from        INT,
    seq_to          INT,
    seq             TEXT,
    UNIQUE(proseq_name, query_id, fragment)
);

DROP TABLE IF EXISTS ab_vregion;
CREATE TABLE ab_vregion (
    proseq_name     VARCHAR(10),
    query_id        INT,
    allele_name     VARCHAR(20),
    specie          VARCHAR(40),
    gene_name       VARCHAR(20),
    gene_family     VARCHAR(20),
    chain_type      VARCHAR(10),
    isotype         VARCHAR(10),
    evalue          DOUBLE,
    bit_score       INT,
    region_names    VARCHAR(100),
    UNIQUE(proseq_name, query_id)
);

DROP TABLE IF EXISTS ab_dregion;
CREATE TABLE ab_dregion (
    proseq_name     VARCHAR(10),
    query_id        INT,
    query_len       INT,
    hit_id          VARCHAR(50),
    organism        VARCHAR(30),
    evalue          DOUBLE,
    bit_score       INT,
    match_seq       VARCHAR(50),
    identities      INT,
    align_len       INT,
    query_seq       VARCHAR(50),
    query_start     INT,
    query_end       INT,
    sbjct_seq       VARCHAR(50),
    sbjct_start     INT,
    sbjct_end       INT,
    INDEX idx_ab_dregion_pq (proseq_name, query_id)
);

DROP TABLE IF EXISTS ab_jregion;
CREATE TABLE ab_jregion (
    proseq_name     VARCHAR(10),
    query_id        INT,
    query_len       INT,
    allele_name     VARCHAR(20),
    specie          VARCHAR(40),
    gene_name       VARCHAR(20),
    gene_family     VARCHAR(20),
    chain_type      VARCHAR(10),
    isotype         VARCHAR(10),
    evalue          DOUBLE,
    bit_score       INT,
    match_seq       VARCHAR(50),
    identities      INT,
    align_len       INT,
    query_seq       VARCHAR(50),
    query_start     INT,
    query_end       INT,
    sbjct_seq       VARCHAR(50),
    sbjct_start     INT,
    sbjct_end       INT,
    INDEX idx_ab_jregion_pq (proseq_name, query_id)
);
