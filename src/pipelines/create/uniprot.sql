/*
uniprot -> uniprot_keyword
        -> uniprot_dbxrefs
        -> uniprot_feature

        +proseq_8 -> uniprot_pro_seq
        -> uniport_af -> uniprot_af_rmsd

*/
DROP TABLE IF EXISTS uniprot;
CREATE TABLE uniprot (
    uniprot_acc   VARCHAR(20),
    pro_name      VARCHAR(100),
    organism      VARCHAR(200),
    pro_len       INT GENERATED ALWAYS AS (LENGTH(pro_seq)) STORED,
    pro_seq       TEXT,
    creation_date DATE,
    seq_date      DATE,
    CONSTRAINT pk_uniprot PRIMARY KEY (uniprot_acc)
);

DROP TABLE IF EXISTS uniprot_keyword;
CREATE TABLE uniprot_keyword (
    uniprot_acc     VARCHAR(20),
    keyword         VARCHAR(300),
    UNIQUE (uniprot_acc, keyword),
    CONSTRAINT fk_keyword_uniprot FOREIGN KEY (uniprot_acc)
        REFERENCES uniprot(uniprot_acc) ON DELETE CASCADE
);

DROP TABLE IF EXISTS uniprot_dbxrefs;
CREATE TABLE uniprot_dbxrefs (
    uniprot_acc     VARCHAR(20),
    db_name         VARCHAR(50),
    db_acc          VARCHAR(50),
    UNIQUE (uniprot_acc, db_name, db_acc),
    CONSTRAINT fk_dbxrefs_uniprot FOREIGN KEY (uniprot_acc)
        REFERENCES uniprot(uniprot_acc) ON DELETE CASCADE
);

DROP TABLE IF EXISTS uniprot_feature;
CREATE TABLE uniprot_feature (
    uniprot_acc     VARCHAR(20),
    feature         VARCHAR(100),
    start           VARCHAR(50),
    end             VARCHAR(50),
    seq             TEXT,
    note            TEXT,
    evidence        TEXT,
    CONSTRAINT fk_feature_uniprot FOREIGN KEY (uniprot_acc)
        REFERENCES uniprot(uniprot_acc) ON DELETE CASCADE
);

DROP TABLE IF EXISTS uniprot_proseq;
CREATE TABLE uniprot_proseq (
    uniprot_acc  VARCHAR(20) PRIMARY KEY,
    proseq_name  VARCHAR(20),
    seq_id       INT,
    CONSTRAINT fk_proseq_uniprot FOREIGN KEY (uniprot_acc)
        REFERENCES uniprot(uniprot_acc) ON DELETE CASCADE
);

-- DROP TABLE IF EXISTS uniprot_af;
-- CREATE TABLE uniprot_af (
--     uniprot_acc     VARCHAR(20),
--     pdb_path        VARCHAR(200),
--     CONSTRAINT fk_af_uniprot FOREIGN KEY (uniprot_acc)
--     REFERENCES uniprot(uniprot_acc) ON DELETE CASCADE
-- );

-- DROP TABLE IF EXISTS uniprot_af_rmsd;
-- CREATE TABLE uniprot_af_rmsd (
--     chain_id        VARCHAR(20),
--     uniprot_acc     VARCHAR(20),
--     ca_rmsd         FLOAT,
--     native_pdb      VARCHAR(100),
--     model_pdb       VARCHAR(100),
--     UNIQUE (chain_id, uniprot_acc),
--     CONSTRAINT fk_afrmsd_uniprot FOREIGN KEY (uniprot_acc)
--         REFERENCES uniprot(uniprot_acc) ON DELETE CASCADE

-- );

-- DROP TABLE IF EXISTS uniprot_af_plddt;
-- CREATE TABLE uniprot_af_plddt (
--     uniprot_acc     VARCHAR(20),
--     model_no        INT,
--     chain_no        VARCHAR(5),
--     avg_plddt       FLOAT,
--     pickle_file     VARCHAR(200),
--     CONSTRAINT fk_plddt_uniprot FOREIGN KEY (uniprot_acc)
--     REFERENCES uniprot(uniprot_acc)
-- );

/*
blastp of pdb chains against uniprot references
pdb_faa -> meta_blastp5 -> align_uniprot
(moved here from align.sql)
*/
DROP TABLE IF EXISTS meta_blastp5;
CREATE TABLE meta_blastp5(
    pdb_id          VARCHAR(10),
    model_no        INT,
    relative_aln    VARCHAR(60),
    CONSTRAINT fk_blastp_pdb FOREIGN KEY (pdb_id)
        REFERENCES pdb(pdb_id) ON DELETE CASCADE
);

DROP TABLE IF EXISTS align_uniprot;
CREATE TABLE align_uniprot(
    pdb_id          VARCHAR(10),
    chain_id        VARCHAR(20),
    uniprot_acc     VARCHAR(20),
    evalue          DOUBLE,
    bit_score       INT,
    identity        FLOAT,
    UNIQUE (chain_id)
);
