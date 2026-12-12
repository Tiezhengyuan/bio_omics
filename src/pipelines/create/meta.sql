/*
execute metadata: one record per (table_name, pdb_group, host);
written by common.helper.add_params, closed by footer
*/
DROP TABLE IF EXISTS meta_execute;
CREATE TABLE meta_execute(
    table_name      VARCHAR(50),
    pdb_group       INT,
    host            VARCHAR(10),
    ip_addr         VARCHAR(30),
    script          VARCHAR(100),
    start_at        TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
    end_at          DATETIME,
    UNIQUE (table_name, pdb_group, host)
);

DROP TABLE IF EXISTS meta;
CREATE TABLE meta(
    pdb_group       INT,
    host            VARCHAR(10),
    ip_addr         VARCHAR(30),
    script          VARCHAR(100),
    start_at        TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
    end_at          DATETIME,
    UNIQUE (table_name, pdb_group, host)
);