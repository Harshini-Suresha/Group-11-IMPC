CREATE DATABASE IF NOT EXISTS database5;
USE database5;


CREATE TABLE IF NOT EXISTS mouse (
  mouse_id int PRIMARY KEY,
  strain varchar(5) NOT NULL,
  life_stage varchar(17),
  CONSTRAINT min_length_strain CHECK (CHAR_LENGTH(strain) >= 3),
  CONSTRAINT min_length_life_stage CHECK (CHAR_LENGTH(life_stage) >= 4)
);

CREATE TABLE IF NOT EXISTS mouse_mgi (
  mouse_mgi_id varchar(11) PRIMARY KEY NOT NULL,
  CONSTRAINT min_length_mouse_mgi_id CHECK (CHAR_LENGTH(mouse_mgi_id) >= 9)
);


CREATE TABLE IF NOT EXISTS original_parameter (
  original_parameter_id int PRIMARY KEY,
  original_description TEXT,
  original_name varchar(255)

  
CREATE TABLE IF NOT EXISTS procedure_info (
  original_parameter_id int PRIMARY KEY,
  procedure_name varchar(255),
  procedure_description TEXT
);


CREATE TABLE IF NOT EXISTS parameter (
  parameter_id varchar(20) PRIMARY KEY,
  parameter_description TEXT,
  parameter_is_mandatory bool,
  parameter_name varchar(150) NOT NULL,
  original_parameter_id int UNIQUE,
  CONSTRAINT min_length_parameter_id CHECK (CHAR_LENGTH(parameter_id) >= 15),
  CONSTRAINT min_length_parameter_name CHECK (CHAR_LENGTH(parameter_name) >= 2),

  CONSTRAINT fk_original_parameter
    FOREIGN KEY (original_parameter_id)
    REFERENCES original_parameter(original_parameter_id)
    
  CONSTRAINT fk_procedure
    FOREIGN KEY (original_parameter_id)
    REFERENCES procedure_info(original_parameter_id)
    ON UPDATE CASCADE
    ON DELETE RESTRICT
);



CREATE TABLE IF NOT EXISTS analysis (
  analysis_id varchar(15) PRIMARY KEY,
  p_value double,
  mouse_mgi_id varchar(11) NOT NULL,
  parameter_id varchar(20) NOT NULL,
  mouse_id int NOT NULL,
  CONSTRAINT min_length_analysis_id CHECK (CHAR_LENGTH(analysis_id) >= 15),
  CONSTRAINT check_p_value CHECK (p_value BETWEEN 0 AND 1),
  CONSTRAINT fk_mouse_mgi1
    FOREIGN KEY (mouse_mgi_id)
    REFERENCES mouse_mgi(mouse_mgi_id)
    ON UPDATE CASCADE
    ON DELETE RESTRICT,
  CONSTRAINT fk_parameter1
    FOREIGN KEY (parameter_id)
    REFERENCES parameter(parameter_id)
    ON UPDATE CASCADE
    ON DELETE RESTRICT,
  CONSTRAINT fk_mouse
    FOREIGN KEY (mouse_id)
    REFERENCES mouse(mouse_id)
    ON UPDATE CASCADE
    ON DELETE RESTRICT
);



CREATE TABLE IF NOT EXISTS omim (
  omim_id varchar(11) PRIMARY KEY NOT NULL
);


CREATE TABLE IF NOT EXISTS do_disease (
  do_disease_id varchar(12) PRIMARY KEY NOT NULL,
  disease_name varchar(255) NOT NULL
);



CREATE TABLE IF NOT EXISTS mouse_mgi_gene_symbol (
  mouse_mgi_gene_symbol_id int PRIMARY KEY,
  gene_symbol varchar(13) NOT NULL,
  mouse_mgi_id varchar(11) NOT NULL,
  CONSTRAINT min_length_gene_symbol CHECK (CHAR_LENGTH(gene_symbol) >= 1),
  CONSTRAINT fk_mouse_mgi2
    FOREIGN KEY (mouse_mgi_id)
    REFERENCES mouse_mgi(mouse_mgi_id)
    ON UPDATE CASCADE
    ON DELETE RESTRICT
);



CREATE TABLE IF NOT EXISTS mouse_mgi_omim_do_disease (
  mouse_mgi_omim_do_disease_id int PRIMARY KEY,
  mouse_mgi_id varchar(11) NOT NULL,
  omim_id varchar(11) NOT NULL,
  do_disease_id varchar(12) NOT NULL,
  CONSTRAINT fk_mouse_mgi3
    FOREIGN KEY (mouse_mgi_id)
    REFERENCES mouse_mgi(mouse_mgi_id)
    ON UPDATE CASCADE
    ON DELETE RESTRICT,
  CONSTRAINT fk_omim
    FOREIGN KEY (omim_id)
    REFERENCES omim(omim_id)
    ON UPDATE CASCADE
    ON DELETE RESTRICT,
  CONSTRAINT fk_do_disease
    FOREIGN KEY (do_disease_id)
    REFERENCES do_disease(do_disease_id)
    ON UPDATE CASCADE
    ON DELETE RESTRICT
);


CREATE TABLE IF NOT EXISTS parameter_groupings (
  parameter_id varchar(20) NOT NULL,
  grouping_name varchar(255) NOT NULL,
  grouping_name_id int AUTO_INCREMENT PRIMARY KEY,
  CONSTRAINT fk_parameter2
    FOREIGN KEY (parameter_id)
    REFERENCES parameter(parameter_id)
    ON UPDATE CASCADE
    ON DELETE RESTRICT
);


CREATE INDEX idx_parameter_name ON parameter (parameter_name);
CREATE INDEX idx_gene_symbol ON mouse_mgi_gene_symbol (gene_symbol);
CREATE INDEX idx_grouping_name ON parameter_groupings (grouping_name);
CREATE INDEX idx_disease_name ON do_disease (disease_name);
