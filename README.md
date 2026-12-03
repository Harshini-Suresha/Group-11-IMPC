# Group 5 — IMPC knockout mouse project

This is our Group 5 DCDM coursework project. We worked with IMPC knockout-mouse data, cleaned up the messy bits, loaded everything into a small MySQL database, and built a Shiny app so the results are actually easy to explore.

It is not a production system — it is a coursework project — but the cleaning steps and checks are written out properly so you can see how we got from the raw files to the final plots.

## What we wanted to find out

The main idea was to make sense of phenotype results from knockout mice:

- When a gene is knocked out, which phenotypes look affected?
- For a chosen phenotype, how do the different knockouts compare?
- Do any genes have similar phenotype score patterns?

The Shiny app covers those three questions with bar charts and a heatmap.

## What is in this repo

| File | What it does |
| --- | --- |
| `step_1_create_db.sql` | Creates the empty `database5` schema with 10 connected tables, foreign keys, FK actions, and indexes. |
| `step_2_cleaning.r` | The main cleaning script in R script form. It imports the raw files, cleans them, writes cleaned CSVs, does quality checks, and loads the final tables into MySQL. |
| `step_2_cleaning.rmd` | The main cleaning script in R Markdown form. It imports the raw files, cleans them, writes cleaned CSVs, does quality checks, and loads the final tables into MySQL. |
| `step_3_r_shiny.r` | The Shiny app. It reads from MySQL and draws the three visualisations. |
| `database5_dump.sql` | A ready-to-import dump of the cleaned database, including the data. |
| `db_schema.png` | The DBeaver ER diagram built from the loaded `database5` database. |
| `ER_diagram.svg` / `ER_diagram.png` | A compact rendered ER diagram for the database schema. |
| `ER_diagram.mmd` | The Mermaid source used to generate the compact diagram. |
| `MySQL_query_commands/` | Four SQL queries for the collaborator: disease associations, phenotyping results and a combined query for the four genes of interest (Ica1, Dclk1, Lpcat1, Irag2), plus a count of parameters in each parameter group. |
| `MySQL_query_commands/database_disease_info_query.sql` | Disease associations (DO disease and OMIM IDs) for the four genes of interest. |
| `MySQL_query_commands/database_procedure_query.sql` | Phenotyping results for the four genes: every analysis with its parameter, procedure, parameter group and p-value. |
| `MySQL_query_commands/database_query.sql` | Combined query: phenotyping results plus strain and linked diseases for the four genes, in one table. |
| `MySQL_query_commands/parameter_groupings_query.sql` | Number of parameters in each parameter group. |


The raw `data/` folder is not tracked in Git because it is large and was provided separately. If you want to rerun the cleaning from scratch, you will need the original `Group5.zip` / `data` folder.

## Database shape

Here are two views of the same schema. This first figure is the ER diagram we built in DBeaver after loading `database5_dump.sql`, so it shows the tables and columns as they appear in the database:

![DBeaver ER diagram for the database5 schema](db_schema.png)

This second figure is a compact version generated from the schema in `step_1_create_db.sql` and `database5_dump.sql`.

![ER diagram of the database5 schema](ER_diagram.svg)

You can also open the [PNG version](ER_diagram.png) or the [Mermaid source](ER_diagram.mmd).

Every table is connected in this schema — there are no orphan tables. `mouse`, `mouse_mgi`, `procedure_info`, `parameter`, `omim`, and `do_disease` are the parent tables, while `analysis`, `mouse_mgi_gene_symbol`, `mouse_mgi_omim_do_disease`, and `parameter_groupings` connect them to the results and lookups. `parameter.original_parameter_id` links each parameter to the procedure it belongs to in `procedure_info`.

The SQL uses `ON UPDATE CASCADE` and `ON DELETE RESTRICT` on every FK, so identifier changes flow through but parent rows cannot be deleted accidentally. It also indexes the fields we look up most often: gene symbol, parameter name, grouping name, and disease name.

## The quick way: use the SQL dump

If you just want to run the app, you do not need to rerun the cleaning.

1. Create a database called `database5` in MySQL/MariaDB.
2. Import the dump:

   ```bash
   mysql -u root -p database5 < database5_dump.sql
   ```

   On Windows PowerShell, use `cmd /c "mysql -u root -p database5 < database5_dump.sql"`, or import it through MySQL Workbench or DBeaver.

3. Install the R packages the app needs:

   ```r
   install.packages(c(
     "shiny", "DBI", "RMariaDB", "ggplot2",
     "tidyverse", "pheatmap", "askpass"
   ))
   ```

4. Run the app:
5. 
   ```r
   source("step_3_r_shiny.r", print.eval = TRUE)
   ```

It will ask for your MySQL connection details (IP, user, database name, port and password), then open in the browser.

## The full way: rebuild from the raw files

If you want to see the whole pipeline working:

1. Download the `Group-11-IMPC` zip file and unzip it. Create a new R Project with an Existing Directory in the unzipped file location, or place `Group5.zip` in the same location as `step_2_cleaning.r` or `step_2_cleaning.rmd`.
2. Run `step_1_create_db.sql` against a local MySQL server to create the schema.
3. Run `step_2_cleaning.rmd` or `step_2_cleaning.r`. The script finds `Group5.zip` automatically and asks for the name, login details and address of the MySQL database. It installs the required R packages, cleans the data, writes CSVs into a `clean_files/` folder, and loads the tables into the provided database.

One warning: the cleaning script truncates every table in `database5` before loading. Do not point it at a database you care about.

## What the cleaning actually does

A few decisions are worth knowing about:

- Text fields are trimmed and IDs are standardised to upper case.
- Gene symbols with inconsistent capitalisation for the same MGI ID (e.g. `IRAG2` / `Irag2`) are standardised to one mouse-style symbol.
- Mouse strains outside the SOP list (`C57BL`, `B6J`, `C3H`, `129SV`) are removed, and the removed rows are saved to `excluded_strain_records.csv`. These were 272 records with values `C50BL` to `C59BL`; all remaining records are `C57BL`, as no other SOP strain occurs in the data.
- Life stages are tidied up, and `"Na"` is treated as missing.
- Parameter names are compared between the result files and the IMPC metadata. Where they conflict, the conflict is saved in `parameter_conflicts.csv` instead of being guessed.
- Procedure names and descriptions from `IMPC_procedure.txt` are stored in `procedure_info`.
- 318 p-values were outside the expected 0–1 range. Since the database has a `CHECK` constraint, those values are stored as `NULL` in the database rather than silently changed.
- The Shiny plots use `parameter_groupings`. Weight, Brain and Grip Strength are assigned by parameter name; Image, Vision, Cardiovascular, Blood, Behaviour and Embryo are assigned by procedure name.

## The Shiny app

There are three views:

1. **Phenotype scores for one knockout mouse** — bars show `-log10(p-value)` for each phenotype group, with a dotted line at the `p = 0.05` cutoff.
2. **Scores for one phenotype group across knockouts** — same idea, but comparing genes instead of phenotypes.
3. **Gene clustering** — a heatmap of genes against phenotype scores.

By default the app filters to four genes: `Ica1`, `Dclk1`, `Lpcat1`, and `Irag2`. There is an **Include all genes in the database** checkbox if you want to see everything.

## Rough edges

- `step_3_r_shiny.r` installs most packages itself, but you may need `askpass` and `httr` installed manually.
- The reload step clears all tables first, so treat it as a rebuild, not an update.

If you clone this just to look around, the SQL dump is the easiest starting point.
