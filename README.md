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
| `ER_diagram_dbeaver.png` | The DBeaver ER diagram built from the loaded `database5` database. |
| `ER_diagram.svg` / `ER_diagram.png` | A compact rendered ER diagram for the database schema. |
| `ER_diagram.mmd` | The Mermaid source used to generate the compact diagram. |


The raw `data/` folder is not tracked in Git because it is large and was provided separately. If you want to rerun the cleaning from scratch, you will need the original `Group5.zip` / `data` folder.

## Database shape

Here are two views of the same schema. This first figure is the ER diagram we built in DBeaver after loading `database5_dump.sql`, so it shows the tables and columns as they appear in the database:

![DBeaver ER diagram for the database5 schema](ER_diagram_dbeaver.png)

This second figure is a compact version generated from the schema in `create_database.sql` and `database5_dump.sql`.

![ER diagram of the database5 schema](ER_diagram.svg)

You can also open the [PNG version](ER_diagram.png) or the [Mermaid source](ER_diagram.mmd).

Every table is connected in this schema — there are no orphan tables. `mouse`, `mouse_mgi`, `parameter`, `omim`, and `do_disease` are the parent tables, while `analysis`, `mouse_mgi_gene_symbol`, `mouse_mgi_omim_do_disease`, and `parameter_groupings` connect them to the results and lookups. The only deliberately optional FK is `parameter.original_parameter_id`, because some parameters do not have a matching IMPC metadata row.

The SQL uses `ON UPDATE CASCADE` and `ON DELETE RESTRICT` on every FK, so identifier changes flow through but parent rows cannot be deleted accidentally. It also indexes the fields we look up most often: gene symbol, parameter name, grouping name, and disease name.

## The quick way: use the SQL dump

If you just want to run the app, you do not need to rerun the cleaning.

1. Create a database called `database5` in MySQL/MariaDB.
2. Import the dump:

   ```bash
   mysql -u root -p database5 < database5_dump.sql
   ```

   On Windows, you can also do this through MySQL Workbench.

3. Install the R packages the app needs:

   ```r
   install.packages(c(
     "shiny", "DBI", "RMariaDB", "ggplot2",
     "tidyverse", "pheatmap", "askpass"
   ))
   ```

4. Run the app:

   ```r
   source("r_shiny.r")
   ```

It will ask for your MySQL password, then open in the browser.

## The full way: rebuild from the raw files

If you want to see the whole pipeline working:

1. Put the original data back in place. The cleaning script expects `IMPC_SOP.csv`, `query_genes.csv`, `IMPC_procedure.txt`, `IMPC_parameter_description.txt`, `Disease_information.txt`, and a `data/` folder full of result CSVs.
2. Open `DCDM_Coursework.rmd` and update the paths near the top. The current paths are from a Windows machine, so they will almost certainly need changing.
3. Run `create_database.sql` against a local MySQL server to create the schema.
4. Knit/run `DCDM_Coursework.rmd`. It installs missing R packages, cleans the data, writes CSVs into a `clean_files/` folder, and loads the tables into `database5`.

One warning: the cleaning script truncates every table in `database5` before loading. Do not point it at a database you care about.

## What the cleaning actually does

A few decisions are worth knowing about:

- Text fields are trimmed and IDs are standardised to upper case.
- Mouse strains outside the SOP list (`C57BL`, `B6J`, `C3H`, `129SV`) are removed, and the removed rows are saved to `excluded_strain_records.csv`.
- Life stages are tidied up, and `"Na"` is treated as missing.
- Parameter names are compared between the result files and the IMPC metadata. Where they conflict, the conflict is saved in `parameter_conflicts.csv` instead of being guessed.
- Eleven p-values were outside the expected 0–1 range. They were checked against the IMPC API and kept in the audit files (`pvalue_qc_audit.csv` and `impc_pvalue_reconciliation.csv`). Since the database has a `CHECK` constraint, those values are stored as `NULL` in the database rather than silently changed.
- The Shiny plots use `parameter_groupings`, which groups parameters into things like Weight, Brain, Grip Strength, Image, Vision, and so on.

## The Shiny app

There are three views:

1. **Phenotype scores for one knockout mouse** — bars show `-log10(p-value)` for each phenotype group, with a dashed line at the `p = 0.05` cutoff.
2. **Scores for one phenotype group across knockouts** — same idea, but comparing genes instead of phenotypes.
3. **Gene clustering** — a heatmap of genes against phenotype scores.

By default the app filters to four genes: `Ica1`, `Dclk1`, `Lpcat1`, and `Irag2`. There is a **Show all genes** checkbox if you want to see everything.

## Rough edges

- The R paths in the cleaning script are machine-specific.
- `r_shiny.r` installs most packages itself, but you may need `askpass` and `httr` installed manually.
- The p-value reconciliation step needs an internet connection because it calls the IMPC API.
- The reload step clears all tables first, so treat it as a rebuild, not an update.

If you clone this just to look around, the SQL dump is the easiest starting point.
