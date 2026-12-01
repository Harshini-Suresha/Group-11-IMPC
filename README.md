# Group 11 — IMPC knockout mouse project

This is our Group 11 DCDM coursework project. We worked with IMPC knockout-mouse data, cleaned up the messy bits, loaded everything into a small MySQL database, and built a Shiny app so the results are actually easy to explore.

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
| `DCDM_Coursework.rmd` | The main cleaning script. It imports the raw files, cleans them, writes cleaned CSVs, does quality checks, and loads the final tables into MySQL. |
| `create_database.sql` | Creates the empty `database5` schema with 10 tables and foreign keys. |
| `database5_dump.sql` | A ready-to-import dump of the cleaned database, including the data. |
| `r_shiny.r` | The Shiny app. It reads from MySQL and draws the three visualisations. |

The raw `data/` folder is not tracked in Git because it is large and was provided separately. If you want to rerun the cleaning from scratch, you will need the original `Group5.zip` / `data` folder.

## Database shape

Here is the ER diagram for the MySQL database. It is also the structure described in `create_database.sql`. The optional relationships reflect foreign keys that are nullable in the schema.

```mermaid
erDiagram
    MOUSE {
        int mouse_id PK
        varchar strain
        varchar life_stage
    }
    MOUSE_MGI {
        varchar mouse_mgi_id PK
    }
    ORIGINAL_PARAMETER {
        int original_parameter_id PK
        text original_description
        varchar original_name
    }
    PARAMETER {
        varchar parameter_id PK
        text parameter_description
        bool parameter_is_mandatory
        varchar parameter_name
        int original_parameter_id FK
    }
    ANALYSIS {
        varchar analysis_id PK
        double p_value
        varchar mouse_mgi_id FK
        varchar parameter_id FK
        int mouse_id FK
    }
    OMIM {
        varchar omim_id PK
    }
    DO_DISEASE {
        varchar do_disease_id PK
        varchar disease_name
    }
    MOUSE_MGI_GENE_SYMBOL {
        int mouse_mgi_gene_symbol_id PK
        varchar gene_symbol
        varchar mouse_mgi_id FK
    }
    MOUSE_MGI_OMIM_DO_DISEASE {
        int mouse_mgi_omim_do_disease_id PK
        varchar mouse_mgi_id FK
        varchar omim_id FK
        varchar do_disease_id FK
    }
    PARAMETER_GROUPINGS {
        int grouping_name_id PK
        varchar parameter_id FK
        varchar grouping_name
    }

    MOUSE ||--o{ ANALYSIS : "has results in"
    MOUSE_MGI ||--o{ ANALYSIS : "appears in"
    PARAMETER ||--o{ ANALYSIS : "measured in"
    ORIGINAL_PARAMETER ||--o| PARAMETER : "describes"
    MOUSE_MGI ||--o{ MOUSE_MGI_GENE_SYMBOL : "has symbol"
    MOUSE_MGI ||--o{ MOUSE_MGI_OMIM_DO_DISEASE : "linked to disease"
    OMIM ||--o{ MOUSE_MGI_OMIM_DO_DISEASE : "linked to disease"
    DO_DISEASE ||--o{ MOUSE_MGI_OMIM_DO_DISEASE : "linked to disease"
    PARAMETER ||--o{ PARAMETER_GROUPINGS : "grouped into"
```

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
