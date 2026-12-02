
## Fill in data
#Please fill in the following data for script to work properly.
#Before running this data cleaning, run the sql script to create the database. 
#To run SQL script it is required to connect it to a MySQL server. This script was adjusted to work with local server.

# Path to zipped data
zdata <- readline("Input the path to zipped data folder: ")

# Path where to unzip the data. Warning - if there are files with the same names in the directory - script will overwrite it. 
data_dir <- readline("Input the path where the data can be extracted: ")

# To put results of cleaning into database
DB_name <- readline("Input the MySQL database name: ")
DB_host <- readline("Input the MySQL ip: ")
DB_port <- readline("Input the MySQL connection port: ")
DB_User <- readline("Input the MySQL user name: ")
DB_password <- askpass::askpass("MySQL password: ")

# Setup

install.packages("tidyverse")
install.packages("here")
install.packages("DBI")
install.packages("RMariaDB")

library(tidyverse)
library(here)
library(DBI)
library(RMariaDB)



unzip(zdata, exdir = data_dir)

target_dir = file.path(data_dir, "Group5")



## Importing and Cleaning the Datasets


impc_sop = read.csv(file.path(target_dir, "IMPC_SOP.csv"), sep = ",", header = T)
head(impc_sop, 5)


# query_genes has no header, so the column name is given here
query_genes <- read.csv(file.path(target_dir, "query_genes.csv"), header = FALSE, col.names = "gene_symbol")
query_genes$gene_symbol <- trimws(query_genes$gene_symbol)

query_genes


impc_proc <- read.csv(file.path(target_dir,"IMPC_procedure.txt"))
impc_param_desc <- read.csv(file.path(target_dir,"IMPC_parameter_description.txt"))
disease_info <- read.delim(file.path(target_dir,"Disease_information.txt"))

## Cleaning IMPC_Param_Desc

# Check data types of each column
glimpse(impc_param_desc)

cat("\n")

# Summarise the data to get a snapshot
summary(impc_param_desc)


#Check duplicate rows and repeated values of ParameterID


cat("Total no. rows:\n")
nrow(impc_param_desc) # total number of rows in table

cat("Unique Parameter ID values:\n")
length(unique(impc_param_desc$parameterId)) # number of unique parameter ID values

cat("Non-unique Parameter ID values:\n")
sum(duplicated(impc_param_desc$parameterId)) # number of duplicate (non-unique) parameter ID values

cat("Total no. duplicate rows:\n")
nrow(impc_param_desc[duplicated(impc_param_desc), ]) #number of duplicate rows

cat("Total no. unique rows:\n")
nrow(unique(impc_param_desc)) # number of unique rows

cat("Unique Orig Parameter ID values:\n")
length(unique(impc_param_desc$impcParameterOrigId)) # number of unique orig parameter ID values

cat("Duplicate Orig Parameter ID values:\n")
sum(duplicated(impc_param_desc$impcParameterOrigId)) # number of duplicate orig parameter ID values

# display orig paramIDs that are there more than once
impc_param_desc %>% count(impcParameterOrigId, sort = TRUE) %>% filter(n > 1)

impc_param_desc[duplicated(impc_param_desc), ] %>% head(5) #display some of the duplicate rows
impc_param_desc[duplicated(impc_param_desc$parameterId), c("parameterId", "name")] %>% head(10) #display some duplicates of paramID


# remove whitespaces from all chr columns
impc_param_clean <- impc_param_desc %>%
  mutate(across(where(is.character), trimws))

impc_param_clean <- impc_param_clean %>% distinct() #remove duplicate rows (same paramID with a different description stays)

sum(duplicated(impc_param_clean)) # should be 0 now

# display the paramIDs that have more than one name
impc_param_clean %>% distinct(parameterId, name) %>%
  count(parameterId) %>% filter(n > 1)

nrow(impc_param_clean)

glimpse(impc_param_clean)

cat("\n")

summary(impc_param_clean)


### Saving the IMPC Param File

write_csv(impc_param_clean, file.path(target_dir, "impc_param_clean.csv"))


## Cleaning IMPC_Proc

# Check data types of each column
glimpse(impc_proc)

cat("\n")

# Summarise the data to get a snapshot
summary(impc_proc)

cat("Total no. rows:\n")
nrow(impc_proc) # total number of rows in table

cat("Unique Original Parameter ID values:\n")
length(unique(impc_proc$impcParameterOrigId)) # number of unique Orig parameter ID values

cat("Duplicate Original Parameter ID values:\n")
sum(duplicated(impc_proc$impcParameterOrigId)) # number of duplicate (non-unique) Orig parameter ID values


# remove whitespaces from all chr columns
impc_proc_clean <- impc_proc %>%
  mutate(across(where(is.character), trimws))


glimpse(impc_proc_clean)

cat("\n")

summary(impc_proc_clean)

#Setting True and False values to 1 and 0
impc_proc_clean$isMandatory <- as.integer(toupper(trimws(impc_proc_clean$isMandatory)) == "TRUE")

table(impc_proc_clean$isMandatory, useNA = "ifany")


#Saving the IMPC Proc File*
write_csv(impc_proc_clean, file.path(target_dir, "impc_proc_clean.csv"))

## Batch import data files

files <- list.files(file.path(target_dir, "data"), pattern = "\\.csv$", full.names = TRUE)

length(files)
stopifnot(length(files) > 0) # stop here if the data folder is empty

read_one <- function(f) {
  read_csv(f, col_names = c("field", "value"),
           col_types = "cc", trim_ws = TRUE, show_col_types = FALSE) %>%
    mutate(field = tolower(field)) %>%   #lower case column names since there is inconsistency
    pivot_wider(names_from = field, values_from = value)
}

raw_data <- map_dfr(files, read_one)

results <- raw_data %>%
  mutate(pvalue = as.numeric(pvalue))

dim(results)
glimpse(results)

results_selected <- results
unique(results_selected$gene_symbol)
nrow(results_selected) # number of rows left

# Upper case the values in 'gene_accession_id'
results_selected <- results_selected %>%
  mutate(gene_accession_id = toupper(trimws(gene_accession_id)))

# which gene_accession_id each gene has
results_selected %>% distinct(gene_symbol, gene_accession_id) %>% arrange(gene_symbol)

glimpse(results)
cat("\n")
summary(results)

colSums(is.na(results)) # count NAs in each column

# p-value can't be below 0 or above 1
invalid_pvalues <- results %>% filter(pvalue < 0 | pvalue > 1)

nrow(invalid_pvalues)
head(invalid_pvalues)

results %>% filter(is.na(mouse_life_stage)) %>% count() # count NA mouse_life_stage values

results %>% count(mouse_strain, sort = TRUE)
results %>% count(mouse_life_stage, sort = TRUE)

sum(duplicated(results$analysis_id)) #display number of duplicate analysis ID values

# p-values below 0
results %>%
  filter(pvalue < 0) %>%
  summarise(negative_values = n(), minimum_value = min(pvalue))

# p-values above 1
results %>%
  filter(pvalue > 1) %>%
  summarise(values_above_one = n(), maximum_value = max(pvalue))

# show the above values
invalid_pvalues %>%
  select(analysis_id, gene_accession_id, gene_symbol, pvalue) %>%
  arrange(pvalue) %>%
  print(n = 20)

summary(invalid_pvalues$pvalue)

missing_life_stage <- results %>% filter(is.na(mouse_life_stage))

head(missing_life_stage, 20)

missing_life_stage %>% count(mouse_strain, sort = TRUE) # is it only some strains that have no life stage?

sort(unique(results$mouse_life_stage))

## Data Conversion

#Check whether values outside what is listed should be converted or excluded

unique(results_selected$mouse_strain) # Values in SOP are C57BL; B6J; C3H; 129SV

strain_values <- c("C57BL", "B6J", "C3H" ,"129SV")

unexpected_strain_records <- results_selected %>%
  filter(!mouse_strain %in% strain_values)

unexpected_strain_records %>% count(mouse_strain, sort = TRUE)  # count each no. values outside the list

results_selected %>%
  filter(str_detect(mouse_strain, "C3H")) # Check for C3H in mouse_strain


#NB: There is no mouse strain with value 'C3H' in the 4 genes

results_selected %>% count(mouse_life_stage, sort = TRUE) # life stages before filtering by strain

#Keeping only values in SOP

permissible_values <- results_selected %>%
  filter(mouse_strain %in% strain_values)

nrow(permissible_values) # rows kept
nrow(unexpected_strain_records) # rows removed


#NB: The recoding of the strains below is not used, since it was not verified.
# Since values in mouse strain are C57BL; B6J; C3H; 129SV, correct values that aren't

# results <- results %>%
#   mutate(mouse_strain = recode(mouse_strain,
#                                "C50BL" = "C57BL",
#                                "C51BL" = "C57BL",
#                                "C52BL" = "C57BL",
#                                "C53BL" = "C57BL",
#                                "C54BL" = "C57BL",
#                                "C55BL" = "C57BL",
#                                "C56BL" = "C57BL",
#                                "C58BL" = "C57BL",
#                                "C59BL" = "C57BL",
#                                "B0J" = "B6J",
#                                "B3J" = "B6J",
#                                "B8J" = "B6J",
#                                "126SV" = "129SV",
#                                "128SV" = "129SV"
#                                ))
#Clean mouse_life_stage column. Standardize the casing.

unique(results$mouse_life_stage)  # Values are E12.5; E15.5; E18.5; E9.5; Early adult; Late adult; Middle aged adult


permissible_values <- permissible_values %>%
  mutate(mouse_life_stage = trimws(mouse_life_stage),
         mouse_life_stage = case_when(
           tolower(mouse_life_stage) == "na" ~ NA_character_, # Set 'Na' values to NA
           toupper(mouse_life_stage) %in% c("E9.5", "E12.5", "E15.5", "E18.5") ~ toupper(mouse_life_stage),
           .default = str_to_sentence(mouse_life_stage) # Sentence case the rest
         ))

sort(unique(permissible_values$mouse_life_stage))

sum(is.na(permissible_values$mouse_life_stage)) # count NA mouse_life_stage values
permissible_values %>% filter(is.na(mouse_life_stage)) # show the above values

permissible_values %>% count(mouse_life_stage, sort = TRUE) # life stages after filtering by strain

#Check for duplicate ID values

# display the number of gene symbols each gene_accession_id has
permissible_values %>% distinct(gene_accession_id, gene_symbol) %>%
  count(gene_accession_id) %>% filter(n > 1)

# display the number of names each parameter_id has
permissible_values %>% distinct(parameter_id, parameter_name) %>%
  count(parameter_id) %>% filter(n > 1)

sum(duplicated(permissible_values$analysis_id)) #display number of duplicate analysis ID values

#NB: We looked at the gene symbols and only removed the whitespaces, the capitalisation is left as it was. 'MGI' in gene_accession_id only tells us which ID system it is, it doesn't prove that the gene symbol is the right one.

#Remove whitespaces in Gene_Symbol

permissible_values <- permissible_values %>%
  mutate(gene_symbol = trimws(gene_symbol))

unique(permissible_values$gene_symbol)

#Standardise Gene_Accession_ID and Parameter_ID values

permissible_values <- permissible_values %>%
  mutate(gene_accession_id = trimws(str_to_upper(gene_accession_id)),
         parameter_id = trimws(str_to_upper(parameter_id))
         ) # Upper case the values in 'gene_accession_id' and parameter_id' columns


# One symbol per MGI ID, preferring the mouse-style spelling (Irag2 over IRAG2)
permissible_values <- permissible_values %>%
  group_by(gene_accession_id) %>%
  mutate(gene_symbol = first(na.omit(c(gene_symbol[gene_symbol != toupper(gene_symbol)], gene_symbol)))) %>%
  ungroup()



### p-value check

# Only marking the p-values here, the values are not changed
permissible_values <- permissible_values %>%
  mutate(pvalue_valid = !is.na(pvalue) & pvalue >= 0 & pvalue <= 1,
         pvalue_qc_status = case_when(
           is.na(pvalue) ~ "Missing p-value",
           pvalue < 0 | pvalue > 1 ~ "Source value outside expected range",
           .default = "Valid"
         ))

permissible_values %>% count(pvalue_qc_status, sort = TRUE)

# count NA values
sum(is.na(permissible_values$parameter_id))
sum(is.na(permissible_values$parameter_name))

# count empty values
sum(trimws(permissible_values$parameter_id) == "")
sum(trimws(permissible_values$parameter_name) == "")

#Check if parameter_id has more than one parameter_name

# parameter names from the batch data files
batch_parameter_names <- permissible_values %>%
  distinct(parameter_id = toupper(trimws(parameter_id)),
           parameter_name = trimws(parameter_name)) %>%
  filter(!is.na(parameter_id), parameter_id != "",
         !is.na(parameter_name), parameter_name != "")

# parameter names from IMPC_param
metadata_parameter_names <- impc_param_clean %>%
  distinct(parameter_id = toupper(trimws(parameterId)),
           parameter_name = trimws(name)) %>%
  filter(!is.na(parameter_id), parameter_id != "",
         !is.na(parameter_name), parameter_name != "")

# put both in one table
parameter_name_comparison <- bind_rows(
  batch_parameter_names %>% mutate(source = "Batch data"),
  metadata_parameter_names %>% mutate(source = "IMPC parameter description")) %>%
  distinct()

# paramIDs that have more than one name
parameter_conflicts <- parameter_name_comparison %>%
  group_by(parameter_id) %>%
  filter(length(unique(parameter_name)) > 1) %>%
  arrange(parameter_id, source) %>%
  ungroup()

length(unique(parameter_conflicts$parameter_id)) # number of these paramIDs

parameter_conflicts


#Creating a new table with parameterID values from the batch data files and IMPC_param

# keep only the paramIDs with one name, in both tables
batch_parameter_unique <- batch_parameter_names %>%
  group_by(parameter_id) %>%
  filter(length(unique(parameter_name)) == 1) %>%
  slice(1) %>%
  ungroup()

metadata_parameter_unique <- metadata_parameter_names %>%
  group_by(parameter_id) %>%
  filter(length(unique(parameter_name)) == 1) %>%
  slice(1) %>%
  ungroup()

# Combine paramID values from both tables into one
parameter_clean <- full_join(batch_parameter_unique, metadata_parameter_unique,
                             by = "parameter_id", suffix = c("_batch", "_metadata")) %>%

  #select the name from IMPC_param if there is no name in the batch data
  mutate(parameter_name = coalesce(parameter_name_batch, parameter_name_metadata)) %>%
  select(parameter_id, parameter_name) %>%
  distinct(parameter_id, .keep_all = TRUE)


dim(parameter_clean)
length(unique(parameter_clean$parameter_id))

parameter_clean %>% count(parameter_id) %>% filter(n > 1) # display duplicates of parameter_id

sum(is.na(parameter_clean$parameter_name))


#NB: We compared the names from the batch data and from IMPC_param. If a paramID had several names in one table, we didn't take its name from that table (all paramIDs with several names are in parameter_conflicts). If both tables have one name, we take the one from the batch data. If only IMPC_param has one name, we take that.

### Parameter Groupings

parameter_clean <- parameter_clean %>%
  mutate(parameter_group = case_when(
    str_detect(parameter_name, regex("grip strength", ignore_case = TRUE)) ~ "Grip Strength",
    str_detect(parameter_name, regex("weight", ignore_case = TRUE)) ~ "Weight",
    str_detect(parameter_name, regex("brain",  ignore_case = TRUE)) ~ "Brain",
    .default = "Other"
  ))

parameter_clean %>% count(parameter_group, sort = TRUE)


### Saving results to .csv files

# keeping unique sets of gene_accession_id and gene_symbol
gene <- permissible_values %>% distinct(gene_accession_id, gene_symbol)

# Create the folder for the results
clean_files_dir <- file.path(target_dir, "clean_files")
dir.create(clean_files_dir, showWarnings = FALSE)

# Save to .csv
write_csv(gene, file.path(clean_files_dir, "gene_clean.csv"))


# Save parameter table to .csv
write_csv(parameter_clean, file.path(clean_files_dir, "parameter_clean.csv"))


# Save the paramIDs with several names and the removed strains too
write_csv(parameter_conflicts, file.path(clean_files_dir, "parameter_conflicts.csv"))
write_csv(unexpected_strain_records, file.path(clean_files_dir, "excluded_strain_records.csv"))


# p-values in the cleaned data
permissible_values %>%
  summarise(total_records = n(),
            missing_pvalues = sum(is.na(pvalue)),
            negative_pvalues = sum(pvalue < 0, na.rm = TRUE),
            pvalues_above_one = sum(pvalue > 1, na.rm = TRUE),
            minimum_pvalue = min(pvalue, na.rm = TRUE),
            maximum_pvalue = max(pvalue, na.rm = TRUE))

# show the ones outside of 0-1
invalid_final_pvalues <- permissible_values %>%
  filter(pvalue < 0 | pvalue > 1) %>%
  select(analysis_id, gene_symbol, gene_accession_id, parameter_id, pvalue, pvalue_valid, pvalue_qc_status) %>%
  arrange(pvalue)

print(invalid_final_pvalues, n = Inf, width = Inf)

# Save to .csv
write_csv(invalid_final_pvalues, file.path(clean_files_dir, "pvalue_qc_audit.csv"))


# create analysis table
analysis <- permissible_values %>%
  select(analysis_id, gene_accession_id, parameter_id, mouse_strain, mouse_life_stage, pvalue)

glimpse(analysis)
nrow(analysis)

#display number of duplicate analysis ID values
sum(duplicated(analysis$analysis_id))

#display number of NA values of analysis_ID
sum(is.na(analysis$analysis_id))

# display number of unique analysis ID values
length(unique(analysis$analysis_id))

# Save to .csv
write_csv(analysis, file.path(clean_files_dir, "analysis_clean.csv"))

#Check the saved files

list.files(clean_files_dir)

# read the files back
gene_export <- read_csv(file.path(clean_files_dir, "gene_clean.csv"), show_col_types = FALSE)
parameter_export <- read_csv(file.path(clean_files_dir, "parameter_clean.csv"), show_col_types = FALSE)
analysis_export <- read_csv(file.path(clean_files_dir, "analysis_clean.csv"), show_col_types = FALSE)

conflicts_export <- read_csv(file.path(clean_files_dir, "parameter_conflicts.csv"), show_col_types = FALSE)
excluded_export <- read_csv(file.path(clean_files_dir, "excluded_strain_records.csv"), show_col_types = FALSE)
pvalue_qc_export <- read_csv(file.path(clean_files_dir, "pvalue_qc_audit.csv"), show_col_types = FALSE)

dim(gene_export)
dim(parameter_export)
dim(analysis_export)
dim(conflicts_export)
dim(excluded_export)
dim(pvalue_qc_export)


# display duplicates of gene_accession_id and parameter_id
gene_export %>% count(gene_accession_id) %>% filter(n > 1)
parameter_export %>% count(parameter_id) %>% filter(n > 1)

sum(duplicated(analysis_export$analysis_id)) #display number of duplicate analysis ID values
sum(is.na(analysis_export$analysis_id)) #display number of NA values of analysis_ID

# More groupings created here, based on the procedure name
proc_names <- impc_param_clean %>%
  distinct(parameterId, .keep_all = TRUE) %>%
  left_join(impc_proc_clean %>% distinct(impcParameterOrigId, .keep_all = TRUE),
            by = "impcParameterOrigId", suffix = c("_param", "_proc")) %>%
  transmute(parameter_id = toupper(trimws(parameterId)), procedure_name = name_proc)

# More groupings created here

parameter_clean <- parameter_clean %>%
  left_join(proc_names, by = "parameter_id") %>%

  mutate(parameter_group = case_when(
    str_detect(parameter_name, regex("grip strength", ignore_case = TRUE)) ~ "Grip Strength",
    str_detect(parameter_name, regex("weight", ignore_case = TRUE)) ~ "Weight",
    str_detect(parameter_name, regex("brain", ignore_case = TRUE)) ~ "Brain",
    str_detect(procedure_name, regex("x-ray|imag", ignore_case = TRUE)) ~ "Image",
    str_detect(procedure_name, regex("eye", ignore_case = TRUE)) ~ "Vision",
    str_detect(procedure_name, regex("heart|electrocardiogram|echo", ignore_case = TRUE)) ~ "Cardiovascular",
    str_detect(procedure_name, regex("chemistry|hematology", ignore_case = TRUE)) ~ "Blood",
    str_detect(procedure_name, regex("open field|light-dark|fear|startle|shirpa", ignore_case = TRUE)) ~ "Behaviour",
    str_detect(procedure_name, regex("embryo|placenta", ignore_case = TRUE)) ~ "Embryo",
    .default = "Other"
  )) %>%
  select(-procedure_name)

parameter_clean$parameter_group <- as.factor(parameter_clean$parameter_group)
summary(parameter_clean$parameter_group)

### Putting the tables into MySQL

# In total 10 tables should be created

# They will be put into the MySQL database, the connection parameters are stored in MySQL variable

  MySQL <- dbConnect(MariaDB(),
                 host = DB_host,
                 port = DB_port,
                 user = DB_User,
                 password = DB_password,
                 dbname = DB_name)



# Empty the tables before filling them
dbExecute(MySQL, "SET FOREIGN_KEY_CHECKS = 0")
for (t in dbListTables(MySQL)) dbExecute(MySQL, paste0("TRUNCATE TABLE `", t, "`"))
dbExecute(MySQL, "SET FOREIGN_KEY_CHECKS = 1")



# First table would be Mouse, it needs columns "Mouse strain" and "Life stage", duplicates allowed. Those two lie in permissible_values.

mouse <-  permissible_values %>% distinct(strain = mouse_strain, life_stage= mouse_life_stage)
mouse$mouse_id <- seq_len(nrow(mouse))

united_results <- permissible_values %>%
  left_join(mouse, by = c("mouse_strain" = "strain",
                          "mouse_life_stage" = "life_stage")) %>%
  left_join(impc_param_clean  %>% distinct(parameterId, .keep_all = TRUE) %>% select(-name), by = c("parameter_id" = "parameterId")) %>% 
  rename(       # Change the names in the table to the column names in SQL.
    mouse_mgi_id = gene_accession_id,
    life_stage = mouse_life_stage,
    p_value = pvalue,
    original_parameter_id = impcParameterOrigId,
    parameter_description = description
    
  )  %>% 
  left_join(parameter_clean %>% select(-parameter_name), by = "parameter_id" )  %>% 
  left_join(impc_proc_clean %>% rename(
    procedure_description = description,
    procedure_name = name,
    parameter_is_mandatory = isMandatory
  ), by = c("original_parameter_id" = "impcParameterOrigId" ))


dbAppendTable(MySQL, "mouse", mouse)




# Next procedure_info. It is built from impc_proc_clean (IMPC_procedure.txt).
# Each original parameter ID is linked to the procedure it belongs to.

procedure_info <- impc_proc_clean %>%
  distinct(original_parameter_id = impcParameterOrigId, .keep_all = TRUE) %>%
  select(original_parameter_id, procedure_name = name, procedure_description = description)

# add original parameter IDs used in the data but missing from the procedure file, so the foreign key in parameter does not fail
missing_ids <- setdiff(na.omit(united_results$original_parameter_id), procedure_info$original_parameter_id)
procedure_info <- bind_rows(procedure_info, tibble(original_parameter_id = missing_ids))

dbAppendTable(MySQL, "procedure_info", procedure_info)

# Next mouse_mgi . 

mouse_mgi <- united_results %>% distinct(mouse_mgi_id)
dbAppendTable(MySQL, "mouse_mgi", mouse_mgi)

# Next parameter . it requires columns parameter_id , parameter_description , parameter_name , original_parameter_id (FK to procedure_info) , parameter_is_mandatory

parameter <- united_results %>% distinct(parameter_id, parameter_description, parameter_name, original_parameter_id, parameter_is_mandatory)
dbAppendTable(MySQL, "parameter", parameter)

# next analysis. it needs  analysis_id, p_value, mouse_mgi_id , parameter_id, mouse_id 

analysis <- united_results %>% distinct(analysis_id, p_value, mouse_mgi_id , parameter_id, mouse_id )
analysis$p_value[analysis$p_value < 0 | analysis$p_value > 1] <-  NA
dbAppendTable(MySQL, "analysis", analysis)

# next table is omim. it needs omim_id
# omim ids holds several ids, they are separated to not lose the data.

disease_long <- disease_info %>%
  separate_longer_delim(OMIM.IDs, delim = "|") %>%
  mutate( omim_id = trimws(OMIM.IDs))%>%
  filter(!is.na(omim_id))

omim <- disease_long %>% distinct(omim_id =OMIM.IDs ) 
dbAppendTable(MySQL, "omim", omim)

# next table is do_disease . it needs do_disease_id, disease_name

do_disease <- disease_info %>% distinct(do_disease_id = DO.Disease.ID
                                     , disease_name = DO.Disease.Name)
dbAppendTable(MySQL, "do_disease", do_disease)

# next is mouse_mgi_gene_symbol . it needs a new primary key, mouse_mgi_gene_symbol_id , and those columns - gene_symbol , mouse_mgi_id
mouse_mgi_gene_symbol <- united_results %>% distinct( gene_symbol ,  mouse_mgi_id) %>%
  mutate(mouse_mgi_gene_symbol_id = row_number())%>% 
  select(mouse_mgi_gene_symbol_id, gene_symbol, mouse_mgi_id)

dbAppendTable(MySQL, "mouse_mgi_gene_symbol", mouse_mgi_gene_symbol)

# next is mouse_mgi_omim_do_disease . large join table. it needs new primary key, mouse_mgi_omim_do_disease_id , and those columns - mouse_mgi_id , omim_id , do_disease_id 

mouse_mgi_omim_do_disease <-  disease_long %>% 
  mutate(do_disease_id = trimws(DO.Disease.ID),
         omim_id = trimws(OMIM.IDs),
         mouse_mgi_id = trimws(Mouse.MGI.ID)
         )  %>%  # this data was not previously cleaned, this is the cleaning step
  filter(
    !is.na(do_disease_id),
    !is.na(omim_id),
    !is.na(mouse_mgi_id), 
    mouse_mgi_id %in% mouse_mgi$mouse_mgi_id)    %>% # in the data provided there is much more disease data that occurs in the samples analysed
  distinct(do_disease_id, omim_id ,mouse_mgi_id )%>% 
  mutate (mouse_mgi_omim_do_disease_id = row_number()) # Add primary key in the end after filtering.

dbAppendTable(MySQL, "mouse_mgi_omim_do_disease", mouse_mgi_omim_do_disease)

# final table is parameter groupings table (parameter_groupings), which is essential for future parameter groups plotting. it needs parameter_id , grouping_name , grouping_name_id (PK)

parameter_groupings <-  united_results %>% 
  distinct(parameter_id, grouping_name = parameter_group)%>% 
  mutate (grouping_name_id = row_number()) # Add primary key in the end after filtering.

dbAppendTable(MySQL, "parameter_groupings", parameter_groupings)

dbDisconnect(MySQL)