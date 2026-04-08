################################### SETUP #####################################

get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    return(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path)))
  }
  getwd()
}

source(file.path(get_script_dir(), "_globalStuff.R"))

script_title <- "1 original tables to working tables"
script_description <- "
Creates the shotgun working matrix and matrix_names file from the original
shotgun abundance workbook. Also regenerates sample_reads.csv for downstream use.
"

working_matrix_path <- "data_tables/working_matrix"
working_matrix_file <- "working_matrix_Species.csv"
original_file <- "data_tables/original/otu_final_raw_abundance.xlsx"

################################## END SETUP ###################################


################################### ANALYSIS ###################################

message("40 # Create working matrix paths")

create_directory(working_matrix_path)

message("50 # Write matrix_names")

matrix_names <- tibble(
  taxa_levs = "Species",
  data_sets = "s0",
  taxa_plural = "Species",
  working_path = file.path(working_matrix_path, working_matrix_file),
  file_name = working_matrix_file,
  file_path = working_path
)

write.csv(matrix_names, "data_tables/matrix_names.csv", row.names = FALSE)

message("70 # Load and reshape original abundance table")

working_matrix <- read_excel(original_file) %>%
  mutate(Taxa = str_replace_all(Taxa, " ", ".")) %>%
  column_to_rownames(var = "Taxa") %>%
  t() %>%
  as.data.frame()

message("90 # Align sample names with metadata")

working_matrix1 <- working_matrix %>%
  rownames_to_column(var = "sample_id") %>%
  left_join(meta) %>%
  select(sample_id, sample_name, everything()) %>%
  filter(!is.na(sample_name)) %>%
  imPlode_sample_name()

message("110 # Summarize sample reads")

sample_reads <- rowSums(working_matrix1) %>%
  as.data.frame() %>%
  setNames("Reads") %>%
  mutate(taxa_level = "Species_Reads") %>%
  xPlode_sample_name()

sample_reads_df <- sample_reads %>%
  pivot_wider(names_from = taxa_level, values_from = Reads) %>%
  imPlode_sample_name()

write.csv(sample_reads_df, "data_tables/sample_reads.csv", row.names = FALSE)

message("130 # Write working matrix")

working_matrix1 %>%
  t() %>%
  as.data.frame() %>%
  write.csv(file.path(working_matrix_path, working_matrix_file))

################################## END ANALYSIS ################################


################################### OUTPUTS ####################################

print(matrix_names)
print(sample_reads_df)

################################## END OUTPUTS #################################


################################################################################
message(paste("170 # FINISHED", script_title))
################################################################################
