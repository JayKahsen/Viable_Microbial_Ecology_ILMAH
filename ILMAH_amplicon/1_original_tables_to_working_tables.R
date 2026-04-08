################################################################################
message("10 # SETUP")
################################################################################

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

#................................ script description ...............................#
script_title <- "working_tables"
script_description <- "
Builds ILMAH amplicon working matrices from the included original tables.
Writes matrix_names.csv, sample_reads.csv, and the working_matrix files used by
the downstream figure scripts.
"

#................................ local settings ..................................#
working_matrix_path <- "data_tables/working_matrix"
taxa_file_map <- c(
  ASV = "Rarefied_FeatureTable_10000.tsv",
  Phylum = "Rarefied_Phylum_10000.tsv",
  Class = "Rarefied_Class_10000.tsv",
  Order = "Rarefied_Order_10000.tsv",
  Family = "Rarefied_Family_10000.tsv",
  Genus = "Rarefied_Genus_10000.tsv"
)

################################################################################
message(paste("40 # END SETUP", script_title))
################################################################################


################################################################################
message("50 # BUILD MATRIX LOOKUP")
################################################################################

create_directory(working_matrix_path)

names(taxa_plural) <- taxa_levels

matrix_names <- tibble(
  taxa_levs = taxa_levels,
  data_sets = "s0",
  taxa_plural = unname(taxa_plural[taxa_levels]),
  working_path = file.path(working_matrix_path, paste0("working_matrix_", taxa_levels, ".csv")),
  file_name = paste0("working_matrix_", taxa_levels, ".csv"),
  file_path = working_path
)

write.csv(matrix_names, "data_tables/matrix_names.csv", row.names = FALSE)
qPrint("created matrix_names.csv")


################################################################################
message("90 # BUILD WORKING MATRICES")
################################################################################

sample_reads_df <- NULL

for (taxa_levs in taxa_levels) {
  qPrint(taxa_levs)

  input_file <- file.path("data_tables", "original", taxa_file_map[[taxa_levs]])

  raw_matrix <- read.delim(
    input_file,
    check.names = FALSE,
    row.names = 1,
    skip = 1
  ) %>%
    t() %>%
    as.data.frame()

  working_matrix <- raw_matrix %>%
    rownames_to_column(var = "sample_id") %>%
    left_join(meta, by = "sample_id") %>%
    select(any_of(meta_names), everything()) %>%
    filter(!is.na(sample_name)) %>%
    imPlode_sample_name()

  sample_reads <- rowSums(working_matrix) %>%
    as.data.frame() %>%
    setNames("Reads") %>%
    mutate(taxa_level = paste0(taxa_levs, "_Reads")) %>%
    xPlode_sample_name()

  sample_reads_df <- bind_rows(sample_reads_df, sample_reads)

  working_matrix %>%
    t() %>%
    as.data.frame() %>%
    write.csv(file.path(working_matrix_path, paste0("working_matrix_", taxa_levs, ".csv")))
}

sample_reads_df %>%
  pivot_wider(names_from = taxa_level, values_from = Reads) %>%
  imPlode_sample_name() %>%
  write.csv("data_tables/sample_reads.csv")


################################################################################
message(paste("150 # FINISHED", script_title))
################################################################################
