#################################### SETUP #####################################

get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep('^--file=', cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub('^--file=', '', file_arg[1]))))
  }
  if (requireNamespace('rstudioapi', quietly = TRUE) && rstudioapi::isAvailable()) {
    return(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path)))
  }
  getwd()
}

script_dir <- get_script_dir()
source(file.path(script_dir, '_globalStuff.R'))

#=============================================================================#
# Build PMA-only Figure 7 tables using the original full-taxon BSL2 filter.
# Keeps only the top 5 taxa by summed abundance and writes count/log-count
# tables in both location-wide and sample-time-wide layouts without plotting.
#=============================================================================#

script_title <- 'Figure_7_PMA_top5_tables'
figure_number <- '7'

################################## END SETUP ###################################

#################################### INPUTS ####################################

parameter_sets <- list(
  set1 = list(
    filter1_group = 'experiment',
    y_axis_group  = 'sample_time',
    x_facet_group = 'location',
    y_facet_group = 'treatment'
  )
)

################################## END INPUTS ###################################

################################## MAIN LOOP ###################################

message('Figure 7 PMA top-5 table build starting')

starting_r <- 1
ending_r <- nrow(matrix_names)

for (r in starting_r:ending_r) {
  taxa_levs <- matrix_names[r, 'taxa_levs']
  data_set  <- matrix_names[r, 'data_sets']

  list2env(parameter_sets[[paste0('set', match(data_set, data_set_order))]], envir = .GlobalEnv)

  groups <- c('filter1_group', 'y_axis_group', 'x_facet_group', 'y_facet_group')
  for (var in groups) {
    group_value <- get(var)
    assign(paste0(var, '_order'), get(paste0(group_value, '_order')))
  }

  message('Loading matrix and filtering metadata groups')
  df_matrix1 <- read.csv(matrix_names[r, 'file_path'], check.names = FALSE, row.names = 1) %>%
    t() %>%
    as.data.frame() %>%
    xPlode_sample_name() %>%
    filter(.data[[filter1_group]] %in% filter1_group_order) %>%
    filter(.data[[y_facet_group]] %in% y_facet_group_order) %>%
    filter(.data[[x_facet_group]] %in% x_facet_group_order) %>%
    filter(.data[[y_axis_group]] %in% y_axis_group_order) %>%
    ungroup()

  message('Applying PMA-only full-taxon BSL2 filter')
  qLoad('data_tables/BSL2_taxa_deselect.xlsx')

  bsl2_taxa_deselect <- BSL2_taxa_deselect %>%
    mutate(
      epithet = sub('^[^ ]+\\s+', '', Taxon),
      full_taxon = sub(' ', '.', Taxon),
      Row = row_number()
    )

  df_matrix_new <- df_matrix1 %>%
    mutate(sample_name = ifelse(is.na(Subject.ID), sample_name, Subject.ID)) %>%
    ungroup() %>%
    filter(treatment == 'PMA') %>%
    imPlode_sample_name() %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column(var = 'Taxa') %>%
    mutate(
      Species = sub('.*;s_', '', Taxa),
      epithet = if_else(
        grepl('\\.', Species),
        sub('^[^.]*\\.', '', Species),
        NA_character_
      )
    ) %>%
    select(Species, epithet, everything())

  df_full_taxon <- bsl2_taxa_deselect %>%
    left_join(
      df_matrix_new %>% select(-epithet),
      by = c('full_taxon' = 'Species'),
      relationship = 'many-to-many'
    ) %>%
    filter(!is.na(Taxa))

  message('Rebuilding PMA sample-by-feature matrix')
  df_matrix_filtered <- df_full_taxon %>%
    column_to_rownames(var = 'Taxa') %>%
    select(-any_of(names(bsl2_taxa_deselect))) %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column(var = 'Subject.ID') %>%
    left_join(meta) %>%
    filter(.data[[filter1_group]] %in% filter1_group_order) %>%
    filter(.data[[y_facet_group]] %in% y_facet_group_order) %>%
    filter(.data[[x_facet_group]] %in% x_facet_group_order) %>%
    filter(.data[[y_axis_group]] %in% y_axis_group_order) %>%
    ungroup()

  df_matrix <- df_matrix_filtered %>%
    imPlode_sample_name() %>%
    mutate_all(as.numeric) %>%
    select(which(colSums(.) > 0))

  feature_names <- names(df_matrix)
  feature_labels_df <- feature_labels(y_facet_group, averaging_group = x_facet_group)

  message('Building long PMA table and selecting top 5 taxa by summed counts')
  plot_ind_df <- df_matrix %>%
    xPlode_sample_name() %>%
    pivot_longer(cols = any_of(feature_names), names_to = 'feature', values_to = 'counts') %>%
    left_join(feature_labels_df %>% select(-c(taxa)), by = c('feature', y_facet_group)) %>%
    group_by(feature, across(any_of(y_facet_group))) %>%
    mutate(grouped_feature_counts = sum(counts)) %>%
    filter(grouped_feature_counts > 0) %>%
    group_by(sample_name) %>%
    mutate(sample_counts = sum(counts)) %>%
    ungroup() %>%
    mutate(rel_abun = counts / sample_counts) %>%
    mutate(
      label_new = feature_label %>%
        sub(';.*', '', .) %>%
        sub('.*_', '', .) %>%
        gsub('\\.', ' ', .) %>%
        ifelse(grepl('^(g__|s__)', feature_label), paste0('<i>', ., '</i>'), .)
    ) %>%
    mutate(label_new2 = paste(label_new, rel_abun_label)) %>%
    select(label_new, location, sample_time, treatment, counts, rel_abun, sample_counts, feature, label_new2) %>%
    distinct() %>%
    filter(treatment == 'PMA')

  top5_labels <- plot_ind_df %>%
    group_by(label_new) %>%
    summarise(label_counts = sum(counts, na.rm = TRUE), .groups = 'drop') %>%
    arrange(desc(label_counts)) %>%
    slice_head(n = 5) %>%
    pull(label_new)

  df_figure_7 <- plot_ind_df %>%
    filter(label_new %in% top5_labels) %>%
    group_by(label_new) %>%
    mutate(label_counts = sum(counts, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(label_new = paste0(label_new, '_', label_counts)) %>%
    arrange(desc(label_counts), sample_time, location)

  day_order <- c('Day 0', 'Day 5', 'Day 10', 'Day 15', 'Day 20')

  message('Creating workbook tables')
  df_counts <- df_figure_7 %>%
    select(label_new, location, sample_time, treatment, counts, feature, label_new2) %>%
    distinct() %>%
    pivot_wider(
      names_from = location,
      values_from = counts,
      values_fill = 0
    ) %>%
    select(treatment, label_new2, any_of(location_order), sample_time) %>%
    arrange(factor(sample_time, levels = day_order), label_new2) %>%
    rename(taxon = label_new2)

  df_log_counts <- df_figure_7 %>%
    select(label_new, location, sample_time, treatment, counts, feature, label_new2) %>%
    mutate(log10_counts = log10(counts + 1)) %>%
    distinct() %>%
    select(-counts) %>%
    pivot_wider(
      names_from = location,
      values_from = log10_counts,
      values_fill = 0
    ) %>%
    select(treatment, label_new2, any_of(location_order), sample_time) %>%
    arrange(factor(sample_time, levels = day_order), label_new2) %>%
    rename(taxon = label_new2)

  df_counts_by_time <- df_figure_7 %>%
    select(label_new, location, sample_time, treatment, counts, feature, label_new2) %>%
    distinct() %>%
    pivot_wider(
      names_from = location,
      values_from = counts,
      values_fill = 0
    ) %>%
    select(treatment, sample_time, any_of(location_order), label_new2) %>%
    arrange(match(label_new2, unique(df_counts$taxon)), factor(sample_time, levels = day_order)) %>%
    rename(taxon = label_new2)

  df_log_counts_by_time <- df_figure_7 %>%
    select(label_new, location, sample_time, treatment, counts, feature, label_new2) %>%
    mutate(log10_counts = log10(counts + 1)) %>%
    distinct() %>%
    select(-counts) %>%
    pivot_wider(
      names_from = location,
      values_from = log10_counts,
      values_fill = 0
    ) %>%
    select(treatment, sample_time, any_of(location_order), label_new2) %>%
    arrange(match(label_new2, unique(df_counts$taxon)), factor(sample_time, levels = day_order)) %>%
    rename(taxon = label_new2)

  figure7_dir <- file.path('Figure 7 files')
  dir.create(figure7_dir, recursive = TRUE, showWarnings = FALSE)

  output_xlsx <- file.path(figure7_dir, 'Figure_7_PMA_top5_BSL2_tables.xlsx')

  sheet_list <- list(
    Figure_7_PMA_counts = df_counts,
    Figure_7_PMA_log_counts = df_log_counts,
    Figure_7_PMA_counts_by_time = df_counts_by_time,
    Figure_7_PMA_log_counts_by_time = df_log_counts_by_time,
    Figure_7_PMA_long = df_figure_7
  )

  write_formatted_workbook(sheet_list, output_xlsx)

  message(paste('Finished:', normalizePath(output_xlsx, winslash = '/')))
}

hash_line('=', 'Figure 7 PMA top-5 table build complete')

################################ END MAIN LOOP #################################


