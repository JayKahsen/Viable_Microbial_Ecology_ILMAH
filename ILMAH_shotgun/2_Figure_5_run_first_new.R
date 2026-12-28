
#################################### SETUP #####################################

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

#=================================== Inputs ===================================#

script_title <- "Figure 5"
script_description <- "
Creates the Figure 5 shotgun abundance panel used by the NMDS assembly workflow.
Saves the abundance plot as an RDS object and review PNG for downstream assembly.
"

matrix_names <- matrix_names %>%
  filter(taxa_levs == "Species")

testing = starting_r = ending_r <- 1

figure_number <- "5"

custom_name <- "";treatment_order <- "PMA"

parameter_sets <- list(
  set1 = list(
    filter1_group = "experiment",
    y_axis_group = "sample_time",
    x_facet_group = "location",
    y_facet_group = "treatment",
    number_size = 1
  )
)

#================================= Functions ==================================#
sample_time_order=c('Day 0','Day 5','Day 10','Day 15','Day 20')


palette_color_sample_time=c(
  'Day 0'  = "#440154",
  'Day 5'  = "#3B528B",
  'Day 10' = "#21918C",
  'Day 15' = "#5DC863",
  #'Day 20' = "#FDE725",
  'Day 20' = "gold"
)


theme_common <- theme_global(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.title.y = element_markdown(size = rel(1.3)),
    axis.text.y = element_markdown(size = rel(1.2), face = "bold"),
    axis.text.x = element_markdown(size = rel(1.2), face = "bold")
  )

gPlot <- function(p) {
  # Example: p <- gPlot(p)
  p +
    scale_color_manual(
      values = palette_color,
      labels = palette_label,
      na.translate = FALSE,
      guide = guide_legend(reverse = TRUE)
    ) +
    scale_fill_manual(
      values = palette_color,
      labels = palette_label,
      na.translate = FALSE#,
     # guide = guide_legend(reverse = TRUE)
    ) +
    labs(
      fill = "",
      title = "",
      caption = "",
      y = "Percent Relative Abundance"
    ) +
    guides(color = "none") +
    theme_common
  print(p)
}

################################## END SETUP ###################################

################################### ANALYSIS ###################################

if (!exists("ending_r")) {
  ending_r <- nrow(matrix_names)
}

if (!exists("starting_r")) {
  starting_r <- 1
}

if (exists("testing")) {
  starting_r <- ending_r <- testing
}

for (r in starting_r:ending_r) {
  
  #============================= Dataset selection ==============================#
  
  taxa_levs <- matrix_names[r, "taxa_levs"]
  data_set <- matrix_names[r, "data_sets"]
  
  list2env(
    parameter_sets[[paste0("set", match(data_set, data_set_order))]],
    envir = .GlobalEnv
  )
  
  groups <- c("filter1_group", "y_axis_group", "x_facet_group", "y_facet_group")
  
  for (var in groups) {
    group_value <- get(var)
    assign(paste0(var, "_order"), get(paste0(group_value, "_order")))
  }
  
  grouping_columns <- c(y_axis_group, x_facet_group, y_facet_group)
  test_across <- c(x_facet_group, y_facet_group)
  output_stem <- paste0(
    "Figure_", figure_number, "_", taxa_levs, "_abundance",
    custom_name
  )
  
  #============================ Load and filter data ============================#
  
  df_matrix1 <- read.csv(matrix_names[r, "file_path"], check.names = FALSE, row.names = 1) %>%
    t() %>%
    as.data.frame() %>%
    xPlode_sample_name() %>%
    filter(.data[[filter1_group]] %in% filter1_group_order) %>%
    filter(.data[[y_facet_group]] %in% y_facet_group_order) %>%
    filter(.data[[x_facet_group]] %in% x_facet_group_order) %>%
    filter(.data[[y_axis_group]] %in% y_axis_group_order) %>%
    ungroup()
  
  #======================= Matrix prep and top features =========================#
  
  df_matrix2 <- df_matrix1 %>%
    imPlode_sample_name() %>%
    mutate_all(as.numeric) %>%
    select(which(colSums(.) > 0))
  
  df_matrix <- combine_keep_top10(
    df = df_matrix2,
    averaging_columns = c("location", "sample_time", "treatment")
  )
  
  feature_names <- names(df_matrix)
  
  kw_group_results <- Kruskal_Mann_Whitney_Test(
    df = df_matrix,
    testing_group = y_axis_group,
    category_group = test_across
  )
  
  feature_labels_df <- feature_labels(y_facet_group, averaging_group = x_facet_group)
  
  y_axis_group_order <- rev(y_axis_group_order)
  
  #====================== Long format for plotting data =========================#
  
  plot_ind_df <- df_matrix %>%
    xPlode_sample_name() %>%
    pivot_longer(
      cols = any_of(feature_names),
      names_to = "feature",
      values_to = "counts"
    ) %>%
    left_join(feature_labels_df %>% select(-c(taxa)), by = c("feature", y_facet_group)) %>%
    group_by(feature, across(any_of(y_facet_group))) %>%
    mutate(grouped_feature_counts = sum(counts)) %>%
    filter(grouped_feature_counts > 0) %>%
    group_by(sample_name) %>%
    mutate(sample_counts = sum(counts)) %>%
    ungroup() %>%
    mutate(rel_abun = counts / sample_counts) %>%
    group_by(across(any_of(y_facet_group))) %>%
    mutate(group_counts = mean(sample_counts)) %>%
    ungroup() %>%
    #mutate(rel_abun_log10 = log10(rel_abun + 1e-9)) %>%
   # mutate(group_counts_log10 = log10(group_counts + 1e-9)) %>%
    arrange(across(any_of(c(y_facet_group, x_facet_group, y_axis_group)))) %>%
    mutate(!!sym(y_facet_group) := factor(!!sym(y_facet_group), levels = y_facet_group_order)) %>%
    mutate(!!sym(y_axis_group) := factor(!!sym(y_axis_group), levels = y_axis_group_order)) %>%
    mutate(!!sym(x_facet_group) := factor(!!sym(x_facet_group), levels = x_facet_group_order)) %>%
    ungroup()
  
  plot_df <- plot_ind_df %>%
    group_by(feature, across(any_of(grouping_columns))) %>%
    summarize(
      rel_abun=rel_abun,
      group_mean_counts = mean(counts),
      sample_counts = mean(sample_counts),
      mean_rel_abun = mean(rel_abun),
      percent_rel_abun = 100 * mean(rel_abun),
      sd_rel_abun = sd(rel_abun, na.rm = TRUE),
      group_counts = mean(group_counts),
      .groups = "drop"
    ) %>%
    ungroup() %>%
    #mutate(xmax_log10 = log10(group_mean_counts + sd_rel_abun + 1e-9)) %>%
    #mutate(mean_rel_abun_log10 = log10(mean_rel_abun + 1e-9)) %>%
   # mutate(group_counts_log10 = log10(group_counts + 1e-9)) %>%
    #mutate(sd_rel_abun_log10 = log10(sd_rel_abun + 1e-9)) %>%
    left_join(feature_labels_df %>% select(-c(taxa)), by = c("feature", y_facet_group)) %>%
    arrange(across(any_of(c(y_facet_group, x_facet_group, y_axis_group)))) %>%
    mutate(!!sym(y_facet_group) := factor(!!sym(y_facet_group), levels = y_facet_group_order)) %>%
    mutate(!!sym(y_axis_group) := factor(!!sym(y_axis_group), levels = y_axis_group_order)) %>%
    mutate(!!sym(x_facet_group) := factor(!!sym(x_facet_group), levels = x_facet_group_order)) %>%
   # mutate(sample_time_old = sample_time) %>%
   # mutate(sample_time = paste(treatment, sample_time_old)) %>%
    mutate(sample_time = factor(sample_time, levels = sample_time_order)) %>%
    mutate(
      label_new = ifelse(
        grepl("Consolidated", feature_label, ignore.case = TRUE),
        feature_label,
        feature_label %>%
          sub("^[a-z]_+", "", .) %>%
          gsub("\\.", " ", .) %>%
          ifelse(
            grepl("^(g_|s_)", feature_label),
            paste0("*", ., "*"),
            .
          )
      )
    ) %>%
    mutate(label_new = sub("_.*$", "", label_new))%>%
    mutate(label_new = ifelse(startsWith(label_new, "*"),
                              paste0("<i>",gsub("\\*", "", label_new),"</i>"),
                              label_new))%>%
    select(rev(everything())) %>%
    group_by(label_new,location)%>%
    mutate(mean_day=mean(mean_rel_abun))%>%
    ungroup()
 
  #=================== Label ordering and factor setup ==========================#
  
  label_new_order <- plot_df %>%
    arrange(plot_order) %>%
    select(feature, label_new,rel_abun_label) %>%
    distinct() %>%
    mutate(
      kingdom = case_when(
        grepl("^k_Bacteria", feature) ~ "Bacteria",
        grepl("^k_Eukaryota", feature) ~ "Eukaryota",
        TRUE ~ "Other"
      )
    ) %>%
    arrange(kingdom,desc(rel_abun_label)) %>% 
    pull(label_new) %>%
    unname()
  
  label_new_order=unique(label_new_order)
  label_new_order
  
  plot_df <- plot_df %>%
    mutate(label_new = factor(label_new, levels = rev(label_new_order))) %>%
    mutate(label_num = as.integer(label_new)) %>%
    select(label_num, label_new, location, sample_time, everything()) %>%
    arrange(rev(label_num))%>%
    ungroup()
  message('#================================= Plotting =================================#')
  assign_palette(label_new_order)
  
  #palette_new <- setNames(
  #  palette_common[seq_along(rev(label_new_order))],
  #  rev(label_new_order)
  #)

   #palette_new
   #palette_color=c(palette_color,palette_new)
  ######################################################
  st_plot <- ggplot(
    plot_df,
    aes(
      x = sample_time,
      y = rel_abun / .01,
      fill = label_new
    )
  ) +
    geom_col(width = 0.75, color = "black", linewidth = 0.15) +
    facet_grid2(
      formula(paste("~", x_facet_group)),
      labeller = labeller(
        .rows = as_labeller(palette_label),
        .cols = as_labeller(palette_label)
      ),
      scale = "free_y",
      space = "free"
    ) +
    coord_cartesian(ylim = c(0, 100)) +
    labs(
      y = "Percent Relative Abundance",
      x = "",
      fill = ""
    ) +
    guides(
      fill = guide_legend(ncol = 7,
      reverse=TRUE)
    ) +
    theme_common +
    theme(
      axis.text.x = element_markdown(
        angle = 90,
        vjust = 0.5,
        hjust = 1
      ),
      legend.text = ggtext::element_markdown(),
      legend.position = "bottom"
    )+    scale_fill_manual(
      values = palette_color,
      #labels = palette_label,
      na.translate = FALSE#,
      # guide = guide_legend(reverse = TRUE)
    ) 

  print(st_plot)
  ######################################################


  #================================== Outputs =================================#
   plot_width <- 18
   plot_height <- 6

  saveRDS(
    st_plot,
    paste0(output_plot, output_stem,'.rds')
  )

  ggsave(
    paste0(output_plot, output_stem,'.png'),
    st_plot,
    width = plot_width,height=plot_height
  )
  
  
  ggsave(
    paste0(output_plot, output_stem, ".tiff"),
    st_plot,width = plot_width,height = plot_height,
    units = "in",dpi = 600,device = "tiff",compression = "lzw"
  )


  
} # end loop over r

################################# END ANALYSIS #################################
################################# supplemental table #################################
#=========================== Supplemental Table Output ===========================#

if (!requireNamespace("openxlsx", quietly = TRUE)) {
  install.packages("openxlsx")
}

library(openxlsx)

supp_title <- paste0(
  "Supplemental Table S",
  figure_number,
  ". Relative abundance (%) of the dominant microbial taxa across ILMAH locations as measured by shotgun metagenomic sequencing."
)

loc_order <- as.character(x_facet_group_order)
time_order <- as.character(sample_time_order)

full_col_grid <- tidyr::expand_grid(
  location = loc_order,
  sample_time = time_order
) %>%
  mutate(col_name = paste(location, sample_time, sep = "__"))

supp_long <- plot_df %>%
  mutate(
    taxon = as.character(label_new),
    taxon = gsub("<[^>]+>", "", taxon),
    taxon = gsub("\\*", "", taxon),
    location = as.character(.data[[x_facet_group]]),
    sample_time = as.character(sample_time),
    col_name = paste(location, sample_time, sep = "__"),
    percent_rel_abun = round(percent_rel_abun, 2)
  ) %>%
  group_by(taxon, col_name) %>%
  summarize(
    percent_rel_abun = mean(percent_rel_abun, na.rm = TRUE),
    .groups = "drop"
  )

taxon_order <- plot_df %>%
  mutate(
    taxon = as.character(label_new),
    taxon = gsub("<[^>]+>", "", taxon),
    taxon = gsub("\\*", "", taxon)
  ) %>%
  distinct(label_num, taxon) %>%
  arrange(label_num) %>%
  pull(taxon)

taxon_order=rev(taxon_order)

supp_wide <- supp_long %>%
  mutate(col_name = factor(col_name, levels = full_col_grid$col_name)) %>%
  pivot_wider(
    id_cols = taxon,
    names_from = col_name,
    values_from = percent_rel_abun,
    values_fill = NA
  )

missing_cols <- setdiff(full_col_grid$col_name, names(supp_wide))

for (mc in missing_cols) {
  supp_wide[[mc]] <- NA_real_
}

supp_wide <- supp_wide %>%
  mutate(taxon = factor(taxon, levels = taxon_order)) %>%
  arrange(taxon) %>%
  mutate(taxon = as.character(taxon)) %>%
  select(taxon, all_of(full_col_grid$col_name))

wb <- createWorkbook()
addWorksheet(wb, "Supplemental Table")

writeData(wb, "Supplemental Table", supp_title, startRow = 1, startCol = 1)

location_header <- c(
  "Taxon",
  ifelse(full_col_grid$sample_time == time_order[1], full_col_grid$location, "")
)

day_header <- c(
  "Taxon",
  full_col_grid$sample_time
)

writeData(
  wb,
  "Supplemental Table",
  t(location_header),
  startRow = 3,
  startCol = 1,
  colNames = FALSE
)

writeData(
  wb,
  "Supplemental Table",
  t(day_header),
  startRow = 4,
  startCol = 1,
  colNames = FALSE
)

writeData(
  wb,
  "Supplemental Table",
  supp_wide,
  startRow = 5,
  startCol = 1,
  colNames = FALSE,
  keepNA = FALSE
)

setColWidths(wb, "Supplemental Table", cols = 1:ncol(supp_wide), widths = "auto")
freezePane(wb, "Supplemental Table", firstActiveRow = 5, firstActiveCol = 2)

saveWorkbook(
  wb,
  paste0(output_data, "Supplemental_Table_S", figure_number, "_", taxa_levs, "_relative_abundance.xlsx"),
  overwrite = TRUE
)



################################################################################
message(paste("310 # FINISHED", script_title))
################################################################################
