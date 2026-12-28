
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

#................................ script description ...............................#
script_title <- "Figure 4"
script_description <- "
Creates the top-10 genus abundance objects and outputs used by the main
Figure 4 assembly workflow.
"

matrix_names <- matrix_names %>%
  filter(taxa_levs == "Genus")

testing = starting_r = ending_r <- 1

figure_number <- "4"

#................................ plot settings ...................................#
custom_name <- "_old"
treatment_order <- "PMA"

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

theme_common <- theme_global(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.text.y = element_markdown(size = rel(1.2), face = "bold")
  )

gPlot <- function(p) {
  # Example: p <- gPlot(p)
  p=p +
    scale_color_manual(
      values = palette_color,
      labels = palette_label,
      na.translate = FALSE,
      guide = guide_legend(reverse = TRUE)
    ) +
    scale_fill_manual(
      values = palette_color,
      labels = palette_label,
      na.translate = FALSE,
      guide = guide_legend(reverse = TRUE)
    ) +
    labs(
      fill = "",
      title = "",
      caption = "",
      y = ""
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
    custom_name)
  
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
    mutate(rel_abun_log10 = log10(rel_abun + 1e-9)) %>%
    mutate(group_counts_log10 = log10(group_counts + 1e-9)) %>%
    arrange(across(any_of(c(y_facet_group, x_facet_group, y_axis_group)))) %>%
    mutate(!!sym(y_facet_group) := factor(!!sym(y_facet_group), levels = y_facet_group_order)) %>%
    mutate(!!sym(y_axis_group) := factor(!!sym(y_axis_group), levels = y_axis_group_order)) %>%
    mutate(!!sym(x_facet_group) := factor(!!sym(x_facet_group), levels = x_facet_group_order)) %>%
    ungroup()
  
  plot_df <- plot_ind_df %>%
    group_by(feature, across(any_of(grouping_columns))) %>%
    summarize(
      group_mean_counts = mean(counts),
      sample_counts = mean(sample_counts),
      mean_rel_abun = mean(rel_abun),
      percent_rel_abun = 100 * mean(rel_abun),
      sd_rel_abun = sd(rel_abun, na.rm = TRUE),
      group_counts = mean(group_counts),
      .groups = "drop"
    ) %>%
    ungroup() %>%
    mutate(xmax_log10 = log10(group_mean_counts + sd_rel_abun + 1e-9)) %>%
    mutate(mean_rel_abun_log10 = log10(mean_rel_abun + 1e-9)) %>%
    mutate(group_counts_log10 = log10(group_counts + 1e-9)) %>%
    mutate(sd_rel_abun_log10 = log10(sd_rel_abun + 1e-9)) %>%
    left_join(feature_labels_df %>% select(-c(taxa)), by = c("feature", y_facet_group)) %>%
    arrange(across(any_of(c(y_facet_group, x_facet_group, y_axis_group)))) %>%
    mutate(!!sym(y_facet_group) := factor(!!sym(y_facet_group), levels = y_facet_group_order)) %>%
    mutate(!!sym(y_axis_group) := factor(!!sym(y_axis_group), levels = y_axis_group_order)) %>%
    mutate(!!sym(x_facet_group) := factor(!!sym(x_facet_group), levels = x_facet_group_order)) %>%
    mutate(sample_time_old = sample_time) %>%
    mutate(sample_time = paste(treatment, sample_time_old)) %>%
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
    mutate(
      had_star = startsWith(label_new, "*"),
      label_new = sub("_.*$", "", label_new),
      label_new = gsub("\\*", "", label_new),
      label_new = if_else(
        had_star,
        paste0("*", label_new, "*"),
        label_new
      )
    ) %>%
    select(-had_star)%>%
    select(rev(everything())) %>%
    ungroup()
  
  #=================== Label ordering and factor setup ==========================#
  
  label_new_order <- plot_df %>%
    arrange(plot_order) %>%
    distinct(label_new) %>%
    pull(label_new) %>%
    { c(
      .[grepl("consolidated", ., ignore.case = TRUE)],
      .[!grepl("consolidated", ., ignore.case = TRUE)]
    ) } %>%
    rev() %>%
    unname()
  
  label_new_order=unique(label_new_order)
  label_new_order
  
  plot_df <- plot_df %>%
    mutate(label_new = factor(label_new, levels = rev(label_new_order))) %>%
    select(label_new, location, sample_time, everything()) %>%
    arrange(rev(label_new))
  
  #================================= Plotting =================================#

    bg_df <- data.frame(
    ymin = seq(1.5, length(label_new_order) - 0.5, by = 2),
    ymax = seq(2.5, length(label_new_order) + 0.5, by = 2)
  )
  limit_x_max=100
  dodge_pos <- position_dodge(width = 0.8)
  
  st_plot <- ggplot(plot_df, aes(x = mean_rel_abun / .01, y = label_new)) +
    geom_rect(
      data = bg_df,
      aes(
        xmin = 1,
        xmax = limit_x_max,
        ymin = ymin,
        ymax = ymax
      ),
      inherit.aes = FALSE,
      fill = "grey95"
    ) +
    geom_col(
      aes(fill = !!sym(y_axis_group)),
      width = .6,
      position = dodge_pos,
      alpha = .7
    ) +
    #  scale_y_discrete(breaks = custom_breaks, labels = custom_labels) +
    scale_x_continuous(breaks = c(0, 25, 50, 75, 100))+
    facet_grid2(
      formula(paste("~", x_facet_group)),
      labeller = labeller(
        .rows = as_labeller(palette_label),
        .cols = as_labeller(palette_label)
      ),
      scale = "free_y",
      space = "free"
    )+
    geom_text(
      aes(
        label = round(mean_rel_abun / .01, 2),
        x = limit_x_max,
        color = "black",
        group = !!sym(y_axis_group)
      ),
      size = number_size,
      hjust = 1.1,
      fontface = "bold",
      show.legend = FALSE,
      position = position_dodge(width = 0.8)
    ) +
   # scale_y_discrete(labels = y_labels) +
    xlab("Percent Relative Abundance")
  
  st_plot <- gPlot(st_plot)
  
  #================================== Outputs =================================#
  
  saveRDS(
    st_plot,
    paste0(output_plot, output_stem, ".rds")
  )
  
  ggsave(
    paste0(output_plot, output_stem, ".png"),
    st_plot,
    width = 18
  )
  
} # end loop over r

################################################################################
message(paste("320 # FINISHED", script_title))
################################################################################

