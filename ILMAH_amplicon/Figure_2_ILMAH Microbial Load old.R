
#################################### SETUP ######################################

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
script_title <- "Figure 2"
script_description <- "
Creates the ILMAH microbial load figure outputs from the metadata-linked
amplicon-associated load measurements.
"

#................................ plot settings ...................................#
options(scipen = 999)

log_limits   <- c(NA, NA)
zoom         <- c(1e3, 3e10)
margin_size  <- 0

#=================================== Theme ====================================#

# Common theme applied to all plots
theme_common <- theme_global(base_size = 11) +
  theme(
    legend.position    = "bottom",
    panel.grid.major.y = element_line(color = "gray85", size = 0.25),
    plot.margin        = margin(margin_size, margin_size, margin_size, margin_size),
    axis.text.y        = element_markdown(size = rel(1.2), face = "bold")
  )
theme_common

#=============================== Plot Wrapper =================================#

# gPlot(): applies palettes, labels, scales, and theme
gPlot <- function(p) {
  p <- p +
    scale_color_manual(values = palette_color, labels = palette_label) +
    scale_fill_manual(values = palette_color, labels = palette_label) +
    scale_shape_manual(values = palette_shape, labels = palette_label) +
    scale_pattern_manual(values = palette_pattern, labels = palette_label) +
    scale_linetype_manual(values = palette_linetype, labels = palette_label) +
    scale_size_manual(values = palette_size, labels = palette_label) +
    labs(
      fill     = "",
      color    = "",
      pattern  = "",
      shape    = "",
      linetype = "",
      size     = "",
      x        = "",
      y        = ""
    ) +
    theme_common
  print(p)
  return(p)
}

############################### DATA PROCESSING ################################

#============================== Long Formatting ================================#

df_plot1 <- meta %>%
  pivot_longer(cols = any_of(metric), names_to = "metric", values_to = "values") %>%
  mutate(
    domain = case_when(
      str_starts(metric, "Bacterial") ~ "Bacterial",
      str_starts(metric, "Fungal")    ~ "Fungal",
      str_starts(metric, "ATP")       ~ "Both",
      TRUE                            ~ "Other"
    ),
    plot_group = factor(metric, levels = metric_order),
    metric     = factor(metric, levels = metric_order)
  ) %>%
  filter(location %in% location_order) %>%
  mutate(
    location    = factor(location, levels = location_order),
    sample_time = factor(sample_time, levels = rev(sample_time_order))
  ) %>%
  ungroup()

#============================== Traffic Grouping ===============================#

df_plot2 <- df_plot1 %>%
  filter(treatment == "No PMA") %>%
  select(sample_name, sample_time, location, treatment, metric, values,
         plot_group, domain) %>%
  mutate(
    traffic = case_when(
      location %in% c("Entrance", "Kitchen", "Bathroom", "Crew Quarters") ~ "High",
      location %in% c("Exercise Module", "Medical Bay",
                      "Plant Production Module", "EVA Module") ~ "Low",
      TRUE ~ NA_character_
    )
  )

#============================== Log Transforming ===============================#

df_plot2_log <- df_plot2 %>%
  mutate(
    values_pc    = values + 1,
    values_log10 = log10(values_pc),
    values_raw   = values,
    values       = values_log10
  )

######################### ANALYSIS (NOT USED FOR PLOT) #########################

#============================= Summary by Location =============================#

summary_loc <- df_plot2_log %>%
  group_by(metric, domain, location) %>%
  summarise(
    n_total    = n(),
    n_zero     = sum(values_pc == 1, na.rm = TRUE),
    n_nonzero  = sum(values_pc > 1,  na.rm = TRUE),
    mean_log10 = mean(values_log10, na.rm = TRUE),
    min_log10  = min(values_log10, na.rm = TRUE),
    max_log10  = max(values_log10, na.rm = TRUE),
    .groups = "drop"
  )
print(summary_loc)

#============================= Summary by Traffic ==============================#

summary_traffic <- df_plot2_log %>%
  group_by(metric, domain, traffic) %>%
  summarise(
    n_total    = n(),
    n_zero     = sum(values_pc == 1, na.rm = TRUE),
    n_nonzero  = sum(values_pc > 1,  na.rm = TRUE),
    mean_log10 = mean(values_log10, na.rm = TRUE),
    min_log10  = min(values_log10, na.rm = TRUE),
    max_log10  = max(values_log10, na.rm = TRUE),
    .groups = "drop"
  )
print(summary_traffic)

#============================== Summary by Domain ==============================#

summary_domain <- df_plot2_log %>%
  group_by(metric, domain) %>%
  summarise(
    n_total    = n(),
    n_zero     = sum(values_pc == 1, na.rm = TRUE),
    n_nonzero  = sum(values_pc > 1,  na.rm = TRUE),
    mean_log10 = mean(values_log10, na.rm = TRUE),
    min_log10  = min(values_log10, na.rm = TRUE),
    max_log10  = max(values_log10, na.rm = TRUE),
    .groups = "drop"
  )
print(summary_domain)

#============================== ANOVA + Tukey =================================#

df_dPCR <- df_plot2_log %>%
  filter(str_detect(metric, "dPCR") | str_detect(metric, "ATP"))

anova_results <- df_dPCR %>%
  group_by(metric, domain) %>%
  group_modify(~ broom::tidy(aov(values ~ location, data = .x))) %>%
  ungroup()
print(anova_results)

sig_tests <- anova_results %>%
  filter(term == "location", p.value < 0.05)
print(sig_tests)

tukey_results <- df_dPCR %>%
  semi_join(sig_tests, by = c("metric", "domain")) %>%
  group_by(metric, domain) %>%
  group_modify(~ {
    a <- aov(values ~ location, data = .x)
    broom::tidy(TukeyHSD(a, "location"))
  }) %>%
  ungroup()
print(tukey_results, n = 100)

#============================== Traffic t-tests ================================#

ttest_results <- df_dPCR %>%
  group_by(metric, domain) %>%
  group_modify(~ broom::tidy(t.test(values ~ traffic, data = .x))) %>%
  ungroup()
print(ttest_results)

################################### PLOTTING ###################################

#============================== Per-Location Plots =============================#

plot_list <- list()

for (loco in location_order) {
  
  df_plot <- df_plot2 %>% filter(location == loco)
  
  column_width <- 0.7
  dodge_width  <- 0.8
  
  p <- ggplot(
    df_plot,
    aes(
      x       = sample_time,
      y       = values,
      group   = metric,
      color   = metric,
      fill    = metric,
      pattern = metric
    )
  ) +
    geom_point(aes(shape = metric, size = metric, linetype = metric), alpha = 0) +
    
    #............................... CFU columns ................................#
    
    geom_col(
      data = df_plot %>% filter(metric %in% c("Bacterial_CFU", "Fungal_CFU")),
      position = position_dodge(width = dodge_width),
      width = column_width
    ) +
    geom_col(
      data = df_plot %>% filter(metric %in% c("Bacterial_CFU", "Fungal_CFU")),
      position = position_dodge(width = dodge_width),
      color = "gray30",
      width = column_width
    ) +
    geom_col_pattern(
      data = df_plot %>% filter(metric %in% c("Bacterial_CFU", "Fungal_CFU")),
      position = position_dodge(width = dodge_width),
      width = column_width,
      pattern_key_scale_factor = 0.2,
      pattern_fill = "black",
      color = "black"
    ) +
    
    #................................. ATP line ..................................#
    
    geom_line(
      data = df_plot %>% filter(metric %in% c("ATP_RLU")),
      aes(color = metric, linetype = metric),
      linewidth = 1
    ) +
    geom_point(
      data = df_plot %>% filter(metric %in% c("ATP_RLU")),
      aes(shape = metric, size = metric)
    ) +
    
    #................................. dPCR lines ................................#
    
    geom_line(
      data = df_plot %>% filter(metric %in% c("Bacterial_dPCR", "Fungal_dPCR")),
      aes(linetype = metric),
      position = position_dodge(width = dodge_width),
      linewidth = 1
    ) +
    geom_point(
      data = df_plot %>% filter(metric %in% c("Bacterial_dPCR", "Fungal_dPCR")),
      aes(shape = metric, size = metric),
      position = position_dodge(width = dodge_width),
      fill = "white"
    ) +
    
    facet_wrap(~ location, nrow = 2, labeller = labeller(.cols = palette_label)) +
    coord_cartesian(ylim = zoom) +
    scale_y_log10(labels = log_labels_bold, breaks = log_breaks, limits = log_limits)
  
  p <- gPlot(p)
  plot_list[[loco]] <- p
}

#============================== Combined Layout ================================#

plot_title   <- ""
y_axis_title <- "Microbial Load (log scale)"
x_axis_title <- "Sampling Days"

plot_layout <- (
  wrap_plots(plot_list, nrow = 2, guides = "collect") &
    theme(
      legend.position    = "bottom",
      legend.box.spacing = unit(2, "lines")
    )
)

final_plot <- plot_layout +
  plot_annotation(
    title = plot_title,
    theme = theme(
      plot.title  = element_text(hjust = 0.5, size = 20, face = "bold"),
      plot.margin = margin(20, 20, 30, 20)
    )
  )

#============================== Axis Label Insets ==============================#

x_width  <- 1
y_width  <- 1
y_adj    <- -3.885
x_adj    <- -0.245
y_center <- 0.663
x_center <- -1.79

final_plot_with_labels <- final_plot +
  inset_element(
    grid::textGrob(x_axis_title, gp = gpar(fontsize = 18, fontface = "bold")),
    left = x_center, bottom = x_adj, right = x_center + x_width, top = x_adj + 0.1
  ) +
  inset_element(
    grid::textGrob(y_axis_title, rot = 90, gp = gpar(fontsize = 18, fontface = "bold")),
    left = y_adj, bottom = y_center, right = y_adj + 0.1, top = y_center + y_width
  )

#################################### OUTPUT ####################################

plot_title  <- "Microbial Load"
plot_width  <- 16
plot_height <- plot_width / 2

ggsave(
  paste0(output_plot, "Figure_2_", plot_title, "_ILMAH_", current_date, ".png"),
  final_plot_with_labels,
  width = plot_width, height = plot_height, dpi = dpi
)

ggsave(
  paste0(output_plot, "Figure_2_", plot_title, "_ILMAH_", current_date, ".pdf"),
  final_plot_with_labels,
  width = plot_width, height = plot_height, dpi = dpi
)
dpi=600
ggsave(
  paste0(output_plot, "Figure_2_", plot_title, "_ILMAH_", current_date, ".jpg"),
  final_plot_with_labels,
  width = plot_width,
  height = plot_height,
  dpi = dpi
)
ggsave(
  paste0(output_plot, "Figure_2_", plot_title, "_ILMAH_", current_date, ".tiff"),
  final_plot_with_labels,
  width = plot_width,
  height = plot_height,
  dpi = dpi,
  compression = "lzw"
)
##################################### END ######################################

