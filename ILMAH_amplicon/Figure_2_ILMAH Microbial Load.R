#################################### SETUP ######################################

get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    return(dirname(
      normalizePath(rstudioapi::getSourceEditorContext()$path)
    ))
  }
  
  getwd()
}

source(file.path(get_script_dir(), "_globalStuff.R"))

#.............................. Script description ..............................#

script_title <- "Figure 2"

script_description <- "
Creates the ILMAH microbial load figure outputs from the metadata-linked
amplicon-associated load measurements.
"

#................................. Plot settings ................................#

options(scipen = 999)

log_limits  <- c(NA, NA)
zoom        <- c(1e3, 3e10)
margin_size <- 5

#=================================== Theme =====================================#

theme_common <- theme_global(base_size = 11) +
  theme(
    legend.position    = "bottom",
    panel.grid.major.y = element_line(
      color = "gray85",
      linewidth = 0.25
    ),
    plot.margin = margin(
      margin_size,
      margin_size,
      margin_size,
      margin_size
    ),
    axis.title.x = element_text(size = rel(1.4), face = "bold"),
    axis.title.y = element_text(size = rel(1.4), face = "bold"),
    axis.text.y = element_markdown(
      size = rel(1.2),
      face = "bold"
    )
    
  )

theme_common

#=============================== Plot Wrapper ==================================#

# gPlot(): applies palettes, labels, scales, and the common theme.

gPlot <- function(p) {
  p <- p +
    scale_color_manual(
      values = palette_color,
      labels = palette_label
    ) +
    scale_fill_manual(
      values = palette_color,
      labels = palette_label
    ) +
    scale_shape_manual(
      values = palette_shape,
      labels = palette_label
    ) +
    scale_pattern_manual(
      values = palette_pattern,
      labels = palette_label
    ) +
    scale_linetype_manual(
      values = palette_linetype,
      labels = palette_label
    ) +
    scale_size_manual(
      values = palette_size,
      labels = palette_label
    ) +
    labs(
      fill     = "",
      color    = "",
      pattern  = "",
      shape    = "",
      linetype = "",
      size     = ""
    ) +
    theme_common
  
  print(p)
  
  return(p)
}

############################### DATA PROCESSING ################################

#============================== Long Formatting ================================#

df_plot1 <- meta %>%
  pivot_longer(
    cols = any_of(metric),
    names_to = "metric",
    values_to = "values"
  ) %>%
  mutate(
    domain = case_when(
      str_starts(metric, "Bacterial") ~ "Bacterial",
      str_starts(metric, "Fungal")    ~ "Fungal",
      str_starts(metric, "ATP")       ~ "Both",
      TRUE                            ~ "Other"
    ),
    plot_group = factor(
      metric,
      levels = metric_order
    ),
    metric = factor(
      metric,
      levels = metric_order
    )
  ) %>%
  filter(location %in% location_order) %>%
  mutate(
    location = factor(
      location,
      levels = location_order
    ),
    sample_time = factor(
      sample_time,
      levels = rev(sample_time_order)
    )
  ) %>%
  ungroup()

#============================== Traffic Grouping ===============================#

df_plot2 <- df_plot1 %>%
  filter(treatment == "No PMA") %>%
  select(
    sample_name,
    sample_time,
    location,
    treatment,
    metric,
    values,
    plot_group,
    domain
  ) %>%
  mutate(
    traffic = case_when(
      location %in% c(
        "Entrance",
        "Kitchen",
        "Bathroom",
        "Crew Quarters"
      ) ~ "High",
      
      location %in% c(
        "Exercise Module",
        "Medical Bay",
        "Plant Production Module",
        "EVA Module"
      ) ~ "Low",
      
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

######################### ANALYSIS (NOT USED FOR PLOT) ##########################

#============================= Summary by Location =============================#

summary_loc <- df_plot2_log %>%
  group_by(
    metric,
    domain,
    location
  ) %>%
  summarise(
    n_total    = n(),
    n_zero     = sum(values_pc == 1, na.rm = TRUE),
    n_nonzero  = sum(values_pc > 1, na.rm = TRUE),
    mean_log10 = mean(values_log10, na.rm = TRUE),
    min_log10  = min(values_log10, na.rm = TRUE),
    max_log10  = max(values_log10, na.rm = TRUE),
    .groups = "drop"
  )

print(summary_loc)

#============================= Summary by Traffic ==============================#

summary_traffic <- df_plot2_log %>%
  group_by(
    metric,
    domain,
    traffic
  ) %>%
  summarise(
    n_total    = n(),
    n_zero     = sum(values_pc == 1, na.rm = TRUE),
    n_nonzero  = sum(values_pc > 1, na.rm = TRUE),
    mean_log10 = mean(values_log10, na.rm = TRUE),
    min_log10  = min(values_log10, na.rm = TRUE),
    max_log10  = max(values_log10, na.rm = TRUE),
    .groups = "drop"
  )

print(summary_traffic)

#============================== Summary by Domain ==============================#

summary_domain <- df_plot2_log %>%
  group_by(
    metric,
    domain
  ) %>%
  summarise(
    n_total    = n(),
    n_zero     = sum(values_pc == 1, na.rm = TRUE),
    n_nonzero  = sum(values_pc > 1, na.rm = TRUE),
    mean_log10 = mean(values_log10, na.rm = TRUE),
    min_log10  = min(values_log10, na.rm = TRUE),
    max_log10  = max(values_log10, na.rm = TRUE),
    .groups = "drop"
  )

print(summary_domain)

#============================== ANOVA + Tukey ==================================#

df_dPCR <- df_plot2_log %>%
  filter(
    str_detect(metric, "dPCR") |
      str_detect(metric, "ATP")
  )

anova_results <- df_dPCR %>%
  group_by(
    metric,
    domain
  ) %>%
  group_modify(
    ~ broom::tidy(
      aov(values ~ location, data = .x)
    )
  ) %>%
  ungroup()

print(anova_results)

sig_tests <- anova_results %>%
  filter(
    term == "location",
    p.value < 0.05
  )

print(sig_tests)

tukey_results <- df_dPCR %>%
  semi_join(
    sig_tests,
    by = c("metric", "domain")
  ) %>%
  group_by(
    metric,
    domain
  ) %>%
  group_modify(
    ~ {
      a <- aov(values ~ location, data = .x)
      
      broom::tidy(
        TukeyHSD(a, "location")
      )
    }
  ) %>%
  ungroup()

print(tukey_results, n = 100)

#============================== Traffic t-tests ================================#

ttest_results <- df_dPCR %>%
  group_by(
    metric,
    domain
  ) %>%
  group_modify(
    ~ broom::tidy(
      t.test(values ~ traffic, data = .x)
    )
  ) %>%
  ungroup()

print(ttest_results)

################################### PLOTTING ####################################

#=============================== Faceted Plot ==================================#

# One ggplot object is used for all locations. Location is retained in the
# plotting data and supplied directly to facet_wrap().

column_width <- 0.7
dodge_width  <- 0.8

p <- ggplot(
  df_plot2,
  aes(
    x       = sample_time,
    y       = values,
    group   = metric,
    color   = metric,
    fill    = metric,
    pattern = metric
  )
) +
  
  # Invisible layer used to represent all mapped aesthetics in the legend.
  
  geom_point(
    aes(
      shape    = metric,
      size     = metric,
      linetype = metric
    ),
    alpha = 0
  ) +
  
  #............................... CFU columns .................................#
  
  geom_col(
    data = df_plot2 %>%
      filter(
        metric %in% c(
          "Bacterial_CFU",
          "Fungal_CFU"
        )
      ),
    position = position_dodge(
      width = dodge_width
    ),
    width = column_width
  ) +
  
  geom_col(
    data = df_plot2 %>%
      filter(
        metric %in% c(
          "Bacterial_CFU",
          "Fungal_CFU"
        )
      ),
    position = position_dodge(
      width = dodge_width
    ),
    color = "gray30",
    width = column_width
  ) +
  
  geom_col_pattern(
    data = df_plot2 %>%
      filter(
        metric %in% c(
          "Bacterial_CFU",
          "Fungal_CFU"
        )
      ),
    position = position_dodge(
      width = dodge_width
    ),
    width = column_width,
    pattern_key_scale_factor = 0.2,
    pattern_fill = "black",
    color = "black"
  ) +
  
  #................................. ATP line ..................................#
  
  geom_line(
    data = df_plot2 %>%
      filter(metric == "ATP_RLU"),
    aes(
      color = metric,
      linetype = metric
    ),
    linewidth = 1
  ) +
  
  geom_point(
    data = df_plot2 %>%
      filter(metric == "ATP_RLU"),
    aes(
      shape = metric,
      size = metric
    )
  ) +
  
  #................................. dPCR lines ................................#
  
  geom_line(
    data = df_plot2 %>%
      filter(
        metric %in% c(
          "Bacterial_dPCR",
          "Fungal_dPCR"
        )
      ),
    aes(
      linetype = metric
    ),
    position = position_dodge(
      width = dodge_width
    ),
    linewidth = 1
  ) +
  
  geom_point(
    data = df_plot2 %>%
      filter(
        metric %in% c(
          "Bacterial_dPCR",
          "Fungal_dPCR"
        )
      ),
    aes(
      shape = metric,
      size = metric
    ),
    position = position_dodge(
      width = dodge_width
    ),
    fill = "white"
  ) +
  
  #................................. Faceting ..................................#
  
  facet_wrap(
    vars(location),
    nrow = 2,
    labeller = labeller(
      location = as_labeller(palette_label)
    ),
    axes = "all_x",
    axis.labels = "all_x"
  ) +
  
  coord_cartesian(
    ylim = zoom
  ) +
  
  scale_y_log10(
    labels = log_labels_bold,
    breaks = log_breaks,
    limits = log_limits
  ) +
  
  labs(
    title = "",
    x = "Sampling Days",
    y = "Microbial Load (log scale)"
  ) +
  
  theme(
    axis.title.x = element_text(
      size = 18,
      face = "bold"
    ),
    axis.title.y = element_text(
      size = 18,
      face = "bold"
    ),
    strip.text = element_text(
      face = "bold"
    ),
    legend.position = "bottom",
    legend.box.spacing = unit(
      2,
      "lines"
    ),
    plot.margin = margin(
      20,
      20,
      30,
      20
    )
  )

final_plot_with_labels <- gPlot(p)

#################################### OUTPUT #####################################

plot_title  <- "Microbial Load"
plot_width  <- 16
plot_height <- plot_width / 2
dpi         <- 600

ggsave(
  paste0(
    output_plot,
    "Figure_2_",
    plot_title,
    "_ILMAH_faceted_",
    current_date,
    ".png"
  ),
  final_plot_with_labels,
  width = plot_width,
  height = plot_height,
  dpi = dpi
)

ggsave(
  paste0(
    output_plot,
    "Figure_2_",
    plot_title,
    "_ILMAH_faceted_",
    current_date,
    ".pdf"
  ),
  final_plot_with_labels,
  width = plot_width,
  height = plot_height
)

ggsave(
  paste0(
    output_plot,
    "Figure_2_",
    plot_title,
    "_ILMAH_faceted_",
    current_date,
    ".jpg"
  ),
  final_plot_with_labels,
  width = plot_width,
  height = plot_height,
  dpi = dpi
)

ggsave(
  paste0(
    output_plot,
    "Figure_2_",
    plot_title,
    "_ILMAH_faceted_",
    current_date,
    ".tiff"
  ),
  final_plot_with_labels,
  width = plot_width,
  height = plot_height,
  dpi = dpi,
  compression = "lzw"
)

##################################### END #######################################