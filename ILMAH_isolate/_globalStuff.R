########################################### SETUP ############################################

#==================================== Clean Workspace ====================================#
rm(list = ls())
set.seed(20240725)
options(scipen = 999)

#================================ Working Directory + Helper ===============================#

wd <- dirname(normalizePath(rstudioapi::getSourceEditorContext()$path))
project_folder <- basename(wd)
setwd(wd)
source(file.path(dirname(wd), "helperJ.R"))

#======================================= Libraries ========================================#

library(ape)
library(readxl)
library(tidyverse)
library(scales)
library(ggtext)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)
library(cowplot)
library(patchwork)

libs <- c("ape","readxl","tidyverse","scales","ggplot2","ggtext","ggtree",
          "ggtreeExtra","ggnewscale","cowplot","patchwork")

#============================== Session Info / Sanity Checks ===============================#

qPrint(project_folder)
conflicts()
version

#======================================= Date Stamp ========================================#

current_date <- format(Sys.Date(), "%Y%m%d")

#================================ Load Data / Objects If Exist =============================#

# qLoad("data_tables/original/Contaminant_Id_Taxa.xlsx")
 qLoad("data_tables/meta.csv")
# qLoad("data_tables/matrix_names.csv")
# qLoad("data_tables/ASV_taxa.csv")
# 
# if (exists("meta")) {
#   meta_names <- names(meta)
#   qPrint(meta_names)
# }

#======================================= Taxa Levels =======================================#

taxa_levels <- c("Phylum", "Family", "Genus", "Species")
taxa_plural <- c("Phyla", "Families", "Genera", "Species")

#==================================== Data Set Order =======================================#

if (exists("matrix_names")) {
  data_set_order <- data_sets <- unique(matrix_names$data_sets)
}

#================================ Output Folders + DPI =====================================#

output_data <- "output_data/"
output_plot <- "output_plot/"
dpi <- 300

#================================== Meta Factor Orders =====================================#

meta_names <- names(meta)

vPrint(unique(meta$sample_time))
vPrint(unique(meta$location))
vPrint(unique(meta$treatment))

sampling_device_order <- c("SALSA", "Polyester Wipe", "cotton", "macrofoam", "Positive Control")
sample_time_order <- c("Day 0", "Day 5", "Day 10", "Day 15", "Day 20", "Reference")
treatment_order <- c("No PMA", "PMA")

selected_locations <- c(
  "Entrance", "Kitchen", "Bathroom", "Crew Quarters",
  "Exercise Module", "Medical Bay", "Plant Production Module",
  "EVA Module", "Field Control", "Negative Control", "Reference"
)

location_order <- selected_locations
order_vector <- unique(location_order, sample_time_order)
location <- location_order

metric_order <- c("ATP_RLU", "Bacterial_CFU", "Fungal_CFU", "Bacterial_dPCR", "Fungal_dPCR")
metric <- metric_order

experiment_order <- "ILMAH"
custom_name <- ""

#================================ Common Plot Settings =====================================#

log_limits <- c(NA, NA)
zoom <- c(NA, NA)
point_size <- 2.5
bar_color <- "gray30"

#====================================== Palette Setup ======================================#

variable_vector <- unique(c(meta$time_point, meta$location, meta$treatment))
qnvPrint(variable_vector)

#................................. palette label ..........................................#

palette_label <- c(
  "space" = "",
  "Reference" = NA,
  "Field Control" = "Field Control",
  "Negative Control" = "Negative Control",
  "Entrance" = "Entrance",
  "Kitchen" = "Kitchen",
  "Bathroom" = "Bathroom",
  "Crew Quarters" = "Crew Quarters",
  "Exercise Module" = "Exercise Module",
  "Medical Bay" = "Medical Bay",
  "Plant Production Module" = "Plant Production Module",
  "EVA Module" = "EVA Module",
  "No PMA" = "No PMA",
  "NA" = "NTC",
  "Zymo community standard" = "Zymo community standard",
  "Extraction Blank PMA" = "Extraction Blank PMA",
  "PMA" = "PMA",
  "Extraction Blank No PMA" = "Extraction Blank No PMA",
  "no template control" = "no template control",
  "default" = "default"
)

assign_palette(variable_vector)

#................................. palette colors ..........................................#

palette_color <- c(
  "Entrance" = palette_common[1],
  "Kitchen" = palette_common[2],
  "Bathroom" = palette_common[3],
  "Crew Quarters" = palette_common[4],
  "Exercise Module" = palette_common[5],
  "Medical Bay" = palette_common[6],
  "Plant Production Module" = palette_common[7],
  "EVA Module" = palette_common[8],
  "Field Control" = palette_common[9],
  "Negative Control" = palette_common[10],
  "No PMA" = palette_common[11],
  "NA" = palette_common[12],
  "Zymo community standard" = palette_common[13],
  "Extraction Blank PMA" = palette_common[14],
  "PMA" = palette_common[15],
  "Extraction Blank No PMA" = palette_common[16],
  "no template control" = palette_common[17],
  "default" = "white"
)

#................................. palette linetype ........................................#

palette_linetype <- c("default" = "solid")
palette_shape <- c("default" = 21)
palette_pattern <- c("default" = "none")

#================================ Themes + Plotting Wrapper ================================#

theme_global <- function(base_size = 11) {
  theme_gray(base_size = base_size) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.background = element_rect(fill = palette_color["default"]),
      panel.background = element_rect(fill = "white", color = "black"),
      axis.title = element_markdown(size = rel(1.2), face = "bold"),
      axis.text = element_markdown(size = rel(1.0), face = "bold"),
      strip.text = element_text(size = rel(1.4), face = "bold"),
      plot.title = element_text(size = rel(1.6), face = "bold", hjust = 0.5),
      legend.position = "bottom"
    )
}

theme_common <- theme_global(base_size = 11)

gPlot <- function(p) {
  p <- p +
    scale_color_manual(values = palette_color, labels = palette_label, na.translate = FALSE) +
    scale_fill_manual(values = palette_color, labels = palette_label, na.translate = FALSE) +
    scale_pattern_manual(values = palette_pattern, labels = palette_label) +
    scale_shape_manual(values = palette_shape, labels = palette_label) +
    theme_common
  print(p)
  p
}

#======================================== Citations ========================================#

cite_R(libs)

########################################### END SETUP ########################################


############################################ END ############################################
