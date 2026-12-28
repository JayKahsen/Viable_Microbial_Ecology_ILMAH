################################### SETUP #####################################

rm(list = ls())
set.seed(20240725)
options(scipen = 999)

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

wd <- get_script_dir()
project_folder <- basename(wd)
setwd(wd)

source(file.path(dirname(wd), "helperJ.R"))

script_title <- "global"
script_description <- "
Loads shared packages, metadata, ordering vectors, palettes, and plot helpers
used by the ILMAH amplicon preprocessing and figure scripts.
"

qPrint(project_folder)

#library(rstudioapi)
library(tidyverse)
library(vegan)
library(ggtext)
library(ggpattern)
library(patchwork)
library(cowplot)
library(grid)
library(ggh4x)

libs <- c("rstudioapi","tidyverse","vegan","ggtext","ggpattern","patchwork",
  "cowplot","grid","ggh4x","ggplot2")


conflicts()
version

current_date <- format(Sys.Date(), "%Y%m%d")

#=================================== Inputs ===================================# 

qLoad("data_tables/meta.csv")
qLoad("data_tables/matrix_names.csv")

if (exists("meta")) {
  meta_names <- names(meta)
  qPrint(meta_names)
}

taxa_levels <- c("Phylum", "Order", "Class", "Family", "Genus", "ASV")
taxa_plural <- c("Phyla", "Orders", "Classes", "Families", "Genera", "ASVs")

if (exists("matrix_names")) {
  data_set_order <- unique(matrix_names$data_sets)
  data_sets <- data_set_order
} else {
  data_set_order <- "s0"
  data_sets <- data_set_order
}

set_output()
dpi <- 300

sampling_device_order <- c("SALSA", "Polyester Wipe", "cotton", "macrofoam", "Positive Control")
treatment_order <- c("No PMA", "PMA")

selected_locations <- c(
  "Entrance", "Kitchen", "Bathroom", "Crew Quarters",
  "Exercise Module", "Medical Bay", "Plant Production Module", "EVA Module"
)

traffic_order=c('high','low')
location_order <- selected_locations
location <- location_order

metric_order <- c("ATP_RLU", "Bacterial_CFU", "Fungal_CFU", "Bacterial_dPCR", "Fungal_dPCR")
metric <- metric_order

experiment_order <- "ILMAH"

sample_time_PMA_order <- rev(c("PMA Day 0", "PMA Day 5", "PMA Day 10", "PMA Day 15", "PMA Day 20"))
sample_time_No_PMA_order <- rev(c("No PMA Day 0", "No PMA Day 5", "No PMA Day 10", "No PMA Day 15", "No PMA Day 20"))
sample_time_order <- c(sample_time_PMA_order, sample_time_No_PMA_order, rev(c("Day 0", "Day 5", "Day 10", "Day 15", "Day 20")))

custom_name <- ""

log_limits <- c(NA, NA)
zoom <- c(NA, NA)
point_size <- 2.5
bar_color <- "gray30"

#================================== Palettes ==================================# 

hash_line('.','palette_line_type')

variable_vector <- unique(c(meta$time_point, meta$location, meta$treatment))
qnvPrint(variable_vector)

#............................... palette_label ................................# 

palette_label <- c(
  "high"="High Traffic",
  "low"="Low Traffic",
  "Humidty" = "Humidity",
  "Temp" = "Temp",
  
  "PMA Day 0" = "Day 0",
  "PMA Day 5" = "Day 5",
  "PMA Day 10" = "Day 10",
  "PMA Day 15" = "Day 15",
  "PMA Day 20" = "Day 20",
  
  "No PMA Day 0" = "Day 0",
  "No PMA Day 5" = "Day 5",
  "No PMA Day 10" = "Day 10",
  "No PMA Day 15" = "Day 15",
  "No PMA Day 20" = "Day 20",
  
  "Entrance" = "Entrance",
  "Kitchen" = "Kitchen",
  "Bathroom" = "Bathroom",
  "Crew Quarters" = "Crew Quarters",
  "Exercise Module" = "Exercise Module",
  "Medical Bay" = "Medical Bay",
  "Plant Production Module" = "Plant Module",
  "EVA Module" = "EVA Module",
  "Field Control" = "Field Control",
  
  "No PMA" = "No PMA",
  "PMA" = "PMA",
  "NA" = "NA",
  
  # richness
  "log5.0" = "log5",
  "log6.5" = "log6.5",
  "log8.0" = "log8",
  "log9.5" = "log9.5",
  
  #bacterial load
  "g0" = ">0",
  "g10" = ">10",
  "g20" = ">20",
  "g40" = ">40",
  "g80" = ">80",
  
  na.value = "NTC",
  "NTC" = "NTC",
  
 # "macrofoam" = "Macrofoam",
  
  "ATP_RLU" = "ATP RLU",
  "Fungal_CFU" = "Fungal CFU",
  "Fungal_dPCR" = "Fungal dPCR",
  "Bacterial_CFU" = "Bacterial CFU",
  "Bacterial_dPCR" = "Bacterial dPCR",
  
  "default" = "default",
  "ILMAH" = "ILMAH",
  
  "richness" = "Richness",
  "evenness" = "Evenness",
  "shannon" = "Shannon",
  "n" = "Reads",
  "dPCR" = "dPCR",
  "both" = "Shared",
  
  "white" = "white"
)

#............................... palette_color ................................# 

assign_palette(variable_vector)

palette_color <- c(
  '<i>Pseudomonas</i>' = palette_common[1],
  '<i>Sphingomonas</i>' = palette_common[2],
  '<i>Psychrobacter</i>' = palette_common[3],
  '<i>Pantoea</i>' = palette_common[4],
  '<i>Stenotrophomonas</i>' = palette_common[5],
  '<i>Pedobacter</i>' = palette_common[7],
  'Enterobacteriaceae' = palette_common[8],
  '<i>Caballeronia</i>' = palette_common[9],
  '<i>Janthinobacterium</i>' = palette_common[10],
  '<i>Variovorax</i>' = palette_common[11],
  '<i>Acinetobacter</i>' = palette_common[13],
  '<i>Mesorhizobium</i>' = palette_common[14],
  '<i>Massilia</i>' = palette_common[15],
  'Burkholderiaceae' = palette_common[16],
  'Pseudomonadaceae' = palette_common[17],
  'Rhizobiaceae' = palette_common[19],
  '<i>Microcella</i>' = palette_common[20],
  '<i>Dyadobacter</i>' = palette_common[21],
  '<i>Comamonas</i>' = palette_common[22],
  'Beijerinckiaceae' = palette_common[23],
  'Consolidated < 0.2%' = palette_gray[2],
  
  '<i>Pseudoclavibacter</i>' = palette_common[25],

  '<i>Cryobacterium</i>' = palette_common[26],
  

 
  
  
  
  
  
  '<i>Pseudomonas</i>' = palette_common[1],
  '<i>Sphingomonas</i>' = palette_common[2],
  '<i>Psychrobacter</i>' = palette_common[3],
  '<i>Pantoea</i>' = palette_common[4],
  '<i>Stenotrophomonas</i>' = palette_common[5],
  'Burkholderiaceae' = palette_common[7],
  '<i>Pedobacter</i>' = palette_common[8],
  'Enterobacteriaceae' = palette_common[9],
  '<i>Caballeronia</i>' = palette_common[10],
  '<i>Janthinobacterium</i>' = palette_common[11],
  'Consolidated < 1.5%' = palette_gray[2],
  
  '<i>Acinetobacter</i>' = palette_common[13],
  'Consolidated < 2.3%' = palette_gray[2],
  
  
  "high"='magenta',
  "low"='cyan',
  "high"=palette_red[3],
  "low"=palette_gold[4],
  "Humidty" = "green",
  "Temp" = "red",
  
  "Entrance" = palette_green[3],
  "Kitchen" = palette_purple[4],
  "Bathroom" = palette_gold[3],
  "Crew Quarters" = palette_blue[3],
  "Exercise Module" = palette_purple[2],
  "Medical Bay" = palette_red[2],
  "Plant Production Module" = palette_green[5],
  "EVA Module" = palette_red[4],
  "Field Control" = palette_gray[3],
  
  "PMA" = palette_blue[4],
  "No PMA" = palette_red[4],
  
  "PMA Day 0" = palette_blue[1],
  "PMA Day 5" = palette_blue[2],
  "PMA Day 10" = palette_blue[3],
  "PMA Day 15" = palette_blue[4],
  "PMA Day 20" = palette_blue[5],
  
  "No PMA Day 0" = palette_red[1],
  "No PMA Day 5" = palette_red[2],
  "No PMA Day 10" = palette_red[3],
  "No PMA Day 15" = palette_red[4],
  "No PMA Day 20" = palette_red[5],
  
  "Day 0" = palette_blue[1],
  "Day 5" = palette_blue[2],
  "Day 10" = palette_blue[3],
  "Day 15" = palette_blue[4],
  "Day 20" = palette_blue[5],
  
  "red" = palette_red[3],
  "black" = "black",
  "gray1" = palette_gray[1],
  "gray2" = palette_gray[2],
  
  "Bacterial_CFU" = "gray100",
  "Fungal_CFU" = "gray100",
  "Bacterial_dPCR" = "navy",
  "Fungal_dPCR" = "navy",
  
  na.value = "grey40",
  "NTC" = "grey40",
  
  "Positive Control" = palette_common[9],
  "ATP_RLU" = "#DC0000FF",
  "ILMAH" = palette_common[17],
  
  "ns" = "gray50",
  "sig" = "red",
  
  "Archaea" = "#FF4040",
  "Bacteria" = "#000080",
  "Eukaryote" = "darkgreen",
  "unknown" = "gray30",
  is.na = "gray",
  
  "panel_outline" = "black",
  "general_background" = "white",
  "panel_background" = "white",
  "plot_outline" = "white",
  
  "default" = "white"
)

#............................. palette_line_type ..............................#

palette_linetype <- c(
  "ATP_RLU" = "solid",
  "Fungal_CFU" = "solid",
  "Fungal_dPCR" = "dotted",
  "Bacterial_CFU" = "solid",
  "Bacterial_dPCR" = "solid",
  "default" = "solid"
)

#............................... palette_shape ................................#

assign_default(variable_vector, 21)

palette_shape <- c(
  "Fungal_dPCR" = 19,
  "Bacterial_dPCR" = 22,
  "ATP_RLU" = 17,
  "Fungal_CFU" = 15,
  "Bacterial_CFU" = 15,
  
  "PMA" = 23,
  "No PMA" = 21,
  
  "Entrance" = 21,
  "Kitchen" = 21,
  "Bathroom" = 21,
  "Crew Quarters" = 21,
  "Exercise Module" = 21,
  "Medical Bay" = 21,
  "Plant Production Module" = 21,
  "EVA Module" = 21,
  "Field Control" = 21,
  
  "Negative Control" = 21,
  "NA" = 21,
  
  "Extraction Blank PMA" = 21,
  "Extraction Blank No PMA" = 21,
  "no template control" = 21,
  
  "default" = 21
)

#................................ palette_size ................................#

assign_default(variable_vector, 3)

palette_size <- c(
  #richness
  "log5.0" = 1,
  "log6.5" = 4,
  "log8.0" = 8,
  "log9.5" = 12,
  
  # bacterial load
  "g0" = 1,
  "g10" = 3,
  "g20" = 6,
  "g40" = 9,
  "g80" = 12,
  
  "ATP_RLU" = 3,
  "Fungal_CFU" = 4,
  "Fungal_dPCR" = 4,
  "Bacterial_CFU" = 4,
  "Bacterial_dPCR" = 4,
  
  "PMA" = 4,
  "No PMA" = 4,
  
  "Entrance" = 3,
  "Kitchen" = 3,
  "Bathroom" = 3,
  "Crew Quarters" = 3,
  "Exercise Module" = 3,
  "Medical Bay" = 3,
  "Plant Production Module" = 3,
  "EVA Module" = 3,
  "Field Control" = 3,
  
  "Negative Control" = 3,
  "NA" = 3,
  
  "Extraction Blank PMA" = 3,
  "Extraction Blank No PMA" = 3,
  "no template control" = 3,
  
  "default" = 4
)

#.............................. palette_pattern ...............................#

palette_pattern <- c(
  "Bacterial_CFU" = "none",
  "Fungal_CFU" = "circle",
  "ATP_RLU" = "none",
  "Fungal_dPCR" = "none",
  "Bacterial_dPCR" = "none",
  "default" = "none"
)

#================================= Functions ==================================# 

#................................... thems ....................................# 

#magnify <- 1
#text_size <- 10
margin_size <- 10

theme_global <- function(base_size = 11) {
  theme_gray(base_size = base_size) +
    theme(
      plot.tag = element_text(size = rel(2), face = "bold"),
      strip.background = element_rect(fill = NA, color = NA),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(margin_size, margin_size, margin_size, margin_size),
      plot.background = element_rect(fill = palette_color["general_background"]),
      panel.background = element_rect(fill = palette_color["panel_background"], color = palette_color["panel_outline"]),
      axis.line.x = element_line(color = "black"),
      legend.background = element_rect(fill = palette_color["general_background"]),
      axis.title = element_text(size = rel(1.2), face = "bold"),
      axis.text = element_markdown(size = rel(1.0), face = "bold"),
      legend.title = element_markdown(size = rel(1.2), face = "bold"),
      legend.text = element_text(size = rel(1.0)),
      strip.text = element_text(size = rel(1.4), face = "bold"),
      plot.title = element_text(size = rel(1.6), face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = rel(1.2)),
      plot.caption = element_text(size = rel(1.2), face = "bold")
    )
}

theme_common <- theme_global(base_size = 11)

#.................................. plotting ..................................# 

gPlot <- function(p) {
  p <- p +
    scale_color_manual(values = palette_color, labels = palette_label, na.translate = FALSE) +
    scale_fill_manual(values = palette_color, labels = palette_label, na.translate = FALSE) +
    scale_pattern_manual(values = palette_pattern, labels = palette_label) +
    scale_x_discrete(labels = palette_label) +
    theme_common
  print(p)
  p
}

#================================= Citations ==================================# 

cite_R(libs)


#################################### END #######################################
