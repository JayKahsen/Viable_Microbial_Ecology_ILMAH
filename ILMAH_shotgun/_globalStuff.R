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

script_title <- "global"
script_description <- "
Shared setup for the ILMAH shotgun workflow.
Loads helper functions, shared libraries, metadata, matrix names, palette objects,
and common plotting settings used by the shotgun scripts.
"

set.seed(20240725)
options(scipen = 999)

wd <- get_script_dir()
project_folder <- basename(wd)
setwd(wd)

source(file.path(dirname(wd), "helperJ.R"))

qPrint(project_folder)

library(tidyverse)
library(vegan)
library(ggtext)
library(ggpattern)
library(patchwork)
library(cowplot)
library(grid)
library(ggh4x)

libs <- c(
  "rstudioapi", "tidyverse", "vegan", "ggtext", "ggpattern", "patchwork",
  "cowplot", "grid", "ggh4x", "ggplot2"
)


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

taxa_levels <- c("Species")
taxa_plural <- c("Species")

if (exists("matrix_names")) {
  data_set_order <- unique(matrix_names$data_sets)
  data_sets <- data_set_order
}

set_output()
dpi <- 300

traffic_order=c('high','low')

#sampling_device_order <- c("SALSA", "Polyester Wipe", "cotton", "macrofoam", "Positive Control")
treatment_order <- c("No PMA", "PMA")

selected_locations <- c(
  "Entrance", "Kitchen", "Bathroom", "Crew Quarters",
  "Exercise Module", "Medical Bay", "Plant Production Module", "EVA Module"
)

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
  
  'flog3'='e3',
  'flog4'='e4',
  'flog5'='e5',
  'flog6'='e6',
  'flog7'='e7',
  
  'log4'='e4',
  'log6'='e6',
  'log8'='e8',
  'log10'='e10',
  
  'log0'=  'e0',
  'log1'='e1',
  'log2'='e2',
  'log3'='e3',
  'log4'='e4',
  'less_than_0'='0',
  
  'ng300'='0',
  'g300'='300',
  'g600'='600',
  'g900'='900',
  'g1200'='1200',
  'g1500'='1500',
  'g300'='300',
  
  'ng250'='0',
  'g250'='250',
  'g500'='500',
  'g1000'='1000',
  'g2000'='2000',
  'g4000'='4000',
  
  na.value = "NTC",
  "NTC" = "NTC",
  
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

  
  'Yersiniaceae' = palette_green[4],
  '<i>Rahnella</i>' = palette_red[4],
  'Oxalobacteraceae' = palette_gold[4],
  'Erwiniaceae' = palette_green[3],
  'Burkholderiaceae' = palette_red[3],
  '<i>Duffyella gerundensis</i>' = palette_gold[3],
  '<i>Pseudomonas grimontii</i>' = palette_green[2],
  '<i>Delftia</i>' = palette_red[2],
  'Alcaligenaceae' = palette_gold[2],
  '<i>Mycobacteroides</i>' = palette_green[1],
  '<i>Pseudomonas caspiana</i>' = palette_red[1],
  '<i>Aeromicrobium fastidiosum</i>' = palette_gold[1],
  
  'Tremellales' = palette_blue[4],
  'Tremellomycetes' = palette_purple[4],
  'Cryptococcaceae' = palette_blue[3],
  'Basidiomycota' = palette_purple[3],
  '<i>Cryptococcus</i>' = palette_blue[2],
  '<i>Alternaria</i>' = palette_purple[2],
  '<i>Penicillium</i>' = palette_blue[1],
  
  '<i>Tanacetum cinerariifolium</i>' = palette_gray[4],
  'Consolidated < 1.1%' = palette_gray[2],
  
  '<i>Achromobacter aestuarii</i>' = palette_gold[5],

  

  
  
  'Yersiniaceae' = palette_common[1],
  '<i>Rahnella</i>' = palette_common[2],
  'Oxalobacteraceae' = palette_common[3],
  'Erwiniaceae' = palette_common[4],
  'Burkholderiaceae' = palette_common[5],
  '<i>Duffyella gerundensis</i>' = palette_common[7],
  '<i>Pseudomonas grimontii</i>' = palette_common[8],
  '<i>Delftia</i>' = palette_common[9],
  'Alcaligenaceae' = palette_common[10],
  '<i>Mycobacteroides</i>' = palette_common[11],
  '<i>Pseudomonas caspiana</i>' = palette_common[13],
  '<i>Aeromicrobium fastidiosum</i>' = palette_common[14],
  'Tremellales' = palette_common[15],
  'Tremellomycetes' = palette_common[16],
  'Cryptococcaceae' = palette_common[17],
  'Basidiomycota' = palette_common[19],
  '<i>Cryptococcus</i>' = palette_common[20],
  '<i>Tanacetum cinerariifolium</i>' = palette_common[21],
  '<i>Alternaria</i>' = palette_common[22],
  '<i>Penicillium</i>' = palette_common[23],
  'Consolidated < 1.1%' = palette_gray[2],
  
  'Yersiniaceae' = palette_common[1],
  '<i>Rahnella</i>' = palette_common[2],
  'Oxalobacteraceae' = palette_common[3],
  'Erwiniaceae' = palette_common[4],
  'Burkholderiaceae' = palette_common[5],
  'Tremellales' = palette_common[7],
  'Tremellomycetes' = palette_common[8],
  'Cryptococcaceae' = palette_common[9],
  'Basidiomycota' = palette_common[10],
  '<i>Tanacetum cinerariifolium</i>' = palette_common[11],
  'Consolidated < 2.4%' = palette_gray[2],
  
  'Alcaligenaceae' = palette_common[13],
  'Consolidated < 2.4%' = palette_gray[2],
  
  "high"='magenta',
  "low"='cyan',
  "high"=palette_green[5],
  "low"=palette_gold[5],
  
  "Humidty" = "green",
  "Temp" = "red",
  
  "Entrance" = palette_green[3],
  "Kitchen" = palette_purple[4],
  "Bathroom Wall" = palette_gold[3],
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
  
  # fungal load shotgun
  'flog3'=1,
  'flog4'=3,
  'flog5'=6,
  'flog6'=9,
  'flog7'=12,
  
  # bacterial load shotgun
  'less_than_0'=1,
  'log4'=3,
  'log6'=6,
  'log8'=9,
  'log10'=12,
  
  
  'log0'=1,
  'log1'=4,
  'log2'=8,
  'log3'=12,
  'log4'=16,
  
  'ng300'=1,
  'g300'=3,
  'g600'=6,
  'g900'=9,
  'g1200'=12,
  'g1500'=16,
  
  #richness shotgun
  'ng250'=1,
  'g250'=3,
  'g500'=6,
  'g1000'=9,
  'g2000'=12,
  'g4000'=15,
  
  
  
  #richness amplicon
  "log5.0" = 1,
  "log6.5" = 4,
  "log8.0" = 8,
  "log9.5" = 12,
  
  # bacterial load amplicon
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
