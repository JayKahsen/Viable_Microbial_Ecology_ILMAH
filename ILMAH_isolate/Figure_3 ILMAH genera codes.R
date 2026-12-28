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

script_title <- "Figure 3"
script_description <- "
Creates the ILMAH isolate phylogenetic tree with metadata overlays and
bootstrap-colored branches for the consolidated Figure 3 output.
"

figure_number <- 3

percent_similar_threshold <- 98.6
similarity_note <- paste("* denotes <", percent_similar_threshold, "similarity with reference")


#=================================== Inputs ===================================#
#library(ape)
#library(ggtree)
#library(ggtreeExtra)
tree <- read.tree("data_tables/Newick Export_ILMAH-bootstrap.nwk") 
tree$Nmode

meta <- read_excel("data_tables/original/AnnotationTable_CleanOrganisms_V2_19AUG25.xlsx", sheet = "Clean bac isolates")%>% 
  rename(location=Location,sample_time='Sampling Date')%>% 
  mutate(label = paste0("IL_", sub(".*_", "", Sample))) %>% 
  mutate(location = case_when(
    location=='Crew Sleeping Quarters (subbed for Laundry area)'~'Crew Quarters',
    location=='Bathroom Wall'~'Bathroom',
    location=='Eva Module'~'EVA Module',
    TRUE~location)) %>%
  select(label,`Dominant Genus`,location,sample_time,everything())

vPrint(sample_time_order)
vPrint(location_order)

#=============================== Plot Settings ================================#

theme_common <- theme_global(base_size = 11) +
  theme(      
    axis.title.x = element_markdown(size = rel(1.5),margin = margin(t = 10)),
    axis.title.y = element_markdown(size = rel(1.5),margin = margin(r = 10)),
    panel.grid.major = element_line(color='gray85',size=.25),
    plot.caption = element_text(size = rel(1.2) , face = 'bold',hjust=0)
  )
################################## END SETUP ###################################

################################ TREE BUILDING #################################

#======================= Base ggtree and Bootstrap Map ========================#

p_data <- ggtree(tree, layout = "circular")

n_tip <- length(tree$tip.label)
boot_nodes <- (n_tip + 1):(n_tip + tree$Nnode)
boot_vals  <- as.numeric(tree$node.label)
boot_map   <- setNames(boot_vals, as.character(boot_nodes))

p_data$data$boot_num <- unname(boot_map[as.character(p_data$data$node)])

df_boot_node <- tibble::as_tibble(p_data$data) %>%
  dplyr::select(node, boot_num) %>%
  dplyr::distinct(node, .keep_all = TRUE)

#======================= Tip Metadata + Derived Columns =======================#

tree_data1 <- p_data$data %>%   
  left_join(meta) %>%
  rename(angle_tip=angle) %>% 
  mutate(location = ifelse(grepl("^NR_", label), "Reference", location)) %>% 
  mutate(sample_time = ifelse(grepl("^NR_", label), "Reference", sample_time)) %>% 
  mutate(location=ifelse(is.na(location),'NA',location)) %>% 
  mutate(location_x = case_when(
    location == "Entrance" ~ 1,
    location == "Kitchen" ~ 2,
    location == "Bathroom" ~ 3,
    location == "Crew Quarters"~4,
    location == "Exercise Module" ~ 5,
    location == "Medical Bay" ~ 6,
    location == "Plant Production Module" ~ 7,
    location == "EVA Module" ~ 8,
    location == "Field Control" ~ 9,
    location == "Negative Control" ~ 10,
    TRUE ~ NA
  )) %>% 
  mutate(sample_time_x = case_when(
    sample_time == "Day 0" ~ 1,
    sample_time == "Day 5" ~ 2,
    sample_time == "Day 10" ~ 3,
    sample_time == "Day 15" ~ 4,
    sample_time == "Day 20" ~ 5,
    TRUE ~ NA
  )) %>% 
  mutate(Phylum = str_extract(`Dominant Genus`, "p__[^;]+") %>% 
           str_remove("^p__")) %>% 
  ungroup()

#==================== Reference Parsing + Phylum Ordering =====================#
df_reference <- tree_data1 %>%
  filter(str_starts(label, "NR_")) %>%
  mutate(
    genus = str_match(label, "^NR_[^_]+_([^_]+)")[, 2] %>% str_to_lower(),
    reference_Phylum = case_when(
      genus %in% c("curtobacterium", "microbacterium", "rhodococcus", "pseudoclavibacter",
                   "micrococcus","frigoribacterium") ~ "Actinomycetota",
      genus %in% c("enterococcus", "aerococcus", "saccharibacillus",'robertmurraya') ~ "Bacillota",
      genus %in% c("pseudomonas", "stenotrophomonas", "achromobacter","phytopseudomonas",
                   "janthinobacterium",'phyllobacterium','psychrobacter','pantoea',
                   'serratia','rahnella','moellerella') ~ "Pseudomonadota",
      genus %in% c("pedobacter") ~ "Bacteroidota",
      genus %in% c('thermodesulfobacterium') ~ "Pseudomonadati",
      TRUE ~ NA_character_
    )
  ) %>% 
  mutate(
    accession = sub("^(([^_]+_[^_]+)).*", "\\1", label),
    genus     = sub("^[^_]+_[^_]+_([^_]+)_.*", "\\1", label),
    species   = sub("^[^_]+_[^_]+_[^_]+_([^_]+)_.*", "\\1", label),
    strain    = sub("^[^_]+_[^_]+_[^_]+_[^_]+_?", "", label)
  ) %>% 
  mutate(
    species = if_else(
      accession == "NR_025146",
      "hydrogeniphilum",
      species
    )
  )%>%
  mutate(species = ifelse(grepl("^NR", species), "", species)) %>% 
  mutate(
    label_reference = paste0(
      "'", accession, "'~italic('", genus, " ", species, "')",
      ifelse(strain != "", paste0("~'", strain, "'"), "")
    )
  ) %>% 
  #................................. no strain ..................................# 
  mutate(
    label_reference = paste0(
      "'", accession, "'~italic('", genus, " ", species, "')"
    )
  )%>%
  #................................. G. species ..................................# 
  mutate(
    genus_abbrev = paste0(substr(genus, 1, 1), "."),
    label_reference = paste0(
      "'", accession, "'~italic('",
      genus_abbrev, " ", species,
      "')"
    )
  )%>%
  ungroup()

phylum_order=unique(df_reference$reference_Phylum)

#df_reference %>%
#  ungroup() %>% 
#  filter(is.na(reference_Phylum)) %>%
#  distinct(genus)

#======================= Assemble tree_data + meta_tree =======================# 

tree_data=tree_data1 %>% 
  left_join(df_reference %>% select(label,reference_Phylum,label_reference,genus)) %>%
  mutate(Phylum=ifelse(is.na(reference_Phylum),Phylum,reference_Phylum)) %>% 
  ungroup()

location_order <- location_order[location_order %in% tree_data$location]

label_order=c(phylum_order,unique(c(sample_time_order,location_order)))

meta_tree=as_tibble(tree_data) %>% 
  select(label,`True Name`,sample_time,location,
         Phylum,angle_tip,location_x,sample_time_x,label_reference,Percentage,genus) %>%
  mutate(true_name = coalesce(`True Name`, label_reference)) %>%
  mutate(
    true_name2 = ifelse(
      Percentage*100 < percent_similar_threshold,
      paste0("paste(", true_name, ", plain('*'))"),
      true_name
    )
  ) %>% 
  mutate(true_name2=ifelse(is.na(`True Name`),label_reference,true_name2)) %>% 
  mutate(Phylum=factor(Phylum,levels=label_order)) %>% 
  mutate(sample_time=factor(sample_time,levels=label_order)) %>% 
  mutate(location=factor(location,levels=label_order)) %>% 
  select(true_name,everything()) %>% 
  arrange(label)

#================================== Palettes ==================================# 

#............................... phylum palette ...............................#

phylum_colors <- setNames(scales::hue_pal()(length(phylum_order)), phylum_order)

palette_color=c(palette_color,phylum_colors)

#............................... legend labels ................................# 

phylum_label=phylum_order
names(phylum_label)=phylum_order
palette_label1=c(phylum_label,palette_label)
palette_label_4abbrev1=c(phylum_label,palette_label_4abbrev)

#============================ Plot Metadata Frames ============================# 

base_meta=meta_tree %>% 
  select(label,Phylum,true_name,true_name2) %>% 
  mutate(true_name = paste0("bold(", true_name, ")"))

location_abbrev=c("FC","NC","EN","KI","BM","CQ","EX","MB","PP","EV")

n_spaces <- 6
loc_order <- paste0(
  strrep("\u00A0", n_spaces),
  c("E", "K", "B", "Q", "X", "M", "P", "V", "F", "N"#, "RF"
    )
)
loc_order

point_meta=meta_tree %>% 
  select(label,location,location_x,sample_time) %>% 
  filter(location!='Reference') %>% 
  mutate(location=factor(location,levels=location_order))%>%
  mutate(
    loc = case_when(
      location == "Entrance" ~ loc_order[1],
      location == "Kitchen" ~ loc_order[2],
      location == "Bathroom" ~ loc_order[3],
      location == "Crew Quarters" ~ loc_order[4],
      location == "Exercise Module" ~ loc_order[5],
      location == "Medical Bay" ~ loc_order[6],
      location == "Plant Production Module" ~ loc_order[7],
      location == "EVA Module" ~ loc_order[8],
      location == "Field Control" ~ loc_order[9],
      location == "Negative Control" ~ loc_order[10],
     # location == "Reference" ~ loc_order[11],
      TRUE ~ NA_character_
    )
  ) %>%
  mutate(
    loc = factor(loc, levels = rev(loc_order))
  )

location_label=location_order[location_order!='Reference']
sample_time_label=sample_time_order[sample_time_order!='Reference']

fill_breaks=phylum_order
fill_labels=palette_label1[phylum_order]
fill_shape=25
fill_color='black'
fill_fill=palette_color[fill_breaks]

color_breaks=sample_time_label
color_labels=palette_label_4abbrev1[color_breaks]
color_shape=21
color_color='black'
color_fill=palette_color[color_breaks]
color_stroke=1.5

sample_time_breaks=sample_time_label
sample_time_labels=palette_label[sample_time_breaks]
sample_time_shape=21
sample_time_color='black'
sample_time_fill=palette_color[color_breaks]
sample_time_stroke=1.5

alpha_breaks=location_label
alpha_labels=palette_label1[alpha_breaks]
alpha_labels=palette_label_4abbrev1[alpha_breaks]

alpha_shape=21
alpha_color=palette_color[alpha_breaks]
alpha_fill=NA
alpha_stroke=1.5

palette_color_sample_time=c(
'Day 0'=palette_blue[1],
'Day 5'=palette_blue[2],
'Day 10'=palette_blue[3],
'Day 15'=palette_blue[4],
'Day 20'=palette_blue[5]
)
palette_color_sample_time=c(
  'Day 0'  = "#2C7BB6",
  'Day 5'  = "#00A6CA",
  'Day 10' = "#7FC97F",
  'Day 15' = "#FDAE61",
  'Day 20' = "#D7191C"
)
palette_color_sample_time=c(
  'Day 0'  = "#440154",
  'Day 5'  = "#3B528B",
  'Day 10' = "#21918C",
  'Day 15' = "#5DC863",
  'Day 20' = "#FDE725"
)

############################## END TREE BUILDING ###############################

################################### PLOTTING ################################### 

#=========================== Base Tree + Main Plot ============================#
hash_line('.','hidden layer for phylum legend')

p_base <- ggtree(tree, layout = "circular") %<+% base_meta+
  geom_tree() 

p=p_base+
  #............................. phylogenetic tile ..............................# 
  geom_fruit(
    geom = geom_tile,
    mapping = aes(y = label, fill = Phylum),
    width = 0.02,
    offset = 0.1
  )+
#      ggtitle('testing')
#    p

  #.......................... hidden layers for legend? ...........................# 
#  geom_fruit(
#    geom = geom_point,
#    data = point_meta,
#    mapping = aes(y = label, x = loc,fill=location,color=sample_time,alpha=location),
#    size = 3,
#    stroke=1.5,
#    shape=21,
#    #alpha=0,
#    grid.params = list(
#      vline = TRUE
#    ),
#    axis.params = list(
#      axis = "x",
#      #text = location_order,
#      #text = location_abbrev,
#      text.size = 2.5,
#      text.angle = 270
#    ),
#    offset = .052)+

  #....................... hidden layer for phylum legend .......................# 
#  geom_fruit(
#    geom = geom_point,
#    mapping = aes(y = label, x = Phylum,fill=Phylum,color=Phylum,
#                  #shape=Phylum,
#                  size=Phylum),
#    size = 3,
#    stroke=1.5,
#    alpha=0,  # for legend?
#    offset = -.1)+  

  
  #.................................... grid ....................................# 
  geom_fruit(
    geom = geom_point,
    data = point_meta,
    mapping = aes(y = label, x = loc,
                  #fill=sample_time,
                  color=sample_time),
    #size = 3,
    size = 2.5,
    #stroke=1.5,
    #shape=21,
    #fill=palette_gray[1],
    #shape=1,
    grid.params = list(
      vline = TRUE
    ),
    axis.params = list(
      axis = "x",
      #text = location_order,
      #text = location_abbrev,
      text.size = 2.5,
      text.angle = 270
    ),
    pwidth = 0.25,
    offset = .06)+
#    ggtitle('testing')
#  p
  #............................... sample_time # ................................# 
#  geom_fruit(
#    geom = geom_point,
#    data = point_meta,
#    mapping = aes(y = label, x = loc,
##                  color=sample_time,
#                  shape=sample_time),
##grid.params = list(
##  vline = TRUE,
##  color = "blue"
##),
#axis.params = list(
#  axis = "x",
#  #text = location_order,
#  #text = location_abbrev,
#  text.size = 2.5,
#  text.angle = 270
#),
#    size = 2,
#pwidth = 0.25,
#    #stroke=1.5,
#    #alpha=0,
#    offset = -.125)+  
#    ggtitle('testing')
#  p
  #................................ leaf labels .................................# 
  geom_fruit(
    geom = geom_text2,
    mapping = aes(
      label = true_name,
      color = Phylum,
      angle = angle
    ),
    size = 2.5,
    parse = TRUE,
    #x = .195,
    x=.2, # adjust here
    offset = 2.5, # some movement
    hjust = 0,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = palette_color,labels=palette_label,guide = 'none')+
  labs(
    color='',
    fill=''
  )+
#      ggtitle('testing')
#    p
  #scale_shape_manual(
  scale_fill_manual(
    values = palette_color,
    #values = rep(25, length(fill_breaks)),
    breaks = fill_breaks,
    labels = fill_labels,
    guide = guide_legend(
      order=1,
      title = "Phylum",
      override.aes = list(
        shape = 22,
        fill=fill_fill,
        color = fill_color,
        stroke=1,
        size = 4,
        alpha=1
      )
    )
  )+
#    ggtitle('testing')
#  p
#  scale_color_manual(
#    values = palette_color,
#    breaks = color_breaks,
#    labels = color_labels,
#    guide = guide_legend(
#      order=2,
#      title = "Location",
#      override.aes = list(
#        color=color_color,
#        shape = color_shape,
#        fill = color_fill,
#        size=4
#      )
#    )
#  )+
#  scale_alpha_manual(
  scale_color_manual(
    #values = rep(1, length(alpha_breaks)),
    values = palette_color_sample_time[sample_time_breaks],
    breaks = sample_time_breaks,
    labels = sample_time_label,
    guide = guide_legend(
      order=3,
      title = "Sample Time",
      override.aes = list(
#        shape = 1,
#        color = sample_time_color,
        #fill = alpha_fill,
        size=4
      )
    )
  )+
#      ggtitle('testing')
#    p
#  scale_shape_manual(
#    values = palette_shape,
#    #breaks = alpha_breaks,
#    #labels = alpha_labels,
#    guide = guide_legend(
#      order=3,
#      title = "Sample Time",
#      override.aes = list(
#        #shape = alpha_shape,
#        #color = alpha_color,
#        #fill = alpha_fill,
#        size=4
#      )
#    )
#  )+
  geom_treescale(x=.135,y=0,width=.02)+
  theme(
    plot.margin = margin(t=25,r=80,b=-25,l=80)
  )

p_skip_boot=p

#============================= Bootstrap Overlay ==============================#
p_old=p

boot_min <- 0.70
boot_digits     <- 0
boot_label_lt <- 1.00

p_tmp <- p_old %<+% df_boot_node

p_tmp$data <- p_tmp$data %>%
  dplyr::mutate(
    boot_show = !isTip & !is.na(boot_num) & boot_num >= boot_min,
    boot_label = dplyr::if_else(
      boot_show & boot_num < boot_label_lt,
      sprintf(paste0("%.", boot_digits, "f"), boot_num * 100),
      ""
    )
  )

print(p_tmp$data %>% dplyr::filter(!isTip) %>% dplyr::select(node, boot_num, boot_show, boot_label) %>% head(12))

#======================== Bootstrap Distribution Check ========================#
boot_min <- 0.70
df_boot_check <- p_tmp$data
df_int <- df_boot_check %>% dplyr::filter(!isTip, !is.na(boot_num))

#=========================== Bootstrap Legend Plot ============================# 
boot_legend=p_base%<+% df_boot_node

boot_legend$data <- boot_legend$data %>%
  dplyr::mutate(
    boot_show = !isTip & !is.na(boot_num) & boot_num >= boot_min,
    boot_label = dplyr::if_else(
      boot_show & boot_num < boot_label_lt,
      sprintf(paste0("%.", boot_digits, "f"), boot_num * 100),
      ""
    )
  )

boot_legend=boot_legend+
  ggnewscale::new_scale_color() +
  ggtree::geom_tree(
    aes(color = boot_num),
    linewidth = 0.5
  ) +
  scale_color_viridis_c(
    limits    = c(min(df_int$boot_num), 1.0),
    direction = -1,
    na.value  = "grey85",
    name      = "Bootstrap"
  )

boot_legend

#================= Main Plot with bootstrap Colored Branches ==================# 
p_new <- p_tmp +
  ggnewscale::new_scale_color() +
  ggtree::geom_tree(
    aes(color = boot_num),
    linewidth = 0.5
  ) +
  scale_color_viridis_c(
    limits    = c(min(df_int$boot_num), 1.0),
    direction = -1,
    na.value  = "grey85",
    name      = "Bootstrap"
  )

p_new

#------------------------- location legend annotation -------------------------# 

hash_line('-','location legend annotation')

left_margin <- .337   # adjust this
left_margin <- .185
title_size  <- 3.5
text_size   <- 2.8

location_key <- ggplot() +
  
  annotate(
    "text",
    x = left_margin,
    y = 1,
    label = "Location Codes",
    hjust = 0,
    vjust = 1,
#    fontface = "bold",
    size = title_size
  ) +
  
  annotate(
    "text",
    x = left_margin,
    y = 0.85,
    hjust = 0,
    vjust = 1,
    size = text_size,
    label = paste(
      "E = Entrance",
      "K = Kitchen",
      "B = Bathroom",
      "Q = Crew Quarters",
      "X = Exercise Module",
      "M = Medical Bay",
      "P = Plant Production Module",
      "V = EVA Module",
      "F = Field Control",
      "N = Negative Control",
     # "RF = Reference",
      sep = "\n"
    )
  ) +
  
  theme_void() +
  xlim(0, 1) +
  ylim(0, 1)

location_key

#------------------------- Genera legend annotation -------------------------# 

genus_order <- meta_tree %>%
  filter(!is.na(genus), genus != "") %>%
  distinct(genus) %>%
  pull(genus)

genus_order <- p_skip_boot$data %>%
  as_tibble() %>%
  filter(isTip) %>%
  arrange(y) %>%
  left_join(meta_tree %>% select(label, genus), by = "label") %>%
  filter(!is.na(genus), genus != "") %>%
  distinct(genus) %>%
  pull(genus)

genus_text <- paste(genus_order, collapse = "\n")

genus_key <- ggplot() +
  annotate(
    "text",
    x = left_margin,
    y = 1,
    label = "Genera",
    hjust = 0,
    vjust = 1,
    size = title_size
  ) +
  annotate(
    "text",
    x = left_margin,
    y = 0.95,
    label = genus_text,
    hjust = 0,
    vjust = 1,
    size = text_size
  ) +
  theme_void() +
  xlim(0, 1) +
  ylim(0, 1)
#=========================== Legends + Final Layout ===========================#

leg_all <- cowplot::get_legend(
  p+
    theme(legend.position = "right",
          legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
          plot.margin = margin(t = 200, r = 0, b = 0, l = 0)
    ))

leg_bootstrap <- cowplot::get_legend(
  boot_legend +
    theme(
      legend.position = "right",
      legend.margin = margin(t = 0, r = 45, b = 0, l = 0),
      plot.margin = margin(t = 0, r = 0, b = 0, l = 0)
    ) 
)

leg_all_pw       <- wrap_elements(leg_all)
leg_bootstrap_pw <- wrap_elements(leg_bootstrap)

right_c <- plot_spacer() /
  leg_all_pw /
  leg_bootstrap_pw /
  plot_spacer() +
  plot_layout(heights = c(2.7, 3, 1, 2.7))

right_c <- plot_spacer() /
  leg_all_pw /
  wrap_elements(location_key) /
  leg_bootstrap_pw /
  plot_spacer() +
  plot_layout(heights = c(5,3,2,1.5,5))

right_c <- plot_spacer() /
  leg_all_pw /
  wrap_elements(location_key) /
  plot_spacer() +
  plot_layout(heights = c(6,3,2,6))

right_c <- plot_spacer() /
  leg_all_pw /
  wrap_elements(location_key) /
  wrap_elements(genus_key) /
  plot_spacer() +
  plot_layout(heights = c(3, 3, 2, 6, 1))


right_col=right_c
print(right_col)


right_col <- right_col +
  theme(
    legend.background = element_blank(),
    legend.box.background = element_blank()
  )


#p_nolegend <- p_new + 
p_nolegend <- p_skip_boot + 
  theme(
    plot.margin = margin(t=-100,r=0,b=-100,l=0),
    legend.position = "none")

left_col=wrap_elements(p_nolegend)
left_col

p_final=left_col |  right_col
p_final <- p_final + plot_layout(widths = c(20,3))

p_final


################################# END PLOTTING #################################

################################### OUTPUTS #################################### 
plot_height <- 18
plot_width <- 18

plot_title <- "tree"
ggsave(
  paste0(output_plot, script_title, "_", plot_title, "_ILMAH_", current_date, ".png"),
  width = plot_width, height = plot_height, dpi = dpi
)

ggsave(
  paste0(output_plot,script_title, "_", plot_title, "_ILMAH_", current_date, ".pdf"),
  width = plot_width, height = plot_height, device = cairo_pdf
)

################################## END OUTPUTS #################################


################################################################################
message(paste("490 # FINISHED", script_title))
################################################################################

