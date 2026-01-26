#################################### SETUP #####################################

source(paste0(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path)), '/_globalStuff.R'))

#=============================================================================#
# This script produces a csv that is used in excel to generate Figure 7.
#=============================================================================#

#================================ Script Identity ==============================#

script_title <- '3D_Bar'
figure_number <- '7'

#============================== Run Configuration ==============================#

testing <- 'yes'
testing_r <- 1

################################## END SETUP ###################################

#################################### INPUTS ####################################

#============================== Parameter Sets =================================#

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

message(' 102 # Main Loop: Process Datasets')

if(!exists('ending_r')){ending_r=nrow(matrix_names);message('\tsetting ending r to nrows matrix names')}
if(!exists('starting_r')){starting_r=1;message('\tsetting starting r to 1')}
if(testing=='yes'){ r=starting_r=ending_r=testing_r;message('\trunning r= ',testing_r)}

for (r in starting_r:ending_r) {
  
  #=========================== Resolve Dataset Vars ============================#
  
  taxa_levs <- matrix_names[r, 'taxa_levs']
  data_set  <- matrix_names[r, 'data_sets']
  
  #=========================== Resolve Parameter Vars ===========================#
  
  list2env(parameter_sets[[paste0('set', match(data_set, data_set_order))]], envir = .GlobalEnv)
  
  groups <- c('filter1_group', 'y_axis_group', 'x_facet_group','y_facet_group')
  for (var in groups) {
    group_value <- get(var)
    assign(paste0(var, "_order"), get(paste0(group_value, "_order")))
  }
  
  grouping_columns=c(y_axis_group, x_facet_group, y_facet_group)
  test_across = c(x_facet_group, y_facet_group)
  
  #============================= Build Output Names =============================#
  
  p_title <- paste0(taxa_levs, '_', script_title, custom_name, '_', data_set)
  qPrint(p_title)
  
  #=========================== Load + Filter Matrix ============================#
  
  message (' 124 # Load and Filter Data')
  
  df_matrix1=read.csv(matrix_names[r,'file_path'],check.names=FALSE,row.names=1)%>%
    t()%>%as.data.frame()%>%
    xPlode_sample_name()%>%
    filter(.data[[filter1_group]] %in% filter1_group_order)%>%
    filter(.data[[y_facet_group]] %in% y_facet_group_order)%>%
    filter(.data[[x_facet_group]] %in% x_facet_group_order)%>%
    filter(.data[[y_axis_group]] %in% y_axis_group_order) %>% 
    ungroup()
  
  #========================== Load BSL2 Deselect List ==========================#
  
  qLoad('data_tables/BSL2_taxa_deselect.xlsx')
  
  BSL2_taxa_deselect=BSL2_taxa_deselect %>% 
    mutate(epithet   = sub("^[^ ]+\\s+", "", Taxon)) %>%
    mutate(full_taxon = sub(" ", ".", Taxon)) %>% 
    mutate(Row = row_number())
  
  df_bsl2=BSL2_taxa_deselect
  
  #=========================== Prepare Matrix Taxa Key =========================#
  
  df_matrix_new=df_matrix1 %>% 
    mutate(sample_name=ifelse(is.na(Subject.ID),sample_name,Subject.ID)) %>% 
    ungroup() %>%
    filter(treatment=='PMA') %>%
    imPlode_sample_name() %>% 
    t()%>%as.data.frame() %>% 
    rownames_to_column(var='Taxa') %>% 
    mutate(Species = sub(".*;s_", "", Taxa)) %>% 
    mutate(
      epithet = if_else(
        grepl("\\.", Species),
        sub("^[^.]*\\.", "", Species),
        NA_character_
      )
    ) %>% 
    select(Species, epithet, everything())
  
  #=========================== Match by Full Taxon =============================#
  
  df_full_taxon <- df_bsl2 %>%
    left_join(
      df_matrix_new %>% select(-epithet),
      by = c("full_taxon" = "Species"),
      relationship = "many-to-many"
    ) %>% 
    filter(!is.na(Taxa))
  
  #=============================== Save Outputs ================================#
  
  write.csv(df_full_taxon,paste0(output_data,'matched_by_full_taxon.csv'),row.names = FALSE)
  
} # end loop over datasets (r in starting_r:ending_r)

################################ END MAIN LOOP #################################

#################################### END #####################################
