# Load global settings and helper functions
source(paste0(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path)), '/_globalStuff.R'))
################################################################################
# Script Title & Output Folders
################################################################################
script_title <- 'NMDS'

meta=meta%>% 
  mutate(traffic=ifelse(location %in% c('Entrance','Kitchen','Bathroom','Crew Quarters'),'high','low'))
meta_names=names(meta)

if(!exists('plot_set_order')){plot_set_order='none'}
for(plot_set in plot_set_order){qPrint(plot_set)
  
  if(plot_set!='none'){ 
    folder=plot_set
    output_data <- paste0('output_data/', script_title, '/')
    output_plot <- paste0('output_plot/', script_title, '/')
    output_data <- paste0('output_data/',folder,'/')
    output_plot <- paste0('output_plot/',folder,'/')
  }
  
  if(plot_set=='standard'){
    normalization_order=c('fixed cycles')
    data_class_order=c('doubleton')
    normalization_name=paste(normalization_order,collapse='_')
    data_class_name=paste(data_class_order,collapse='_')
    
  }
  if(plot_set=='normalization'){
    normalization_order=c('fixed cycles','targeted fluorescence')
    data_class_order=c('doubleton')
    normalization_name=paste(normalization_order,collapse='_')
    data_class_name=paste(data_class_order,collapse='_')
    
  }
  if(plot_set=='data_class'){
    normalization_order=c('targeted fluorescence')
    data_class_order=c('singleton','doubleton')
    normalization_name=paste(normalization_order,collapse='_')
    data_class_name=paste(data_class_order,collapse='_')
    
  }
  
  ################################################################################
  # Dataset selection
  ################################################################################
  #library(rlang)
  starting_r <- 3  # Control starting dataset index
  ending_r <- 3    # Control ending dataset index
  testing='yes';testing_r=1 # run single dataset index
  
  number_of_permutations=1000
  #number_of_permutations=2
  trymax_value=20
  
  k_value=2
  calculate_new_nmds='yes'
  
  
  
  ################################################################################
  # Data processing settings
  ################################################################################
  #make_new_data_files <- 'yes'
  use_custom_labels <- 'no' # can customize strip labels
  ################################################################################
  # Variable sets for analysis
  ################################################################################
  treatment_order='PMA'
  #custom_name=paste0('_',folder)# start with underscore
  
  # defaults
  # test_across = c(color_group,plot_group)
  # testing_group=shape_group
  figure_number='5'
  parameter_sets <- list(
    set1 = list(
      filter1_group = 'traffic',
      shape_group = 'location',
     color_group = 'sample_time',
      plot_group = 'treatment',
      #   testing_group=c('temperature'),
      number_size = 1
      # ),
      # set2 = list(
      #   filter1_group = 'data_class',
      #   shape_group = 'normalization',
      #   color_group = 'temperature',
      #   plot_group = 'sample_type',
      #   #  testing_group=c('normalization'),
      #   number_size = 1
      # ),
      # set3 = list(
      #   filter1_group = 'normalization',
      #   shape_group = 'data_class',
      #   color_group = 'temperature',
      #   plot_group = 'sample_type',
      #   #  testing_group=c('data_class'),
      #   number_size = 1
    )
  )
  ################################################################################
  # optional Run_Group
  
  # Run_Group='primer_set' # will make separate runs for each value in subgroup_order
  # Run_Group_order='Standard'
  ################################################################################
  # functions 
  ################################################################################
  
  # Extract NMDS Scores (only first 2 dimensions)
  extract_nmds_scores <- function(nmds_model, model_name) {
    scores <- as.data.frame(scores(nmds_model, display = "sites")[, 1:2])
    colnames(scores) <- c(paste0("x_", model_name), paste0("y_", model_name))
    scores$sample_name <- rownames(scores)
    return(scores)
  }
  
  # Extract NMDS Species Scores (only first 2 columns)
  extract_nmds_species_scores <- function(nmds_model, model_name) {
    # Extract site and species scores for the first two NMDS dimensions
    scores <- as.data.frame(scores(nmds_model, display = "sites")[, 1:2])
    loadings <- as.data.frame(scores(nmds_model, display = "species")[, 1:2])
    
    # Calculate combined R value for each species as the Euclidean norm of the first two dimensions
    combined_R <- sqrt(loadings[, 1]^2 + loadings[, 2]^2)
    
    # Normalize combined R to range 0-1 for comparison
    normalized_R <- combined_R / max(combined_R)
    loadings$normalized_R <- normalized_R  # Add normalized R as a third column
    
    # Scaling factor calculation for plotting
    min_plot_dim <- min(max(abs(c(min(scores[, 1]), max(scores[, 1]), 
                                  min(scores[, 2]), max(scores[, 2])))))
    max_loading <- max(abs(c(loadings[, 1], loadings[, 2])))
    scf <- min_plot_dim / max_loading
    
    # Apply scaling factor to loadings for plotting
    loadings[, 1] <- loadings[, 1] * scf
    loadings[, 2] <- loadings[, 2] * scf
    
    # Rename columns
    colnames(loadings)[1:3] <- c(paste0("x_", model_name), paste0("y_", model_name), paste0("R_", model_name))
    loadings$Species <- rownames(loadings)
    
    return(loadings)
  }
  ################################################################################
  message(' 102 # Main Loop: Process Datasets')
  ################################################################################
  Loop_Group_order=Loop_Group='run_once'
  if(exists('Run_Group')){Loop_Group=Run_Group;Loop_Group_order=Run_Group_order}
  for(lp in Loop_Group_order){
    
    if(!exists('ending_r')){ending_r=nrow(matrix_names);message('\tsetting ending r to nrows matrix names')}
    if(!exists('starting_r')){starting_r=1;message('\tsetting starting r to 1')}
    if(testing=='yes'){ r=starting_r=ending_r=testing_r;message('\trunning r= ',testing_r)}
    r=1 # for manual testing
    
    for (r in starting_r:ending_r) {
      # Extract dataset details
      taxa_levs <- matrix_names[r, 'taxa_levs']
      data_set <- matrix_names[r, 'data_sets']
      taxa_plural <- matrix_names[r, 'taxa_plural']
      
      if(plot_set!='none'){
        # # Adjusting for full loop
        data_set=plot_set
        data_set_order=plot_set_order
      }
      # Assign analysis parameters dynamically
      list2env(parameter_sets[[paste0('set', match(data_set, data_set_order))]], envir = .GlobalEnv)
      groups <- c('filter1_group', 'shape_group', 'color_group','plot_group')
      for (var in groups) {
        group_value <- get(var)  # e.g., "data_class"
        assign(paste0(var, "_order"), get(paste0(group_value, "_order")))
      }
      grouping_columns=c(shape_group, color_group,plot_group)
      test_across = c(color_group,plot_group)
      testing_group=shape_group
      # group_within=c(shape_group,plot_group)
      
      run_suffix=''
      if(exists('Run_Group')){run_suffix=paste0('_',lp)}
      
      p_title <- paste0(taxa_levs, '_', script_title,custom_name,'_',data_set,run_suffix)
      
      qPrint(p_title)
      
      ################################################################################
      message (' 124 # Load and Filter Data')
      ################################################################################
      df_matrix1=read.csv(matrix_names[r,'file_path'],check.names=FALSE,row.names=1)%>%
        t()%>%as.data.frame()%>%
        xPlode_sample_name()%>%
        filter(.data[[filter1_group]] %in% filter1_group_order)%>%
        filter(.data[[plot_group]] %in% plot_group_order)%>%
        filter(.data[[shape_group]] %in% shape_group_order)%>%
        filter(.data[[color_group]] %in% color_group_order) %>% 
       # filter(str_detect(Figure, figure_number)) %>% 
        ungroup()
      
      if(exists('Run_Group')){
        df_matrix1=df_matrix1%>%filter(.data[[Loop_Group]] %in% lp)
      }
      
      df_matrix=df_matrix1%>%
        imPlode_sample_name()%>%
        mutate_all(as.numeric)%>%
        select(which(colSums(.) > 0))
      
      feature_names=names(df_matrix)
      
      ################################################################################
      # dfx_matrix = df_matrix + meta
      ################################################################################
      
      dfx_matrix=df_matrix%>%
        as.data.frame()%>%
        xPlode_sample_name()%>%
        ungroup()
      
      
      df_kingdom=dfx_matrix %>% 
        pivot_longer(cols=all_of(feature_names),values_to = 'counts',names_to = 'taxa') %>% 
        mutate(kingdom = sub("^k[_-]*([^;]+).*", "\\1", taxa)) %>% 
        filter(kingdom=='Eukaryota') %>% 
        select(sample_name, taxa, counts) %>%
        pivot_wider(
          names_from  = taxa,
          values_from = counts,
          values_fill = 0
        ) %>% 
        imPlode_sample_name()
      
      feature_names=names(df_kingdom)
      
      dfx_matrix=df_kingdom %>%
        xPlode_sample_name()
      
      

      
      df_richness=dfx_matrix %>% 
        rowwise()%>%
        mutate(smp_richness = qRichness(c_across(any_of(feature_names)))) %>% 
        ungroup() %>% 
        select(sample_name,smp_richness)
      
      
      ################################################################################
      print('185 # pre loop initializing')
      ################################################################################
      plot_groups=unique(dfx_matrix[[plot_group]])
      
      pcs_df=loadings_df=percent_explained_df=data.frame()
      
      df_permdisp=df_permanova=NULL
      
      p_vector=numeric()
      # names(p_vector)=plot_groups
      test_group_vector=f_vector=disp_p_vector=disp_f_vector=p_vector
      ################################################################################
      print('199 # Begin plotting group loop for data')
      for (pg in plot_group_order){
        qPrint(plot_group)
        qPrint(pg)
        ################################################################################
        df_plot_group=dfx_matrix%>%
          filter(.data[[plot_group]] == pg) %>%
          imPlode_sample_name()%>%
          select(where(~ sum(.) > 0)) 
        
        df_meta=df_plot_group%>%
          xPlode_sample_name()%>%
          select(any_of(meta_names))%>%
          mutate(temp=sample_name)%>%
          column_to_rownames(var='sample_name')%>%
          mutate(!!sym(filter1_group):=factor(!!sym(filter1_group), levels = filter1_group_order))%>%
          mutate(!!sym(shape_group):=factor(!!sym(shape_group), levels = shape_group_order))%>%
          mutate(!!sym(color_group):=factor(!!sym(color_group), levels = color_group_order))# %>% 
          #mutate(traffic=factor(taffic,levels=traffic_order))
        
        df_normalized=df_plot_group/rowSums(df_plot_group)
        ################################################################################
        print('212 # distance matrix,mds, points, percentage explained, assemble types')
        ################################################################################
        #  if(exists('calculate_new_nmds')){
        set.seed(123)
        
        nmds_bray <- metaMDS(df_normalized, k = k_value, 
                             maxit = number_of_permutations, 
                             trymax = trymax_value,
                             autotransform = FALSE, # ask
                             # init = init,
                             distance = "bray",
                             wascores = TRUE)
        
        nmds_bray_scores <- extract_nmds_scores(nmds_bray, "nmds_bray")
        
        nmds_bray_species_scores <- extract_nmds_species_scores(nmds_bray, "nmds_bray")
        
        df_nmds=nmds_bray_scores%>%
          mutate(stress= nmds_bray$stress)%>%
          mutate(!!plot_group:=pg)
        
        df_NMDS_loadings=nmds_bray_species_scores%>%
          mutate(!!plot_group:=pg)
        #########
      

        

        kingdom_percent=dfx_matrix %>% 
          pivot_longer(cols=all_of(feature_names),values_to = 'counts',names_to = 'taxa') %>% 
          mutate(kingdom = sub("^k[_-]*([^;]+).*", "\\1", taxa)) %>% 
          group_by(sample_name) %>% 
          mutate(sample_counts=sum(counts)) %>% 
          group_by(sample_name,kingdom) %>% 
          mutate(kingdom_sample_counts=sum(counts)) %>%
          ungroup() %>% 
          mutate(percent_kingdom=round(kingdom_sample_counts/sample_counts/.01)) %>% 
          select(sample_name,kingdom,percent_kingdom) %>% 
          distinct()
        
        envfit_data <- kingdom_percent %>%
          pivot_wider(
            names_from = kingdom,
            values_from = percent_kingdom,
            names_prefix = "Percent_",
            values_fill = 0
          ) %>% 
          left_join(df_richness) 
        
        # prepare numeric matrix for envfit
        env_data_fit <- envfit_data %>%
          tibble::column_to_rownames("sample_name") %>%
          select(where(is.numeric))
        
        
        
        
        ################
        # fit environmental vectors
        ef <- envfit(nmds_bray, env_data_fit, permutations = 999)
        
        # inspect results
        print(ef)
        
        ef_summary <- as.data.frame(ef$vectors$arrows) %>%
          mutate(variable = rownames(.),
                 r2 = ef$vectors$r,
                 p = ef$vectors$pvals)
        
        # Keep only significant (p < 0.05)
        ef_sig <- ef_summary %>% filter(p < 0.05)
        
        # Envfit vectors
        ef_scores <- as.data.frame(scores(ef, display = "vectors"))
        ef_scores$variable <- rownames(ef_scores)
        ef_scores$p <- ef$vectors$pvals
        ef_scores <- ef_scores %>% filter(p < 0.05)
        ef_scores
        
        envfit_scores=ef_summary %>% 
          mutate(p_adj = p.adjust(p, method = "BH")) %>% 
          mutate(variable=row.names(.)) %>% 
          mutate(variable=case_when(
            variable=='smp_richness'~'Richness',
            variable=='Percent_Bacteria'~'% Bacteria',
            variable=='Percent_Eukaryota'~'% Eukaryota',
            TRUE~variable)) %>% 
          mutate(label = paste0(variable,
                                " R²=", round(r2, 2),
                                " p(BH)=", signif(p_adj, 2))) %>% 
          rename(x = NMDS1, y = NMDS2) %>% 
          mutate(
            angle = atan2(y, x) * 180 / pi,
            angle_adj = ifelse(angle > 90, angle - 180,
                               ifelse(angle < -90, angle + 180, angle))
          ) %>% 
          mutate(
            x_scaled=x*sqrt(r2),
            y_scaled=y*sqrt(r2)
          )
        
        envfit_scores$label
                 
                 
        names(ef_summary)
        #########
        
        #############################################################################
        print('266 # permANOVA as NMDS BEGIN')
        #############################################################################
        dist_matrix <- vegdist(df_normalized, method = "bray")
        
        if(!exists('df_meta')){df_meta=meta_df}
        # run_adonis <- function(formula, method = NULL) {
        #   set.seed(123)
        #   formula_string <- paste('dist_matrix ~', formula)
        #   formula_str <- as.formula(formula_string)
        #   print(formula_str)
        #   
        #   # Run adonis2 with renamed argument
        #   res <- adonis2(formula_str, data = df_meta, permutations = 1000, by = method)
        #   
        #   if (is.null(method)) method <- NA
        #   
        #   # Tidy the results
        #   as.data.frame(res) %>%
        #     rownames_to_column(var = "Term") %>%
        #     rename(
        #       Df = Df,
        #       SumOfSqs = SumOfSqs,
        #       R2 = R2,
        #       F_value = F,
        #       p_value = `Pr(>F)`
        #     ) %>%
        #     mutate(
        #       formula = formula,
        #       method = method,
        #       test = "permANOVA"
        #     ) %>% 
        #     mutate(Df_residual = Df[Term == "Residual"]) %>% 
        #     mutate(Df_total = Df[Term == "Total"]) %>%
        #     select(method,formula,Term,everything())
        # }
        # 
        # 
        # 
        # 
        # # Function to run PERMDISP and return tidy result
        # run_permdisp <- function(dist_matrix, grouping_var) {
        #   # Example usage: run_permdisp(dist_matrix, "Treatment")
        #   
        #   set.seed(123)
        #   
        #   # Compute betadisper object using median
        #   bd <- betadisper(dist_matrix, group = df_meta[[grouping_var]], type = "median")
        #   
        #   # Run permutation test
        #   perm_disp <- permutest(bd, permutations = 1000)
        #   
        #   # Extract distances to median
        #   dist_to_median <- bd$distances
        #   
        #   # Compute group-wise average distances
        #   group_means <- tapply(dist_to_median, bd$group, mean, na.rm = TRUE)
        #   group_means <- round(group_means, 2)
        #   
        #   # Create formatted string
        #   average_dist_median <- paste0(names(group_means), "=", group_means, collapse = "___")
        #   
        #   # Format output table
        #   result_df <- as.data.frame(perm_disp$tab) %>%
        #     rownames_to_column(var = "Term") %>%
        #     mutate(
        #       test = "permDISP",
        #       grouping_var = grouping_var,
        #       average_dist_median = average_dist_median
        #     )%>% 
        #     mutate(Df_residual = Df[Term == "Residuals"])
        #   
        #   return(result_df)
        # }
        
        
        
        # Helper function to check if a grouping variable is valid
        is_valid_group <- function(varname, df_meta) {
          var <- df_meta[[varname]]
          var <- var[!is.na(var)]
          length(unique(var)) > 1
        }
        
        #new_group1='traffic'
        perm_group <- unique(c(
     #    if (is_valid_group(new_group1, df_meta)) new_group1,
          if (is_valid_group(color_group, df_meta)) color_group,
          if (is_valid_group(shape_group, df_meta)) shape_group
          #,if (is_valid_group(filter1_group, df_meta)) filter1_group
        ))
        perm_group2 <- unique(c(
          #    if (is_valid_group(new_group1, df_meta)) new_group1,
          if (is_valid_group(color_group, df_meta)) color_group,
        #  if (is_valid_group(shape_group, df_meta)) shape_group,
          if (is_valid_group(filter1_group, df_meta)) filter1_group
        ))
        # perm_group3 <- unique(c(
        #     if (is_valid_group(color_group, df_meta)) color_group,
        #     if (is_valid_group(shape_group, df_meta)) shape_group,
        #   if (is_valid_group(filter1_group, df_meta)) filter1_group
        # ))
        
        
        panov_margin<- if (length(perm_group) > 0)
          run_adonis(formula = paste(perm_group, collapse = " + "),method='margin')
        else
          NULL
        
        panov_margin2<- if (length(perm_group2) > 0)
          run_adonis(formula = paste(perm_group2, collapse = " + "),method='margin')
        else
          NULL
        # panov_margin3<- if (length(perm_group3) > 0)
        #   run_adonis(formula = paste(perm_group3, collapse = " + "),method='margin')
        # else
        #   NULL
        
        
        panov_terms <- NULL
        
        if (is_valid_group(color_group, df_meta) && is_valid_group(shape_group, df_meta)) {
          panov_terms <- rbind(panov_terms,
                               run_adonis(formula = paste(color_group, "*", shape_group), method = 'terms'))
        }
        
        if (is_valid_group(color_group, df_meta) && is_valid_group(filter1_group, df_meta)) {
          panov_terms <- rbind(panov_terms,
                               run_adonis(formula = paste(color_group, "*", filter1_group), method = 'terms'))
        }
        
        if (is_valid_group(shape_group, df_meta) && is_valid_group(filter1_group, df_meta)) {
          panov_terms <- rbind(panov_terms,
                               run_adonis(formula = paste(shape_group, "*", filter1_group), method = 'terms'))
        }
        
        
        panov_onedf <- if (length(perm_group) > 0)
          run_adonis(formula = paste(perm_group, collapse = " + "), method = 'onedf')
        else
          NULL
        
        df_permanova1 <- dplyr::bind_rows(panov_margin,
                                          panov_margin2,
                                       #   panov_margin3,
                                          panov_terms, panov_onedf) %>% 
          mutate(!!plot_group := pg)
        
        
        # Similarly for PERMDISP
       # disp_color <- if (is_valid_group(new_group1, df_meta)) run_permdisp(dist_matrix, new_group1) else NULL
        disp_color <- if (is_valid_group(color_group, df_meta)) run_permdisp(dist_matrix, color_group) else NULL
        disp_shape <- if (is_valid_group(shape_group, df_meta)) run_permdisp(dist_matrix, shape_group) else NULL
        disp_filter1 <- if (is_valid_group(filter1_group, df_meta)) run_permdisp(dist_matrix, filter1_group) else NULL
        
        df_permdisp1 <- list(disp_color, disp_shape, disp_filter1
                             #,new_group1
                             ) %>%
          compact() %>%
          bind_rows() %>%
          mutate(!!plot_group := pg)
        
        print(df_permdisp1)
        print(df_permanova1)
        
        df_permanova=bind_rows(df_permanova,df_permanova1)
        df_permdisp=bind_rows(df_permdisp,df_permdisp1)
        #############################################################################
        print('396 # permANOVA as NMDS END')
        #############################################################################
        
      }# end plot group data loop
      
      ################################################################################
      print('147 # optional loadings not done yet')
      ################################################################################
      if(exists('use_loadings')){
        loadings_long_df <- df_NMDS_loadings %>%
          rename(Feature = Species) %>%
          pivot_longer(cols = starts_with("x_") | starts_with("y_")| starts_with("R_"),
                       names_to = c(".value", "model","data_type"),
                       names_sep = "_")%>%
          rename(normalized_R='R')
        
        df_feature_labels=feature_labels()
        
        plot_loadings=loadings_long_df%>%
          mutate(ASV=Feature)%>%
          mutate(feature=Feature)%>%
          group_by(model,data_type)%>%
          mutate(x_scale_adjust=max(x)-min(x))%>%
          mutate(y_scale_adjust=max(y)-min(y))%>%
          mutate(scale_adjust=max(x_scale_adjust,y_scale_adjust))%>%
          mutate(scale_adjust=1)%>%
          mutate(x_adj=x*scale_adjust)%>%
          mutate(y_adj=y*scale_adjust)%>%
          left_join(df_feature_labels)%>%
          mutate(data_type=factor(data_type,levels=c('bray','normalized','pseudo','euclidean','clr')))
        
        if(taxa_levs!='Phylum'){  
          
          plot_loadings=loadings_long_df%>%
            mutate(contribution=sqrt((x*x+y*y)))#%>%
          mutate(ASV=Feature)%>%
            mutate(feature=Feature)%>%
            group_by(model,data_type)%>%
            arrange(desc(contribution))%>%
            slice(1:10)%>%
            mutate(x_scale_adjust=max(x)-min(x))%>%
            mutate(y_scale_adjust=max(y)-min(y))%>%
            mutate(scale_adjust=max(x_scale_adjust,y_scale_adjust))%>%
            mutate(scale_adjust=1)%>%
            mutate(x_adj=x*scale_adjust)%>%
            mutate(y_adj=y*scale_adjust)%>%
            left_join(df_feature_labels)#%>%
          mutate(ASV_label4=sapply(str_split(ASV, ";"), function(x) x[6]))%>%
            mutate(ASV_label3=paste0(ASV_label4,'_',rel_abun_label))%>%
            mutate(data_type=factor(data_type,levels=c('bray','normalized','pseudo','euclidean','clr')))
        }   
        
        p=q+geom_segment(aes(x = 0, y = 0, xend = x_adj, yend = y_adj),
                         data=plot_loadings, arrow = arrow(length = unit(0.2, "cm")), linewidth = .5,color='gray30',
                         alpha=.5)+
          geom_text(data=plot_loadings,aes(x=x_adj*1.1,y=y_adj*1.1,label = feature_label3,color=Domain),show.legend = FALSE,alpha=.8,size=2)
        p
        
        
      }
      
      ################################################################################
      # common Theme and gPlot
      ################################################################################
      annotate_text_size=6
      vjust_margin=1.5
      text_size=18
      title_size=text_size+2
      strip_text_size=title_size
      caption_size=text_size
      
      margin_size=20
      loading_text_size=2.1
      
      theme_common<-theme_global(base_size = 11)+
        theme(      
         # plot.tag = element_text(size = rel(2), face = "bold"),
          axis.title.x = element_markdown(size = rel(1.5),margin = margin(t = 10)),
          axis.title.y = element_markdown(size = rel(1.5),margin = margin(r = 10)),
          panel.grid.major = element_line(color='gray85',size=.25),
          plot.caption = element_text(size = rel(1.2) , face = 'bold',hjust=0),
          plot.margin = margin(margin_size, margin_size, margin_size, margin_size)
        )
      
      
      
      gPlot <- function(p) {
        p=p+
          scale_color_manual(values = palette_color,labels=palette_label)+
          scale_size_manual(values = palette_size,labels=palette_label)+
          scale_shape_manual(values = palette_shape,labels=palette_label)+
          scale_fill_manual(values = palette_color,labels=palette_label)+
          theme_common+
        labs(title='')
        print(p)
        p
      }
      tPlot <- function(p) {
        p=p+
          theme_common+
          theme(
            #  strip.background = element_rect(fill = "gray40", color = "black"),
            strip.background = element_rect(fill = NA, color = NA),
            #  strip.text = element_text(color = "white",face='bold'),
            strip.text = element_text(color = "black",face='bold'),
            panel.grid.major = element_blank(),  # remove major gridlines
            panel.grid.minor = element_blank(),   # remove minor gridlines
            panel.spacing = unit(0, "pt"),
            #panel.background = element_rect(fill = "gray40", color = "black"),
            axis.title.x = element_blank(),
            axis.title.y = element_blank(),
            axis.text.x  = element_blank(),
            axis.text.y  = element_blank(),
            axis.ticks.x = element_blank(),
            axis.ticks.y = element_blank(),
            panel.background = element_blank(),
            legend.position = 'none')+
          scale_fill_manual(values = palette_color,labels=palette_label)+
          scale_color_manual(values = palette_color,labels=palette_label)+
          scale_x_discrete(expand = c(0, 0)) +
          scale_y_discrete(expand = c(0, 0))
        print(p)
        p  
      }
      
      
      ################################################################################
      print('416 # pre loop initializing')
      ################################################################################
      plot_list_fungi=plot_list_richness=plot_list_log10=plot_list =plot_list_anova=plot_list_disp<- list()
      
      ################################################################################
      print('421 # Begin plotting group loop for plotting')
      ################################################################################
      disp_p_label=disp_f_label=p_label=f_label=list()
      
      df_permdisp1=df_permdisp%>%
        rename('SumOfSqs'='Sum Sq','F_value'='F','p_value'='Pr(>F)','formula'='grouping_var') %>% 
        mutate(Term=case_when(!Term %in% c('Residual','Total','Residuals')~formula,
                              TRUE~Term))
      
      df_tests <- bind_rows(df_permdisp1,df_permanova) %>% 
      #  select(experiment,test,method,formula,Term,Df,R2,F_value,p_value,everything())
      select(treatment,test,method,formula,Term,Df,R2,F_value,p_value,everything())
      df_tests
      
      for (pg in plot_groups){print(pg)
        
        ################################################################################
        print('529 # Annotations as NMDS begin')
        ################################################################################
        
        col_order=c('test','method','formula','Term','average_dist_median','R2','Df','F_value','p_value')
        
        df_tests1=df_tests %>%   
          filter(.data[[plot_group]] == pg)%>%
          mutate(rownames = row_number())%>%
          filter(!Term %in% c('Residual','Total','Residuals'))%>% 
          #ungroup()
          # mutate(Term = ifelse(
          #   Term == "locationCrew Sleeping Quarters (subbed for Laundry area)",
          #   "locationCrew Sleeping Quarters",
          #   Term
          # )) %>% 
          mutate(Df=paste0(Df,' (',Df_residual,')'))%>%
          mutate(F_value=round(F_value,2))%>%
          mutate(R2=round(R2,2))%>%
          mutate(p_value=round(p_value,4))%>%
          mutate(short_name=paste(test,method,formula,sep='_')) %>% 
          mutate(test_name=paste(short_name,rownames,sep='_')) %>% 
          mutate(across(everything(), as.character)) %>% 
          select(any_of(col_order),everything()) %>% 
          mutate(Term=ifelse(formula=='sample_time + traffic' & Term=='sample_time','sample_time2',Term)) %>% 
          ungroup()
        head(df_tests1)
        unique(df_tests1$test)
        
        names(df_tests1)
        
        unique(df_tests1$Term)
        
        tests_text=df_tests1 %>% 
          #   filter(is.na(by) | by != 'onedf') %>% 
          select(any_of(col_order))%>%
          mutate(
            label = ifelse(
              test == 'permDISP',
              paste0(test, ' ',testing,' (',formula,'):   ADM=(',average_dist_median,') Df=',Df,' F=',F_value,' p=',p_value),
              paste0(test, ' ',testing,' (',formula,') ',Term,':   R2=',R2,' Df=',Df,' F=',F_value,' p=',p_value)
            )
          ) %>% 
          pull(label) %>%
          paste(collapse = "\n")
        ################################################################################
        print('450 # Annotations as NMDS end')
        ################################################################################
        ################################################################################
        print('# 497 perm test plot')
        ################################################################################
        
        # df_permdisp1=df_permdisp%>%
        #   rename('SumOfSqs'='Sum Sq','F_value'='F','p_value'='Pr(>F)','formula'='grouping_var')
        
        names(df_tests1)
        col_order=c('method','formula','Term','average_dist_median','R2','Df','F_value','p_value')
        col_disp=c('formula','Term','average_dist_median','R2','Df','F_value','p_value')
        col_anova=c('method','formula','Term','R2','Df','F_value','p_value')
        
        # Example data
        df_tests_plot1 <- df_tests1 %>% 
          mutate(average_dist_median = str_replace_all(average_dist_median, "___", "\n")) %>% 
          mutate(formula = paste0('(~',formula,')')) %>% 
          filter(!is.na(p_value)) %>% 
          pivot_longer(any_of(col_order), names_to = "col", values_to = "val")%>%
          filter(!is.na(val)) %>% 
          mutate(widths = case_when(
            col == "average_dist_median" ~ 10,
            col == "formula" ~ 5,
            col == "Term" ~ 5,
            col == "method" ~ 2,
            col == "test" ~ 2,
            TRUE~2
          ))%>%
          
          
          mutate(col = factor(col, levels = col_order))%>%
          mutate(test_name = factor(test_name, levels = unique(test_name))) %>% 
          group_by(short_name) %>%
          mutate(group_color = as.integer(as.factor(short_name)) %% 2 + 1)
        
        unique(df_tests_plot1$col)
        names(df_tests_plot1)
        names(df_tests)
        
        alt_colors <- c("gray60", "gray80")
        alt_colors <- rep(c("gray60", "gray80"), 10)
        ################################################################################
        print('540 # first plot  permDISP')
        ################################################################################
        
        df_disp_plot=df_tests_plot1 %>% 
          filter(test=='permDISP') %>% 
          filter(col %in% col_disp) %>% 
          ungroup() %>% 
          mutate(short_name=factor(short_name,levels=unique(short_name)))
        
        
        breaks=as.character(unique(df_disp_plot$short_name))
        values=alt_colors[1:length(breaks)]
        names(values)=breaks
        
        p=ggplot(df_disp_plot, aes(x = col, y = short_name,fill=short_name)) +
          geom_tile(aes(width = widths
                        #  ,height=heights
          ), 
          #fill = "white",
          color = "black") +
          geom_text(aes(label = paste(val))) +
          facet_grid2(test ~ col, scales = "free", space = "free"
                      #,independent = "all"
          )
        
        plot_disp=tPlot(p)
        
        plot_list_disp[[pg]] <- plot_disp
        print(plot_disp)
     #   ggsave('test.png',plot_disp,width=12,height=8)
        
        ################################################################################
        print('540 # repeat for permANOVA')
        ################################################################################
        df_anova_plot=df_tests_plot1 %>% 
          filter(test=='permANOVA') %>% 
          filter(col %in% col_anova) %>% 
          #filter(!col %in% c('method','Term')) %>% 
          ungroup() %>% 
          mutate(short_name=factor(short_name,levels=unique(short_name)))
        
        
        breaks=as.character(unique(df_anova_plot$short_name))
        values=alt_colors[1:length(breaks)]
        names(values)=breaks
        
        breaks
        values
        
        
        p=ggplot(df_anova_plot, aes(x = col, y = rev(test_name),fill=short_name)) +
          geom_tile(aes(width = widths
                        #  ,height=heights
          ), 
          #fill = "white",
          color = "black") +
          geom_text(aes(label = paste(val))) +
          facet_grid2(test ~ col, scales = "free", space = "free"
                      #,independent = "all"
          )
        p
        plot_anova=tPlot(p)
        
        plot_list_anova[[pg]] <- plot_anova
        print(plot_anova)
        

        ################################################################################
        print('540 # plot combined perm disp anova')
        ################################################################################
        
        col_permDispAnova=c('Term','R2','Df','F_value','p_value')
       # col_permDispAnova=c('Term','R2','Df','F_value','p_value')
        
        df_permDispAnova=df_tests1 %>% 
          select(test,method,formula,Term,R2,Df,F_value,p_value,test_name) %>% 
          filter(method == 'margin' | is.na(method)) %>% 
          mutate(short_name=Term) %>% 
          mutate(test_name=paste(test,Term,sep='_')) %>% 
          pivot_longer(any_of(col_permDispAnova), names_to = "col", values_to = "val")%>%
          mutate(col = case_when(
            col=='formula'~'Formula',
            TRUE~col
          )) %>%
          mutate(col=factor(col,levels=col_permDispAnova)) %>% 
          filter(!is.na(val)) %>% 
          select(short_name,test,test_name,col,val) %>% 
          mutate(widths=2) %>% 
          arrange(short_name) %>%
          mutate(short_name = factor(short_name, levels = unique(short_name))) %>% 
          mutate(fill = ifelse(as.integer(short_name) %% 2 == 1, 'gray1', 'gray2')) %>% 
          mutate(color = ifelse(col == 'p_value' & val < .05, 'red', 'black')) %>% 

          mutate(val = case_when(
            val=='location'~'Location',
            val=='sample_time'~'Sample\nTime',
            #val=='sample_time2'~'Sample\nTime',
            val=='treatment'~'Treatment',
            val=='traffic'~'Traffic',
            val=='sample_time + location'~'Sample Time\n+ Location',
            val=='sample_time + traffic'~'Sample Time\n+ Traffic',
            TRUE~val
          )) %>% 
          
          ungroup()
        df_permDispAnova$val
        
        
        margin_adj=100
          
          pd=ggplot(df_permDispAnova %>% filter(test=='permDISP')%>% filter(col!='Formula')
                    , aes(x = col, y = rev(test_name),fill=fill)) +
            geom_tile(aes(width = widths
                          #  ,height=heights
            ), 
            fill = "white",
            color = "black") +
            geom_text(aes(
              label = paste(val),
              color = color
            ), fontface = 'bold',size=4)+
            facet_grid2(test ~ col, scales = "free", space = "free"
                        #,independent = "all"
            )
          pd
         pd=tPlot(pd)
          pd
          df_permDispAnova= df_permDispAnova %>% 
            mutate(val = case_when(
              val=='Sample\nTime'~'Sample\nTime-L',
              val=='sample_time2'~'Sample\nTime-T',
             # val=='Location'~'Location\nt1',
             # val=='Traffic'~'Traffic\nt2',

              TRUE~val
            )) 
          
          #vPrint(unique(df_permDispAnova$val))
          
          
          
          pa=ggplot(df_permDispAnova %>% filter(test=='permANOVA'), aes(x = col, y = rev(test_name),fill=fill)) +
            geom_tile(aes(width = widths
                          #  ,height=heights
            ), 
            fill = "white",
            color = "black") +
            geom_text(aes(
              label = paste(val),
              color = color
            ), fontface = 'bold',size=4)+
            facet_grid2(test ~ col, scales = "free", space = "free"
                        #,independent = "all"
            )
         pa=tPlot(pa)
          pa
          permDispAnova_plot=pd /pa
          print(permDispAnova_plot)
          
        #  ggsave(permDispAnova_plot, file = paste0(output_plot,'Figure_',figure_number,'_',p_title,'_permDispAnova.png'))
 
        names(df_tests1)
        ################################################################################
        print('540 # Annotations as NMDS end')
        ################################################################################
        ################################################################################
        print('387 # df_plot')
        ################################################################################
        richness_size_order=c('ng250','g250','g500','g1000','g2000','g4000')
        
        log10_size_order=c('less_than_0','log0','log4','log6','log8','log10')
        
        fungi_size_order=c('flog3','flog4','flog5','flog6','flog7')
        
        df=df_nmds%>%
          left_join(meta)%>%
          left_join(df_richness)%>%
          mutate(richness_size=case_when(
            smp_richness>4000~'g4000',
            smp_richness>2000~'g2000',
            smp_richness>1000~'g1000',
            smp_richness>500~'g500',
            smp_richness>250~'g250',
            #smp_richness>300~'g300',
            TRUE~'ng250'
          )) 
        
        stress=df_nmds%>%
          filter(.data[[plot_group]] == pg) %>%
          distinct(stress)%>%
          pull(stress)

        df_plot <- df%>%
          #select(sample_name,any_of(grouping_columns),x_nmds_bray,y_nmds_bray,,smp_richness,richness_size) %>% 
          mutate(log10_value=log10(Bacterial_dPCR)) %>% 
          mutate(log10_size=case_when(
            log10_value>10~'log10',
            log10_value>8~'log8',
            log10_value>6~'log6',
            log10_value>4~'log4',
            log10_value>0~'log0',
            TRUE~'less_than_0'
          )) %>% 
          mutate(log10_fungal=log10(Fungal_dPCR)) %>% 
          mutate(fungi_size=case_when(
            log10_fungal>7~'flog7',
            log10_fungal>6~'flog6',
            log10_fungal>5~'flog5',
            log10_fungal>4~'flog4',
            log10_fungal>3~'flog3',
            TRUE~'less_than_0'
          )) %>% 
          pivot_longer(cols = c('richness_size','log10_size','fungi_size'),names_to ='method' ,values_to = 'size') %>% 
          # mutate(log10_Bacterial_dPCR_size=factor(log10_Bacterial_dPCR_size, levels = c('log0','log4','log6','log8','log10')))%>%
          mutate(!!sym(filter1_group):=factor(!!sym(filter1_group), levels = filter1_group_order))%>%
          mutate(!!sym(shape_group):=factor(!!sym(shape_group), levels = shape_group_order))%>%
          mutate(!!sym(color_group):=factor(!!sym(color_group), levels = color_group_order))%>%
          mutate(sample_time_old=sample_time) %>% 
          mutate(sample_time=paste(treatment,sample_time_old)) %>% 
          mutate(sample_time=factor(sample_time,levels=sample_time_order)) %>% 
          mutate(size=factor(size,levels=c(richness_size_order,log10_size_order,fungi_size_order))) %>% 
          rename(x=x_nmds_bray,y=y_nmds_bray ) 
        names(df_plot)
        names(df)
        ################################################################################
        ################################################################################
        
        
        
        
        ###############################################################################
        message('607 # strip backgrounds with outlines')
        ################################################################################
        unique_y_labels <- rev(unique(df_plot[[plot_group]]))
        
        
        outline_color_y='black'
        
        s=paste0('backgrounds_y <- list(element_rect(color=outline_color_y,fill = palette_color["',paste0(unique_y_labels,collapse='"]),element_rect(color=outline_color_y,fill = palette_color["'),'"]))')
        print(s)
        eval(parse(t=s))
        text_color=c("white", rep("black", length(unique_y_labels) - 1))
        
        
        if (use_custom_labels=='yes'){
          custom_y_labels=c("slope","1500TF","x3FC","slope","1500TF","x3FC",'24cycles',rep('Soil',3),rep('Zymo',3),'NTC')
          
          custom_y_labels
          unique_y_labels=custom_y_labels
          s=paste0('backgrounds_y <- list(element_rect(color=outline_color_y,fill = palette_color["',paste0(unique_y_labels,collapse='"]),element_rect(color=outline_color_y,fill = palette_color["'),'"]))')
          print(s)
          eval(parse(t=s))
        }
        
        y_strip=as.data.frame(unique_y_labels)%>%
          mutate(text_color=ifelse(unique_y_labels=='Soil','white','black'))%>%
          mutate(text_color='white')%>%
          mutate(face='bold')%>%
          mutate(text_size=strip_text_size)%>%
          ungroup()
        
        ################################################################################
        unique_x_labels =unique(df_plot[[plot_group]])
        
        
        outline_color_x='black'
        
        s=paste0('backgrounds_x <- list(element_rect(color=outline_color_x,fill = palette_color["',paste0(unique_x_labels,collapse='"]),element_rect(color=outline_color_x,fill = palette_color["'),'"]))')
        print(s)
        eval(parse(t=s))
        text_color=c("white", rep("black", length(unique_x_labels) - 1))
        
        
        if (use_custom_labels=='yes'){
          custom_x_labels=c("slope","1500TF","x3FC","slope","1500TF","x3FC",'24cycles',rep('Soil',3),rep('Zymo',3),'NTC')
          
          custom_y_labels
          unique_y_labels=custom_y_labels
          s=paste0('backgrounds_y <- list(element_rect(color=outline_color_y,fill = palette_color["',paste0(unique_y_labels,collapse='"]),element_rect(color=outline_color_y,fill = palette_color["'),'"]))')
          print(s)
          eval(parse(t=s))
        }
        
        x_strip=as.data.frame(unique_x_labels)%>%
          mutate(text_color=ifelse(unique_x_labels=='Soil','white','black'))%>%
          mutate(text_color='white')%>%
          mutate(face='bold')%>%
          mutate(text_size=strip_text_size)%>%
          ungroup()
         ################################################################################ 
        ################################################################################
        print('# plot facet_richness')
        plot_title=paste(p_title,pg,'sample_time_richness',sep='_')
        plot_title
        ################################################################################
        p=ggplot(df_plot %>% filter(method=='richness_size'), aes(x = x, y = y)) +
          geom_hline(yintercept = 0, linetype = "dashed") +
          geom_vline(xintercept = 0, linetype = "dashed") +
          geom_point(aes(fill = !!sym(color_group),size=size
                         #,shape = !!sym(shape_group)
                         #,size = !!sym(shape_group)
          )
          ,shape=21
          #,size=5
          )+  
          #scale_size(range = c(1, 12))+  
          geom_path(aes(group=filter1_group),size = .8,alpha=.5) +
          facet_grid2(formula(paste("~",shape_group)),
                      labeller = labeller(
                        .rows = function(value) palette_label[as.character(value)],
                        .cols = function(value) palette_label[as.character(value)]
                      )
                      # ,
                      # #strip.position = "right",
                      # strip = strip_themed(
                      #   
                      #   background_x = backgrounds_x, 
                      #   text_x = elem_list_text(
                      #     face = x_strip$face,
                      #     size = x_strip$text_size,
                      #     color = x_strip$text_color), 
                      #   
                      #   background_y = backgrounds_y,
                      #   text_y = elem_list_text(
                      #     face = y_strip$face,
                      #     size = y_strip$text_size,
                      #     color = y_strip$text_color)),
                      #  scale = 'free'
          ) +
          # guides(
          #   # size = "none",
          #   color = guide_legend(title='Ellipses',override.aes = list(linewidth=1.5)), 
          #   fill = guide_legend(title='',override.aes = list(shape=22,size=5),order=1,nrow=1), 
          #   shape = guide_legend(title='Point Shape',override.aes = list(size=5)), 
          #   size = guide_legend(title='Richness >',order=2,nrow=1), 
          # )+
          guides(
            color = "none",
            #fill = guide_legend(title='',override.aes = list(shape=22,size=5),order=1,nrow=1), 
            fill = "none", 
            shape = "none",
            size = guide_legend(title = "Richness >", order = 2, nrow = 1)
          )+
        
          labs(
            y=paste0("NMDS2; <span style='color:transparent'>_</span> k = ",k_value),
            x=paste0("NMDS1; <span style='color:transparent'>_</span> stress = ",round(stress,2)),
            title = plot_title,
            fill='',
            color='',
          )+
          theme(
            # Add border around the panel
            panel.border = element_rect(color = "gray30", fill = NA, size = 1),
            
            # Add border around the strip background
            strip.background = element_rect(color = "gray30", size = 1),
            legend.position = 'bottom',
            legend.box = "vertical"
            
          )
        p
        gPlot(p)
        plot_richness=gPlot(p)+theme(legend.position = 'bottom',legend.box = "vertical")
        plot_richness
        plot_list_richness[[pg]]=plot_richness
        # ggsave(paste0(output_plot,plot_title,'.png'),plot_sample_time,width=36,height=10)
        # ggsave(paste0(output_plot,'Figure_4_',plot_title,'_ILMAH_',current_date,'.png'),plot_sample_time,width=36,height=10)
        ################################################################################ 
        ################################################################################
        print('# plot facet_log10')
        plot_title=paste(p_title,pg,'size_log10',sep='_')
        plot_title
        ################################################################################
        p=ggplot(df_plot %>% filter(method=='log10_size'), aes(x = x, y = y)) +
          geom_hline(yintercept = 0, linetype = "dashed") +
          geom_vline(xintercept = 0, linetype = "dashed") +
          geom_point(aes(fill = !!sym(color_group),size=size
                         #,shape = !!sym(shape_group)
                         #,size = !!sym(shape_group)
          )
          ,shape=21
          )+  
          #scale_size(range = c(1, 12))+  
          geom_path(aes(group=filter1_group),size = .8,alpha=.5) +
          facet_grid2(formula(paste("~",shape_group)),
                      labeller = labeller(
                        .rows = function(value) palette_label[as.character(value)],
                        .cols = function(value) palette_label[as.character(value)]
                      )
                      # ,
                      # #strip.position = "right",
                      # strip = strip_themed(
                      #   
                      #   background_x = backgrounds_x, 
                      #   text_x = elem_list_text(
                      #     face = x_strip$face,
                      #     size = x_strip$text_size,
                      #     color = x_strip$text_color), 
                      #   
                      #   background_y = backgrounds_y,
                      #   text_y = elem_list_text(
                      #     face = y_strip$face,
                      #     size = y_strip$text_size,
                      #     color = y_strip$text_color)),
                      # #  scale = 'free'
          ) +
          # guides(
          #   # size = "none",
          #   color = guide_legend(title='',override.aes = list(linewidth=1.5)), 
          #   fill = guide_legend(title='',override.aes = list(shape=22,size=5),order=1,nrow=1), 
          #   shape = guide_legend(title='',override.aes = list(size=5)), 
          #   size = guide_legend(title='Bacterial dPCR >',order=2,nrow=1), 
          # )+
          guides(
            color = "none",
            fill = "none", 
            #fill = guide_legend(title='',override.aes = list(shape=22,size=5),order=1,nrow=1), 
            shape = "none",
            size = guide_legend(title='Bacterial dPCR >',order=2,nrow=1), 
          )+
        
          labs(
            y=paste0("NMDS2; <span style='color:transparent'>_</span> k = ",k_value),
            x=paste0("NMDS1; <span style='color:transparent'>_</span> stress = ",round(stress,2)),
            title = plot_title,
            fill='',
            color='',
          )+
          theme(
            # Add border around the panel
            panel.border = element_rect(color = "gray30", fill = NA, size = 1),
            
            # Add border around the strip background
            strip.background = element_rect(color = "gray30", size = 1),
            legend.position = 'bottom'
            
          )
        p
        gPlot(p)
        plot_log10=gPlot(p)+theme(legend.position = 'bottom')
        plot_log10
        
        plot_list_log10[[pg]]=plot_log10
        # ggsave(paste0(output_plot,plot_title,'.png'),plot_sample_time,width=36,height=10)
        #ggsave(paste0(output_plot,'Figure_4_',plot_title,'_ILMAH_',current_date,'.png'),plot_sample_time,width=36,height=10)
        ################################################################################ 
        ################################################################################
        message('# 1147 plot facet_fungi')
        plot_title=paste(p_title,pg,'sample_time_fungi',sep='_')
        plot_title
        ################################################################################
        p=ggplot(df_plot %>% filter(method=='fungi_size'), aes(x = x, y = y)) +
          geom_hline(yintercept = 0, linetype = "dashed") +
          geom_vline(xintercept = 0, linetype = "dashed") +
          geom_point(aes(fill = !!sym(color_group),size=size
                         #,shape = !!sym(shape_group)
                         #,size = !!sym(shape_group)
          )
          ,shape=21
          #,size=5
          )+  
          #scale_size(range = c(1, 12))+  
          geom_path(aes(group=filter1_group),size = .8,alpha=.5) +
          facet_grid2(formula(paste("~",shape_group)),
                      labeller = labeller(
                        .rows = function(value) palette_label[as.character(value)],
                        .cols = function(value) palette_label[as.character(value)]
                      )
                      # ,
                      # #strip.position = "right",
                      # strip = strip_themed(
                      #   
                      #   background_x = backgrounds_x, 
                      #   text_x = elem_list_text(
                      #     face = x_strip$face,
                      #     size = x_strip$text_size,
                      #     color = x_strip$text_color), 
                      #   
                      #   background_y = backgrounds_y,
                      #   text_y = elem_list_text(
                      #     face = y_strip$face,
                      #     size = y_strip$text_size,
                      #     color = y_strip$text_color)),
                      #  scale = 'free'
          ) +
          # guides(
          #   # size = "none",
          #   color = guide_legend(title='Ellipses',override.aes = list(linewidth=1.5)), 
          #   fill = guide_legend(title='',override.aes = list(shape=22,size=5),order=1,nrow=1), 
          #   shape = guide_legend(title='Point Shape',override.aes = list(size=5)), 
          #   size = guide_legend(title='Richness >',order=2,nrow=1), 
          # )+
          guides(
            color = "none",
            #fill = guide_legend(title='',override.aes = list(shape=22,size=5),order=1,nrow=1), 
            fill = "none", 
            shape = "none",
            size = guide_legend(title = "Fungal dPCR >", order = 2, nrow = 1)
          )+
          
          labs(
            y=paste0("NMDS2; <span style='color:transparent'>_</span> k = ",k_value),
            x=paste0("NMDS1; <span style='color:transparent'>_</span> stress = ",round(stress,2)),
            title = plot_title,
            fill='',
            color='',
          )+
          theme(
            # Add border around the panel
            panel.border = element_rect(color = "gray30", fill = NA, size = 1),
            
            # Add border around the strip background
            strip.background = element_rect(color = "gray30", size = 1),
            legend.position = 'bottom',
            legend.box = "vertical"
            
          )
        p
        gPlot(p)
        plot_fungi=gPlot(p)+theme(legend.position = 'bottom',legend.box = "vertical")
        plot_fungi
        plot_list_fungi[[pg]]=plot_fungi
        # ggsave(paste0(output_plot,plot_title,'.png'),plot_sample_time,width=36,height=10)
        # ggsave(paste0(output_plot,'Figure_4_',plot_title,'_ILMAH_',current_date,'.png'),plot_sample_time,width=36,height=10)
        ################################################################################ 
        message('# 1225 plot normal plot')
        plot_title=paste(p_title,pg,sep='_')
        plot_title
        ###############################################################################

        
        df_plot=df_plot %>% 
          select(x,y,any_of(c(grouping_columns,filter1_group
                              #,'new_group'
                              ))) %>% 
          distinct()
        
        p=ggplot(df_plot, aes(x = x, y = y)) +
          geom_hline(yintercept = 0, linetype = "dashed") +
          geom_vline(xintercept = 0, linetype = "dashed") +
          geom_point(aes(fill = !!sym(color_group),color = !!sym(shape_group)
                         #,shape = !!sym(shape_group),size = !!sym(shape_group)
          )
          ,size=5,shape=21,stroke=2
          
          )+  
          
          # geom_point(aes(shape = !!sym(shape_group)
          #                #,shape = !!sym(shape_group),size = !!sym(shape_group)
          # )
          # ,size=3.5,color=palette_gold[3]
          
         #)+  
          # facet_wrap2(formula(paste("~", plot_group)),strip.position = "right"
          # ,strip = strip_themed(
          #   background_x = backgrounds_x, 
          #   text_x = elem_list_text(
          #     face = x_strip$face,
          #     size = x_strip$text_size,
          #     color = x_strip$text_color), 
          #   background_y = backgrounds_y,
          #   text_y = elem_list_text(
          #     face = y_strip$face,
          #     size = y_strip$text_size,
          #     color = y_strip$text_color)),
          # scale = 'free'
          # ) +
          labs(
            y=paste0("NMDS2; <span style='color:transparent'>_</span> k = ",k_value),
            x=paste0("NMDS1; <span style='color:transparent'>_</span> stress = ",round(stress,2)),
            #caption=tests_text,
            title=plot_title#,
            #caption = 'no ellipse for exercise module or medical bay'
          )+
          guides(
            size = "none",
            color = guide_legend(title='Ellipses',override.aes = list(linewidth=1.5)), 
            fill = guide_legend(title='Point Color',override.aes = list(shape=22,size=5)), 
            # shape = guide_legend(title='Point Shape',override.aes = list(size=5)), 
          )+
          ggtitle(plot_title)
        p
        
        if (filter1_group %in% colnames(df) && length(unique(df[[filter1_group]])) > 1) {
          p <- p + stat_ellipse(aes(group = !!sym(filter1_group), color = !!sym(filter1_group)), linewidth = 5, level = 0.95,alpha=.2)
        }
        # if (color_group %in% colnames(df) && length(unique(df[[color_group]])) > 1) {
        #   p <- p + stat_ellipse(aes(group = !!sym(color_group), color = !!sym(color_group)), linewidth = 2, level = 0.95,alpah=.1)
        # }
        if (shape_group %in% colnames(df) && length(unique(df[[shape_group]])) > 1) {
          p <- p + stat_ellipse(aes(group = !!sym(shape_group), color = !!sym(shape_group)), linewidth = 1.2, level = 0.95)
        }
        
        p <- p + stat_ellipse(aes(group = filter1_group, color = filter1_group), linewidth = 5, level = 0.95,alpha=.3)
        p
        ###############
        
        length_adj=2
        p=p+
          geom_segment(
            data = envfit_scores %>% filter(p_adj<.05),
            aes(x = 0, y = 0, xend = x_scaled*length_adj, yend = y_scaled*length_adj),
            arrow = arrow(length = unit(0.3, "cm")),
            color = "red2", linewidth = 1
          ) +
          geom_text(
            data = envfit_scores %>% filter(p_adj<.05),
            aes(x = x_scaled * 1.1*length_adj, y = y_scaled * 1.1*length_adj, label = label,angle=angle_adj),
            color = "red3", size = 4, fontface = "bold",vjust=-.6
          ) +
          coord_equal(xlim = c(-2.5, 2.5), ylim = c(-2.5, 2.5))
        
        p
        ###############
        
        p
        p=gPlot(p)
        plot_list[[pg]] <- gPlot(p)
        
        ################################################################################ 
      message('# 1316 legend plot')
        plot_title=paste(p_title,pg,sep='_')
        plot_title
        ###############################################################################
        library(cowplot)
        
        p=p+
          guides(
            size = "none",
            color = guide_legend(title='Location',
                                 #override.aes = list(linewidth=1.5),
                                 ncol = 1,reverse = TRUE), 
            fill = guide_legend(title='Sample Time',override.aes = list(shape=22,size=5), ncol = 1,reverse = TRUE), 
            #  shape = guide_legend(title='Point Shape',override.aes = list(size=5), ncol = 1), 
          )+
          theme(
            legend.position = "right",
            legend.box = "horizontal"
          )
        p
        
        legend_grob <- get_legend(p)
        # legend_plot <- ggdraw(legend)
        # legend_plot
        legend_plot <- ggplot() +
          theme_void() +
          annotation_custom(legend_grob) +
          coord_cartesian(clip = "off")
        
      }
      
      
      # ############################################################################
     message('# 1347 save plots')
      # ############################################################################
      
      # Create a list of combined plots (each combined plot is one object)
      combined_plot_list <- Map(function(top,middle,bottom) {
        wrap_elements(top) / wrap_elements(middle)/ wrap_elements(bottom) +
          plot_layout(heights = c(5,2.5,2.5))
      }, plot_list, plot_list_disp, plot_list_anova)
      
      combined_plot_list
      
      
      combined_test_list <- Map(function(top,bottom) {
        wrap_elements(top) / wrap_elements(bottom) +
          plot_layout(heights = c(2.5,2.5))
      },plot_list_disp, plot_list_anova)
      
      combined_test_list
      
      combined_facet_list <- Map(function(top,bottom) {
        wrap_elements(top) / wrap_elements(bottom) +
          plot_layout(heights = c(1,1))
      },plot_list_richness, plot_list_log10)
      
      combined_facet_list
      
      plot_width=12*length(combined_plot_list)/max(1,floor(length(combined_plot_list)/2))
      plot_height=12*max(1,floor(length(combined_plot_list)/2))
      
      patch_combined_plots <- wrap_plots(combined_plot_list)
      patch_combined_plots
      
      patch_test_plots <- wrap_plots(combined_test_list)
      print(patch_test_plots)
      
      patch_facet_plots <- wrap_plots(combined_facet_list)
      patch_facet_plots
      
      
      patch_plots <- wrap_plots(plot_list)
      print(patch_plots)
      
      #ggsave(paste0(output_plot,'Figure_',figure_number,'_',p_title,'_NMDS_',current_date,'.png'),patch_plots,width=plot_width,height=plot_height)
      
     # ggsave(paste0(output_plot,'Figure_',figure_number,'_',p_title,'_combined_',current_date,'.png'),patch_combined_plots,width=plot_width+4,height=plot_height*2+4)
     # ggsave(paste0(output_plot,'Figure_',figure_number,'_',p_title,'_tests_',current_date,'.png'),patch_test_plots,width=plot_width+4,height=plot_height+2)
     # ggsave(paste0(output_plot,'Figure_',figure_number,'_',p_title,'_facets_',current_date,'.png'),patch_facet_plots,width=plot_width+8,height=plot_height)
      
      #write.csv(df_plot,paste0(output_plot,'Figure_',figure_number,'_',plot_title,'_PPR_',current_date,'.csv'),row.names=FALSE)
      #write.csv(df_tests,paste0(output_plot,'Figure_',figure_number,'_',plot_title,'_TESTS_PPR_',current_date,'.csv'),row.names=FALSE)
   
      ################################################################################
      qPrint('# plots Assemble')
      message(' #1400 plots assemble')
      ################################################################################
      sc=3
      
     # st_plot <- readRDS(paste0(output_plot, 'Figure_4_Genus_abundance_s0_st_plot_.rds'))
    #  mn_plot <- readRDS(paste0(output_plot, 'Figure_4_Genus_abundance_s0_mn_plot_.rds'))
      st_plot1 <- readRDS(paste0(output_plot,'Figure_',figure_number,'_',taxa_levs,'_abundance',custom_name,'_s0_st_plot.rds'))
      #mn_plot1 <- readRDS(paste0(output_plot,'Figure_',figure_number,'_',taxa_levs,'_abundance_s0_mn_plot_.rds'))
      
      x_min=log10(2);x_alt=1;
      #filter2_group = 'experiment';
      y_axis_group = 'sample_time';
      x_facet_group = 'location';y_facet_group = 'treatment'
      ################################################################################
      ################################################################################
      permDispAnova1=pd
      permDispAnova2=pa
      nmds=wrap_plots(plot_list)
      nmds=nmds+theme(legend.position='none')
      richness=wrap_plots(plot_list_richness)
      log10=wrap_plots(plot_list_log10)
      fungi=wrap_plots(plot_list_fungi)
      ################################################################################
      library(patchwork)
      library(ggplot2)
      
      theme_custom=theme(
        strip.text = element_text(size = rel(1.4),face='bold'),
        axis.text = element_markdown(size = rel(1.2),face='bold',color='black'),
        axis.title.x = element_markdown(size = rel(1.2)),  
        axis.title.y = element_markdown(size = rel(1.2)),  
      )
      

 
      # mn_plot=mn_plot1+theme_custom+
      #   theme(
      #     legend.position='right',
      #     axis.title.y = element_markdown(size = rel(1.3))
      #   )#+
       # labs(caption = 'remove legend, or bottom (1 or 2?) or right?')
      
      st_plot=st_plot1+theme_custom+
        scale_x_log10(labels=log10_labels_percent,  expand = c(0, 0),breaks=c(1,10,100)) +
        coord_cartesian(xlim = c(.9, 200)) +
        theme(legend.position='bottom',
              axis.title.y = element_markdown(size = rel(1.3))
        )
      
      st_plot
 
 rich_plot= richness+theme_custom
 log_plot=log10+theme_custom
 fungi_plot=fungi+theme_custom
 log_plot
 nmds_plot=nmds+theme_custom
 

      
      
      middle_row   <- rich_plot / log_plot / fungi_plot
      bottom_row   <- st_plot
      
      
      right_element1 <- plot_spacer()/ permDispAnova1 / permDispAnova2 / plot_spacer()/ legend_plot / plot_spacer()
      right_element<-right_element1+plot_layout(heights = c(1,2,2,.5,2,1))  # Adjust spacer height as needed
      
      top <-  nmds_plot | right_element | plot_spacer()
      
      top_row1 <- top + plot_layout(widths = c(4,1.5,.1))  # now apply layout
      top_row1
      
      top_row=top_row1
      
      final_plot <- free(bottom_row) / top_row / middle_row +
        plot_layout(heights = c(1.5, 3, 3)) +
        plot_annotation(
        #tag_levels = "A") 
        tag_levels = list(c('A', 'B', 'C','','','D','E','F'))
        )
      
      plot_width=18;plot_height=30
      ################################################################################
      ggsave(paste0(output_plot,'Figure_',figure_number,'_',taxa_levs,'_',current_date,'_fungi.png'),final_plot,width=plot_width,height=plot_height,dpi=dpi)
      write.csv(df_tests,paste0(output_plot,'Figure_',figure_number,'_Table_',taxa_levs,'_',current_date,'_fungi.csv'))
      ggsave(paste0(output_plot,'Figure_',figure_number,'_',taxa_levs,'_',current_date,'_fungi.pdf'),final_plot,width=plot_width,height=plot_height,dpi=dpi)
      
      
       }# plot group  r/ASV level
  } # r loop ASV levels # run group
  
} # end asv levels # plot set order
#}# end Run_Group/loop group 

#plot_list_disp   df_tests      print(plot_anova)
################################################################################
################################################################################

################################################################################
################################################################################




################################################################################

