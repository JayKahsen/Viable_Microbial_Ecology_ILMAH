#################################### SETUP #####################################

source(paste0(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path)), '/_globalStuff.R'))

#================================ Script Identity ==============================#

script_title <- 'alpha_diversity'
figure_number <- "6"

#============================== Metric Definitions ==============================#

metric_order=c('unique_features','chimeras','percent_Muri','percent_Lachno',
               'percent_Propi','percent_Archaea','percent_good','ideal_score',
               'richness', 'evenness', 'shannon','n')

selected_metric=c('richness', 'evenness', 'shannon','n')
selected_kingdom='Eukaryota'

#============================== Run Configuration ==============================#

make_new_data_files <- 'yes'

testing = starting_r = ending_r <- 1

################################## END SETUP ###################################

#################################### INPUTS ####################################

#============================= Dataset Selection ==============================#

matrix_names <- matrix_names %>%
  filter(taxa_levs == "Species")

#============================== Parameter Sets =================================#

parameter_sets <- list(
  set1 = list(
    filter1_group='sample_time',
    x_axis_group='treatment',
    x_facet_group='location',
    plot_group='experiment'
  ))

################################## END INPUTS ###################################

################################## MAIN LOOP ###################################

message(' 102 # Main Loop: Process Datasets')

r=1
if(!exists('ending_r')){ending_r=nrow(matrix_names);message('\tsetting ending r to nrows matrix names')}
if(!exists('starting_r')){starting_r=1;message('\tsetting starting r to 1')}
if(exists('testing')){ r=starting_r=ending_r=testing;message('\trunning r= ',testing)}

for (r in starting_r:ending_r) {
  
  #=========================== Resolve Dataset Vars ============================#
  
  taxa_levs <- matrix_names[r, 'taxa_levs']
  data_set <- matrix_names[r, 'data_sets']
  
  #=========================== Resolve Parameter Vars ===========================#
  
  list2env(parameter_sets[[paste0('set', match(data_set, data_set_order))]], envir = .GlobalEnv)
  
  groups <- c('filter1_group', 'x_axis_group', 'x_facet_group','plot_group')
  for (var in groups) {
    group_value <- get(var)
    assign(paste0(var, "_order"), get(paste0(group_value, "_order")))
  }
  
  grouping_columns=c(x_axis_group,x_facet_group,plot_group)
  test_across = c(x_facet_group,plot_group)
  group_within=grouping_columns
  
  #============================= Build Output Names =============================#
  
  run_suffix=''
  if(exists('Run_Group')){run_suffix=paste0('_',lp)}
  
  filter1_names=(paste(filter1_group_order,collapse='_'))
  x_axis_names=(paste(x_axis_group_order,collapse='_'))
  x_facet_names=(paste(x_facet_group_order,collapse='_'))
  
  unique_names_order=unique(c(filter1_group_order,x_axis_group_order,x_facet_group_order))
  unique_names=paste(unique_names_order,collapse='_')
  
  p_title <- paste0(taxa_levs, '_', script_title,custom_name,'_',data_set,run_suffix)
  qPrint(p_title)
  
  #=========================== Load + Filter Matrix ============================#
  
  if (make_new_data_files=='yes'){
    
    message (' 124 # Load and Filter Data')
    
    matrix_df1=read.csv(matrix_names[r,'file_path'],check.names=FALSE,row.names=1)%>%
      t()%>%as.data.frame()%>%
      xPlode_sample_name()%>%
      filter(.data[[filter1_group]] %in% filter1_group_order)%>%
      filter(.data[[plot_group]] %in% plot_group_order)%>%
      filter(.data[[x_axis_group]] %in% x_axis_group_order)%>%
      filter(.data[[x_facet_group]] %in% x_facet_group_order)
    
    matrix_df2=matrix_df1%>%
      imPlode_sample_name()%>%
      mutate_all(as.numeric)%>%
      select(which(colSums(.) > 0))
    
    feature_names=names(matrix_df2)
    
    df_kingdom=matrix_df2 %>% 
      xPlode_sample_name() %>% 
      pivot_longer(cols=all_of(feature_names),values_to = 'counts',names_to = 'taxa') %>% 
      mutate(kingdom = sub("^k[_-]*([^;]+).*", "\\1", taxa)) %>% 
      filter(kingdom==selected_kingdom) %>% 
      select(sample_name, taxa, counts) %>%
      pivot_wider(
        names_from  = taxa,
        values_from = counts,
        values_fill = 0
      ) %>% 
      imPlode_sample_name() %>% 
      select(which(colSums(.) > 0))
    
    feature_names=names(df_kingdom)
    matrix_df=df_kingdom
    
    # numeric matrix with only nonzero features
    matrix_df=matrix_df1%>%
      imPlode_sample_name()%>%
      mutate_all(as.numeric)%>%
      select(which(colSums(.) > 0))
    
    feature_names=names(matrix_df)
    
    #====================== Build Long Format for Taxa % =======================#
    
    message('# 134 get percent Archaea and other taxa of interest')
    
    df2=matrix_df%>%
      xPlode_sample_name()%>%
      pivot_longer(col=all_of(feature_names),names_to='feature',values_to='counts')%>%
      group_by(feature,across(any_of(test_across)))%>%
      mutate(feature_grouped_counts=sum(counts))%>%
      filter(feature_grouped_counts>0)%>%
      mutate(taxa=feature)%>%
      group_by(sample_name) %>%
      mutate(sample_counts=sum(counts))%>%
      ungroup()
    
    # unique-feature count per sample within grouping (kept for optional QC usage)
    num_unique_features_df=df2%>%
      select(sample_name,feature,counts,any_of(group_within))%>%
      filter(counts>0)%>%
      group_by(across(all_of(group_within)), feature) %>%
      filter(n_distinct(sample_name) == 1) %>%
      ungroup()%>%
      group_by(across(all_of(group_within)), sample_name) %>%
      summarise(smp_unique_features = n(), .groups = "drop")%>%
      select(sample_name,smp_unique_features)%>%
      distinct()
    
    if(matrix_names[r,"taxa_levs"]=='ASV'){
      df2=df2%>%
        rename(ASV=taxa)%>%
        left_join(ASV_taxa%>%select(ASV,taxa,Family))%>%
        ungroup()
    }
    
    Archaea_df <- extract_taxa_percentage(df2, name="Archaea", target="archaea")
    Propi_df <- extract_taxa_percentage(df2, name="Propi", target="g__Cutibacterium")
    Lachno_df <- extract_taxa_percentage(df2, "Lachno", "f__Lachnospiraceae")
    Muri_df <- extract_taxa_percentage(df2, "Muri", "f__Muribaculaceae")
    
    #=========================== Compute Alpha Metrics ===========================#
    
    print('218 # for Zymo Testing Ideal Score')
    message ('210 # Generate alpha diversity metrics')
    
    metrics_df <- matrix_df %>%
      as.data.frame() %>%
      xPlode_sample_name()%>%
      rowwise()%>%
      mutate(
        mn = mean(c_across(any_of(feature_names))),
        sd=sd(c_across(any_of(feature_names))),
        smp_n=sum(c_across(any_of(feature_names))),
        smp_shannon=qShannon(c_across(any_of(feature_names))),
        smp_evenness=qEvenness(c_across(any_of(feature_names))),
        smp_richness = qRichness(c_across(any_of(feature_names)))
      )%>%
      select(-any_of(feature_names))%>%
      left_join(Archaea_df)%>%
      left_join(Propi_df)%>%
      left_join(Lachno_df)%>%
      left_join(Muri_df)%>%
      group_by(across(any_of(grouping_columns))) %>%
      mutate(across(starts_with("smp_"), ~mean(., na.rm = TRUE), .names = "{sub('smp_', 'mean_', .col)}"))%>%
      rename_with(~gsub("smp_", "", .), starts_with("ratio_smp_"))%>%
      ungroup()%>%
      select(where(~!all(is.na(.))))
    
    write.csv(metrics_df,paste0(output_data,p_title,'_metrics_df.csv'),row.names = FALSE)
  }
  
  #============================== Load Saved Metrics ============================#
  
  if (make_new_data_files!='yes'){
    metrics_df=read.csv(paste0(output_data,p_title,'_metrics_df.csv'),check.names = FALSE)
  }
  
  #============================ Long Format + Means =============================#
  
  result_df=data_df=metrics_df%>%
    pivot_longer(cols = starts_with("smp_"), names_to = "metric")%>%
    group_by(across(any_of(grouping_columns)),metric)%>%
    mutate(mean_value=mean(value, na.rm = TRUE))%>%
    ungroup()
  
  #============================== Pairwise Test (2 Groups) ======================#
  
  print('267 # T-test if length(x_axis_group)==2')
  
  unique_values <- unique(data_df[[x_axis_group]])
  
  if (length(unique(data_df[[x_axis_group]])) == 2) {
    
    t_test_results <- data_df %>%
      filter(!is.nan(value)) %>%
      group_by(across(any_of(test_across)), metric) %>%
      summarise(
        t_test_summary = {
          unique_subgroups <- unique(.data[[x_axis_group]])
          if (length(unique_subgroups) != 2) {
            list(data.frame(p.value = NA, statistic = NA))
          } else {
            subgroup_counts <- map(unique_subgroups, ~ n_distinct(.data$value[.data[[x_axis_group]] == .x]))
            if (any(unlist(subgroup_counts) == 1)) {
              list(data.frame(p.value = NA, statistic = NA))
            } else {
              list(broom::tidy(wilcox.test(value ~ .data[[x_axis_group]])))
            }
          }
        },
        .groups = 'drop'
      ) %>%
      unnest(t_test_summary)
    
    t_test_df <- t_test_results %>%
      select(any_of(test_across), metric, p.value)
    
    join_by <- setNames(c(test_across, "metric"), c(test_across, "metric"))
    
    result_df <- data_df %>%
      left_join(t_test_df, by = join_by) %>%
      rename(p_value = p.value) %>%
      mutate(metric = factor(metric, levels = rev(paste0("smp_", metric_order))))
  }
  
  #============================== Plot Styling ================================#
  
  message('320 # looping  plots by plot group')
  
  geom_text_size=3
  
  theme_common<-theme_global(base_size = 11)+
    theme(
      plot.tag = element_text(size = 36, face = "bold"),
      legend.position = "bottom",
      axis.title = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_markdown(size=rel(1.2),face='bold'),
      axis.text.x = element_markdown(angle = 90, hjust = 1, vjust = 0.5,face='bold',size= rel(1.0))
    )
  
  gPlot <- function(p) {
    p=p+
      scale_color_manual(values = palette_color,labels=palette_label)+
      scale_fill_manual(values = palette_color,labels=palette_label)+
      theme_common+
      guides(
        color = guide_legend(order = 1),
        fill = guide_legend(order=2,nrow=1)
      )+
      labs(title='',color='',fill='',x = '',y = '')
  }
  
  #============================ Plot Loop Per Category =========================#
  
  message('429 # begin plotting loop')
  
  plot_list <- list()
  list_category=unique(result_df[[plot_group]])
  
  for (t in list_category) {
    
    qPrint(unique(result_df[[plot_group]]))
    qPrint(t)
    
    df=result_df%>%
      filter(.data[[plot_group]]==t) %>%
      mutate(metric = factor(metric, levels = rev(paste0("smp_", metric_order))))
    
    print('362 # Changing strip labels')
    print('483 # Plotting')
    
    # sample-size label data (built from smp_n)
    summary_df <- df %>%
      select(sample_name,any_of(grouping_columns),metric,value) %>%
      filter(metric=='smp_n')%>%
      distinct() %>%
      group_by(across(any_of(grouping_columns))) %>%
      mutate(max_reads=max(value))%>%
      mutate(y_label=max_reads/2)%>%
      mutate(count = n())%>%
      mutate(metric='n')%>%
      select(-c(sample_name,value)) %>%
      distinct() %>%
      filter(metric %in% selected_metric) %>% 
      mutate(metric = factor(metric, levels = rev(metric_order)))%>%
      mutate(!!x_axis_group := factor(.data[[x_axis_group]], levels = x_axis_group_order))%>%
      mutate(!!x_facet_group := factor(.data[[x_facet_group]], levels = x_facet_group_order))%>%
      mutate(!!plot_group := factor(.data[[plot_group]], levels = plot_group_order))
    
    # plotting data for selected metrics
    plot_df=df%>%
      mutate(metric = gsub("smp_", "", metric))%>%
      filter(metric %in% selected_metric) %>% 
      mutate(metric = factor(metric, levels = rev(metric_order)))%>%
      mutate(mean_value_label=signif(mean_value,3))%>%
      mutate(mean_value_label=if_else(mean_value_label>1000,round(mean_value,0),mean_value_label))%>%
      mutate(!!x_axis_group := factor(.data[[x_axis_group]], levels = x_axis_group_order))%>%
      mutate(!!x_facet_group := factor(.data[[x_facet_group]], levels = x_facet_group_order))%>%
      mutate(!!filter1_group := factor(.data[[filter1_group]], levels = filter1_group_order))%>%
      mutate(!!plot_group := factor(.data[[plot_group]], levels = plot_group_order))%>%
      mutate(sample_time_old=sample_time) %>% 
      mutate(sample_time=paste(treatment,sample_time_old)) %>% 
      mutate(sample_time=factor(sample_time,levels=rev(sample_time_order))) %>% 
      ungroup()
    
    # placeholder for p-value adjustment (computed but not yet applied)
    bh_adj=plot_df %>% 
      filter(metric!='n') %>% 
      select(any_of(grouping_columns),metric,p_value)
    
    #============================ P-value Label Helper ==========================#
    
    add_pvalue_labels <- function(p, p_value_size = 3, selected_metric = selected_metric) {
      
      plot_df2 <- df %>%
        mutate(metric = gsub("smp_", "", metric)) %>%
        filter(metric %in% selected_metric) %>%
        mutate(metric = factor(metric, levels = rev(metric_order))) %>%
        mutate(p_label = paste0("p = ", format(p_value, scientific = TRUE, digits = 3))) %>%
        mutate(significance = ifelse(p_value < .05, "sig", "ns")) %>%
        mutate(p_label = ifelse(metric == "n", "", p_label)) %>%
        mutate(p_label_colored = paste0("<span style='color:", palette_color[significance], "'>", p_label, "</span>")) %>%
        mutate(mean_value_label = signif(mean_value, 3)) %>%
        mutate(mean_value_label = if_else(mean_value_label > 1000, round(mean_value, 0), mean_value_label)) %>%
        group_by(across(any_of(plot_group)), metric) %>%
        mutate(y_p_label = max(value) / 2) %>%
        mutate(!!x_axis_group := factor(.data[[x_axis_group]], levels = x_axis_group_order)) %>%
        mutate(!!x_facet_group := factor(.data[[x_facet_group]], levels = x_facet_group_order)) %>%
        mutate(!!filter1_group := factor(.data[[filter1_group]], levels = filter1_group_order)) %>%
        mutate(!!plot_group := factor(.data[[plot_group]], levels = plot_group_order)) %>%
        ungroup() %>%
        filter(metric != "n")
      
      p +
        geom_richtext(
          data = plot_df2 %>% filter(significance == "sig"),
          aes(x = 1.5, y = y_p_label, label = p_label_colored),
          color = "red",
          inherit.aes = FALSE,
          fill = scales::alpha("gray95", 0.1),
          show.legend = FALSE,
          hjust = 0.5,
          vjust = 1,
          size = p_value_size,
          fontface = "bold"
        ) +
        geom_richtext(
          data = plot_df2 %>% filter(significance == "ns" | is.na(significance)),
          aes(x = 1.5, y = y_p_label, label = p_label),
          color = "gray50",
          inherit.aes = FALSE,
          fill = scales::alpha("gray90", 0.05),
          show.legend = FALSE,
          hjust = 0.5,
          vjust = 1,
          size = p_value_size,
          fontface = "bold"
        )
    }
    
    unique(plot_df$metric)
    
    x_label=(1+length(x_axis_group_order))/2
    
    plot_title=paste(t,'\n',p_title)
    plot_df_backup=plot_df
    
    # convert scientific notation labels for read counts panel
    plot_df = plot_df_backup %>%
      mutate(mean_value_label = ifelse(
        metric == "n",
        gsub("e\\+?(\\d+)", " *x* 10^\\1", formatC(mean_value_label, format = "e", digits = 1)),
        as.character(mean_value_label)
      ))
    
    unique(plot_df$mean_value_label)
    
    pad=0
    
    #=============================== Panel 1: n ================================#
    
    p1= ggplot(plot_df %>% filter(metric %in% c('n')),aes(x = get(x_axis_group), y = value, color = get(x_axis_group))) +
      geom_col(aes(fill = get(filter1_group)), position = position_dodge(width = 0.8), width = 0.8)+
      geom_text(aes(label = paste0('  ',mean_value_label)),y=-Inf,vjust=-1,hjust=.5,color='black', show.legend=FALSE,size=geom_text_size,angle=0,parse=TRUE)+
      facet_grid2(metric~ get(x_facet_group), labeller = labeller(.cols = palette_label, .rows = palette_label), scale = "free") +
      scale_y_continuous(limits=c(0,NA))+
      scale_x_discrete(labels = function(x) {
        color <- palette_color[x]
        label <- palette_label[x]
        paste0("<span style='color:", color, "'>", label, "</span>")
      }) +
      labs(title = plot_title, x = '', y = '')
    
    p1=gPlot(p1)+
      theme(plot.margin=margin(b=pad),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            legend.position='none')+
      scale_y_log10(limits = c(NA, NA), labels = log_labels_bold)
    
    #============================ Panel 2: shannon =============================#
    
    p2= ggplot(plot_df%>% filter(metric %in% c('shannon')),aes(x = get(x_axis_group), y = value, color = get(x_axis_group))) +
      geom_col(aes(fill = get(filter1_group)), position = position_dodge(width = 0.8), width = 0.8)+
      geom_text(aes(label = paste0('  ',mean_value_label)),y=0,vjust=.5,hjust=0,color='black', show.legend=FALSE,size=geom_text_size,angle=90)+
      geom_text(data=summary_df%>% filter(metric %in% c('shannon')),aes(y=y_label,label = paste('n =',count)), vjust = -4,hjust=.5,size=geom_text_size,fontface='bold',color='black') +
      facet_grid2(metric~ get(x_facet_group), labeller = labeller(.cols = palette_label, .rows = palette_label), scale = "free") +
      scale_y_continuous(limits=c(0,NA))+
      scale_x_discrete(labels = function(x) {
        color <- palette_color[x]
        label <- palette_label[x]
        paste0("<span style='color:", color, "'>", label, "</span>")
      }) +
      labs(title = plot_title, x = '', y = '')
    
    p2=gPlot(p2)+
      theme(plot.margin=margin(t=pad,b=pad),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            strip.text.x = element_blank(),
            legend.position = 'none')
    
    p2 <- add_pvalue_labels(p2,selected_metric = selected_metric[3])
    
    #=========================== Panel 3: evenness =============================#
    
    p3= ggplot(plot_df%>% filter(metric %in% c('evenness')),aes(x = get(x_axis_group), y = value, color = get(x_axis_group))) +
      geom_col(aes(fill = get(filter1_group)), position = position_dodge(width = 0.8), width = 0.8)+
      geom_text(aes(label = paste0('  ',mean_value_label)),y=0,vjust=.5,hjust=0,color='black', show.legend=FALSE,size=geom_text_size,angle=90)+
      geom_text(data=summary_df%>% filter(metric %in% c('evenness')),aes(y=y_label,label = paste('n =',count)), vjust = -4,hjust=.5,size=geom_text_size,fontface='bold',color='black') +
      facet_grid2(metric~ get(x_facet_group), labeller = labeller(.cols = palette_label, .rows = palette_label), scale = "free") +
      scale_y_continuous(limits=c(0,NA))+
      scale_x_discrete(labels = function(x) {
        color <- palette_color[x]
        label <- palette_label[x]
        paste0("<span style='color:", color, "'>", label, "</span>")
      }) +
      labs(title = plot_title, x = '', y = '')
    
    p3=gPlot(p3)+
      theme(plot.margin=margin(t=pad,b=pad),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            strip.text.x = element_blank(),
            legend.position = 'none')
    
    p3 <- add_pvalue_labels(p3,selected_metric = selected_metric[2])
    
    #============================ Panel 4: richness ============================#
    
    p4= ggplot(plot_df %>% filter(metric %in% c('richness')),aes(x = get(x_axis_group), y = value, color = get(x_axis_group))) +
      geom_col(aes(fill = get(filter1_group)), position = position_dodge(width = 0.8), width = 0.8)+
      geom_text(aes(label = paste0('  ',mean_value_label)),y=0,vjust=.5,hjust=0,color='black', show.legend=FALSE,size=geom_text_size,angle=90)+
      geom_text(data=summary_df%>% filter(metric %in% c('richness')),aes(y=y_label,label = paste('n =',count)), vjust = -4,hjust=.5,size=geom_text_size,fontface='bold',color='black') +
      facet_grid2(metric~ get(x_facet_group), labeller = labeller(.cols = palette_label, .rows = palette_label), scale = "free") +
      scale_y_continuous(limits=c(0,NA))+
      scale_x_discrete(labels = function(x) {
        color <- palette_color[x]
        label <- palette_label[x]
        paste0("<span style='color:", color, "'>", label, "</span>")
      }) +
      labs(title = plot_title, x = '', y = '')
    
    p4=gPlot(p4)+
      guides(color = guide_legend(
        order=1,
        override.aes = list(shape = 22,size  = 5,alpha=1,linewidth=1.2,stroke = 2,fill  =NA)
      ))+
      theme(plot.margin=margin(t=pad),
            legend.key=element_rect(color=NA),
            strip.text.x = element_blank())
    
    p4 <- add_pvalue_labels(p4,selected_metric = selected_metric[1])
    
  } # end loop over plot_group categories (list_category)
  
} # end loop over datasets (r in starting_r:ending_r)

################################ END MAIN LOOP #################################

################################### OUTPUTS ####################################

#================================ Save Combined Plot ===========================#

print('# 685 save plots')

combined_plot <- (p1 / p2 / p3 / p4) +
  plot_layout(heights = c(1, 1, 1, 1)) +
  plot_annotation(
    title = selected_kingdom
  ) &
  theme(
    plot.margin = margin(0, 0, 0, 0),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_blank(),
    plot.caption = element_blank()
  )

ggsave(paste0(output_plot,p_title,'_',selected_kingdom,'_',current_date,'.png'),combined_plot,width=20,height=10,dpi=dpi)
ggsave(paste0(output_plot,p_title,'_',selected_kingdom,'_',current_date,'.pdf'),combined_plot,width=20,height=10,dpi=dpi)


#################################### END #####################################

############################################################################
print('# 833 start ANOVA')
############################################################################
names(plot_df)
df_for_ANOVA=plot_df %>%
  select(sample_name,treatment,location,sample_time,metric,value) %>% 
  #filter(metric %in% c('shannon','richness')) %>%
  mutate(traffic=case_when(
    location %in% c('Entrance','Kitchen','Bathroom','Crew Quarters')~'high',
    TRUE~'Low'
  ))


# Run location-wise ANOVA within each treatment
anova_results <- df_for_ANOVA %>%
  group_by(treatment,metric) %>%
  do({
    df_sub <- .
    # Fit ANOVA model: value ~ location
    fit <- aov(value ~ location, data = df_sub)
    
    # Tidy output
    broom::tidy(fit)
  }) %>%
  ungroup()

print(anova_results)

# Run location-wise ANOVA within each treatment
anova_results <- df_for_ANOVA %>%
  group_by(treatment,metric) %>%
  do({
    df_sub <- .
    # Fit ANOVA model: value ~ location
    fit <- aov(value ~ sample_time, data = df_sub)
    
    # Tidy output
    broom::tidy(fit)
  }) %>%
  ungroup()

print(anova_results)

tukey_location <- df_for_ANOVA %>%
  group_by(treatment, metric) %>%
  do({
    fit <- aov(value ~ location, data = .)
    broom::tidy(TukeyHSD(fit, "location"))
  }) %>%
  ungroup()

tukey_location
tukey=     tukey_location %>% 
  filter(treatment=='No PMA') %>% 
  filter(metric=='richness') %>% 
  filter(term=='location')

summary_stats <- df_for_ANOVA %>%
  group_by(treatment, location, metric) %>%
  summarise(
    n     = n(),
    mean  = mean(value, na.rm = TRUE),
    min   = min(value, na.rm = TRUE),
    max   = max(value, na.rm = TRUE),
    range = max - min,
    sd    = sd(value, na.rm = TRUE)
  ) %>%
  ungroup() %>% 
  arrange(metric,treatment,desc(mean))

print(summary_stats,n=100)

ttest_results <- df_for_ANOVA %>%
  group_by(treatment, metric) %>%
  do({
    df <- .
    
    # t-test: value ~ traffic  (High vs Low)
    t_res  <- t.test(value ~ traffic, data = df)
    tidy_t <- broom::tidy(t_res)
    
    # n per traffic level, from the SAME data used in the test
    n_high <- sum(df$traffic == "high" & !is.na(df$value))
    n_Low  <- sum(df$traffic == "Low"  & !is.na(df$value))
    
    tidy_t %>%
      mutate(
        n_high = n_high,
        n_Low  = n_Low
      )
  }) %>%
  ungroup()
# testing traffic
ttest_results



ttest_results <- df_for_ANOVA %>%
  group_by(treatment, metric) %>%
  do({
    df <- .
    
    # compute group means
    mean_high <- mean(df$value[df$traffic == "high"], na.rm = TRUE)
    mean_low  <- mean(df$value[df$traffic == "Low"],  na.rm = TRUE)
    
    # ratio (High / Low)
    high_low_ratio <- mean_high / mean_low
    low_high_ratio <- mean_low / mean_high
    
    # t-test
    t_res  <- t.test(value ~ traffic, data = df)
    tidy_t <- broom::tidy(t_res)
    
    tidy_t %>%
      mutate(
        mean_high = mean_high,
        mean_low  = mean_low,
        high_low_ratio = high_low_ratio,
        low_high_ratio = low_high_ratio
      )
  }) %>%
  ungroup()

testing_traffic=ttest_results %>% 
  filter(p.value<.05) %>% 
  select(treatment,metric,statistic,p.value,low_high_ratio,method,alternative)

testing_traffic


############################################################################
print('# 833 end ANOVA')
############################################################################
