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

script_title <- "Figure 5"
script_description <- "
Creates the supplemental consolidated Figure 5 shotgun NMDS output by combining
the saved supplemental abundance panel with the ordination and statistical panels.
"

matrix_names <- matrix_names %>%
  filter(taxa_levs == "Species")

figure_number <- "5"
custom_name <- "_supplemental"#;treatment_order <- "PMA"

number_of_permutations <- 999
trymax_value <- 20
k_value <- 2

starting_r=ending_r=testing <- 1

parameter_sets <- list(
  set1 = list(
    filter1_group = "traffic",
    shape_group = "location",
    color_group = "sample_time",
    plot_group = "treatment"
  )
)

parameter_sets <- list(
  set1 = list(
    filter1_group = 'treatment',
    shape_group = 'location',
    color_group = 'sample_time',
    plot_group = 'experiment'
  )
)

meta=meta%>% 
  mutate(traffic=ifelse(location %in% c('Entrance','Kitchen','Bathroom','Crew Quarters'),'high','low'))
meta_names=names(meta)

#================================== Functions =================================#

#............................... nmds helpers ..................................#

extract_nmds_scores <- function(nmds_model, model_name) {
  scores <- as.data.frame(scores(nmds_model, display = "sites")[, 1:2])
  colnames(scores) <- c(paste0("x_", model_name), paste0("y_", model_name))
  scores$sample_name <- rownames(scores)
  return(scores)
}

extract_nmds_species_scores <- function(nmds_model, model_name) {
  scores <- as.data.frame(scores(nmds_model, display = "sites")[, 1:2])
  loadings <- as.data.frame(scores(nmds_model, display = "species")[, 1:2])
  
  combined_R <- sqrt(loadings[, 1]^2 + loadings[, 2]^2)
  normalized_R <- combined_R / max(combined_R)
  loadings$normalized_R <- normalized_R
  
  min_plot_dim <- min(max(abs(c(min(scores[, 1]), max(scores[, 1]),
                                min(scores[, 2]), max(scores[, 2])))))
  max_loading <- max(abs(c(loadings[, 1], loadings[, 2])))
  scf <- min_plot_dim / max_loading
  
  loadings[, 1] <- loadings[, 1] * scf
  loadings[, 2] <- loadings[, 2] * scf
  
  colnames(loadings)[1:3] <- c(paste0("x_", model_name), paste0("y_", model_name), paste0("R_", model_name))
  loadings$Species <- rownames(loadings)
  
  return(loadings)
}

#............................ pairwise permanova ...............................#

pairwise_permanova_location <- function(dist_matrix, df_meta, group_var, nperm = number_of_permutations) {
  groups <- unique(df_meta[[group_var]])
  results <- list()
  
  for (i in 1:(length(groups) - 1)) {
    for (j in (i + 1):length(groups)) {
      
      g1 <- groups[i]
      g2 <- groups[j]
      
      keep <- df_meta[[group_var]] %in% c(g1, g2)
      sub_meta <- df_meta[keep, , drop = FALSE]
      sub_dist <- as.matrix(dist_matrix)[keep, keep]
      
      sub_dist <- as.dist(sub_dist)
      
      set.seed(123)
      res <- adonis2(sub_dist ~ sub_meta[[group_var]], permutations = nperm)
      
      out <- as.data.frame(res)[1, ]
      out$Group1 <- g1
      out$Group2 <- g2
      out$Comparison <- paste(g1, "vs", g2)
      results[[length(results) + 1]] <- out
    }
  }
  
  bind_rows(results)
}

################################## END SETUP ###################################


################################### ANALYSIS ###################################

#=============================================================================#
# Dataset loop: each r selects one row of matrix_names (taxa_levs × data_set).
# testing (if it exists) forces starting_r and ending_r to that single index.
#=============================================================================#
r <- 1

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
  taxa_plural <- matrix_names[r, "taxa_plural"]
  
  list2env(parameter_sets[[paste0("set", match(data_set, data_set_order))]], envir = .GlobalEnv)
  
  groups <- c("filter1_group", "shape_group", "color_group", "plot_group")
  
  for (var in groups) {
    group_value <- get(var)
    assign(paste0(var, "_order"), get(paste0(group_value, "_order")))
  }
  
  grouping_columns <- c(shape_group, color_group, plot_group)
  test_across <- c(color_group, plot_group)
  testing_group <- shape_group
  
  p_title <- paste0(taxa_levs, "_", script_title, custom_name, "_", data_set)
  abundance_stem <- paste0(
    "Figure_", figure_number, "_", taxa_levs, "_abundance",
    custom_name, "_", data_set
  )
  
  qPrint(p_title)
  
  #============================ Load and filter data ============================#
  
  df_matrix1 <- read.csv(matrix_names[r, "file_path"], check.names = FALSE, row.names = 1) %>%
    t() %>%
    as.data.frame() %>%
    xPlode_sample_name() %>%
    filter(.data[[filter1_group]] %in% filter1_group_order) %>%
    filter(.data[[plot_group]] %in% plot_group_order) %>%
    filter(.data[[shape_group]] %in% shape_group_order) %>%
    filter(.data[[color_group]] %in% color_group_order) %>%
    ungroup()
  
  df_matrix <- df_matrix1 %>%
    imPlode_sample_name() %>%
    mutate_all(as.numeric) %>%
    select(which(colSums(.) > 0))
  
  feature_names <- names(df_matrix)
  
  dfx_matrix <- df_matrix %>%
    as.data.frame() %>%
    xPlode_sample_name() %>%
    ungroup()
  
  #============================= Richness per sample ============================#
  
  df_richness <- dfx_matrix %>%
    rowwise() %>%
    mutate(smp_richness = qRichness(c_across(any_of(feature_names)))) %>%
    ungroup() %>%
    select(sample_name, smp_richness)
  
  #==================================== NMDS ====================================# 
  
  #................................. initialize .................................# 
  
  plot_groups <- unique(dfx_matrix[[plot_group]]) # = 'ILMAH' one loop
  
  pcs_df <- loadings_df <- percent_explained_df <- data.frame()
  
  df_permdisp <- df_permanova <- NULL
  
  p_vector <- numeric()
  test_group_vector <- f_vector <- disp_p_vector <- disp_f_vector <- p_vector
  
  for (pg in plot_group_order) {
    
    qPrint(plot_group)
    qPrint(pg)
    
    #................................ filter data .................................# 
    
    df_plot_group <- dfx_matrix %>%
      filter(.data[[plot_group]] == pg) %>%
      imPlode_sample_name() %>%
      select(where(~ sum(.) > 0))
    
    #.................................. metadata ..................................# 
    
    df_meta <- df_plot_group %>%
      xPlode_sample_name() %>%
      select(any_of(meta_names)) %>%
      mutate(temp = sample_name) %>%
      column_to_rownames(var = "sample_name") %>%
      mutate(!!sym(filter1_group) := factor(!!sym(filter1_group), levels = filter1_group_order)) %>%
      mutate(!!sym(shape_group) := factor(!!sym(shape_group), levels = shape_group_order)) %>%
      mutate(!!sym(color_group) := factor(
        !!sym(color_group),
        levels = intersect(color_group_order, unique(!!sym(color_group)))
      ))
    
    #................................. normalize ..................................# 
    
    df_normalized <- df_plot_group / rowSums(df_plot_group)
    
    #.................................. run NMDS ..................................# 
    
    set.seed(123)
    
    nmds_bray <- metaMDS(
      df_normalized,
      k = k_value,
      maxit = number_of_permutations,
      trymax = trymax_value,
      autotransform = FALSE,
      distance = "bray",
      wascores = TRUE
    )
    
    nmds_bray_scores <- extract_nmds_scores(nmds_bray, "nmds_bray")
    nmds_bray_species_scores <- extract_nmds_species_scores(nmds_bray, "nmds_bray")
    
    df_nmds <- nmds_bray_scores %>%
      mutate(stress = nmds_bray$stress) %>%
      mutate(!!plot_group := pg)
    
    df_NMDS_loadings <- nmds_bray_species_scores %>%
      mutate(!!plot_group := pg)
    
    #================================ Kingdom Data ================================# 
    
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
    
    #................................... envfit ...................................#
    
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
    
    #======================== PERMANOVA and PERMDISP ============================#
    
    dist_matrix <- vegdist(df_normalized, method = "bray")
    
    is_valid_group <- function(varname, df_meta) {
      var <- df_meta[[varname]]
      var <- var[!is.na(var)]
      length(unique(var)) > 1
    }
    
    perm_group <- unique(c(
      if (is_valid_group(color_group, df_meta)) color_group,
      if (is_valid_group(shape_group, df_meta)) shape_group
    ))
    
    perm_group2 <- unique(c(
      if (is_valid_group(color_group, df_meta)) color_group,
      if (is_valid_group(filter1_group, df_meta)) filter1_group
    ))
    
    panov_margin <- panov_margin2 <- NULL
    
    if (length(perm_group) > 0) {
      panov_margin <- rbind(
        panov_margin,
        run_adonis(formula = paste(perm_group, collapse = " + "), method = "margin"),
      run_adonis(formula = paste(perm_group, collapse = " + "), method = "margin", strata_var = "sample_time"),
      run_adonis(formula = paste(perm_group, collapse = " + "), method = "margin", strata_var = "location")
      )
      } else {
      NULL
      }
    
    if (length(perm_group2) > 0) {
      panov_margin2 <- rbind(
        panov_margin2,
        run_adonis(formula = paste(perm_group2, collapse = " + "), method = "margin"),
        run_adonis(formula = paste(perm_group2, collapse = " + "), method = "margin", strata_var = "sample_time")
      )
    } else {
      NULL
    }
    
    panov_terms <- NULL
    
    if (is_valid_group(color_group, df_meta) && is_valid_group(shape_group, df_meta)) {
      panov_terms <- rbind(
        panov_terms,
        run_adonis(formula = paste(color_group, "*", shape_group), method = "terms")
      )
    }
    
    if (is_valid_group(color_group, df_meta) && is_valid_group(filter1_group, df_meta)) {
      panov_terms <- rbind(
        panov_terms,
        run_adonis(formula = paste(color_group, "*", filter1_group), method = "terms")
      )
    }
    
    if (is_valid_group(shape_group, df_meta) && is_valid_group(filter1_group, df_meta)) {
      panov_terms <- rbind(
        panov_terms,
        run_adonis(formula = paste(shape_group, "*", filter1_group), method = "terms")
      )
    }
    
    panov_onedf <- if (length(perm_group) > 0) {
      run_adonis(formula = paste(perm_group, collapse = " + "), method = "onedf")
    } else {
      NULL
    }
    
    df_permanova1 <- dplyr::bind_rows(
      panov_margin,
      panov_margin2,
      # panov_margin_strata_location,
      # panov_margin_strata_sample_time,
      panov_terms,
      panov_onedf
    ) %>%
      mutate(!!plot_group := pg)
    
    disp_color <- if (is_valid_group(color_group, df_meta)) run_permdisp(dist_matrix, color_group) else NULL
    disp_shape <- if (is_valid_group(shape_group, df_meta)) run_permdisp(dist_matrix, shape_group) else NULL
    disp_filter1 <- if (is_valid_group(filter1_group, df_meta)) run_permdisp(dist_matrix, filter1_group) else NULL
    
    df_permdisp1 <- list(disp_color, disp_shape, disp_filter1) %>%
      compact() %>%
      bind_rows() %>%
      mutate(!!plot_group := pg)
    
    df_permanova <- bind_rows(df_permanova, df_permanova1)
    df_permdisp <- bind_rows(df_permdisp, df_permdisp1)
    
  } # end loop over plot_group_order

  #================================ Plot helpers ================================#
  
  margin_size <- 20
  
  theme_common <- theme_global(base_size = 11) +
    theme(
      axis.title.x = element_markdown(size = rel(1.5), margin = margin(t = 10)),
      axis.title.y = element_markdown(size = rel(1.5), margin = margin(r = 10)),
      panel.grid.major = element_line(color = "gray85", size = .25),
      plot.caption = element_text(size = rel(1.2), face = "bold", hjust = 0),
      plot.margin = margin(margin_size, margin_size, margin_size, margin_size)
    )
  
  gPlot <- function(p) {
    p = p +
      scale_color_manual(values = palette_color, labels = palette_label) +
      scale_size_manual(values = palette_size, labels = palette_label) +
      scale_shape_manual(values = palette_shape, labels = palette_label) +
      scale_fill_manual(values = palette_color, labels = palette_label) +
      theme_common +
      labs(title = "")
    print(p)
    p
  }
  
  tPlot <- function(p) {
    p = p +
      theme_common +
      theme(
        strip.background = element_rect(fill = NA, color = NA),
        strip.text = element_text(color = "black", face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.spacing = unit(0, "pt"),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x  = element_blank(),
        axis.text.y  = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_blank(),
        panel.background = element_blank(),
        legend.position = "none"
      ) +
      scale_fill_manual(values = palette_color, labels = palette_label) +
      scale_color_manual(values = palette_color, labels = palette_label) +
      scale_x_discrete(expand = c(0, 0)) +
      scale_y_discrete(expand = c(0, 0))
    print(p)
    p
  }
  
  #============================= Assemble test tables ===========================#
  
  plot_list_fungi <- plot_list_richness <- plot_list_log10 <- plot_list <- plot_list_anova <- plot_list_disp <- list()
  
  disp_p_label <- disp_f_label <- p_label <- f_label <- list()
  
  df_permdisp1 <- df_permdisp %>%
    rename("SumOfSqs" = "Sum Sq", "F_value" = "F", "p_value" = "Pr(>F)", "formula" = "grouping_var") %>%
    mutate(Term = case_when(!Term %in% c("Residual", "Total", "Residuals") ~ formula,
                            TRUE ~ Term))
  
  df_tests <- bind_rows(df_permdisp1, df_permanova) %>%
    select(test, method, formula, Term, Df, R2, F_value, p_value, everything())
  names(df_tests)
  df_tests
  
  #============================= Plotting per plot_group ========================#
  
  for (pg in plot_groups) { #plot_groups='ILMAH' Only one loop
    
    #................... wrangling tests - some plots not used ....................#
    
    col_order <- c("test", "method", "formula", "Term", "average_dist_median", "R2", "Df", "F_value", "p_value")
    
    df_tests1 <- df_tests %>%
      filter(.data[[plot_group]] == pg) %>%
      mutate(rownames = row_number()) %>%
      filter(!Term %in% c("Residual", "Total", "Residuals")) %>%
      mutate(Df = paste0(Df, " (", Df_residual, ")")) %>%
      mutate(F_value = round(F_value, 2)) %>%
      mutate(R2 = round(R2, 2)) %>%
      mutate(p_value = round(p_value, 4)) %>%
      mutate(short_name = paste(test, method, formula, sep = "_")) %>%
      mutate(test_name = paste(short_name, rownames, sep = "_")) %>%
      mutate(across(everything(), as.character)) %>%
      select(any_of(col_order), everything()) %>%
      mutate(Term = ifelse(formula == "sample_time + traffic" & Term == "sample_time", "sample_time2", Term)) %>%
      ungroup()
    
    head(df_tests1)
    unique(df_tests1$test)
    
    names(df_tests1)
    
    tests_text <- df_tests1 %>%
      select(any_of(col_order)) %>%
      mutate(
        label = ifelse(
          test == "permDISP",
          paste0(test, " ", testing, " (", formula, "):   ADM=(", average_dist_median, ") Df=", Df, " F=", F_value, " p=", p_value),
          paste0(test, " ", testing, " (", formula, ") ", Term, ":   R2=", R2, " Df=", Df, " F=", F_value, " p=", p_value)
        )
      ) %>%
      pull(label) %>%
      paste(collapse = "\n")
    
    col_order <- c("method", "formula", "Term", "average_dist_median", "R2", "Df", "F_value", "p_value")
    col_disp <- c("formula", "Term", "average_dist_median", "R2", "Df", "F_value", "p_value")
    col_anova <- c("method", "formula", "Term", "R2", "Df", "F_value", "p_value")
    
    df_tests_plot1 <- df_tests1 %>%
      mutate(average_dist_median = str_replace_all(average_dist_median, "___", "\n")) %>%
      mutate(formula = paste0("(~", formula, ")")) %>%
      filter(!is.na(p_value)) %>%
      pivot_longer(any_of(col_order), names_to = "col", values_to = "val") %>%
      filter(!is.na(val)) %>%
      mutate(widths = case_when(
        col == "average_dist_median" ~ 10,
        col == "formula" ~ 5,
        col == "Term" ~ 5,
        col == "method" ~ 2,
        col == "test" ~ 2,
        TRUE ~ 2
      )) %>%
      mutate(col = factor(col, levels = col_order)) %>%
      mutate(test_name = factor(test_name, levels = unique(test_name))) %>%
      group_by(short_name) %>%
      mutate(group_color = as.integer(as.factor(short_name)) %% 2 + 1)
    
    df_disp_plot <- df_tests_plot1 %>%
      filter(test == "permDISP") %>%
      filter(col %in% col_disp) %>%
      ungroup() %>%
      mutate(short_name = factor(short_name, levels = unique(short_name)))
    
    p <- ggplot(df_disp_plot, aes(x = col, y = short_name, fill = short_name)) +
      geom_tile(aes(width = widths), color = "black") +
      geom_text(aes(label = paste(val))) +
      facet_grid2(test ~ col, scales = "free", space = "free")
    
    plot_disp <- tPlot(p)
    
    plot_list_disp[[pg]] <- plot_disp
    print(plot_disp)
    
    df_anova_plot <- df_tests_plot1 %>%
      filter(test == "permANOVA") %>%
      filter(col %in% col_anova) %>%
      ungroup() %>%
      mutate(short_name = factor(short_name, levels = unique(short_name)))
    
    p <- ggplot(df_anova_plot, aes(x = col, y = rev(test_name), fill = short_name)) +
      geom_tile(aes(width = widths), color = "black") +
      geom_text(aes(label = paste(val))) +
      facet_grid2(test ~ col, scales = "free", space = "free")
    
    plot_anova <- tPlot(p)
    
    plot_list_anova[[pg]] <- plot_anova
    print(plot_anova)
    
    col_permDispAnova <- c("Term", "R2", "Df", "F_value", "p_value")
    
    names(df_tests1)
    
    df_permDispAnova=df_tests1 %>% 
      select(test,method,formula,Term,R2,Df,F_value,p_value,test_name,strata_var,formula,method) %>% 
      filter(method == 'margin' | is.na(method)) %>% 
      filter(!( !is.na(strata_var) & strata_var == Term )) %>% 
      mutate(short_name=Term) %>% 
      mutate(test_name=paste(test,Term,sep='_')) %>% 
      pivot_longer(any_of(col_permDispAnova), names_to = "col", values_to = "val")%>%
      mutate(col = case_when(
        col=='formula'~'Formula',
        TRUE~col
      )) %>%
      mutate(col=factor(col,levels=col_permDispAnova)) %>% 
      filter(!is.na(val)) %>% 
      select(short_name,test,test_name,col,val,strata_var,formula,method) %>% 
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
      mutate(by_strata = if_else(str_detect(short_name, "strata"), "yes", "no")) %>% 
      ungroup()
    
    #margin_adj <- 100
    
    #............................... permdisp plot ................................# 
    
    pd <- ggplot(df_permDispAnova %>% filter(test == "permDISP"), aes(x = col, y = rev(test_name), fill = fill)) +
      geom_tile(aes(width = widths), fill = "white", color = "black") +
      geom_text(aes(label = paste(val), color = color), fontface = "bold", size = 4) +
      facet_grid2(test ~ col, scales = "free", space = "free")
    
    pd <- tPlot(pd)
    pd
    
    #............................... permanova plot ...............................# 
    check=df_permDispAnova %>%
      filter(test == "permANOVA") %>% 
      filter(!is.na(strata_var))
      
    df_permDispAnova= df_permDispAnova %>% 
      mutate(val = case_when(
        val=='Sample\nTime'~'Sample\nTime-L',
        val=='sample_time2'~'Sample\nTime-T',
        TRUE~val
      )) 
    
    pa <- ggplot(
      df_permDispAnova %>% filter(test == "permANOVA")%>% filter(is.na(strata_var)), aes(x = col, y = rev(test_name), fill = fill)) +
      geom_tile(aes(width = widths), fill = "white", color = "black") +
      geom_text(aes(label = paste(val), color = color), fontface = "bold", size = 4) +
      facet_grid2(test ~ col, scales = "free", space = "free")
    
    pa <- tPlot(pa)
    pa
    
    #......................... permanova plot with strata .........................# 
    
    pa_strata <- ggplot(
      df_permDispAnova %>% filter(test == "permANOVA")%>% filter(!is.na(strata_var)), aes(x = col, y = rev(test_name), fill = fill)) +
      geom_tile(aes(width = widths), fill = "white", color = "black") +
      geom_text(aes(label = paste(val), color = color), fontface = "bold", size = 4) +
      facet_grid2(test ~ col, scales = "free", space = "free")
    
    pa_strata <- tPlot(pa_strata)
    pa_strata
    
    permDispAnova_plot <- pd / pa
    print(permDispAnova_plot)

    #........................ prepping for faceted plots ..........................# 
    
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
    
    #............................ nmds richness plot ..............................# 
    
    plot_title <- paste(p_title, pg, "sample_time_richness", sep = "_")
    plot_title
    
    p <- ggplot(df_plot %>% filter(method == "richness_size"), aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_vline(xintercept = 0, linetype = "dashed") +
      geom_point(aes(fill = !!sym(color_group), size = size), shape = 21) +
      geom_path(aes(group = filter1_group), size = .8, alpha = .5) +
      facet_grid2(
        formula(paste(filter1_group,"~", shape_group)),
        labeller = labeller(
          .rows = function(value) palette_label[as.character(value)],
          .cols = function(value) palette_label[as.character(value)]
        )
      ) +
      guides(
        color = "none",
        fill = "none",
        shape = "none",
        size = guide_legend(title = "Richness >", order = 2, nrow = 1)
      ) +
      labs(
        y = paste0("NMDS2; <span style='color:transparent'>_</span> k = ", k_value),
        x = paste0("NMDS1; <span style='color:transparent'>_</span> stress = ", round(stress, 2)),
        title = plot_title,
        fill = "",
      ) +
      theme(
        panel.border = element_rect(color = "gray30", fill = NA, size = 1),
        strip.background = element_rect(color = "gray30", size = 1),
        legend.position = "bottom",
        legend.box = "vertical"
      )
    
    p
    gPlot(p)
    
    plot_richness <- gPlot(p) + theme(legend.position = "bottom", legend.box = "vertical")
    plot_richness
    
    plot_list_richness[[pg]] <- plot_richness
   
    #......................... nmds bacterial load plot ...........................#
    
    plot_title <- paste(p_title, pg, "size_log10", sep = "_")
    plot_title
    
    p <- ggplot(df_plot %>% filter(method == "log10_size"), aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_vline(xintercept = 0, linetype = "dashed") +
      geom_point(aes(fill = !!sym(color_group), size = size), shape = 21) +
      geom_path(aes(group = filter1_group), size = .8, alpha = .5) +
      facet_grid2(
        formula(paste(filter1_group,"~", shape_group)),
        labeller = labeller(
          .rows = function(value) palette_label[as.character(value)],
          .cols = function(value) palette_label[as.character(value)]
        )
      ) +
      guides(
        color = "none",
        fill = "none",
        shape = "none",
        size = guide_legend(title = "Bacterial dPCR >", order = 2, nrow = 1)
      ) +
      labs(
        y = paste0("NMDS2; <span style='color:transparent'>_</span> k = ", k_value),
        x = paste0("NMDS1; <span style='color:transparent'>_</span> stress = ", round(stress, 2)),
        title = plot_title,
        fill = "",
      ) +
      theme(
        panel.border = element_rect(color = "gray30", fill = NA, size = 1),
        strip.background = element_rect(color = "gray30", size = 1),
        legend.position = "bottom"
      )
    
    p
    gPlot(p)
    
    plot_log10 <- gPlot(p) + theme(legend.position = "bottom")
    plot_log10
    
    plot_list_log10[[pg]] <- plot_log10
    

    
    #................................ fungal plot .................................# 
    
    plot_title=paste(p_title,pg,'sample_time_fungi',sep='_')
    plot_title
    
    p=ggplot(df_plot %>% filter(method=='fungi_size'), aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_vline(xintercept = 0, linetype = "dashed") +
      geom_point(aes(fill = !!sym(color_group), size = size), shape = 21) +
      geom_path(aes(group = filter1_group), size = .8, alpha = .5) +
      facet_grid2(
        formula(paste(filter1_group,"~", shape_group)),
        labeller = labeller(
          .rows = function(value) palette_label[as.character(value)],
          .cols = function(value) palette_label[as.character(value)]
        )
      ) +
      guides(
        color = "none",
        fill = "none",
        shape = "none",
        size = guide_legend(title = "Bacterial dPCR >", order = 2, nrow = 1)
      ) +
      labs(
        y = paste0("NMDS2; <span style='color:transparent'>_</span> k = ", k_value),
        x = paste0("NMDS1; <span style='color:transparent'>_</span> stress = ", round(stress, 2)),
        title = plot_title,
        fill = "",
      ) +
      theme(
        panel.border = element_rect(color = "gray30", fill = NA, size = 1),
        strip.background = element_rect(color = "gray30", size = 1),
        legend.position = "bottom"
      )
    
    p
    gPlot(p)
    plot_fungi=gPlot(p)+theme(legend.position = 'bottom',legend.box = "vertical")
    plot_fungi
    plot_list_fungi[[pg]]=plot_fungi
    
    #................................. nmds plot ..................................#
    
    plot_title <- paste(p_title, pg, sep = "_")
    plot_title
    
    df_plot <- df_plot %>%
      select(x, y, any_of(c(grouping_columns, filter1_group))) %>%
      distinct()
    
    p <- ggplot(df_plot, aes(x = x, y = y)) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_vline(xintercept = 0, linetype = "dashed") +
      geom_point(aes(fill = !!sym(color_group), color = !!sym(shape_group)), size = 5, shape = 21, stroke = 2) +
      labs(
        y = paste0("NMDS2; <span style='color:transparent'>_</span> k = ", k_value),
        x = paste0("NMDS1; <span style='color:transparent'>_</span> stress = ", round(stress, 2)),
        title = plot_title
      ) +
      guides(
        size = "none",
        color = guide_legend(title = "Ellipses", override.aes = list(linewidth = 1.5)),
        fill = guide_legend(title = "Point Color", override.aes = list(shape = 22, size = 5))
      ) +
      ggtitle(plot_title)
    
    p
    
    if (filter1_group %in% colnames(df) && length(unique(df[[filter1_group]])) > 1) {
      p <- p + stat_ellipse(aes(group = !!sym(filter1_group), color = !!sym(filter1_group)), linewidth = 5, level = 0.95, alpha = .2)
    }
    
    if (shape_group %in% colnames(df) && length(unique(df[[shape_group]])) > 1) {
      p <- p + stat_ellipse(aes(group = !!sym(shape_group), color = !!sym(shape_group)), linewidth = 1.2, level = 0.95)
    }
    
    p
    p <- gPlot(p)
    
    p <- p +
      guides(
        size = "none",
        color = guide_legend(title = "Location", override.aes = list(linewidth = 1.5), ncol = 1, reverse = TRUE),
        fill = guide_legend(title = "Sample Time", override.aes = list(shape = 22, size = 5), ncol = 1, reverse = TRUE)
      ) +
      theme(
        legend.position = "right",
        legend.box = "horizontal"
      )
    
    p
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
    
    plot_list[[pg]] <- gPlot(p)
    #................................ legend plot .................................#
    
    legend_grob <- get_legend(p)
    
    legend_plot <- ggplot() +
      theme_void() +
      annotation_custom(legend_grob) +
      coord_cartesian(clip = "off")
    
    legend_plot
    
  } # end loop over plot_groups
  
  #============================= Patchwork assembly =============================#
  
  qPrint("# plots Assemble")
  
  st_plot1 <- readRDS(paste0(output_plot, abundance_stem, "_st_plot.rds"))
  
  
  permDispAnova1 <- pd
  permDispAnova2 <- pa
  
  nmds <- wrap_plots(plot_list)
  nmds <- nmds + theme(legend.position = "none")
  
  richness <- wrap_plots(plot_list_richness)
  log10 <- wrap_plots(plot_list_log10)
  fungi=wrap_plots(plot_list_fungi)
  
  theme_custom <- theme(
    strip.text = element_text(size = rel(1.4), face = "bold"),
    axis.text = element_markdown(size = rel(1.2), face = "bold", color = "black"),
    axis.title.x = element_markdown(size = rel(1.2)),
    axis.title.y = element_markdown(size = rel(1.2))
  )
  
  st_plot <- st_plot1 + theme_custom +
    scale_x_log10(labels = log10_labels_percent, expand = c(0, 0), breaks = c(1, 10, 100)) +
    coord_cartesian(xlim = c(.9, 200)) +
    theme(
      legend.position = "bottom",
      axis.title.y = element_markdown(size = rel(1.3))
    )
  
  st_plot
  
  rich_plot <- richness + theme_custom
  log_plot <- log10 + theme_custom
  fungi_plot=fungi+theme_custom
  log_plot
  
  nmds_plot <- nmds + theme_custom
  
  middle_row   <- rich_plot / log_plot / fungi_plot
  bottom_row <- st_plot
  
  right_element1 <- plot_spacer() / permDispAnova1 / permDispAnova2 / plot_spacer() / legend_plot / plot_spacer()
  right_element <- right_element1 + plot_layout(heights = c(.1, 4, 4, 1, 4, .1))
  
  top <- nmds_plot | right_element | plot_spacer()
  
  top_row1 <- top + plot_layout(widths = c(4, 1.8, .1))
  top_row1
  
  top_row <- top_row1
  
  final_plot <- free(bottom_row) / top_row / middle_row +
    plot_layout(heights = c(4.5, 6, 8)) +
    plot_annotation(
      #tag_levels = "A") 
      tag_levels = list(c('A', 'B', 'C','','','D','E','F'))
    )
  
  plot_width=18;plot_height=30
  
  ggsave(paste0(output_plot, "Figure_", figure_number, "_", taxa_levs, "_", current_date,custom_name, ".png"),
         final_plot, width = plot_width, height = plot_height, dpi = dpi)
  
  ggsave(paste0(output_plot, "Figure_", figure_number, "_", taxa_levs, "_", current_date,custom_name, ".pdf"),
         final_plot, width = plot_width, height = plot_height, dpi = dpi)
  
  #==================== Additional Plot for PERMANOVA strata ====================# 
  
  right_element1 <- plot_spacer() / pa_strata / permDispAnova2 / plot_spacer() / legend_plot / plot_spacer()
  right_element <- right_element1 + plot_layout(heights = c(.1, 4, 4, 1, 4, .1))
  
  top <- nmds_plot | right_element | plot_spacer()
  
  top_row1 <- top + plot_layout(widths = c(4, 1.8, .1))
  top_row1
  
  top_row <- top_row1
  
  final_plot <- free(bottom_row) / top_row / middle_row +
    plot_layout(heights = c(4.5, 6, 8)) +
    plot_annotation(
      #tag_levels = "A") 
      tag_levels = list(c('A', 'B', 'C','','','D','E','F'))
    )
  
  plot_width=18;plot_height=30
  
  ggsave(paste0(output_plot, "Figure_", figure_number, "_", taxa_levs, "_strata_", current_date,custom_name, ".png"),
         final_plot, width = plot_width, height = plot_height, dpi = dpi)
  
  ggsave(paste0(output_plot, "Figure_", figure_number, "_", taxa_levs, "_strata_", current_date,custom_name, ".pdf"),
         final_plot, width = plot_width, height = plot_height, dpi = dpi)
  
} # end loop over r

################################# END ANALYSIS #################################


################################### OUTPUTS ####################################

df_pairwise_location <- pairwise_permanova_location(
  dist_matrix = dist_matrix,
  df_meta = df_meta,
  group_var = shape_group,
  nperm = number_of_permutations
) %>%
  mutate(
    test = "pairwise_permANOVA",
    Term = "Location"
  )

write.csv(df_pairwise_location, paste0(output_data, p_title, "_pairwise.csv"), row.names = FALSE)
write.csv(df_tests, paste0(output_data, "Figure_", figure_number, "_Table_", taxa_levs, "_", current_date,custom_name, ".csv"))

print(df_pairwise_location)

################################## END OUTPUTS #################################
