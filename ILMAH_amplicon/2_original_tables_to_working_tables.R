
# load file for common project stuff
source(paste0(dirname(normalizePath(rstudioapi::getSourceEditorContext()$path)),'/_globalStuff.R'))
################################################################################
# Description
script_title='rarefied_tables'
################################################################################
# Read in raw tables from QIIME2 output
# create Matrix.names.csv for other scripts
# Ready tables for use in other scripts
#Drop low sample counts, Rarefy, filter to minimum counts or relative abundance.
################################################################################
#library(scales)
################################################################################
# IMPORTANT DATA
################################################################################
if(!exists('data_sets')){data_sets='s0';s0='s0'}
if(data_sets=='s0'){s0='s0'}
qPrint(data_sets)
for(data_set in data_sets){print(get(sym(data_set)))}




################################################################################
# Switches 
################################################################################
use_minimum_count_group=making_filtered_matrix=making_matrix_names=making_raw_matrix=making_rarefied_matrix=look_at_counts=testing='no'

# 54 create matrix_names.csv to load files for other scripts
making_matrix_names='yes'

# 79 format QIIME2 tables for standard operations
making_raw_matrix='yes'     # make sure names match with meta

qPrint(data_sets)
for(data_set in data_sets){print(get(sym(data_set)))}
# determine min sample count
  look_at_counts='yes'

# 213 separate data by primer sets;drop low count samples and rarefy by repeated subsampling for each Type
#
# filtering rarefied matrix by feature abundance across samples by Type
making_filtered_matrix='yes'

#testing='yes'


################################################################################
# Variables for script
################################################################################
# define minimum number of acceptable counts

raw_matrix_path='data_tables/raw_matrix'
taxa_levels # defined in global_stuff
data_sets # defined in global_stuff

################################################################################
# make matrix names
# - a file to help work on different data sets
################################################################################

if (making_matrix_names == 'yes') { qPrint(making_matrix_names)
  
  create_directory(raw_matrix_path)

  names(taxa_plural) <- taxa_levels
  
  matrix_names <- expand.grid(taxa_levs = taxa_levels, data_sets = data_sets) %>%
    mutate(taxa_plural = case_when(
      taxa_levs %in% names(taxa_plural) ~ taxa_plural[taxa_levs],
      TRUE ~ taxa_levs))%>%
    mutate(raw_path = paste0(raw_matrix_path,'/raw_matrix_',taxa_levs,'.csv'))%>%
    mutate(file_path = raw_path)%>%
    arrange(taxa_levs)
  
  write.csv(matrix_names,'data_tables/matrix_names.csv',row.names = FALSE)
  print('created matrix_names.csv')
  message()   
  stop('\tdeselect making matrix names to continue') 
}

################################################################################
# make raw matrix
# - create a matrix for each data set in a standard form
################################################################################
if(making_raw_matrix=='yes'){qPrint(making_raw_matrix)
  sample_reads_df2=NULL
  
  for (taxa_levs in taxa_levels){qPrint(taxa_levs)
    
    if(taxa_levs=='ASV'){next()
      raw_matrix <- read.delim(paste0('data_tables/original/Table_Features_PostRemoval.tsv'),check.names = FALSE,row.names = 1, skip = 1)%>%
        t%>%as.data.frame()
      feature_names=names(raw_matrix)
    }else{
      raw_matrix <- read.delim(paste0('data_tables/original/Rarefied_',taxa_levs,'_10000.tsv'),check.names = FALSE,row.names = 1, skip = 1)%>%
        t%>%as.data.frame()
    }

    raw_matrix1=raw_matrix%>%
      rownames_to_column(var='sample_id')%>%
      left_join(meta)%>%
      select(any_of(meta_names),everything())%>%
      filter(!is.na(sample_name))%>%
      imPlode_sample_name()

    sample_reads=rowSums(raw_matrix1)%>%
      as.data.frame()%>%
      setNames(paste("Reads"))%>%
      mutate(taxa_level=paste0(taxa_levs,'_Reads'))%>%
      xPlode_sample_name()
    
    sample_reads_df2=rbind(sample_reads_df2,sample_reads)
    
    # transpose for quicker reading
    raw_matrix1%>%
      t()%>%as.data.frame()%>%
      write.csv(paste0(raw_matrix_path,'/raw_matrix_',taxa_levs,'.csv'))
  }
  print('created raw matrixes')
  
  sample_reads_df=sample_reads_df2%>%
    pivot_wider(names_from = taxa_level,values_from = Reads)%>%
    imPlode_sample_name()
  
  write.csv(sample_reads_df,paste0('data_tables/sample_reads.csv'))
  print('created raw matrices.csv')
  stop('\tdeselect making raw matrix to continue') 
} # skipping if making_raw_matrix != yes
