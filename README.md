# Viable Microbial Ecology and Functional Potential of the Integrated Lunar-Mars Analog Habitat (ILMAH)

This repository contains the **R scripts and associated data tables used to generate all main and supplementary figures** for the manuscript:

**"Viable Microbial Ecology and Functional Potential of the Integrated Lunar-Mars Analog Habitat (ILMAH) Revealed by Multi-Omic Analyses."**

---

## Repository purpose

This is a **figure-reproducibility repository**.  
It includes only the code and input tables required to run the figure-generation scripts.

- One or more scripts correspond to each manuscript figure
- Only data files explicitly read by the scripts are included
- Raw sequencing files (FASTQs) are **not** included here

## Data

This repository includes analysis-level data tables required to reproduce the figures
(e.g., feature/BIOM-style sample x taxa count tables, isolate summary table, and
associated metadata).

Files in `data_tables/original/` represent as-received feature or summary tables and are
not raw sequencing data. Raw sequencing files (FASTQs) are not included in this repository
and are available via public repositories as described in the manuscript.

---

## Repository structure

```text
Viable_Microbial_Ecology_ILMAH/
|-- helperJ.R
|
|-- ILMAH_amplicon/
|   |-- _globalStuff.R
|   |-- 1_original_tables_to_working_tables.R
|   |-- Figure_2_ILMAH Microbial Load.R
|   |-- Figure_4__run_first_percent_relative_abundance_top10.R
|   |-- Figure_4__run_first_percent_relative_abundance_top10_supplemental.R
|   |-- Figure_4_ILMAH_NMDS_assemble.R
|   |-- Figure_4_ILMAH_NMDS_assemble_supplemental.R
|   |-- R_package_citations.txt
|   |
|   \-- data_tables/
|       |-- meta.csv
|       |-- matrix_names.csv
|       |-- sample_reads.csv
|       |
|       |-- original/
|       |   |-- Rarefied_FeatureTable_10000.tsv
|       |   |-- Rarefied_Phylum_10000.tsv
|       |   |-- Rarefied_Class_10000.tsv
|       |   |-- Rarefied_Order_10000.tsv
|       |   |-- Rarefied_Family_10000.tsv
|       |   \-- Rarefied_Genus_10000.tsv
|       |
|       \-- working_matrix/
|           |-- working_matrix_ASV.csv
|           |-- working_matrix_Phylum.csv
|           |-- working_matrix_Class.csv
|           |-- working_matrix_Order.csv
|           |-- working_matrix_Family.csv
|           \-- working_matrix_Genus.csv
|
|-- ILMAH_shotgun/
|   |-- _globalStuff.R
|   |-- 1_original_tables_to_working_tables.R
|   |-- 2_Figure_5_percent_relative_abundance_top10.R
|   |-- 2_Figure_5_percent_relative_abundance_top10_supplemental.R
|   |-- alpha_diversity_stats_Bacteria.R
|   |-- alpha_diversity_stats_Eukaryota.R
|   |-- Figure_5_ILMAH_NMDS_assemble.R
|   |-- Figure_5_ILMAH_NMDS_assemble_Supplemental.R
|   |-- Figure_5_ILMAH_NMDS_modified_fungi.R
|   |-- Figure_6_ILMAH_alpha_diversity_stats.R
|   |-- Figure 7 3D Bar.R
|   |-- R_package_citations.txt
|   |
|   \-- data_tables/
|       |-- meta.csv
|       |-- matrix_names.csv
|       |-- sample_reads.csv
|       |-- AnnotationTable_CleanOrganisms.xlsx
|       |-- BSL2_taxa_deselect.xlsx
|       |
|       |-- original/
|       |   \-- otu_final_raw_abundance.xlsx
|       |
|       \-- working_matrix/
|           \-- working_matrix_Species.csv
|
|-- ILMAH_isolate/
|   |-- _globalStuff.R
|   |-- Figure_3 ILMAH.R
|   |-- R_package_citations.txt
|   |
|   \-- data_tables/
|       |-- meta.csv
|       |-- Newick Export_ILMAH-bootstrap.nwk
|       \-- original/
|           \-- AnnotationTable_CleanOrganisms_V2_19AUG25.xlsx
|
\-- LICENSE
```
