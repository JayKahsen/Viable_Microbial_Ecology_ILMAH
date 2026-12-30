# Viable microbial ecology of ILMAH

Scripts, processed inputs, and figure references for Boles et al., **Viable microbial ecology and functional potential of the Integrated Lunar-Mars Analog Habitat revealed by multi-omics analyses**, Microbiome 14, 291 (2026). [Article](https://doi.org/10.1186/s40168-026-02516-4).

The article and extracted reference figures are in `publication/`. This repository was consolidated from the current local review workflow; older alternatives are preserved in local-only history archives and Git history.

## Reproduce available figures

```shell
Rscript run_figures.R main
Rscript run_figures.R supplemental
```

The runner launches a fresh R session for each step, prints progress, saves logs in `validation/run_logs`, and stops on error. Individual keys are `2`, `3`, `4a`, `4b`, `5a`, `5b`, `6`, `7tables`, `S2a`, `S2b`, `S3a`, `S3b`; abundance step `a` precedes assembly step `b`. Use `all` for both sets. Reference environment: R 4.5.3; package dependencies are listed in each dataset's `_globalStuff.R`.

| Figure | Active source |
|---|---|
| 1 | Manual workflow diagram; published reference retained |
| 2 | `ILMAH_amplicon/Figure_2_ILMAH Microbial Load.R` |
| 3 | `ILMAH_isolate/Figure_3 ILMAH current.R` |
| 4 | `ILMAH_amplicon/Figure_4_run_first_new.R`, then `Figure_4_run_second_new.R` |
| 5 | `ILMAH_shotgun/2_Figure_5_run_first_new.R`, then `Figure_5_run_second.R` |
| 6 | `ILMAH_shotgun/Figure_6_ILMAH_alpha_diversity_stats.R` |
| 7 | `ILMAH_shotgun/Figure_7_PMA_top5_tables.R`; 3D artwork assembled in Excel |
| 8 | Published reference retained; final generating workflow/data not located |
| Supplemental community views | Four supplemental scripts named in `run_figures.R` |

The `new` and `current` filenames identify the selected historical revisions; they are not switches to new annotation. Original processed inputs are retained, with SHA-256 checksums in `INPUT_MANIFEST.json`. Helpers and inputs are project-local; installed R packages are required separately. FASTQs are not included; see BioProject PRJNA1338503.

## Validation and limits

See `PUBLICATION_VALIDATION.md`. Figures 2-6 were freshly rendered and visually compared with the article. Numerical checks support the selected versions, but pixel identity with publisher images is not claimed. The generating workflows for main Figure 8 and supplemental Figure S4 are still needed for complete reproduction. The final supplement is archived and S2/S3 comparisons are complete. Until then, the current workflow remains on the publication-audit branch.

Plots and formatted workbook summaries are in each dataset's `output_plot`; analysis tables and caches are in `output_data`. Figure 7's chart-source workbooks remain in `ILMAH_shotgun/Figure 7 files`.

Back up the full local folder, including `.git`, `local_history`, and ignored outputs. Large original media, prior submission artwork, superseded scripts, and old outputs are retained in `local_history` and are not all on GitHub.


Update, 29 December 2026: the final publisher supplementary PDF was downloaded and archived as `publication/ILMAH_published_supplement.pdf`. Supplemental Figures S2/S3 were visually compared: abundance patterns, ordination structure, stress values and displayed test values closely agree. Export proportions differ; the S3 test-table text overlap is also present in the published reference. S1 is manual artwork; S4 is a functional heatmap whose generating workflow remains unavailable, like main Figure 8. The earlier missing-supplement download limitation is resolved.
