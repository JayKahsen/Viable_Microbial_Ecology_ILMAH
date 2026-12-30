# Publication verification — 29 December 2026

Article: https://doi.org/10.1186/s40168-026-02516-4. The user-supplied PDF has 23 pages and SHA-256 `b8bcd8f452eb7d3b206cb53744a0541d8ebac995ebaeea9ae98883f318a47c48`.

## Completed checks

- Main Figures 2-6 render successfully from the retained historical inputs. Fresh images were compared visually against figures extracted from the publication. Layouts and plotted patterns closely match; spacing, figure proportions, and rasterization are not pixel-identical.
- Figure 3's fresh PNG is byte-identical to the archived 7 July 2026 PNG after the batch-execution repair.
- Figure 4's full saved test table matches the 1 July table to a maximum numeric difference of approximately 5.63e-11; every p-value is identical. This is comparison to archived analysis data, not a full digitization of the published image.
- Figure 5's full saved test table is byte-identical to the archived 26 June table.
- Figure 6's sample-level metric CSV is byte-identical to the archived CSV.
- Figure 7's PMA top-five tables rebuilt successfully. The species-based retained Excel artwork is visually close to published Figure 7; the older day-based artwork is superseded.
- The four supplemental scripts run successfully. Their S2/S3 plots closely agree with the final publisher supplement, now archived; see the supplement comparison note below.
- Repaired scripts for Figures 3, 6, and the shotgun supplemental assembly also completed when sourced from another working directory.

## Minimal execution repairs

- Figure 6 resolves its script directory without requiring RStudio.
- Dataset globals and repaired entry points recognize sourced-file paths.
- Figure 3 omits unused bootstrap preview rendering and an unused bootstrap legend; the final plot already used the non-bootstrap tree. Explicit plot objects are passed to export calls so sourcing and direct execution save the same figure.
- Shotgun supplemental assembly explicitly sets `filter2_group = "traffic"`, which was present in its earlier overwritten configuration and is used by the downstream code.
- Formatted abundance workbook exports go to `output_plot` using their existing styles. Statistical and abundance calculations were preserved.

## Remaining gaps

Published Figure 8 differs from the stored functional heatmap: its panels and taxon selection were revised. No generating script or final source data was found in this repository or the nearby ILMAH R projects. The exact published reference image is retained, but it is not a substitute for the missing reproducible analysis.

The publisher supplementary PDF is now archived and S2/S3 have been visually compared. Figures 1 and 7 include manual artwork; Figure 8 cannot currently be regenerated from this repository. These limitations prevent claiming a fully validated reproduction of every publication figure.

Expected warnings include log-scale zeros in Figure 2, sparse NMDS ellipses, package deprecations, and tied-rank exact-test warnings. These were retained rather than silently changing the analysis.

Local evidence: `validation/Figure_*_fresh_comparison.jpg`, `validation/Figure_*_artwork_comparison.jpg`, per-script logs, and `local_history/outputs_before_publication_check_20261228.zip`. Input identity is recorded in `INPUT_MANIFEST.json`.


Update, 29 December 2026: the final publisher supplementary PDF was downloaded and archived as `publication/ILMAH_published_supplement.pdf`. Supplemental Figures S2/S3 were visually compared: abundance patterns, ordination structure, stress values and displayed test values closely agree. Export proportions differ; the S3 test-table text overlap is also present in the published reference. S1 is manual artwork; S4 is a functional heatmap whose generating workflow remains unavailable, like main Figure 8. The earlier missing-supplement download limitation is resolved.
