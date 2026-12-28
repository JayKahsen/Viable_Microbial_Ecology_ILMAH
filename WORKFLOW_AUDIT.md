# Current local workflow snapshot

This branch (`publication-audit-2026-12-28`) preserves the current local R scripts and tracked inputs from the former Out for Review folder. It is not yet certified as a reproduction of the published article. The main branch retains the prior workflow plus the publication status documentation.

The paper is Boles et al., Microbiome 14, 291 (2026), DOI [10.1186/s40168-026-02516-4](https://doi.org/10.1186/s40168-026-02516-4). The publisher confirms publication on 28 September and a version of record dated 16 December 2026. The article identifies this GitHub repository as the source for scripts and processed tables.

The previous GitHub workflow was committed on 8 April 2026. Local revisions include July microbial-load figures, revised genus/species abundance and NMDS layouts, several isolate-tree versions, and a species-level Figure 7. File modification dates alone do not establish which version was published. Alternative scripts remain available until that comparison is complete.

Current local submission artifacts are retained in `Final Figures with supplemental/`; Figure 1 and Figure 7 include manually assembled artwork. Drone footage and other large original media are local backup material, not required R-package dependencies. No scientific calculations were changed during folder cleanup.

Outstanding verification:

- Obtain the supplementary ZIP. The user supplied the publisher PDF on 28 December 2026; it is verified and retained in `publication/Viable_microbial_ecology_ILMAH_Boles_2026.pdf`.
- Compare each main and supplementary figure with the retained submission files and select the matching script versions.
- Rerun the selected workflow and compare numerical results and rendered figures before merging this branch to main.

Back up the entire local repository, including untracked media, submission files, output caches, and `.git`; this branch alone is not a complete media backup.

Repository naming was corrected on 28 December 2026: GitHub repository ID 1142361532 contained ILMAH but was named Cultivable_is_not_Accountable. It is now correctly named Viable_Microbial_Ecology_ILMAH.
