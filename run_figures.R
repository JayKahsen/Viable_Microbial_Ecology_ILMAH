rm(list = ls())

get_project_dir <- function() {
  for (frame in rev(sys.frames())) {
    if (!is.null(frame$ofile)) return(dirname(normalizePath(frame$ofile)))
  }
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg)) return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  getwd()
}
project_dir <- get_project_dir()
scripts <- c(
  "2" = "ILMAH_amplicon/Figure_2_ILMAH Microbial Load.R",
  "3" = "ILMAH_isolate/Figure_3 ILMAH current.R",
  "4a" = "ILMAH_amplicon/Figure_4_run_first_new.R",
  "4b" = "ILMAH_amplicon/Figure_4_run_second_new.R",
  "5a" = "ILMAH_shotgun/2_Figure_5_run_first_new.R",
  "5b" = "ILMAH_shotgun/Figure_5_run_second.R",
  "6" = "ILMAH_shotgun/Figure_6_ILMAH_alpha_diversity_stats.R",
  "7tables" = "ILMAH_shotgun/Figure_7_PMA_top5_tables.R",
  "S2a" = "ILMAH_amplicon/Figure_4_run_first_supplemental_new.R",
  "S2b" = "ILMAH_amplicon/Figure_4_run_second_supplemental.R",
  "S3a" = "ILMAH_shotgun/2_Figure_5_run_first_supplemental_new.R",
  "S3b" = "ILMAH_shotgun/Figure_5_run_second_Supplemental.R"
)
args <- commandArgs(TRUE)
selection <- if (length(args)) args[1] else "main"
ids <- switch(selection,
  main = names(scripts)[1:8],
  supplemental = names(scripts)[9:12],
  all = names(scripts),
  selection
)
if (!all(ids %in% names(scripts))) stop("Use main, supplemental, all, or a script key: ", paste(names(scripts), collapse = ", "))
log_dir <- file.path(project_dir, "validation", "run_logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
for (i in seq_along(ids)) {
  id <- ids[i]
  script <- file.path(project_dir, scripts[[id]])
  logfile <- file.path(log_dir, paste0(id, ".log"))
  message(sprintf("[%d/%d] Starting %s", i, length(ids), scripts[[id]]))
  status <- system2(file.path(R.home("bin"), "Rscript.exe"), shQuote(script), stdout = logfile, stderr = logfile)
  if (status != 0L) stop("Figure ", id, " failed; see ", logfile)
  message(sprintf("[%d/%d] Completed %s; log: %s", i, length(ids), id, logfile))
}
message("=== SELECTED ILMAH FIGURE RUN COMPLETE ===")
