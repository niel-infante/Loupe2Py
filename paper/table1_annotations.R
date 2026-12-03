#!/usr/bin/env Rscript
# Table 1b, R front end: Loupe Browser annotations vs. Loupe Browser's own export.
#
#   Rscript paper/table1_annotations.R      -> results/table1b_r.json
#
# Same comparison as table1_annotations.py, on what cloupe_to_seurat() returns.
# Loupe2R sanitises column names with make.names() and keeps the original
# track names in Misc(srt, "cloupe_column_names"); the exported track is
# matched through that. Renamed clusters are the track "<clustering>
# (Override)". The exports are read as plain text (no NA strings, no type
# conversion), so "NA", "TRUE" and "0001" stay strings.
# Environment: LOUPE_PAPER_DATA, LOUPE2R_SRC (optional), RETICULATE_PYTHON.

suppressPackageStartupMessages(library(jsonlite))
here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
data_dir <- Sys.getenv("LOUPE_PAPER_DATA", file.path(here, "data"))
annot <- fromJSON(file.path(here, "samples.json"))[["_annotated"]]
src <- Sys.getenv("LOUPE2R_SRC", "")
if (nzchar(src)) suppressMessages(devtools::load_all(src, quiet = TRUE)) else
  suppressPackageStartupMessages(library(Loupe2R))

read_export <- function(path) {
  x <- read.csv(path, colClasses = "character", na.strings = character(0),
                check.names = FALSE, encoding = "UTF-8", strip.white = FALSE)
  stopifnot(names(x)[1] == "Barcode", ncol(x) == 2)
  list(track = names(x)[2], labels = setNames(x[[2]], x$Barcode))
}

srt <- suppressMessages(cloupe_to_seurat(file.path(data_dir, annot$cloupe), include_image = FALSE))
md <- srt[[]]
original <- unlist(SeuratObject::Misc(srt, "cloupe_column_names"))     # column -> original name

tracks <- list()
for (f in sort(list.files(file.path(data_dir, annot$exports), pattern = "\\.csv$", full.names = TRUE))) {
  e <- read_export(f)
  want <- c(paste0(e$track, " (Override)"), e$track)
  col <- names(original)[match(want, original)]
  col <- col[!is.na(col)][1]
  row <- list(export_file = basename(f), track = e$track, column = col)
  if (is.na(col)) {
    row$error <- "no matching column"
  } else {
    ours <- setNames(as.character(md[[col]]), rownames(md))
    labelled <- e$labels[e$labels != ""]
    expected_missing <- if (any(e$labels == "")) names(e$labels)[e$labels == ""] else
      setdiff(rownames(md), names(labelled))
    row$labelled <- length(labelled)
    row$includes_unlabelled <- any(e$labels == "")
    row$labels <- sort(unique(unname(labelled)))
    row$label_mismatches <- sum(is.na(ours[names(labelled)]) | ours[names(labelled)] != labelled)
    row$missing_set_identical <- setequal(names(ours)[is.na(ours)], expected_missing)
    row$barcodes_not_in_cloupe <- sum(!names(labelled) %in% rownames(md))
    row$identical <- row$label_mismatches == 0 && row$missing_set_identical && row$barcodes_not_in_cloupe == 0
  }
  message(sprintf("  %-38s -> %-30s %s", basename(f), col, if (isTRUE(row$identical)) "identical" else "DIFFERS"))
  tracks[[length(tracks) + 1]] <- row
}
out <- list(sample = annot$title, front_end = "Loupe2R::cloupe_to_seurat",
            loupe2r_version = as.character(utils::packageVersion("Loupe2R")), tracks = tracks)
out_file <- file.path(here, "results", "table1b_r.json")
write_json(out, out_file, auto_unbox = TRUE, pretty = TRUE)
message("wrote ", out_file)
