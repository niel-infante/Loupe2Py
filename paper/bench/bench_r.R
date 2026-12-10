#!/usr/bin/env Rscript
# One Table 2 benchmark run (R readers). Called by table2_benchmark.sh under
# /usr/bin/time -l; prints one RESULT line.
#
#   Rscript bench_r.R <case> <sample>
#
# Cases (sample = crc | kidney):
#   loupe2r           cloupe_to_seurat(<.cloupe>)   image at 2 um per pixel; polygons for cells
#   loupe2r_noimage   cloupe_to_seurat(<.cloupe>, include_image = FALSE)
#   seurat_load10x    Load10X_Spatial(<outs>, bin.size = 8)            (binned)
#                     Load10X_Spatial(<outs>, bin.size = "polygons")   (cells)
#   seurat_h5         Read10X_h5(<filtered .h5>) + CreateSeuratObject() (counts only)

suppressPackageStartupMessages(library(jsonlite))
here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  dirname(dirname(normalizePath(f)))
})
args <- commandArgs(trailingOnly = TRUE)
case <- args[1]; key <- args[2]
data_dir <- Sys.getenv("LOUPE_PAPER_DATA", file.path(here, "data"))
s <- fromJSON(file.path(here, "samples.json"))[[key]]
dp <- function(rel) file.path(data_dir, rel)

if (startsWith(case, "loupe2r")) {
  src <- Sys.getenv("LOUPE2R_SRC", "")
  if (nzchar(src)) suppressMessages(devtools::load_all(src, quiet = TRUE)) else
    suppressPackageStartupMessages(library(Loupe2R))
} else {
  suppressPackageStartupMessages(library(Seurat))
}

t0 <- Sys.time()
obj <- suppressMessages(switch(case,
  loupe2r         = cloupe_to_seurat(dp(s$cloupe)),
  loupe2r_noimage = cloupe_to_seurat(dp(s$cloupe), include_image = FALSE),
  seurat_load10x  = if (!is.null(s$positions)) Load10X_Spatial(dp(s$outs), bin.size = 8) else
                      Load10X_Spatial(dp(s$outs), bin.size = "polygons"),
  seurat_h5       = CreateSeuratObject(counts = Read10X_h5(dp(s$matrix))),
  stop("unknown case ", case)
))
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("RESULT\tcase=%s\tsample=%s\telapsed=%.3f\tn_obs=%d\tn_var=%d\n",
            case, key, secs, ncol(obj), nrow(obj)))
