#!/usr/bin/env Rscript
# Table 1, R front end: Loupe2R output vs. official Space Ranger output.
#
#   Rscript paper/table1_concordance.R [crc] [kidney]   -> results/table1_r.json
#
# The same metrics as table1_concordance.py, computed independently in R on
# what cloupe_to_seurat() returns (default arguments: image and, for cell
# segmentation, polygons included). The official side is read with R's own
# readers: Seurat::Read10X_h5() for the matrix, arrow for the positions,
# sf (GDAL/GEOS) for the polygons and their centroids, read.csv for the
# clusterings and UMAP. Image registration is a property of the shared
# cloupe_extract core and is reported once, by the Python script.
#
# Environment: LOUPE_PAPER_DATA (data directory, see 00_download.sh);
# LOUPE2R_SRC (optional) loads Loupe2R from a source checkout with
# devtools::load_all() instead of the installed package; RETICULATE_PYTHON
# must point at a Python with cloupe_extract installed.

suppressPackageStartupMessages({
  library(Matrix)
  library(jsonlite)
})

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
data_dir <- Sys.getenv("LOUPE_PAPER_DATA", file.path(here, "data"))
samples <- fromJSON(file.path(here, "samples.json"), simplifyVector = TRUE)
samples <- samples[!startsWith(names(samples), "_")]
dp <- function(rel) if (is.null(rel)) NULL else file.path(data_dir, rel)

src <- Sys.getenv("LOUPE2R_SRC", "")
if (nzchar(src)) {
  suppressMessages(devtools::load_all(src, quiet = TRUE))
} else {
  suppressPackageStartupMessages(library(Loupe2R))
}
loupe2r_version <- as.character(utils::packageVersion("Loupe2R"))

# ---- metrics ---------------------------------------------------------------

matrix_metrics <- function(srt, h5) {
  off <- Seurat::Read10X_h5(h5)                      # dgCMatrix genes x barcodes
  if (is.list(off)) off <- off[["Gene Expression"]]
  A <- SeuratObject::LayerData(srt, layer = "counts")
  cb <- colnames(srt); ob <- colnames(off)
  # Seurat turns "_" into "-" in feature names; compare names that way.
  fn_ok <- identical(rownames(srt), gsub("_", "-", rownames(off)))
  B <- off[, match(cb, ob)[cb %in% ob], drop = FALSE]
  A <- A[, cb %in% ob, drop = FALSE]
  same <- identical(dim(A), dim(B)) && identical(A@p, B@p) && identical(A@i, B@i) &&
    identical(as.numeric(A@x), as.numeric(B@x))
  diff <- if (same) 0 else length(Matrix::drop0(A - B)@x)
  list(
    barcodes = list(cloupe = length(cb), official = length(ob),
                    identical_set = setequal(cb, ob),
                    only_cloupe = length(setdiff(cb, ob)), only_official = length(setdiff(ob, cb))),
    features = list(cloupe = nrow(srt), official = nrow(off), identical_names_in_order = fn_ok),
    matrix = list(entries_compared = as.numeric(nrow(A)) * ncol(A), differing_entries = diff,
                  nnz_cloupe = length(A@x), nnz_official = length(B@x),
                  total_counts_cloupe = sum(A@x), total_counts_official = sum(B@x))
  )
}

positions_binned <- function(srt, parquet, mpp) {
  pos <- as.data.frame(arrow::read_parquet(parquet))
  rownames(pos) <- pos$barcode
  md <- srt[[]]
  bc <- rownames(md)[rownames(md) %in% rownames(pos)]
  p <- pos[bc, ]; m <- md[bc, ]
  d <- max(abs(m$pxl_row_in_fullres - p$pxl_row_in_fullres),
           abs(m$pxl_col_in_fullres - p$pxl_col_in_fullres))
  list(
    positions = list(compared = length(bc), max_abs_diff_px = d, max_abs_diff_um = d * mpp),
    array = list(compared = length(bc), row_exact = sum(m$array_row == p$array_row),
                 col_exact = sum(m$array_col == p$array_col),
                 all_exact = all(m$array_row == p$array_row & m$array_col == p$array_col))
  )
}

read_official_polygons <- function(geojson) {
  g <- sf::st_read(geojson, quiet = TRUE)
  g$barcode <- sprintf("cellid_%09d-1", as.integer(g$cell_id))
  g
}

positions_cells <- function(srt, g, mpp) {
  sf::sf_use_s2(FALSE)
  cen <- suppressWarnings(sf::st_coordinates(sf::st_centroid(sf::st_geometry(g))))
  rownames(cen) <- g$barcode
  md <- srt[[]]
  bc <- rownames(md)[rownames(md) %in% g$barcode]
  d <- pmax(abs(md[bc, "pxl_col_in_fullres"] - cen[bc, "X"]),
            abs(md[bc, "pxl_row_in_fullres"] - cen[bc, "Y"]))
  list(compared = length(bc), max_abs_diff_px = max(d, na.rm = TRUE),
       max_abs_diff_um = max(d, na.rm = TRUE) * mpp,
       nan_positions = sum(!is.finite(md$pxl_row_in_fullres)),
       reference = "sf/GEOS centroid of the official polygon")
}

polygon_metrics <- function(srt, g, slice = "slice1") {
  seg <- srt[[slice]][["segmentations"]]
  mine <- SeuratObject::GetTissueCoordinates(seg)        # x, y, cell; vertex order
  ref <- sf::st_coordinates(sf::st_geometry(g))          # X, Y, L1 (ring), L2 (feature)
  ref <- data.frame(x = ref[, "X"], y = ref[, "Y"], cell = g$barcode[ref[, "L2"]])
  # Both list each polygon's vertices in their own order, polygon by
  # polygon. Put the official vertices in our cell order (stable within a
  # cell), then compare vertex by vertex for cells with equal vertex counts.
  mc <- factor(mine$cell, levels = unique(mine$cell))
  stopifnot(!is.unsorted(as.integer(mc)))                 # our rows grouped by cell
  ref <- ref[ref$cell %in% levels(mc), ]
  rf <- factor(ref$cell, levels = levels(mc))
  o <- order(as.integer(rf), seq_len(nrow(ref)))
  ref <- ref[o, ]; rf <- rf[o]
  nm <- tabulate(as.integer(mc), nlevels(mc)); nr <- tabulate(as.integer(rf), nlevels(mc))
  ok <- nm == nr & nr > 0
  km <- ok[as.integer(mc)]; kr <- ok[as.integer(rf)]
  d <- pmax(abs(mine$x[km] - ref$x[kr]), abs(mine$y[km] - ref$y[kr]))
  cell_max <- tapply(d, as.integer(mc)[km], max)
  official_cells <- unique(g$barcode)
  list(cloupe_polygons = nlevels(mc), official_polygons = length(official_cells),
       identical = sum(cell_max == 0), max_abs_vertex_diff_px = max(d),
       only_official = length(setdiff(official_cells, levels(mc))),
       only_cloupe = length(setdiff(levels(mc), official_cells)))
}

scalefactor_metrics <- function(srt, sf_json, slice = "slice1") {
  off <- fromJSON(sf_json)
  out <- list(microns_per_pixel = list(note = "not stored on the Seurat object"))
  img <- srt[[slice]]
  if (methods::is(img, "VisiumV2") || methods::is(img, "VisiumV1")) {
    s <- img@scale.factors
    spot_full <- s$spot             # Seurat's convention: the full-resolution diameter
    if (!is.null(off$spot_diameter_fullres))
      out$spot_diameter_fullres <- list(cloupe = spot_full, official = off$spot_diameter_fullres,
                                        rel_diff = abs(spot_full - off$spot_diameter_fullres) /
                                          off$spot_diameter_fullres)
  }
  b <- SeuratObject::Misc(srt, "bin_size_um")
  if (!is.null(off$bin_size_um))
    out$bin_size_um <- list(cloupe = b, official = off$bin_size_um,
                            rel_diff = if (is.null(b)) NULL else abs(b - off$bin_size_um) / off$bin_size_um)
  out
}

clustering_metrics <- function(srt, analysis) {
  dirs <- list.dirs(file.path(analysis, "clustering"), recursive = FALSE)
  dirs <- dirs[!grepl("^antibody_capture_", basename(dirs))]
  colmap <- unlist(SeuratObject::Misc(srt, "cloupe_column_names"))   # col -> original name
  md <- srt[[]]
  out <- list()
  for (d in dirs) {
    name <- sub("^gene_expression_", "", basename(d))
    want <- if (name == "graphclust") "Graph-based" else {
      k <- sub("^kmeans_(\\d+)_clusters$", "\\1", name); sprintf("(K=%s)", k)
    }
    hit <- names(colmap)[if (name == "graphclust") colmap == want else endsWith(colmap, want)]
    if (!length(hit)) { out[[name]] <- list(matched = FALSE); next }
    off <- read.csv(file.path(d, "clusters.csv"), stringsAsFactors = FALSE)
    lab <- md[[hit[1]]]; names(lab) <- rownames(md)
    both <- intersect(off$Barcode, names(lab))
    num <- as.integer(sub("^Cluster ", "", as.character(lab[both])))
    ref <- off$Cluster[match(both, off$Barcode)]
    out[[name]] <- list(matched = TRUE, seurat_column = hit[1], compared = length(both),
                        labels_identical = identical(num, as.integer(ref)),
                        unassigned_cloupe = sum(is.na(lab)),
                        unassigned_are_official_omissions =
                          setequal(names(lab)[is.na(lab)], setdiff(names(lab), off$Barcode)))
  }
  list(identical = sum(vapply(out, function(x) isTRUE(x$labels_identical), logical(1))),
       total = length(out), detail = out)
}

umap_metrics <- function(srt, analysis) {
  f <- file.path(analysis, "umap", "gene_expression_2_components", "projection.csv")
  if (!file.exists(f) || !"umap" %in% SeuratObject::Reductions(srt)) return("n/a")
  u <- read.csv(f, stringsAsFactors = FALSE)
  e <- SeuratObject::Embeddings(srt, "umap")
  both <- intersect(u$Barcode, rownames(e))
  ref <- as.matrix(u[match(both, u$Barcode), 2:3])
  nan <- rownames(e)[apply(is.na(e), 1, all)]
  list(compared = length(both), max_abs_diff = max(abs(e[both, ] - ref)),
       nan_rows = length(nan),
       nan_set_equals_official_omissions = setequal(nan, setdiff(rownames(e), u$Barcode)))
}

# ---- driver ----------------------------------------------------------------

run <- function(key) {
  s <- samples[[key]]
  cloupe <- dp(s$cloupe)
  sf_json <- file.path(dp(s$spatial), "scalefactors_json.json")
  mpp <- fromJSON(sf_json)$microns_per_pixel
  message("== ", key, ": ", cloupe)
  t0 <- Sys.time()
  srt <- cloupe_to_seurat(cloupe)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  message(sprintf("  cloupe_to_seurat: %.0f s", secs))

  res <- list(sample = s$title, mode = s$mode, dataset_id = s$dataset_id,
              cloupe_file = basename(cloupe), front_end = "Loupe2R::cloupe_to_seurat",
              loupe2r_version = loupe2r_version,
              seurat_version = as.character(utils::packageVersion("Seurat")))
  res <- c(res, matrix_metrics(srt, dp(s$matrix)))
  res$scalefactors <- scalefactor_metrics(srt, sf_json)
  if (!is.null(s$positions)) {
    pb <- positions_binned(srt, dp(s$positions), mpp)
    res$positions <- pb$positions; res$array <- pb$array
    res$polygons <- "n/a: binned file"
  } else {
    g <- read_official_polygons(dp(s$geojson))
    res$positions <- positions_cells(srt, g, mpp)
    res$array <- "n/a: cells have no grid indices"
    res$polygons <- polygon_metrics(srt, g)
  }
  res$clusterings <- clustering_metrics(srt, dp(s$analysis))
  res$umap <- umap_metrics(srt, dp(s$analysis))
  res
}

args <- commandArgs(trailingOnly = TRUE)
keys <- intersect(args, names(samples))
if (!length(keys)) keys <- names(samples)
out_file <- file.path(here, "results", "table1_r.json")
out <- if (file.exists(out_file) && !setequal(keys, names(samples))) fromJSON(out_file, simplifyVector = FALSE) else list()
for (k in keys) out[[k]] <- run(k)
dir.create(dirname(out_file), showWarnings = FALSE)
write_json(out, out_file, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
message("wrote ", out_file)
