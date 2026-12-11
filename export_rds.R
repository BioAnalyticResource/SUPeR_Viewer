#!/usr/bin/env Rscript
# Export a Seurat RDS for SUPeR's local mode. Python can't read .rds files, so
# this writes the object once into a folder that mini_app.py --data reads.
#
#   Rscript export_rds.R my_object.rds my_export
#   uv run mini_app.py --data my_export --labels
#
# Needs R with Seurat >= 5 (it reads v3, v4 and v5 objects), Matrix and
# jsonlite. Written from the RDS walkthrough of Dec 9 (rds_tutorial.R), with
# its teaching steps left out.
#
# The folder holds, genes x cells: counts.mtx (if the object has counts),
# data.mtx (ln(1 + CP10K)), features.tsv, barcodes.tsv; and obs.csv (the
# meta.data, plus active_ident), reduction_<name>.csv for each embedding and
# export_info.json.
missing <- Filter(function(p) !requireNamespace(p, quietly = TRUE), c("Seurat", "Matrix", "jsonlite"))
if (length(missing))
  stop("export_rds.R needs the R package(s) ", paste(missing, collapse = ", "),
       ". Install with: install.packages(c(\"", paste(missing, collapse = "\", \""), "\"))", call. = FALSE)
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(jsonlite) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript export_rds.R input.rds out_dir", call. = FALSE)
in_rds <- args[1]; out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

## The object -----------------------------------------------------------------
obj <- readRDS(in_rds)
if (!inherits(obj, "Seurat"))
  stop("Not a Seurat object (", paste(class(obj), collapse = "/"), "). ",
       "Save a SingleCellExperiment or AnnData as .h5ad instead.", call. = FALSE)
if (obj@version < package_version("3.0.0")) obj <- UpdateSeuratObject(obj)
assay <- if ("RNA" %in% Assays(obj)) "RNA" else DefaultAssay(obj)
layers_before <- Layers(obj[[assay]])
joined <- FALSE
if (inherits(obj[[assay]], "Assay5") && length(Layers(obj[[assay]], search = "counts")) > 1) {
  obj[[assay]] <- JoinLayers(obj[[assay]]); joined <- TRUE  # counts split per sample
}
say("%s: %d cells, assay %s (%s)", in_rds, ncol(obj), assay, class(obj[[assay]])[1])

## The matrices: data must be ln(1 + CP10K) ------------------------------------
get_layer <- function(l) {
  m <- tryCatch(LayerData(obj, assay = assay, layer = l), error = function(e) NULL)
  if (is.null(m) || prod(dim(m)) == 0) NULL else as(m, "CsparseMatrix")
}
counts <- get_layer("counts"); data <- get_layer("data")
tot <- if (is.null(data)) NA else colSums(expm1(data))  # ln(1+CP10K): every cell sums to 10,000
if (!is.null(data) && all(data@x == round(data@x))) {
  say("data holds integers (never normalised): running NormalizeData")
  obj <- NormalizeData(obj, assay = assay, scale.factor = 1e4, verbose = FALSE); data <- get_layer("data")
} else if (is.null(data) || any(abs(tot / 1e4 - 1) > 1e-3)) {
  if (is.null(counts)) stop("No counts, and data is not ln(1 + CP10K). Ask for the raw counts.", call. = FALSE)
  say("data is not ln(1 + CP10K): rebuilding it from counts")
  obj <- NormalizeData(obj, assay = assay, scale.factor = 1e4, verbose = FALSE); data <- get_layer("data")
}

## Write the folder ----------------------------------------------------------
obj$active_ident <- Idents(obj)
md <- obj@meta.data
if (!is.null(counts)) invisible(writeMM(get_layer("counts"), file.path(out_dir, "counts.mtx")))
invisible(writeMM(data, file.path(out_dir, "data.mtx")))
writeLines(rownames(data), file.path(out_dir, "features.tsv"))
writeLines(colnames(data), file.path(out_dir, "barcodes.tsv"))
write.csv(md, file.path(out_dir, "obs.csv"))
for (r in Reductions(obj)) write.csv(Embeddings(obj, r), file.path(out_dir, paste0("reduction_", r, ".csv")))
write_json(list(source = in_rds, object_version = as.character(obj@version),
                seurat = as.character(packageVersion("Seurat")),
                seuratobject = as.character(packageVersion("SeuratObject")),
                assay = assay, assay_class = class(obj[[assay]])[1], default_assay = DefaultAssay(obj),
                layers_before = layers_before, joined_layers = joined),
           file.path(out_dir, "export_info.json"), auto_unbox = TRUE, pretty = TRUE)
say("exported to %s: %s", out_dir, paste(list.files(out_dir), collapse = ", "))
say("next: uv run mini_app.py --data %s --labels", out_dir)
