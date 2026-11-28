#' Read H5AD file
#' 
#' Wrapper for zellkonverter::readH5AD to import AnnData objects as SingleCellExperiment.
#'
#' `zellkonverter::readH5AD(reader = "R")` reads the file with `rhdf5` and
#' needs no Python environment; the default `reader = "python"` goes through
#' zellkonverter's own basilisk environment.
#' 
#' @title ReadH5AD
#' @param file Path to the .h5ad file
#' @param ... Additional arguments passed to zellkonverter::readH5AD, e.g.
#'   `reader = "R"`.
#' @return A SingleCellExperiment object
#' @export
#' @examples
#' \dontrun{
#' # needs the 'zellkonverter' Suggests package
#' sce <- ReadH5AD("cells.h5ad", reader = "R")
#' dim(sce)
#' }
ReadH5AD <- function(file, ...) {
    if (!requireNamespace("zellkonverter", quietly = TRUE)) {
        stop("Package 'zellkonverter' is needed for this function to work. Please install it.")
    }
    
    zellkonverter::readH5AD(file, ...)
}

#' Write H5AD file
#' 
#' Wrapper for zellkonverter::writeH5AD to export SingleCellExperiment objects as .h5ad.
#'
#' Writing always goes through zellkonverter's Python (basilisk) environment;
#' zellkonverter has no pure-R writer.
#' 
#' @title WriteH5AD
#' @param object A SingleCellExperiment object
#' @param file Path to the output .h5ad file
#' @param ... Additional arguments passed to zellkonverter::writeH5AD
#' @return Invisible NULL
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the 'zellkonverter' Suggests package
#' WriteH5AD(sce, file.path(tempdir(), "cells.h5ad"))
#' }
WriteH5AD <- function(object, file, ...) {
    if (!requireNamespace("zellkonverter", quietly = TRUE)) {
        stop("Package 'zellkonverter' is needed for this function to work. Please install it.")
    }
    
    zellkonverter::writeH5AD(object, file, ...)
}

sclet_require_seurat <- function() {
    if (!requireNamespace("Seurat", quietly = TRUE) ||
        !requireNamespace("SeuratObject", quietly = TRUE)) {
        stop("Package 'Seurat' is needed for this function to work. Please install it.")
    }
    invisible(TRUE)
}

# Resolve the assay that feeds a Seurat layer. A layer left at its default is
# dropped when the object does not have it (a counts-only object converts with
# `counts` alone); an assay the caller named explicitly must exist.
sclet_seurat_layer_assay <- function(x, assay, layer, is_default) {
    if (is.null(assay)) {
        return(NULL)
    }
    if (!is.character(assay) || length(assay) != 1L || is.na(assay)) {
        stop("`", layer, "` must be a single assay name or NULL.", call. = FALSE)
    }
    if (assay %in% SummarizedExperiment::assayNames(x)) {
        return(assay)
    }
    if (is_default) {
        return(NULL)
    }
    stop("Assay '", assay, "' (requested for the Seurat '", layer, "' layer) is not in the object. ",
         "Available assays: ", paste(SummarizedExperiment::assayNames(x), collapse = ", "), ".",
         call. = FALSE)
}

# Warnings Seurat raises on every conversion that describe its own
# bookkeeping, not a problem with the input:
# - as.Seurat() rewrites every '_' in a feature name to '-' (reported once,
#   with a count, by as.Seurat() and undone by as.SCE());
# - it derives a reduction key from the first column name and, for "UMAP1" or
#   "PC1", produces a key without the trailing '_' and then corrects itself
#   (the original column names are restored by as.SCE());
# - as.SingleCellExperiment() asks a v5 assay for its `data` and `scale.data`
#   layers whether or not they exist.
sclet_seurat_convert_quietly <- function(expr) {
    patterns <- c(
        "Feature names cannot have underscores",
        "Keys should be one or more alphanumeric characters followed by an underscore",
        "Layer 'data' is empty",
        "Layer 'scale.data' is empty"
    )
    sclet_muffle_known_warnings(expr, patterns = patterns)
}

sclet_seurat_one_experiment <- function(x, exp_name, counts, data, project) {
    x <- methods::as(x, "SingleCellExperiment")
    SingleCellExperiment::altExps(x) <- list()
    SingleCellExperiment::mainExpName(x) <- exp_name
    sclet_seurat_convert_quietly(
        Seurat::as.Seurat(x, counts = counts, data = data, project = project)
    )
}

#' Convert to Seurat object
#' 
#' Convert a SingleCellExperiment object to a Seurat object.
#'
#' The main experiment becomes the default Seurat assay (named after
#' `mainExpName(object)`, or `"originalexp"`) with a `counts` layer from the
#' `counts` assay and a `data` layer from the `data` assay. All genes, the
#' `colData` (as `meta.data`), `rowData` (as feature metadata) and every
#' reduced dimension are carried over, and the active identity
#' (`ActiveIdent(object)`) becomes `Idents()`.
#'
#' Alternative experiments become additional Seurat assays. An altExp that has
#' neither of the requested assays (for example a spike-in altExp that was not
#' normalized, as in `scuttle::mockSCE()` followed by `logNormCounts()`) is
#' skipped with a warning; `Seurat::as.Seurat()` itself stops on it with
#' "No data in provided assay", and when it does convert one it leaves the
#' *last* altExp as the default assay.
#'
#' Seurat does not allow `_` in feature names and replaces it with `-`. The
#' original names, the `rowData`, the reduced-dimension names, column names and
#' attributes (e.g. `percentVar`), the active identity and `metadata(object)` —
#' which holds sclet's analysis state — are kept in `misc(seurat)$sclet`, from
#' which [as.SCE()] restores them.
#'
#' Tested with Seurat 6.0.0 / SeuratObject 5.4.0. The conversion uses
#' `Seurat::as.Seurat()`'s `SingleCellExperiment` method, whose interface is the
#' same in Seurat 5, and it writes Seurat v3-style `Assay` objects there.
#' 
#' @title as.Seurat
#' @param object A SingleCellExperiment object
#' @param counts Assay to use for the Seurat `counts` layer, or `NULL`.
#' @param data Assay to use for the Seurat `data` (log-normalized) layer, or
#'   `NULL`. A layer left at its default is omitted when the assay is absent; an
#'   assay named explicitly must exist.
#' @param altexps `TRUE` (all altExps), `FALSE` (none), or a character vector of
#'   altExp names to convert as additional assays.
#' @param project Seurat project name.
#' @return A Seurat object
#' @seealso [as.SCE()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' \dontrun{
#' # needs the 'Seurat' Suggests package
#' seurat_obj <- as.Seurat(sce)
#' class(seurat_obj)[1]
#' }
as.Seurat <- function(object, counts = "counts", data = "logcounts", altexps = TRUE,
                      project = "SingleCellExperiment") {
    sclet_require_seurat()
    if (!methods::is(object, "SingleCellExperiment")) {
        stop("`object` must be a SingleCellExperiment.", call. = FALSE)
    }
    if (is.null(colnames(object))) {
        stop("`object` must have column (cell) names to convert to Seurat.", call. = FALSE)
    }
    if (is.null(rownames(object))) {
        stop("`object` must have row (feature) names to convert to Seurat.", call. = FALSE)
    }

    main_counts <- sclet_seurat_layer_assay(object, counts, "counts", missing(counts))
    main_data <- sclet_seurat_layer_assay(object, data, "data", missing(data))
    if (is.null(main_counts) && is.null(main_data)) {
        stop("Neither the `counts` nor the `data` assay is present; nothing to convert. ",
             "Available assays: ", paste(SummarizedExperiment::assayNames(object), collapse = ", "), ".",
             call. = FALSE)
    }

    alt_names <- SingleCellExperiment::altExpNames(object)
    if (isTRUE(altexps)) {
        use_alt <- alt_names
    } else if (isFALSE(altexps) || is.null(altexps)) {
        use_alt <- character(0)
    } else {
        missing_alt <- setdiff(altexps, alt_names)
        if (length(missing_alt) > 0) {
            stop("altExp(s) not found: ", paste(missing_alt, collapse = ", "), call. = FALSE)
        }
        use_alt <- altexps
    }

    main_name <- SingleCellExperiment::mainExpName(object) %||% "originalexp"
    so <- sclet_seurat_one_experiment(object, main_name, main_counts, main_data, project)

    alt_features <- list()
    for (nm in use_alt) {
        ae <- SingleCellExperiment::altExp(object, nm)
        a_counts <- if (!is.null(counts) && counts %in% SummarizedExperiment::assayNames(ae)) counts
        a_data <- if (!is.null(data) && data %in% SummarizedExperiment::assayNames(ae)) data
        if (is.null(a_counts) && is.null(a_data)) {
            warning("altExp '", nm, "' has neither '", counts %||% "<NULL>", "' nor '", data %||% "<NULL>",
                    "'; it is not converted.", call. = FALSE)
            next
        }
        if (nm %in% SeuratObject::Assays(so)) {
            warning("altExp '", nm, "' has the same name as the main experiment; it is not converted.",
                    call. = FALSE)
            next
        }
        colnames(ae) <- colnames(object)
        alt_so <- sclet_seurat_one_experiment(ae, nm, a_counts, a_data, project)
        so[[nm]] <- alt_so[[nm]]
        alt_features[[nm]] <- rownames(ae)
    }
    SeuratObject::DefaultAssay(so) <- main_name

    ident_source <- ActiveIdent(object)
    ident_column <- if (identical(ident_source, "colLabels")) "label" else ident_source
    if (!is.null(ident_column) && ident_column %in% colnames(so[[]])) {
        SeuratObject::Idents(so) <- factor(so[[]][[ident_column]])
    }

    renamed <- sum(grepl("_", rownames(object), fixed = TRUE))
    if (renamed > 0) {
        message("Seurat replaced '_' with '-' in ", renamed,
                " feature name(s); as.SCE() restores the original names.")
    }

    reduced <- list()
    for (dr in SingleCellExperiment::reducedDimNames(object)) {
        mat <- SingleCellExperiment::reducedDim(object, dr)
        attrs <- attributes(mat)
        reduced[[toupper(dr)]] <- list(
            name = dr,
            colnames = colnames(mat),
            attributes = attrs[setdiff(names(attrs), c("dim", "dimnames"))]
        )
    }

    misc <- methods::slot(so, "misc")
    misc$sclet <- list(
        format = 1L,
        main_exp_name = SingleCellExperiment::mainExpName(object),
        seurat_main_assay = main_name,
        cells = colnames(object),
        features = rownames(object),
        alt_features = alt_features,
        row_data = SummarizedExperiment::rowData(object),
        reduced_dims = reduced,
        ident = list(source = ident_source, column = ident_column),
        metadata = S4Vectors::metadata(object)
    )
    methods::slot(so, "misc") <- misc
    so
}

# Map Seurat's '-' feature names back to the original names; NULL when the
# names cannot be matched one-to-one (e.g. features renamed in Seurat).
sclet_seurat_restore_names <- function(current, original) {
    if (is.null(original) || length(current) == 0) {
        return(NULL)
    }
    idx <- match(current, gsub("_", "-", original, fixed = TRUE))
    if (anyNA(idx) || anyDuplicated(idx)) {
        return(NULL)
    }
    idx
}

sclet_seurat_join_split_layers <- function(object) {
    for (a in SeuratObject::Assays(object)) {
        assay <- object[[a]]
        if (!inherits(assay, "Assay5")) {
            next
        }
        layers <- SeuratObject::Layers(assay)
        if (any(duplicated(sub("\\..*$", "", layers)))) {
            object[[a]] <- SeuratObject::JoinLayers(assay)
        }
    }
    object
}

#' Convert to SingleCellExperiment object
#' 
#' Convert a Seurat object to a SingleCellExperiment object.
#'
#' Each Seurat assay becomes an experiment (the default assay the main one,
#' the others altExps), with `counts`, `logcounts` (from `data`) and, when it
#' covers every feature, `scaledata`. `meta.data` becomes `colData`, with the
#' Seurat identities added as an `ident` column, and every reduction becomes a
#' reduced dimension. Split Seurat v5 layers are joined first.
#'
#' When the object was made by [as.Seurat()], what Seurat cannot hold is
#' restored from `misc(object)$sclet`: the original feature names (Seurat
#' writes `-` for `_`), the main experiment's `rowData`, the reduced-dimension
#' names (Seurat upper-cases them), column names and attributes, the main
#' experiment name, the active identity, and `metadata()` — including sclet's
#' analysis state. The state is restored only when the cells are exactly those
#' that were converted: records describe the object they were made on, so
#' after cells were added, removed or reordered in Seurat the state is dropped
#' with a warning rather than attached to a different object. When the Seurat
#' identities were changed after conversion, the active identity becomes the
#' `ident` column.
#'
#' A Seurat object that did not come from [as.Seurat()] has no sclet state to
#' restore; its identities become the active identity (`ident`).
#'
#' Seurat's own additions to `meta.data` (`orig.ident`, `nCount_*`,
#' `nFeature_*`) are kept as `colData` columns.
#' 
#' @title as.SCE
#'
#' @details
#' `Seurat` exports a generic of the same name, so this function is masked once
#' `Seurat` is attached (`library(Seurat)`, or any package that attaches it at
#' its first use -- `scPAS` does). Call `sclet::as.Seurat()` explicitly in that
#' session, or attach `sclet` last.
#' @param object A Seurat object
#' @param ... Additional arguments passed to Seurat::as.SingleCellExperiment
#'   (e.g. `assay`).
#' @return A SingleCellExperiment object
#' @seealso [as.Seurat()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' \dontrun{
#' # needs the 'Seurat' Suggests package
#' seurat_obj <- as.Seurat(sce)
#' dim(as.SCE(seurat_obj))
#' }
as.SCE <- function(object, ...) {
    sclet_require_seurat()
    if (!methods::is(object, "Seurat")) {
        stop("`object` must be a Seurat object.", call. = FALSE)
    }
    object <- sclet_seurat_join_split_layers(object)
    stash <- methods::slot(object, "misc")$sclet
    sce <- sclet_seurat_convert_quietly(Seurat::as.SingleCellExperiment(object, ...))

    if (is.null(stash)) {
        if ("ident" %in% colnames(SummarizedExperiment::colData(sce))) {
            sce <- sclet_set_active_ident(sce, "ident")
        }
        return(sce)
    }

    if (identical(SingleCellExperiment::mainExpName(sce), stash$seurat_main_assay)) {
        idx <- sclet_seurat_restore_names(rownames(sce), stash$features)
        if (!is.null(idx)) {
            rd <- stash$row_data[idx, , drop = FALSE]
            rownames(rd) <- NULL
            if (ncol(rd) > 0) {
                SummarizedExperiment::rowData(sce) <- rd
            }
            rownames(sce) <- stash$features[idx]
        }
        SingleCellExperiment::mainExpName(sce) <- stash$main_exp_name
    }
    for (nm in intersect(SingleCellExperiment::altExpNames(sce), names(stash$alt_features))) {
        ae <- SingleCellExperiment::altExp(sce, nm)
        idx <- sclet_seurat_restore_names(rownames(ae), stash$alt_features[[nm]])
        if (!is.null(idx)) {
            rownames(ae) <- stash$alt_features[[nm]][idx]
            SingleCellExperiment::altExp(sce, nm) <- ae
        }
    }

    rds <- SingleCellExperiment::reducedDims(sce)
    if (length(rds) > 0) {
        new_names <- names(rds)
        for (i in seq_along(rds)) {
            info <- stash$reduced_dims[[names(rds)[[i]]]]
            if (is.null(info)) {
                next
            }
            mat <- rds[[i]]
            if (length(info$colnames) == ncol(mat)) {
                colnames(mat) <- info$colnames
            }
            for (a in names(info$attributes)) {
                attr(mat, a) <- info$attributes[[a]]
            }
            rds[[i]] <- mat
            new_names[[i]] <- info$name
        }
        names(rds) <- new_names
        SingleCellExperiment::reducedDims(sce) <- rds
    }

    cd <- SummarizedExperiment::colData(sce)
    same_cells <- identical(colnames(sce), stash$cells)
    if (same_cells) {
        S4Vectors::metadata(sce) <- stash$metadata
    } else if (length(stash$metadata) > 0) {
        warning("The Seurat object's cells differ from those converted by as.Seurat() (",
                ncol(sce), " now, ", length(stash$cells), " then); the SingleCellExperiment ",
                "metadata, including sclet's analysis state, was not restored.", call. = FALSE)
    }

    ident_column <- stash$ident$column
    ident_kept <- !is.null(ident_column) && ident_column %in% colnames(cd) &&
        "ident" %in% colnames(cd) &&
        identical(as.character(cd[[ident_column]]), as.character(cd$ident))
    if (ident_kept && same_cells) {
        sce <- sclet_set_active_ident(sce, stash$ident$source)
    } else if (ident_kept) {
        sce <- sclet_set_active_ident(sce, ident_column)
    } else if ("ident" %in% colnames(cd)) {
        sce <- sclet_set_active_ident(sce, "ident")
    }
    sce
}
