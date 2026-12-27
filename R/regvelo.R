#' Run RegVelo RNA velocity analysis
#'
#' Run RegVelo through the pywork job engine and register its outputs as a
#' sclet velocity state. RegVelo combines spliced/unspliced counts with a prior gene
#' regulatory network.
#'
#' @param sce A SingleCellExperiment object.
#' @param grn Prior gene regulatory network. Either a numeric matrix with
#'   targets in rows and regulators in columns, or a data.frame with
#'   `target`, `regulator`, and optional `weight` columns.
#' @param regulators Optional character vector of regulator genes. If `NULL`,
#'   regulators are inferred from `grn`.
#' @param spliced_assay,unspliced_assay Assays containing spliced and unspliced
#'   counts.
#' @param reduction Optional dimensionality reduction copied to AnnData obsm.
#'   Defaults to `DefaultReduction(sce)`.
#' @param name Velocity record id. Defaults to `"regvelo"`.
#' @param max_epochs Maximum training epochs passed to RegVelo.
#' @param lam,lam2 RegVelo regularization parameters.
#' @param batch_size Optional training batch size.
#' @param seed Optional random seed.
#' @param backend Python execution backend: `"pywork"` (the sole engine,
#'   detached file-contract job via the pywork package).
#' @param python Optional Python executable or conda environment name used when
#'   `backend = "reticulate"`.
#' @param ... Additional parameters passed to the RegVelo model constructor.
#'
#' @return A SingleCellExperiment object with RegVelo velocity state updated.
#' @importFrom S4Vectors metadata metadata<-
#' @importFrom SummarizedExperiment colData colData<- rowData rowData<-
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the reticulate package and a RegVelo Python environment
#' grn <- matrix(rnorm(50 * 2), nrow = 50,
#'               dimnames = list(rownames(sce), c("Gene_0001", "Gene_0002")))
#' sce <- RunRegVelo(sce, grn = grn, backend = "reticulate")
#' }
RunRegVelo <- function(
    sce,
    grn,
    regulators = NULL,
    spliced_assay = "spliced",
    unspliced_assay = "unspliced",
    reduction = NULL,
    name = "regvelo",
    max_epochs = 1500L,
    lam = 1,
    lam2 = 0,
    batch_size = NULL,
    seed = 0L,
    backend = c("pywork"),
    python = NULL,
    ...
) {
    backend <- match.arg(backend)
    if (!requireNamespace("pywork", quietly = TRUE)) {
        cli::cli_abort("{.pkg pywork} is required to run RegVelo.",
                       class = "sclet_package_missing")
    }

    assay_names <- SummarizedExperiment::assayNames(sce)
    missing_assays <- setdiff(c(spliced_assay, unspliced_assay), assay_names)
    if (length(missing_assays)) {
        cli::cli_abort(
            "Required assay(s) not found: {.val {missing_assays}}.",
            class = "sclet_missing_assay"
        )
    }

    if (is.null(reduction)) {
        reduction <- DefaultReduction(sce)
    }
    if (!is.null(reduction) && !reduction %in% SingleCellExperiment::reducedDimNames(sce)) {
        cli::cli_abort(
            "Reduction {.val {reduction}} not found in {.cls SingleCellExperiment}.",
            class = "sclet_missing_reduction"
        )
    }

    prior <- sclet_prepare_regvelo_prior(grn, rownames(sce), regulators = regulators)
    features <- prior$genes
    if (length(features) == 0) {
        cli::cli_abort(
            "No overlapping genes between {.arg grn} and {.arg sce}.",
            class = "sclet_regvelo_empty_prior"
        )
    }
    if (length(prior$regulators) == 0) {
        cli::cli_abort(
            "No valid regulator genes found in {.arg grn}.",
            class = "sclet_regvelo_empty_regulators"
        )
    }

    spliced <- sclet_extract_cell_feature_matrix(sce, spliced_assay, features = features)
    unspliced <- sclet_extract_cell_feature_matrix(sce, unspliced_assay, features = features)

    model_params <- list(...)

    cli::cli_alert_info("Running RegVelo via pywork (detached job)...")
    prev_state <- sclet_get_state(sce)
    rv_res <- sclet_pywork_run_regvelo(
        spliced = spliced, unspliced = unspliced, prior_W = prior$W,
        regulators = prior$regulators, features = features,
        cell_names = colnames(sce), reduction = reduction,
        emb = if (!is.null(reduction))
            as.matrix(SingleCellExperiment::reducedDim(sce, reduction))
          else NULL,
        max_epochs = as.integer(max_epochs), lam = lam, lam2 = lam2,
        batch_size = batch_size,
        seed = if (is.null(seed)) NULL else as.integer(seed),
        model_params = model_params)
    sce <- sclet_restore_state(sce, prev_state)

    velocity_assay <- paste0(name, "_velocity")
    SummarizedExperiment::assay(sce, velocity_assay) <- sclet_gene_cell_matrix(
        rv_res$velocity,
        rownames_target = rownames(sce),
        colnames_target = colnames(sce),
        features = features
    )

    coldata_fields <- character()
    if (!is.null(rv_res$latent_time)) {
        latent_col <- paste0(name, "_latent_time")
        SummarizedExperiment::colData(sce)[[latent_col]] <- rv_res$latent_time
        coldata_fields <- c(coldata_fields, latent_col)
    }
    if (!is.null(rv_res$velocity_confidence)) {
        confidence_col <- paste0(name, "_velocity_confidence")
        SummarizedExperiment::colData(sce)[[confidence_col]] <- rv_res$velocity_confidence
        coldata_fields <- c(coldata_fields, confidence_col)
    }
    if (!is.null(rv_res$directional_uncertainty)) {
        uncertainty_col <- paste0(name, "_directional_uncertainty")
        SummarizedExperiment::colData(sce)[[uncertainty_col]] <- rv_res$directional_uncertainty
        coldata_fields <- c(coldata_fields, uncertainty_col)
    }

    rowdata_fields <- character()
    for (field in names(rv_res$rowdata)) {
        row_col <- paste0(name, "_", field)
        values <- rep(NA_real_, nrow(sce))
        names(values) <- rownames(sce)
        values[features] <- rv_res$rowdata[[field]]
        SummarizedExperiment::rowData(sce)[[row_col]] <- values
        rowdata_fields <- c(rowdata_fields, row_col)
    }

    regvelo_analysis <- list(
        id = name,
        method = "regvelo::REGVELOVI",
        inputs = list(
            assays = c(spliced = spliced_assay, unspliced = unspliced_assay),
            reduction = reduction,
            grn = list(
                n_targets = length(features),
                n_regulators = length(prior$regulators),
                n_edges = sum(prior$W != 0)
            )
        ),
        artifacts = list(
            velocity_assay = velocity_assay,
            colData = coldata_fields,
            rowData = rowdata_fields,
            analysis_key = name
        ),
        params = list(
            device = "cpu",
            max_epochs = max_epochs,
            lam = lam,
            lam2 = lam2,
            batch_size = batch_size,
            seed = seed,
            backend = backend,
            python = python
        ),
        summary = list(
            n_features = length(features),
            n_cells = ncol(sce),
            n_regulators = length(prior$regulators)
        ),
        results = rv_res,
        created_at = Sys.time()
    )
    sce <- sclet_record_env_provenance(sce, "sclet_regvelo_env")
    sce <- sclet_cache_put(sce, sclet_analysis_key("velocity", name), regvelo_analysis)
    sce <- sclet_set_state_record(
        object = sce,
        type = "velocity",
        id = name,
        active = TRUE,
        value = regvelo_analysis
    )
    sce <- sclet_log_command(
        sce,
        "RunRegVelo",
        params = list(
            spliced_assay = spliced_assay,
            unspliced_assay = unspliced_assay,
            reduction = reduction,
            name = name,
            max_epochs = max_epochs,
            lam = lam,
            lam2 = lam2,
            batch_size = batch_size,
            seed = seed,
            backend = backend,
            python = python
        ),
        outputs = list(
            analysis = "velocity",
            velocity = name,
            assay = velocity_assay
        )
    )

    sce
}

sclet_prepare_regvelo_prior <- function(grn, genes, regulators = NULL) {
    genes <- as.character(genes)

    if (is.matrix(grn) || methods::is(grn, "Matrix")) {
        W <- as.matrix(grn)
        if (is.null(rownames(W)) || is.null(colnames(W))) {
            stop("Matrix `grn` must have rownames as targets and colnames as regulators.")
        }
        W[is.na(W)] <- 0
        keep_targets <- intersect(genes, rownames(W))
        if (is.null(regulators)) {
            regulators <- colnames(W)
        }
        regulators <- intersect(as.character(regulators), genes)
        regulators <- intersect(regulators, colnames(W))
        W <- W[keep_targets, regulators, drop = FALSE]
        return(list(W = W, genes = rownames(W), regulators = colnames(W)))
    }

    if (!is.data.frame(grn)) {
        stop("`grn` must be a matrix-like object or a data.frame edge table.")
    }

    required <- c("target", "regulator")
    if (!all(required %in% colnames(grn))) {
        stop("Data-frame `grn` must contain columns: target, regulator.")
    }
    if (!"weight" %in% colnames(grn)) {
        grn$weight <- 1
    }

    grn$target <- as.character(grn$target)
    grn$regulator <- as.character(grn$regulator)
    grn$weight <- as.numeric(grn$weight)
    grn$weight[is.na(grn$weight)] <- 0
    grn <- grn[grn$target %in% genes & grn$regulator %in% genes, , drop = FALSE]

    targets <- intersect(genes, unique(grn$target))
    if (is.null(regulators)) {
        regulators <- unique(grn$regulator)
    }
    regulators <- intersect(as.character(regulators), genes)
    regulators <- intersect(regulators, unique(grn$regulator))

    W <- matrix(0, nrow = length(targets), ncol = length(regulators),
                dimnames = list(targets, regulators))
    if (nrow(grn) && length(targets) && length(regulators)) {
        grn <- grn[grn$target %in% targets & grn$regulator %in% regulators, , drop = FALSE]
        idx <- cbind(match(grn$target, targets), match(grn$regulator, regulators))
        W[idx] <- grn$weight
    }

    list(W = W, genes = rownames(W), regulators = colnames(W))
}

sclet_gene_cell_matrix <- function(mat, rownames_target, colnames_target, features) {
    out <- Matrix::Matrix(0, nrow = length(rownames_target), ncol = length(colnames_target), sparse = TRUE)
    rownames(out) <- rownames_target
    colnames(out) <- colnames_target
    if (is.null(mat)) {
        return(out)
    }
    mat <- sclet_as_dgCMatrix(mat)
    expected_cell_gene <- c(length(colnames_target), length(features))
    expected_gene_cell <- rev(expected_cell_gene)
    if (identical(dim(mat), expected_cell_gene)) {
        mat <- Matrix::t(mat)
    } else if (!identical(dim(mat), expected_gene_cell)) {
        stop(
            "Unexpected RegVelo velocity matrix dimensions: got ",
            paste(dim(mat), collapse = " x "),
            ", expected cells x genes (", paste(expected_cell_gene, collapse = " x "),
            ") or genes x cells (", paste(expected_gene_cell, collapse = " x "), ")."
        )
    }
    rownames(mat) <- features
    colnames(mat) <- colnames_target
    out[features, colnames_target] <- mat
    out
}

