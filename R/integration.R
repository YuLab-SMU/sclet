
# Which design columns is this batch column (nearly) collinear with? The same
# minority-share rule the identifiability check uses: a level holding a real
# share of the cells but almost none of one level of another column means the
# two contrasts are the same contrast.
sclet_batch_confounders <- function(object, batch) {
    cd <- SummarizedExperiment::colData(object)
    if (!batch %in% colnames(cd)) {
        return(data.frame(column = character(), level = character(), share = numeric(),
            minority_share = numeric(), batch_level = character(),
            stringsAsFactors = FALSE))
    }
    b <- as.character(cd[[batch]])
    if (anyNA(b) || length(unique(b)) < 2L || length(unique(b)) > 50L) {
        return(data.frame(column = character(), level = character(), share = numeric(),
            minority_share = numeric(), batch_level = character(),
            stringsAsFactors = FALSE))
    }
    candidates <- setdiff(colnames(cd), batch)
    candidates <- candidates[!grepl(paste0(
        "clust|cluster|label|annot|ident|cell_?type|^type$|",
        "multiplets|doublet|singlet|ambient|qc|ncount|nfeature|percent|mito|ribo|",
        "phase|cycle|size_?factor|is_"), candidates, ignore.case = TRUE)]
    out <- list()
    reported <- list()
    for (col in candidates) {
        x <- as.character(cd[[col]])
        if (anyNA(x) || length(unique(x)) < 2L || length(unique(x)) > 50L) next
        if (any(vapply(reported, identical, logical(1L), x))) next
        tab <- table(x, b)
        if (ncol(tab) < 2L) next
        share <- rowSums(tab) / sum(tab)
        minority <- apply(tab, 1L, function(row) min(row) / max(sum(row), 1))
        hit <- which(share >= 0.02 & minority < 0.02)
        if (!length(hit)) next
        reported[[length(reported) + 1L]] <- x
        out[[length(out) + 1L]] <- data.frame(column = col, level = names(hit),
            share = as.numeric(share[hit]),
            minority_share = as.numeric(minority[hit]),
            batch_level = colnames(tab)[apply(tab[hit, , drop = FALSE], 1L, which.min)],
            stringsAsFactors = FALSE)
    }
    if (!length(out)) {
        return(data.frame(column = character(), level = character(), share = numeric(),
            minority_share = numeric(), batch_level = character(),
            stringsAsFactors = FALSE))
    }
    do.call(rbind, out)
}

#' Run Integration
#' 
#' Unified entry point for batch correction and integration methods.
#' 
#' @title RunIntegration
#' @param object A SingleCellExperiment object
#' @param method Integration method to use. Currently supports "fastMNN", "Harmony", and "scVI".
#' @param batch The column name in colData representing the batch variable.
#' @param features Features to use for integration. If NULL, automatically uses VariableFeatures.
#' @param layer Layer to use for expression-based integration (e.g. fastMNN). If NULL, uses DefaultLayer.
#' @param reduction Reduction to use for reduction-based integration (e.g. Harmony). If NULL, the computation space is used (PCA or an integrated embedding; never a UMAP/tSNE display embedding).
#' @param name Integration record id. Defaults to the method name.
#' @param seed integer seed for the stochastic backends. `harmony::RunHarmony()`
#' @param allow_confounded_batch Record the correction even when `batch` is collinear
#'   with a design column. Defaults to `FALSE`, which refuses: correcting such a
#'   batch also corrects the design column.
#' @param device Which device the torch-backed methods use: `"auto"` (the
#'   default), `"cpu"`, or `"cuda"`. `"auto"` uses the GPU when one is usable
#'   and falls back to CPU otherwise; the analysis record says which one ran.
#'   Only `method = "scVI"` has a torch backend. A session-wide default can be
#'   set with `options(sclet.python.device = )` or `SCLET_PYTHON_DEVICE`.
#' and scVI's training both initialise from random numbers, so the same input
#' otherwise returns a different embedding on each call; the seed is recorded
#' with the integration state so the route can actually be reproduced.
#' fastMNN is deterministic and ignores it.
#' @param engine Execution engine for `method = "scVI"`: `"pywork"` (default,
#'   a detached file-contract job via the pywork package; requires `pywork`
#'   installed) or `"basilisk"` (the in-process reticulate callback, kept
#'   as a fallback during migration). Only scVI supports engine selection;
#'   fastMNN and Harmony are pure R and ignore the default.
#' @param epochs Maximum training epochs for scVI. `NULL` (default) keeps
#'   scvi-tools' own heuristic, identical on both engines.
#' @param ... Additional arguments passed to the underlying integration functions.
#' @return A SingleCellExperiment object with integration results recorded.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' sce <- RunPCA(sce, n_pcs = 5)
#' colData(sce)$batch <- rep(c("b1", "b2"), length.out = ncol(sce))
#' \dontrun{
#' # needs the 'harmony' Suggests package (scVI also needs a Python environment)
#' sce <- RunIntegration(sce, method = "Harmony", batch = "batch")
#' SingleCellExperiment::reducedDimNames(sce)
#' }
RunIntegration <- function(object, method = c("fastMNN", "Harmony", "scVI"), batch = NULL, features = NULL, layer = NULL, reduction = NULL, name = NULL, seed = 1L, device = NULL, allow_confounded_batch = FALSE, engine = c("pywork", "basilisk"), epochs = NULL, ...) {
    method <- match.arg(method)
    engine_explicit <- !missing(engine)
    engine <- match.arg(engine)
    # fastMNN / Harmony are pure R: the new default engine must not turn
    # into an error for callers that never asked for an engine.
    if (engine_explicit && !identical(engine, "basilisk") &&
        !identical(method, "scVI")) {
        stop("`engine` is currently only supported for method = \"scVI\".",
             call. = FALSE)
    }
    if (!identical(method, "scVI")) engine <- "basilisk"
    
    if (is.null(batch)) {
        # Batch is a design role, and the AI layer refuses design-gated actions
        # until the role is declared (ConfirmAIDesignSemantics). Point at that
        # rather than only saying a name is missing, so the caller learns the
        # channel it has to go through.
        stop(
            "`batch` must name the colData column that is the technical batch. ",
            "If you are driving this through the AI layer, declare the role first ",
            "with ConfirmAIDesignSemantics(object, design = list(batch = \"<column>\")), ",
            "or see check_integration_readiness() for what is missing.",
            call. = FALSE
        )
    }
    
    if (!batch %in% colnames(SummarizedExperiment::colData(object))) {
        available <- colnames(SummarizedExperiment::colData(object))
        stop("Batch column '", batch, "' not found in colData. Available columns: ",
            paste(utils::head(available, 12L), collapse = ", "),
            if (length(available) > 12L) ", ..." else "",
            ". Add it with `colData(sce)$", batch, " <- ...` or pass an existing column.",
            call. = FALSE)
    }

    # A batch correction is only meaningful when the batch is separable from the
    # biology. When the batch column is (nearly) collinear with a design column,
    # "correcting the batch" also removes that column's effect -- on Kang IFNB
    # every stim cell came from one 10x library and almost every control from
    # another, so the correction would have taken the treatment with it
    # (2026-12-05; see the identifiability experiment).
    confounded <- sclet_batch_confounders(object, batch)
    if (nrow(confounded) && !isTRUE(allow_confounded_batch)) {
        sclet_ai_error(
            "sclet_batch_confounded",
            paste0(
                "`", batch, "` is confounded with ",
                paste(unique(confounded$column), collapse = ", "),
                ": ", paste(sprintf("`%s` = %s is %d%% of the cells and %d%% of them are in `%s` = %s",
                    confounded$column, confounded$level,
                    round(confounded$share * 100),
                    round(confounded$minority_share * 100),
                    batch, confounded$batch_level), collapse = "; "),
                ". Correcting this column also corrects that one, so the effect ",
                "cannot be separated from the batch. Compare within the ",
                "identifiable stratum instead (AuditDesign() names it), or pass ",
                "allow_confounded_batch = TRUE to record the correction anyway."
            ),
            parent = NULL
        )
    }
    
    if (is.null(name)) {
        name <- tolower(method)
    }
    
    if (method == "fastMNN") {
        # fastMNN uses BatchRemover internally
        # Prepare inputs
        source <- sclet_resolve_expression_source(object, layer = layer, context = "RunIntegration(fastMNN)")
        
        # BatchRemover uses 'sce$batch' if batch is a vector, or looks for it
        # Actually BatchRemover expects `batch` as a vector or NULL. If NULL, it uses sce$batch.
        batch_vec <- SummarizedExperiment::colData(object)[[batch]]
        
        # Run BatchRemover
        object <- BatchRemover(sce = object, batch = batch_vec, HVG = features, assay.type = source$assay, name = name, ...)
        
    } else if (method == "Harmony") {
        if (!requireNamespace("harmony", quietly = TRUE)) {
            stop("Package 'harmony' is required. Please install it.")
        }
        
        if (is.null(reduction)) {
            # the computation space (PCA or an integrated embedding), never the
            # active display embedding: after PCA -> UMAP this used to
            # integrate the 2-D UMAP.
            reduction <- sclet_default_compute_reduction(object, error = FALSE)
        }
        if (is.null(reduction) || !reduction %in% SingleCellExperiment::reducedDimNames(object)) {
            reduction <- "PCA"
        }
        if (!reduction %in% SingleCellExperiment::reducedDimNames(object)) {
            object <- RunPCA(
                object,
                subset_row = features,
                layer = layer
            )
            reduction <- "PCA"
        }
        
        reduction_state <- sclet_get_state_record(object, "reduction", tolower(reduction))

        # RunHarmony.SingleCellExperiment operates on the "PCA" reducedDim and
        # does not accept Seurat-style `reduction=` arguments. If the user asks
        # for another source reduction, temporarily mirror it into "PCA".
        had_pca <- "PCA" %in% SingleCellExperiment::reducedDimNames(object)
        original_pca <- if (had_pca) SingleCellExperiment::reducedDim(object, "PCA") else NULL
        if (!identical(reduction, "PCA")) {
            SingleCellExperiment::reducedDim(object, "PCA") <- SingleCellExperiment::reducedDim(object, reduction)
        }

        object <- sclet_with_seed(seed, {
            harmony::RunHarmony(
                object,
                group.by.vars = batch,
                reduction.save = "HARMONY",
                ...
            )
        })

        if (!identical(reduction, "PCA")) {
            if (had_pca) {
                SingleCellExperiment::reducedDim(object, "PCA") <- original_pca
            } else {
                SingleCellExperiment::reducedDim(object, "PCA") <- NULL
            }
        }
        
        # Register integration state
        # Harmony outputs a reduction, not a layer
        object <- sclet_set_analysis_state(
            object = object,
            type = "integration",
            id = name,
            method = "harmony::RunHarmony",
            inputs = list(
                reduction = reduction,
                layer = if (!is.null(reduction_state)) reduction_state$inputs$layer else NULL,
                batch = batch
            ),
            artifacts = list(
                reduction = "HARMONY"
            ),
            params = list(
                seed = seed
            ),
            summary = list(
                batch_var = batch,
                n_components = ncol(SingleCellExperiment::reducedDim(object, "HARMONY"))
            )
        )
        
        # Register it as a reduction state as well, so downstream tools like RunUMAP can trace it
        object <- sclet_set_analysis_state(
            object = object,
            type = "reduction",
            id = "harmony",
            method = "harmony::RunHarmony",
            inputs = list(
                reduction = reduction,
                layer = if (!is.null(reduction_state)) reduction_state$inputs$layer else NULL,
                integration = name
            ),
            artifacts = list(
                reduction = "HARMONY"
            ),
            summary = list(
                n_components = ncol(SingleCellExperiment::reducedDim(object, "HARMONY"))
            )
        )
        
        object <- sclet_set_active_reduction(object, "HARMONY")
        
        object <- sclet_log_command(
            object,
            "RunIntegration",
            params = list(method = method, batch = batch, reduction = reduction, seed = seed),
            outputs = list(integration = name, reduction = "HARMONY")
        )
    } else if (method == "scVI") {
        if (identical(engine, "basilisk") &&
            !requireNamespace("sclet.backends", quietly = TRUE)) {
            stop("Package 'sclet.backends' is required for scVI.")
        }
        if (identical(engine, "pywork") &&
            !requireNamespace("pywork", quietly = TRUE)) {
            stop("Package 'pywork' is required for engine = \"pywork\".")
        }
        if (!requireNamespace("zellkonverter", quietly = TRUE)) {
            stop("Package 'zellkonverter' is required for scVI.")
        }

        # Determine features
        if (is.null(features)) {
            features <- VariableFeatures(object)
        }
        if (length(features) == 0) {
            stop("No VariableFeatures found. Please provide 'features' or run FindVariableFeatures.")
        }

        # scVI typically uses raw counts.
        if (!"counts" %in% SummarizedExperiment::assayNames(object)) {
            stop("Assay 'counts' is required for scVI.")
        }

        batch_vec <- as.character(SummarizedExperiment::colData(object)[[batch]])

        message("Running scVI via ", engine, "...")

        # The CPU environment is the default; the GPU one is only used when the
        # caller asks for it and it can actually see a card. Both run the same
        # callback -- scvi-tools takes the accelerator as an argument, so the
        # only difference is which interpreter runs it.
        # `device` defaults to "auto": when a card is visible this runs on it.
        # The scVI environment carries CPU-only torch, so a CUDA step uses the
        # dedicated GPU environment when that is the one that can see a card;
        # an explicit "cuda" with nothing available is an error, not a silent
        # fall back to the CPU.
        requested <- sclet_ai_device(device)
        env <- "sclet_scvi_env"
        accelerator <- "cpu"
        if (identical(requested, "cuda")) {
            gpu_env <- sclet_gpu_env_for("sclet_scvi_env")
            if (is.null(gpu_env)) {
                sclet_ai_error(
                    "sclet_gpu_unavailable",
                    paste(
                        "device = \"cuda\" was requested but no sclet environment can see a device.",
                        "Run sclet_gpu_status() to see what it found.",
                        "Build the environment once with sclet_env_path(\"sclet_gpu_env\", create = TRUE),",
                        "or use device = \"cpu\"."
                    )
                )
            }
            env_name <- gpu_env
            env <- gpu_env
            accelerator <- "gpu"
        }
        if (!exists("env_name", inherits = FALSE)) {
            env_name <- "sclet_scvi_env"
        }

        if (identical(engine, "pywork")) {
            # pywork engine: the scVI adapter lives in this package
            # (R/pywork-scvi.R + inst/adapters/scvi_job.py); pywork supplies
            # only the job runtime and the file contract.
            object <- sclet_pywork_run_scvi(
                object,
                batch = batch,
                features = features,
                env = env_name,
                epochs = epochs,
                seed = seed,
                device = if (identical(accelerator, "gpu")) "cuda" else "cpu",
                name = "scVI"
            )
            latent <- SingleCellExperiment::reducedDim(object, "scVI")
        } else {
            # Subset to HVG genes and keep only counts assay
            sce_sub <- object[features, ]
            SummarizedExperiment::assays(sce_sub) <- SummarizedExperiment::assays(sce_sub)["counts"]
            # Strip colData / rowData columns to avoid h5py type errors on write
            SummarizedExperiment::colData(sce_sub) <- SummarizedExperiment::colData(sce_sub)[, 0, drop = FALSE]
            SummarizedExperiment::rowData(sce_sub) <- SummarizedExperiment::rowData(sce_sub)[, 0, drop = FALSE]
            # Also strip metadata (sclet state records may contain datetime objects)
            S4Vectors::metadata(sce_sub) <- list()

            # Write to H5AD to bypass dgCMatrix -> scipy conversion issues
            tmp_h5ad <- tempfile(fileext = ".h5ad")
            on.exit(unlink(tmp_h5ad), add = TRUE)
            message("Writing H5AD for scVI...")
            zellkonverter::writeH5AD(sce_sub, tmp_h5ad)

            message("(First run will take several minutes to set up the Python environment)")

            latent <- sclet_basilisk_run(
            env,
            function(h5ad_path, batches, seed = NULL, accelerator = "cpu", epochs = NULL, ...) {
            scvi <- reticulate::import("scvi")
            ad <- reticulate::import("anndata")
            pl <- reticulate::import("pytorch_lightning")

            adata <- ad$read_h5ad(h5ad_path)
            adata$obs[["batch"]] <- batches

            scvi$model$SCVI$setup_anndata(adata, batch_key = "batch")
            # Without a seed the training is random, so the same input returns a
            # different latent space on each call and the route cannot be
            # reproduced. `seed` is NOT a constructor argument (measured on
            # scvi-tools 1.4.3 and 1.5.1: neither declares it, and 1.5 rejects it
            # even through **kwargs), so it is set where the library reads it --
            # lightning's global seed -- before the model is constructed.
            if (!is.null(seed)) {
                pl$seed_everything(as.integer(seed))
            }
            model <- scvi$model$SCVI(adata)
            # The accelerator is a training argument, not a global: a GPU model
            # trained on one device is reproducible the same way a CPU one is.
            # max_epochs = NULL keeps scvi-tools' own heuristic, identical to
            # the pywork engine's default.
            model$train(accelerator = accelerator, max_epochs = epochs)

            return(model$get_latent_representation())
        },
            h5ad_path = tmp_h5ad,
            batches = batch_vec,
            seed = seed,
            accelerator = accelerator,
            epochs = epochs
        )

        rownames(latent) <- colnames(object)
        colnames(latent) <- paste0("scVI_", seq_len(ncol(latent)))

        SingleCellExperiment::reducedDim(object, "scVI") <- latent
        }

        # The scVI record names the interpreter and its versions: the same
        # parameters on a different scvi-tools give different latents.
        object <- sclet_record_env_provenance(object, env_name)
        
        # Register integration state
        object <- sclet_set_analysis_state(
            object = object,
            type = "integration",
            id = name,
            method = "scvi-tools",
            inputs = list(
                layer = "counts",
                batch = batch
            ),
            artifacts = list(
                reduction = "scVI"
            ),
            params = list(
                # Which device produced the latent: the same data on a card and
                # on the CPU are not bit-identical, and a reader cannot tell
                # from the numbers.
                device = if (identical(accelerator, "gpu")) "cuda" else "cpu",
                environment = env_name,
                seed = seed,
                engine = engine,
                epochs = epochs
            ),
            summary = list(
                batch_var = batch,
                n_components = ncol(latent)
            )
        )
        
        object <- sclet_set_analysis_state(
            object = object,
            type = "reduction",
            id = "scvi",
            method = "scvi-tools",
            inputs = list(
                layer = "counts",
                integration = name
            ),
            artifacts = list(
                reduction = "scVI"
            ),
            summary = list(
                n_components = ncol(latent)
            )
        )
        
        object <- sclet_set_active_reduction(object, "scVI")
        
        object <- sclet_log_command(
            object,
            "RunIntegration",
            params = list(method = method, batch = batch, seed = seed,
                          engine = engine),
            outputs = list(integration = name, reduction = "scVI")
        )
    }
    
    return(object)
}
