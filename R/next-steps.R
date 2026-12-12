#' Aggregate navigator: what can I do with this object next?
#'
#' `Next()` (alias `Doctor()`) collects the object status, recorded checks,
#' every `check_*_readiness()` gate, the active design audit and the open
#' issues from [CheckAnalysis()] into one bounded summary. The returned object
#' is fully structured for code and AI callers; printing it gives a short
#' human-readable brief with concrete next actions.
#'
#' @param object A `SingleCellExperiment`.
#' @param max_recommendations Maximum number of suggested next steps to keep.
#' @details `Doctor()` is an alias for `Next()`.
#' @return A `sclet_next_summary` list.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
#' n <- Next(sce)
#' n$recommendations
Next <- function(object, max_recommendations = 5L) {
    if (!methods::is(object, "SingleCellExperiment")) {
        stop("`object` must be a SingleCellExperiment.", call. = FALSE)
    }
    status <- Status(object)
    checks <- CheckAnalysis(object)
    check_rows <- if (is.data.frame(checks)) checks else as.data.frame(checks)
    open_checks <- if (nrow(check_rows)) {
        check_rows[as.character(check_rows$status) != "ok", , drop = FALSE]
    } else check_rows

    gate_names <- c(
        "check_de_readiness", "check_enrichment_readiness",
        "check_integration_readiness", "check_annotation_readiness",
        "check_trajectory_readiness", "check_velocity_readiness",
        "check_fate_readiness", "check_fate_drivers_readiness",
        "check_communication_readiness", "check_milo_readiness",
        "check_rare_cell_readiness", "check_cnv_readiness",
        "check_spatial_readiness", "check_multimodal_readiness"
    )
    gates <- lapply(gate_names, function(nm) {
        fn <- get(nm, envir = asNamespace("sclet"))
        res <- tryCatch(fn(object), error = function(e) {
            list(status = "error", questions = conditionMessage(e),
                blocked_actions = character())
        })
        label <- sub("^check_", "", sub("_readiness$", "", nm))
        list(gate = label, status = as.character(res$status %||% "unknown")[[1L]],
            blocked = as.character(res$blocked_actions %||% character()),
            questions = as.character(res$questions %||% character()))
    })
    names(gates) <- vapply(gates, `[[`, character(1L), "gate")

    design <- tryCatch(GetDesignAudit(object), error = function(e) NULL)
    design_summary <- if (is.null(design)) NULL else list(
        verdict = as.character(design$verdict %||% "")[[1L]],
        unit = as.character(design$unit %||% NA_character_)[[1L]],
        within = as.character(design$within %||% NA_character_)[[1L]],
        n_confounders = if (is.data.frame(design$confounders)) {
            nrow(design$confounders)
        } else 0L
    )

    recommendations <- character()
    avail <- status$available %||% list()
    if (!"logcounts" %in% (avail$assays %||% character())) {
        recommendations <- c(recommendations,
            "Run RunBasicWorkflow(sce) to normalize the object.")
    }
    if (!length(avail$graphs %||% list())) {
        recommendations <- c(recommendations,
            "Build a neighbour graph (RunBasicWorkflow or FindNeighbors).")
    }
    ready <- vapply(gates, function(g) identical(g$status, "ready_for_diagnostic") ||
        identical(g$status, "ready"), logical(1L))
    if (any(ready)) {
        recommendations <- c(recommendations, paste0("Ready to run: ",
            paste(names(gates)[ready], collapse = ", "), "."))
    }
    for (g in gates) {
        if (length(g$questions) && !identical(g$status, "ready_for_diagnostic") &&
            !identical(g$status, "ready")) {
            recommendations <- c(recommendations,
                paste0("Resolve ", g$gate, ": ", g$questions[[1L]]))
        }
    }
    if (nrow(open_checks)) {
        recommendations <- c(recommendations, paste0("Review recorded checks: ",
            paste(open_checks$check, collapse = ", "), "."))
    }
    recommendations <- utils::head(unique(recommendations), max_recommendations)

    structure(list(
        object_summary = list(
            n_genes = nrow(object), n_cells = ncol(object),
            assays = avail$assays %||% character(),
            reductions = avail$reductions %||% character(),
            graphs = avail$graphs %||% character(),
            active = status$active %||% list(),
            n_commands = status$n_commands %||% 0L
        ),
        checks = check_rows,
        gates = gates,
        design = design_summary,
        recommendations = recommendations
    ), class = c("sclet_next_summary", "list"))
}

#' @rdname Next
#' @export
Doctor <- Next

#' @export
print.sclet_next_summary <- function(x, ...) {
    s <- x$object_summary
    cat("sclet: ", s$n_genes, " genes x ", s$n_cells, " cells\n", sep = "")
    cat("Assays: ", paste(s$assays, collapse = ", "), "\n", sep = "")
    cat("Plots: ", if (length(s$reductions)) paste(s$reductions, collapse = ", ") else "none",
        "\n", sep = "")
    ready <- vapply(x$gates, function(g) identical(g$status, "ready_for_diagnostic") ||
        identical(g$status, "ready"), logical(1L))
    cat("Ready:", if (any(ready)) paste(names(x$gates)[ready], collapse = ", ") else "none",
        "\n")
    if (length(x$recommendations)) {
        cat("Next:\n")
        cat(paste0("  - ", x$recommendations), sep = "\n")
        cat("\n")
    }
    cat("Full detail: str(x)\n")
    invisible(x)
}
