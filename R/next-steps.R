sclet_gate_label <- c(
    de = "differential expression",
    enrichment = "enrichment",
    integration = "batch integration",
    annotation = "cell-type annotation",
    trajectory = "trajectory inference",
    velocity = "RNA velocity",
    fate = "cell fate",
    fate_drivers = "fate drivers",
    communication = "cell-cell communication",
    milo = "Milo neighbourhoods",
    rare_cell = "rare-cell detection",
    cnv = "CNV inference",
    spatial = "spatial analysis",
    multimodal = "multimodal (ADT)"
)
sclet_optional_gates <- c("integration", "annotation", "velocity", "fate",
    "fate_drivers", "cnv", "spatial", "multimodal", "milo")
# Friendlier English labels for the console only. Machine fields keep the
# canonical gate/label so code and agents still see stable ids.
sclet_gate_print_label <- c(
    de = "differential expression", enrichment = "functional enrichment",
    integration = "batch integration", annotation = "cell-type annotation",
    trajectory = "trajectory inference", velocity = "RNA velocity",
    fate = "cell fate", fate_drivers = "fate-driver summary",
    communication = "cell-cell communication", milo = "neighbourhood differential abundance",
    rare_cell = "rare-cell detection", cnv = "copy-number variation",
    spatial = "spatial analysis", multimodal = "multimodal (ADT/ATAC)"
)
# Short reasons for the home-screen print; the full gate question stays in
# str(x) and in x$gates[[gate]]$questions.
sclet_gate_short_hint <- c(
    de = "needs groups or an identity", enrichment = "needs a DE result",
    integration = "needs a batch column", annotation = "needs a reference",
    trajectory = "needs clusters + a start", velocity = "needs spliced/unspliced",
    fate = "needs velocity", fate_drivers = "needs a fate result",
    communication = "needs sender/receiver groups", milo = "needs PCA + design",
    rare_cell = "needs a cluster column", cnv = "needs a reference",
    spatial = "needs spatial data", multimodal = "needs an ADT assay"
)

#' Aggregate navigator: what can I do with this object next?
#'
#' `Next()` (alias `Doctor()`) collects the object status, recorded checks,
#' every `check_*_readiness()` gate, the active design audit and the open
#' issues from [CheckAnalysis()] into one bounded summary. The returned object
#' is fully structured for code and AI callers; printing it gives a short
#' human-readable brief. Actions are grouped into *start here*, *ready to
#' run*, *needs your input* and *can wait*, so an optional mainline never
#' buries the first step.
#'
#' @param object A `SingleCellExperiment`.
#' @param max_recommendations Maximum number of suggestions to keep per group in
#'   the structured result. The printed view is intentionally shorter.
#' @param depth `"quick"` (default) skips readiness gates that must load an
#'   optional backend just to answer; `"full"` runs all gates.
#' @details `Doctor()` is an alias for `Next()`. The printed view is bounded;
#'   the full set is always in `x$recommendations_all`.
#' @return A `sclet_next_summary` list.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
#' n <- Next(sce)
#' n$recommendations_all
Next <- function(object, max_recommendations = 5L, depth = c("quick", "full")) {
    if (!methods::is(object, "SingleCellExperiment")) {
        stop("`object` must be a SingleCellExperiment.", call. = FALSE)
    }
    depth <- match.arg(depth)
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
    # These two gates must load an optional backend (SpatialExperiment, TxDb)
    # just to answer; quick mode reports them as deferred instead.
    heavy_gates <- c("check_spatial_readiness", "check_cnv_readiness")
    run_gate <- function(nm) {
        fn <- get(nm, envir = asNamespace("sclet"))
        # Readiness probes may load optional backends; their startup banners
        # must not pollute the recommended first door.
        res <- tryCatch(suppressPackageStartupMessages(fn(object)),
            error = function(e) {
                list(status = "error", questions = conditionMessage(e),
                    blocked_actions = character())
            })
        label <- sub("^check_", "", sub("_readiness$", "", nm))
        list(gate = label,
            label = as.character(sclet_gate_label[label] %||% label)[[1L]],
            status = as.character(res$status %||% "unknown")[[1L]],
            blocked = as.character(res$blocked_actions %||% character()),
            questions = as.character(res$questions %||% character()))
    }
    gates <- lapply(gate_names, function(nm) {
        label <- sub("^check_", "", sub("_readiness$", "", nm))
        if (identical(depth, "quick") && nm %in% heavy_gates) {
            return(list(gate = label,
                label = as.character(sclet_gate_label[label] %||% label)[[1L]],
                status = "deferred_quick_mode", blocked = character(),
                questions = character()))
        }
        run_gate(nm)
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

    avail <- status$available %||% list()
    start_here <- character()
    if (!"logcounts" %in% (avail$assays %||% character())) {
        # One first action should do the most work. RunBasicWorkflow already
        # gives normalization, graph, clustering and UMAP on the standard path.
        start_here <- c(start_here, "Run RunBasicWorkflow(sce)")
    } else if (!length(avail$graphs %||% list())) {
        start_here <- c(start_here,
            "Build a neighbour graph (FindNeighbors or rerun RunBasicWorkflow).")
    }
    is_ready <- function(g) identical(g$status, "ready_for_diagnostic") ||
        identical(g$status, "ready")
    ready_to_run <- vapply(gates[vapply(gates, is_ready, logical(1L))],
        `[[`, character(1L), "label")
    needs_input <- character()
    optional_later <- character()
    for (g in gates) {
        if (is_ready(g)) next
        if (length(g$questions) == 0L) next
        line <- paste0(g$label, ": ", g$questions[[1L]])
        if (g$gate %in% sclet_optional_gates) {
            optional_later <- c(optional_later, line)
        } else {
            needs_input <- c(needs_input, line)
        }
    }
    recorded_checks <- if (nrow(open_checks)) {
        paste0("Review recorded checks: ",
            paste(open_checks$check, collapse = ", "), ".")
    } else character()

    recommendations_all <- unique(c(start_here,
        if (length(ready_to_run)) {
            paste0("Ready to run: ", paste(ready_to_run, collapse = ", "), ".")
        },
        needs_input, optional_later, recorded_checks))
    cap <- function(x) {
        out <- utils::head(unique(x), max_recommendations)
        list(shown = out,
            omitted = max(0L, length(unique(x)) - length(out)))
    }
    start_cap <- cap(start_here)
    needs_cap <- cap(needs_input)
    optional_cap <- cap(optional_later)
    all_cap <- utils::head(recommendations_all, max_recommendations)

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
        recommendations = all_cap,
        recommendations_all = recommendations_all,
        n_recommendations_omitted = max(0L,
            length(recommendations_all) - length(all_cap)),
        recommendation_groups = list(
            start_here = start_cap$shown,
            start_here_omitted = start_cap$omitted,
            ready_to_run = ready_to_run,
            needs_input = needs_cap$shown,
            needs_input_total = length(needs_input),
            needs_input_omitted = needs_cap$omitted,
            optional_later = optional_cap$shown,
            optional_later_total = length(optional_later),
            optional_later_omitted = optional_cap$omitted,
            recorded_checks = recorded_checks
        )
    ), class = c("sclet_next_summary", "list"))
}

#' @rdname Next
#' @export
Doctor <- Next

print_group <- function(title, items, omitted, total = NULL) {
    if (!length(items)) return(invisible(NULL))
    heading <- title
    if (!is.null(total)) heading <- paste0(heading, " (", total, ")")
    cat(heading, ":\n", sep = "")
    cat(paste0("  - ", items), sep = "\n")
    cat("\n")
    if (omitted > 0L) {
        cat("  ... and ", omitted, " more (str(x) has every item)\n", sep = "")
    }
    invisible(NULL)
}

#' @export
print.sclet_next_summary <- function(x, ...) {
    s <- x$object_summary
    # Home screen: one identity line, one design line, then short actionable
    # rows. Full gate questions and all actions stay in the object.
    cat("sclet: ", s$n_genes, " genes x ", s$n_cells, " cells",
        " | assays: ", paste(s$assays, collapse = ", "),
        " | plots: ", if (length(s$reductions)) paste(s$reductions, collapse = ", ") else "none",
        "\n", sep = "")
    d <- x$design
    if (is.null(d)) {
        cat("Design: not audited\n")
    } else {
        verdict <- switch(d$verdict,
            identifiable = "identifiable",
            identifiable_within = "identifiable within a stratum",
            not_identifiable = "not identifiable",
            d$verdict)
        cat("Design: ", verdict,
            if (!is.na(d$unit)) paste0(" (unit: ", d$unit, ")") else "",
            if (identical(d$verdict, "not_identifiable")) " - do not read a group difference as an effect" else "",
            "\n", sep = "")
    }
    g <- x$recommendation_groups
    if (length(g$start_here)) {
        cat("Start here:\n  - ", g$start_here[[1L]], "\n\n", sep = "")
    }
    print_label <- function(label) {
        gate <- names(sclet_gate_print_label)[
            match(label, sclet_gate_print_label)]
        if (is.na(gate)) {
            gate <- names(sclet_gate_label)[match(label, sclet_gate_label)]
        }
        if (is.na(gate)) label else as.character(sclet_gate_print_label[gate] %||% label)[[1L]]
    }
    ready_print <- vapply(g$ready_to_run, print_label, character(1L))
    cat("Ready to run: ",
        if (length(ready_print)) paste(ready_print, collapse = ", ") else "none",
        "\n\n", sep = "")
    gates <- x$gates
    is_ready <- function(gg) identical(gg$status, "ready_for_diagnostic") ||
        identical(gg$status, "ready")
    blocked <- Filter(function(gg) !is_ready(gg) && length(gg$questions), gates)
    core <- Filter(function(gg) !gg$gate %in% sclet_optional_gates, blocked)
    optional <- Filter(function(gg) gg$gate %in% sclet_optional_gates, blocked)
    short_line <- function(gg) {
        # Show the gate's real first question, truncated to one line. The
        # static hint alone could hide the actual fix (e.g. one population
        # needs re-clustering, not a new group column).
        reason <- if (length(gg$questions)) {
            as.character(gg$questions[[1L]])
        } else {
            as.character(sclet_gate_short_hint[[gg$gate]] %||% "check inputs")
        }
        reason <- gsub("\\s+", " ", trimws(reason))
        if (nchar(reason) > 90L) {
            reason <- paste0(substr(reason, 1L, 87L), "...")
        }
        plain <- as.character(sclet_gate_print_label[gg$gate] %||% gg$label)[[1L]]
        paste0("  - ", plain, ": ", reason)
    }
    if (length(core)) {
        shown <- utils::head(core, 2L)
        cat("Needs your input (", length(core), "):\n", sep = "")
        cat(vapply(shown, short_line, character(1L)), sep = "\n")
        cat("\n")
        if (length(core) > length(shown)) {
            cat("  ... and ", length(core) - length(shown),
                " more\n", sep = "")
        }
    }
    if (length(optional)) {
        # Optional mainlines are not the first decision. Show only the count
        # on the home screen; str(x) lists them when the user wants to choose.
        cat("Can wait: ", length(optional),
            " optional mainlines (str(x) to list)\n", sep = "")
    }
    if (length(g$recorded_checks)) {
        cat("Recorded checks:\n  - ", g$recorded_checks, "\n", sep = "")
    }
    cat("More: str(x) or ?sclet-api for the full map.\n")
    invisible(x)
}
