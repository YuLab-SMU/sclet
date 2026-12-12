# An MCP server for external agents: open R code, recorded and checked.
#
# The registry path (ValidateAIPlan/ExecuteAIPlan) lets an agent do only what
# was registered, so its ceiling is our foresight: in the 2026-11-29 PBMC
# comparison the registry arm could not filter cells or sweep a resolution,
# both of which plain Seurat code did in a few lines. Here the agent runs any R
# code in a resident session, and the package does the part a model cannot do
# for itself: it records every step (code, declared parameters, the object diff,
# time) in the object's ledger, checks the ledger afterwards, and renders a
# report whose numbers come from the records. Registry actions stay available as
# tested recipes (`run_action`). Plan: .dev/plan-2026-12-open-code-mcp.md.

# ---- session ---------------------------------------------------------------

sclet_mcp_new_session <- function(objects = list()) {
    session <- new.env(parent = emptyenv())
    # Objects live in an environment whose parent is the global environment,
    # so code run by the agent sees attached packages and can create helper
    # variables that persist between calls, exactly like an R console.
    session$env <- new.env(parent = globalenv())
    for (name in names(objects)) {
        assign(name, objects[[name]], envir = session$env)
    }
    session$seq <- 0L
    session$jobs <- list()
    # The agent's project directory, for resolving the relative paths a step
    # says it wrote. The server's own getwd() is wherever the client launched
    # it, which is not where the agent works (2026-12-04).
    session$project_dir <- NULL
    # The lazy-load database is replaced by an install; a session that survives
    # one then fails with "sclet.rdb is corrupt" at an unrelated call. Pin the
    # version and say what happened instead (2026-12-06).
    session$version <- as.character(utils::packageVersion("sclet"))
    session$project_dir <- session$project_dir %||% NULL
    session
}

sclet_mcp_next_id <- function(session, prefix) {
    session$seq <- session$seq + 1L
    sprintf("%s_%03d_%s", prefix, session$seq, format(Sys.time(), "%Y%m%d%H%M%S"))
}

sclet_mcp_sce_names <- function(session) {
    names <- ls(session$env, all.names = FALSE)
    names[vapply(names, function(n) {
        methods::is(get(n, envir = session$env), "SingleCellExperiment")
    }, logical(1L))]
}

sclet_mcp_get_object <- function(session, name) {
    if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
        stop("`name` must be the name of an object in the session.", call. = FALSE)
    }
    if (!exists(name, envir = session$env, inherits = FALSE)) {
        available <- sclet_mcp_sce_names(session)
        stop("No object named '", name, "' in the session. ",
            if (length(available)) paste0("Objects: ", paste(available, collapse = ", "), ".")
            else "Load one with load_object().", call. = FALSE)
    }
    object <- get(name, envir = session$env)
    if (!methods::is(object, "SingleCellExperiment")) {
        stop("'", name, "' is a ", class(object)[[1L]], ", not a SingleCellExperiment.",
            call. = FALSE)
    }
    object
}

# ---- what changed ----------------------------------------------------------

# The facts about an object that a step can change and a reader needs to see.
sclet_mcp_snapshot <- function(object) {
    state <- tryCatch(sclet_get_state(object), error = function(e) list())
    records <- state$states$records %||% list()
    record_keys <- unlist(lapply(names(records), function(type) {
        if (length(records[[type]])) paste0(type, "::", names(records[[type]]))
    }), use.names = FALSE)
    list(
        cells = colnames(object) %||% as.character(seq_len(ncol(object))),
        n_genes = nrow(object),
        genes = rownames(object) %||% character(),
        coldata = colnames(SummarizedExperiment::colData(object)),
        assays = SummarizedExperiment::assayNames(object),
        reductions = SingleCellExperiment::reducedDimNames(object),
        altexps = SingleCellExperiment::altExpNames(object),
        records = record_keys %||% character(),
        analyses = names(state$analyses %||% list())
    )
}

sclet_mcp_diff <- function(before, after) {
    if (is.null(before)) {
        before <- list(cells = character(), n_genes = 0L, genes = character(),
            coldata = character(), assays = character(), reductions = character(),
            altexps = character(), records = character(), analyses = character())
    }
    list(
        cells_before = length(before$cells),
        cells_after = length(after$cells),
        cells_removed = length(setdiff(before$cells, after$cells)),
        cells_added = length(setdiff(after$cells, before$cells)),
        genes_before = before$n_genes,
        genes_after = after$n_genes,
        genes_removed = length(setdiff(before$genes, after$genes)),
        coldata_added = setdiff(after$coldata, before$coldata),
        coldata_removed = setdiff(before$coldata, after$coldata),
        assays_added = setdiff(after$assays, before$assays),
        assays_removed = setdiff(before$assays, after$assays),
        reductions_added = setdiff(after$reductions, before$reductions),
        reductions_removed = setdiff(before$reductions, after$reductions),
        records_added = setdiff(after$records, before$records),
        analyses_added = setdiff(after$analyses, before$analyses)
    )
}

sclet_mcp_diff_is_empty <- function(diff) {
    diff$cells_removed == 0L && diff$cells_added == 0L && diff$genes_removed == 0L &&
        identical(diff$genes_before, diff$genes_after) &&
        !length(c(diff$coldata_added, diff$coldata_removed, diff$assays_added,
            diff$assays_removed, diff$reductions_added, diff$reductions_removed,
            diff$records_added, diff$analyses_added))
}

sclet_mcp_clip <- function(text, max_chars = 4000L) {
    text <- paste(text, collapse = "\n")
    if (nchar(text) > max_chars) {
        text <- paste0(substr(text, 1L, max_chars),
            "\n... [", nchar(text) - max_chars, " more characters]")
    }
    text
}

# ---- recording -------------------------------------------------------------

# One ai_code record. It goes in the analyses ledger (the state types are a
# closed set; the ledger is where execution and report records already live),
# so GetAnalysisLedger(), the fingerprint and RenderAIReport() all see it.
# A step's params can name files it says it wrote ("export": "results/markers.csv").
# An auditor found a record claiming an export that was not in the delivery
# directory (2026-12-04), so the paths are checked when the step is recorded and
# the answer is stored with it.
sclet_mcp_declared_outputs <- function(params, dir = getwd()) {
    # A step declares its outputs under a name that says so (`export`, `outputs`,
    # `file`, `save`...). Reading every parameter turned `logfc.threshold = 0.25`
    # into a declared file "0.25" and then reported it missing (2026-12-05).
    keys <- names(params %||% list())
    output_keys <- keys[grepl("export|output|^file|files|^path|paths|save|write|^out$",
        keys, ignore.case = TRUE)]
    values <- if (length(output_keys)) {
        unlist(params[output_keys], use.names = FALSE, recursive = TRUE)
    } else {
        unlist(params, use.names = FALSE, recursive = TRUE)
    }
    values <- as.character(values)
    # An alphabetic extension: "markers.csv" is a path, "0.25" is a number.
    likely <- values[grepl("\\.[A-Za-z][A-Za-z0-9]{1,4}$", values) &
        !grepl("^[/~]", values) & nchar(values) < 200L]
    if (!length(likely)) {
        return(NULL)
    }
    stats::setNames(vapply(likely, function(p) file.exists(file.path(dir, p)), logical(1L)),
        likely)
}

sclet_mcp_record_step <- function(object, id, method, code, rationale, params,
    diff, status, seconds, printed, warnings, error, fingerprint_before,
    project_dir = NULL) {
    record <- list(
        id = id,
        type = "ai_code",
        method = method,
        inputs = list(context_fingerprint = fingerprint_before),
        params = params %||% list(),
        artifacts = list(
            code = code,
            rationale = rationale %||% "",
            # Store the same window the tool shows: a later round could not
            # reproduce what the agent actually saw (2026-12-11).
            printed = sclet_mcp_clip(printed, 4000L),
            warnings = as.list(utils::head(unique(warnings), 10L)),
            error = error %||% "",
            declared_outputs = sclet_mcp_declared_outputs(params %||% list(),
                dir = project_dir %||% getwd()),
            working_directory = project_dir %||% getwd()
        ),
        summary = c(
            list(status = status, seconds = round(seconds, 2)),
            diff[c("cells_before", "cells_after", "cells_removed", "cells_added",
                "genes_before", "genes_after", "genes_removed")],
            lapply(diff[c("coldata_added", "coldata_removed", "assays_added",
                "assays_removed", "reductions_added", "reductions_removed",
                "records_added")], function(x) paste(x, collapse = ","))
        ),
        created_at = Sys.time()
    )
    sclet_set_analysis(object, id, record)
}

# Evaluate `code` in the session; record a step on every SingleCellExperiment
# it changed (or on `name` when it failed). Returns a list for the caller.
sclet_mcp_run_code <- function(session, code, name = NULL, rationale = "",
    params = list(), method = "run_r") {
    if (!is.character(code) || !length(code) || !nzchar(paste(code, collapse = ""))) {
        stop("`code` must be R code as a string.", call. = FALSE)
    }
    code <- paste(code, collapse = "\n")
    params <- if (is.list(params)) params else list()
    tracked <- sclet_mcp_sce_names(session)
    before_values <- mget(tracked, envir = session$env)
    before <- lapply(before_values, sclet_mcp_snapshot)
    fingerprints <- lapply(before_values, function(o) {
        tryCatch(GetAnalysisLedger(o)$fingerprint, error = function(e) NA_character_)
    })
    warnings <- character()
    messages <- character()
    error <- NULL
    started <- proc.time()[["elapsed"]]
    printed <- utils::capture.output({
        value <- withCallingHandlers(
            tryCatch(
                withVisible(eval(parse(text = code), envir = session$env)),
                error = function(e) {
                    error <<- conditionMessage(e)
                    NULL
                }
            ),
            warning = function(w) {
                warnings <<- c(warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            },
            message = function(m) {
                messages <<- c(messages, sub("\n$", "", conditionMessage(m)))
                invokeRestart("muffleMessage")
            }
        )
        if (!is.null(value) && isTRUE(value$visible)) {
            print(value$value)
        }
    }, type = "output")
    seconds <- proc.time()[["elapsed"]] - started
    status <- if (is.null(error)) "completed" else "failed"

    if (!is.null(error)) {
        # A failed call leaves the session as it was: put back every object
        # that existed and changed, so a half-done step is not mistaken for a
        # result.
        for (n in tracked) assign(n, before_values[[n]], envir = session$env)
        # A failing step may have created a new SCE. Leaving it in the session
        # contradicts the "left as they were" contract and lets an agent build
        # on an object the ledger never recorded (2026-12-10).
        created <- setdiff(sclet_mcp_sce_names(session), tracked)
        if (length(created)) {
            rm(list = created, envir = session$env)
        }
    }

    after_names <- sclet_mcp_sce_names(session)
    targets <- if (is.null(error)) after_names else intersect(name %||% character(), after_names)
    recorded <- list()
    for (n in targets) {
        object <- get(n, envir = session$env)
        diff <- sclet_mcp_diff(before[[n]], sclet_mcp_snapshot(object))
        if (is.null(error) && n %in% tracked && sclet_mcp_diff_is_empty(diff) &&
            !identical(n, name)) {
            next
        }
        id <- sclet_mcp_next_id(session, "ai_code")
        object <- sclet_mcp_record_step(object, id, method, code, rationale, params,
            diff, status, seconds, c(printed, messages), warnings, error,
            fingerprints[[n]] %||% NA_character_, project_dir = session$project_dir)
        assign(n, object, envir = session$env)
        recorded[[n]] <- list(id = id, diff = diff)
    }
    list(status = status, seconds = seconds, printed = printed, messages = messages,
        warnings = warnings, error = error, recorded = recorded)
}

sclet_mcp_format_run <- function(result) {
    lines <- c(sprintf("status: %s (%.2f s)", result$status, result$seconds))
    if (!is.null(result$error)) {
        lines <- c(lines, paste0("error: ", result$error),
            "the session objects were left as they were before this call")
    }
    for (n in names(result$recorded)) {
        d <- result$recorded[[n]]$diff
        lines <- c(lines, sprintf("recorded on '%s' as %s", n, result$recorded[[n]]$id),
            sprintf("  cells %d -> %d (removed %d)  genes %d -> %d",
                d$cells_before, d$cells_after, d$cells_removed, d$genes_before, d$genes_after))
        for (field in c("coldata_added", "coldata_removed", "assays_added",
            "reductions_added", "records_added")) {
            if (length(d[[field]])) {
                lines <- c(lines, sprintf("  %s: %s", field, paste(d[[field]], collapse = ", ")))
            }
        }
    }
    if (length(result$warnings)) {
        lines <- c(lines, "warnings:", paste0("  ", utils::head(unique(result$warnings), 10L)))
    }
    output <- c(result$printed, result$messages)
    if (length(output) && any(nzchar(output))) {
        lines <- c(lines, "output:", sclet_mcp_clip(output))
    }
    paste(lines, collapse = "\n")
}

# ---- checks ----------------------------------------------------------------

sclet_mcp_code_records <- function(object) {
    analyses <- tryCatch(sclet_get_state(object)$analyses, error = function(e) list()) %||% list()
    records <- Filter(function(r) identical(as.character(r$type %||% ""), "ai_code"), analyses)
    if (!length(records)) {
        return(list())
    }
    stamps <- vapply(records, function(r) as.character(r$created_at %||% ""), character(1L))
    records[order(stamps)]
}

sclet_mcp_split <- function(x) {
    x <- as.character(x %||% "")
    x <- unlist(strsplit(x, ",", fixed = TRUE))
    x[nzchar(x)]
}

#' Check an analysis after the fact
#'
#' Reads the code steps recorded by the MCP session ([ServeMCP()]) and the
#' object, and reports what a reader of the analysis would need to know. These
#' are checks, not gates: nothing is refused, every finding is a line in the
#' result.
#'
#' * `cells_removed_without_parameters`: a step removed cells and declared no
#'   parameters, so the thresholds are not in the record.
#' * `clusters_without_parameters`: a step added a cluster-like column and
#'   declared no parameters (sclet's own `FindClusters()` records them itself).
#' * `labels_without_reference`: a cell-type-like column exists, no annotation
#'   record exists and the step that added it declared no `reference`; such
#'   labels are a reading of marker genes, not an annotation.
#' * `failed_steps`: steps that ended in an error.
#'
#' @param object A `SingleCellExperiment`.
#' @return A data frame with columns `check`, `status` (`"ok"` or `"warn"`) and
#'   `detail`.
#' @seealso [ServeMCP()], [RenderAIReport()]
#' @family AI entry points
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' CheckAnalysis(sce)
#' @export
CheckAnalysis <- function(object) {
    if (!methods::is(object, "SingleCellExperiment")) {
        stop("`object` must be a SingleCellExperiment.", call. = FALSE)
    }
    steps <- sclet_mcp_code_records(object)
    out <- list()
    add <- function(check, status, detail) {
        out[[length(out) + 1L]] <<- data.frame(check = check, status = status,
            detail = detail, stringsAsFactors = FALSE)
    }

    removed <- Filter(function(r) {
        as.integer(r$summary$cells_removed %||% 0L) > 0L && !length(r$params %||% list())
    }, steps)
    if (length(removed)) {
        add("cells_removed_without_parameters", "warn", paste0(
            paste(vapply(removed, function(r) sprintf("%s removed %s cells", r$id,
                r$summary$cells_removed), ""), collapse = "; "),
            " -- declare the thresholds in `params` so they are part of the record"))
    } else {
        add("cells_removed_without_parameters", "ok", "every step that removed cells declared its parameters")
    }

    cluster_pattern <- "clust|leiden|louvain|seurat_clusters"
    unparam <- Filter(function(r) {
        any(grepl(cluster_pattern, sclet_mcp_split(r$summary$coldata_added), ignore.case = TRUE)) &&
            !length(r$params %||% list())
    }, steps)
    if (length(unparam)) {
        add("clusters_without_parameters", "warn", paste0(
            paste(vapply(unparam, function(r) sprintf("%s added %s", r$id,
                paste(grep(cluster_pattern, sclet_mcp_split(r$summary$coldata_added),
                    ignore.case = TRUE, value = TRUE), collapse = ",")), ""),
                collapse = "; "),
            " -- a cluster count belongs with the resolution, the dimensions and the graph that produced it"))
    } else {
        add("clusters_without_parameters", "ok", "no unparameterised clustering step")
    }

    label_pattern <- "cell_?type|celltype|annotation|cell_label|predicted"
    label_cols <- grep(label_pattern, colnames(SummarizedExperiment::colData(object)),
        ignore.case = TRUE, value = TRUE)
    annotated <- length(tryCatch(sclet_get_state(object)$states$records$annotation,
        error = function(e) NULL) %||% list()) > 0L
    declared <- any(vapply(steps, function(r) {
        !is.null(r$params$reference) &&
            any(grepl(label_pattern, sclet_mcp_split(r$summary$coldata_added), ignore.case = TRUE))
    }, logical(1L)))
    if (length(label_cols) && !annotated && !declared) {
        add("labels_without_reference", "warn", paste0(
            "column(s) ", paste(label_cols, collapse = ", "),
            " look like cell-type labels but no reference annotation is recorded",
            " -- report them as provisional readings of marker genes"))
    } else {
        add("labels_without_reference", "ok", if (length(label_cols)) {
            "cell-type labels have a recorded reference"
        } else {
            "no cell-type label column"
        })
    }

    missing_outputs <- unlist(lapply(steps, function(r) {
        declared <- r$artifacts$declared_outputs %||% list()
        if (!length(declared)) return(character())
        names(unlist(declared))[!unlist(declared)]
    }), use.names = FALSE)
    add("declared_outputs_present",
        if (length(missing_outputs)) "warn" else "ok",
        if (length(missing_outputs)) {
            paste0("declared but not found: ", paste(unique(missing_outputs), collapse = ", "))
        } else {
            "every file a step said it wrote exists"
        })

    # A contrast whose group column is (nearly) collinear with another column
    # cannot be separated from it: in Kang IFNB every stim cell came from one 10x
    # library and 14,619 of the 14,932 control cells from another, so the
    # treatment effect and the library effect are the same contrast, and pairing
    # by donor does not remove it (2026-12-04: an agent reported the donor
    # pairing but not this). Exact nesting misses it -- 313 controls sit in the
    # "stim" library -- so the test is a minority-group fraction per level.
    detest_records <- tryCatch(sclet_get_state(object)$states$records$detest,
        error = function(e) NULL) %||% list()
    confounded <- character()
    cd <- SummarizedExperiment::colData(object)
    reported_values <- list()   # identical columns (donor/subject) are one fact
    for (rec in detest_records) {
        group_col <- rec$params$group %||% rec$inputs$group %||% NULL
        adjusted <- as.character(unlist(rec$inputs$covariates %||% rec$params$covariates %||%
            character()))
        if (is.null(group_col) || !nzchar(group_col) || !group_col %in% colnames(cd)) {
            next
        }
        g <- as.character(cd[[group_col]])
        used <- !is.na(g)
        excluded <- sclet_mcp_split(rec$inputs$excluded_covariate_combinations %||% "")
        if (length(excluded) && length(adjusted)) {
            used <- used & !(as.character(cd[[adjusted[[1L]]]]) %in% excluded)
        }
        if (sum(used) < 2L) next
        g <- g[used]
        # Design columns, not results: a clustering or a cell-type label may
        # correlate with the treatment because the treatment changed the cells,
        # which is not a confounder.
        candidates <- setdiff(colnames(cd), c(group_col, adjusted))
        candidates <- candidates[!grepl("clust|cluster|label|annot|ident|cell_?type|type$",
            candidates, ignore.case = TRUE)]
        for (col in candidates) {
            x <- as.character(cd[[col]])[used]
            if (anyNA(x) || length(unique(x)) < 2L || length(unique(x)) > 50L) next
            if (any(vapply(reported_values, identical, logical(1L), x))) next
            tab <- table(x, g)
            if (ncol(tab) < 2L) next
            share <- rowSums(tab) / sum(tab)
            minority <- apply(tab, 1L, function(row) min(row) / sum(row))
            hit <- which(share >= 0.02 & minority < 0.02)
            if (length(hit)) {
                reported_values[[length(reported_values) + 1L]] <- x
                confounded <- c(confounded, sprintf(
                    "`%s` is confounded with `%s` (%s)", col, group_col,
                    paste(sprintf("%s holds %d%% of the cells but only %d%% are %s",
                        names(hit), round(share[hit] * 100),
                        round(minority[hit] * 100),
                        colnames(tab)[apply(tab[hit, , drop = FALSE], 1L, which.min)]),
                        collapse = "; ")))
            }
        }
    }
    add("contrast_without_confounding",
        if (length(confounded)) "warn" else "ok",
        if (length(confounded)) {
            paste0(paste(unique(confounded), collapse = "; "),
                " -- the contrast is also a difference between those levels; say so, or compare within them")
        } else {
            "no design column is nested inside a tested contrast"
        })

    failed <- Filter(function(r) identical(as.character(r$summary$status %||% ""), "failed"), steps)
    add("failed_steps", if (length(failed)) "warn" else "ok", if (length(failed)) {
        paste(vapply(failed, function(r) sprintf("%s: %s", r$id,
            substr(as.character(r$artifacts$error %||% ""), 1L, 160L)), ""), collapse = "; ")
    } else {
        "none"
    })
    result <- do.call(rbind, out)
    # The MCP/check_analysis_data door needs the data.frame; a human typing
    # CheckAnalysis(sce) gets a short review instead of a wide table.
    class(result) <- c("sclet_check_analysis", class(result))
    result
}

# ---- reading the object ----------------------------------------------------

sclet_mcp_inspect <- function(object, name) {
    cd <- SummarizedExperiment::colData(object)
    columns <- vapply(colnames(cd), function(col) {
        x <- cd[[col]]
        if (is.numeric(x) && !is.factor(x)) {
            sprintf("- %s (numeric): range %s to %s, NA %d", col,
                signif(suppressWarnings(min(x, na.rm = TRUE)), 4),
                signif(suppressWarnings(max(x, na.rm = TRUE)), 4), sum(is.na(x)))
        } else {
            tab <- table(as.character(x), useNA = "no")
            if (length(tab) <= 20L) {
                sprintf("- %s (%s, %d levels): %s", col, class(x)[[1L]], length(tab),
                    paste(sprintf("%s=%d", names(tab), as.integer(tab)), collapse = ", "))
            } else {
                sprintf("- %s (%s, %d distinct values)", col, class(x)[[1L]], length(tab))
            }
        }
    }, character(1L))
    reductions <- SingleCellExperiment::reducedDimNames(object)
    red <- if (length(reductions)) paste(vapply(reductions, function(r) {
        sprintf("%s (%d)", r, ncol(SingleCellExperiment::reducedDim(object, r)))
    }, ""), collapse = ", ") else "none"
    state <- tryCatch(sclet_get_state(object), error = function(e) list())
    records <- state$states$records %||% list()
    rec <- unlist(lapply(names(records), function(type) {
        if (length(records[[type]])) paste0(type, "::", names(records[[type]]))
    }))
    steps <- sclet_mcp_code_records(object)
    paste(c(
        sprintf("# %s: %d genes x %d cells", name, nrow(object), ncol(object)),
        sprintf("assays: %s", paste(SummarizedExperiment::assayNames(object), collapse = ", ")),
        sprintf("reducedDims: %s", red),
        sprintf("altExps: %s", if (length(SingleCellExperiment::altExpNames(object)))
            paste(SingleCellExperiment::altExpNames(object), collapse = ", ") else "none"),
        sprintf("active identity: %s", tryCatch(as.character(sclet_get_active_ident(object) %||% "none"),
            error = function(e) "none")),
        sprintf("rowData columns: %s", paste(colnames(SummarizedExperiment::rowData(object)), collapse = ", ")),
        "colData columns:", columns,
        sprintf("state records: %s", if (length(rec)) paste(rec, collapse = ", ") else "none"),
        sprintf("recorded code steps: %d", length(steps))
    ), collapse = "\n")
}

sclet_mcp_ledger_text <- function(object) {
    steps <- sclet_mcp_code_records(object)
    lines <- c(sprintf("fingerprint: %s", tryCatch(GetAnalysisLedger(object)$fingerprint,
        error = function(e) "-")))
    if (length(steps)) {
        lines <- c(lines, "", "| step | status | s | cells | removed | added columns | params | rationale |",
            "|---|---|---|---|---|---|---|---|")
        for (r in steps) {
            p <- r$params %||% list()
            lines <- c(lines, sprintf("| %s | %s | %s | %s->%s | %s | %s | %s | %s |",
                r$id, r$summary$status, r$summary$seconds,
                r$summary$cells_before, r$summary$cells_after, r$summary$cells_removed,
                r$summary$coldata_added %||% "",
                if (length(p)) gsub("\\|", "/", as.character(jsonlite::toJSON(p, auto_unbox = TRUE))) else "",
                substr(gsub("\\|", "/", as.character(r$artifacts$rationale %||% "")), 1L, 80L)))
        }
    }
    state <- tryCatch(sclet_get_state(object), error = function(e) list())
    records <- state$states$records %||% list()
    rec <- unlist(lapply(names(records), function(type) {
        if (length(records[[type]])) paste0(type, "::", names(records[[type]]))
    }))
    other <- setdiff(names(state$analyses %||% list()),
        vapply(steps, function(r) as.character(r$id), ""))
    paste(c(lines, "", sprintf("state records: %s", if (length(rec)) paste(rec, collapse = ", ") else "none"),
        sprintf("other ledger records: %s", if (length(other)) paste(other, collapse = ", ") else "none")),
        collapse = "\n")
}

# ---- jobs ------------------------------------------------------------------

sclet_mcp_start_job <- function(session, code, name, rationale = "", params = list()) {
    if (!requireNamespace("callr", quietly = TRUE)) {
        stop("Background jobs need the 'callr' package.", call. = FALSE)
    }
    object <- sclet_mcp_get_object(session, name)
    id <- sclet_mcp_next_id(session, "job")
    dir <- file.path(tempdir(), id)
    dir.create(dir, recursive = TRUE)
    input <- file.path(dir, "input.rds")
    output <- file.path(dir, "output.rds")
    saveRDS(object, input)
    proc <- callr::r_bg(function(input, output, code, name) {
        suppressMessages(library(sclet))
        env <- new.env(parent = globalenv())
        assign(name, readRDS(input), envir = env)
        error <- NULL
        printed <- utils::capture.output(
            tryCatch(eval(parse(text = code), envir = env),
                error = function(e) error <<- conditionMessage(e)),
            type = "output")
        saveRDS(list(object = if (exists(name, envir = env)) get(name, envir = env) else NULL,
            printed = printed, error = error), output)
        invisible(TRUE)
    }, args = list(input = input, output = output, code = paste(code, collapse = "\n"),
        name = name), libpath = .libPaths(), supervise = TRUE)
    session$jobs[[id]] <- list(id = id, proc = proc, name = name, code = paste(code, collapse = "\n"),
        rationale = rationale, params = params, output = output, started = Sys.time(),
        fingerprint = tryCatch(GetAnalysisLedger(object)$fingerprint, error = function(e) NA_character_),
        snapshot = sclet_mcp_snapshot(object), collected = FALSE)
    id
}

sclet_mcp_job <- function(session, id) {
    job <- session$jobs[[id]]
    if (is.null(job)) {
        stop("No job '", id, "'. Jobs: ", paste(names(session$jobs), collapse = ", "), call. = FALSE)
    }
    job
}

sclet_mcp_collect_job <- function(session, id) {
    job <- sclet_mcp_job(session, id)
    if (job$proc$is_alive()) {
        return(list(status = "running"))
    }
    if (isTRUE(job$collected)) {
        return(list(status = "already collected"))
    }
    if (!file.exists(job$output)) {
        err <- tryCatch(job$proc$read_all_error(), error = function(e) "")
        result <- list(object = NULL, printed = character(), error = paste("the job ended without a result.", err))
    } else {
        result <- readRDS(job$output)
    }
    seconds <- as.numeric(difftime(Sys.time(), job$started, units = "secs"))
    current <- sclet_mcp_get_object(session, job$name)
    status <- if (is.null(result$error)) "completed" else "failed"
    object <- if (is.null(result$error) && methods::is(result$object, "SingleCellExperiment")) {
        result$object
    } else {
        current
    }
    diff <- sclet_mcp_diff(job$snapshot, sclet_mcp_snapshot(object))
    rid <- sclet_mcp_next_id(session, "ai_code")
    object <- sclet_mcp_record_step(object, rid, "start_job", job$code, job$rationale,
        job$params, diff, status, seconds, result$printed, character(), result$error,
        job$fingerprint, project_dir = session$project_dir)
    assign(job$name, object, envir = session$env)
    session$jobs[[id]]$collected <- TRUE
    list(status = status, seconds = seconds, printed = result$printed, messages = character(),
        warnings = character(), error = result$error,
        recorded = stats::setNames(list(list(id = rid, diff = diff)), job$name))
}

# ---- tools -----------------------------------------------------------------

sclet_mcp_tool <- function(name, description, parameters, execute) {
    aisdk::tool(name = name, description = description, parameters = parameters,
        execute = execute)
}

# The Tool keeps its function in `private$.execute` and exposes `run(args)`;
# wrapping means building a new Tool whose `run` delegates, with the session
# bound by factory so it cannot go missing (2026-12-06).
sclet_mcp_wrap_tool <- function(tool, session) {
    force(tool)
    force(session)
    aisdk::tool(
        name = tool$name,
        description = tool$description,
        parameters = tool$parameters,
        execute = function(args) {
            sclet_mcp_version_check(session)
            tool$run(args)
        })
}

sclet_mcp_version_check <- function(session) {
    loaded <- session$version %||% NULL
    if (is.null(loaded)) return(invisible(TRUE))
    on_disk <- tryCatch(as.character(utils::packageVersion("sclet")),
        error = function(e) NA_character_)
    if (!is.na(on_disk) && !identical(on_disk, loaded)) {
        stop("This session loaded sclet ", loaded, " but the installed package is now ",
            on_disk, ": the package was reinstalled while the session was running, ",
            "and its lazy-load database is stale. Restart the MCP server ",
            "(stop it and let the client relaunch ServeMCP()).", call. = FALSE)
    }
    invisible(TRUE)
}

sclet_mcp_tools <- function(session) {
    z <- function(...) aisdk::z_object(...)
    str <- function(d) aisdk::z_string(description = d)
    any <- function(d) aisdk::z_any(description = d)
    int <- function(d) aisdk::z_integer(description = d)
    # aisdk refuses an object schema with no property, so argument-less tools
    # take an optional placeholder.
    none <- function() z(detail = str("Unused; leave empty"), .required = character())
    # Discovery tiers: the first five tools are the recommended default path;
    # the rest stay available but are marked advanced. Nothing is removed.
    core <- c("next_steps", "result_data", "plot", "run_action", "check_analysis")
    tier <- function(name, description) {
        prefix <- if (name %in% core) "[core] " else "[advanced] "
        paste0(prefix, description)
    }
    tool <- function(name, description, ...) {
        sclet_mcp_tool(name, tier(name, description), ...)
    }
    list(
        tool("list_skills",
            "Step 3 of the bootstrap: list sclet's skills. Read sclet-driver first, then sclet-analysis, before planning; they carry stage order, traps, calibration and which decisions belong to the user.",
            none(), function(args) {
                paste(vapply(AISkills(), function(s) {
                    text <- readLines(system.file("skills", s, "SKILL.md", package = "sclet"),
                        warn = FALSE)
                    # The first sentence of the frontmatter description.
                    start <- grep("^description:", text)
                    desc <- if (length(start)) {
                        body <- text[seq.int(start[[1L]] + 1L, min(length(text), start[[1L]] + 6L))]
                        body <- trimws(body[!grepl("^---", body)])
                        sub("([.]).*$", "\\1", paste(body, collapse = " "))
                    } else ""
                    paste0("- ", s, ": ", desc)
                }, ""), collapse = "\n")
            }),
        tool("read_skill", "Step 3-4 of the bootstrap: read one sclet skill in full. Start with sclet-driver, then sclet-analysis.",
            z(skill = str("Skill name from list_skills, e.g. sclet-analysis")),
            function(args) ReadAISkill(args$skill)),
        tool("load_object",
            "Step 1 of the bootstrap: load a SingleCellExperiment from an .rds file under a session name, then call inspect_object.",
            z(path = str("Path to an .rds file"), name = str("Session name for the object, e.g. sce"),
                .required = c("path", "name")),
            function(args) {
                object <- readRDS(args$path)
                if (!methods::is(object, "SingleCellExperiment")) {
                    stop(args$path, " holds a ", class(object)[[1L]], ", not a SingleCellExperiment.")
                }
                assign(args$name, object, envir = session$env)
                sclet_mcp_inspect(object, args$name)
            }),
        tool("save_object", "Save a session object to an .rds file.",
            z(name = str("Session object name"), path = str("Destination .rds path")),
            function(args) {
                saveRDS(sclet_mcp_get_object(session, args$name), args$path)
                paste("saved", args$name, "to", args$path)
            }),
        tool("list_objects", "Step 1 of the bootstrap: list SingleCellExperiment objects already in the session; call inspect_object on the one you will use.",
            none(), function(args) {
                n <- sclet_mcp_sce_names(session)
                if (!length(n)) return("no objects; use load_object()")
                paste(vapply(n, function(x) {
                    o <- get(x, envir = session$env)
                    sprintf("- %s: %d genes x %d cells", x, nrow(o), ncol(o))
                }, ""), collapse = "\n")
            }),
        tool("inspect_object",
            "Step 2 of the bootstrap: describe a session object (dimensions, assays, reductions, colData levels, state records, recorded steps) before planning any work.",
            z(name = str("Session object name")),
            function(args) sclet_mcp_inspect(sclet_mcp_get_object(session, args$name), args$name)),
        tool("inspect_object_data",
            "Structured, untruncated object inventory as JSON: every assay, reduction, colData column with ALL levels, active state and recorded step ids. Use this when inspect_object's prose rounds or drops a value.",
            z(name = str("Session object name")),
            function(args) {
                object <- sclet_mcp_get_object(session, args$name)
                cd <- as.data.frame(SummarizedExperiment::colData(object))
                columns <- lapply(names(cd), function(nm) {
                    v <- cd[[nm]]
                    if (is.factor(v) || is.character(v) || is.logical(v)) {
                        list(name = nm, class = class(v)[1L],
                            levels = as.character(unique(v[!is.na(v)])),
                            n_missing = sum(is.na(v)))
                    } else {
                        list(name = nm, class = class(v)[1L],
                            min = suppressWarnings(min(v, na.rm = TRUE)),
                            max = suppressWarnings(max(v, na.rm = TRUE)),
                            n_missing = sum(is.na(v)))
                    }
                })
                state <- tryCatch(sclet_get_state(object), error = function(e) list())
                payload <- list(
                    name = args$name, n_genes = nrow(object), n_cells = ncol(object),
                    assays = SummarizedExperiment::assayNames(object),
                    reductions = SingleCellExperiment::reducedDimNames(object),
                    colData = unname(columns),
                    active_ident = tryCatch(as.character(ActiveIdent(object)),
                        error = function(e) character()),
                    record_ids = unlist(lapply(state$states$records %||% list(), names),
                        use.names = FALSE),
                    n_commands = nrow(CommandLog(object))
                )
                jsonlite::toJSON(payload, auto_unbox = TRUE, null = "null")
            }),
        tool("explain_object",
            "Plain-language summary of a session object for newcomers: what it contains, what is active, and what to do next. Prefer this over decoding inspect_object output when starting out.",
            z(name = str("Session object name")),
            function(args) {
                object <- sclet_mcp_get_object(session, args$name)
                assays <- SummarizedExperiment::assayNames(object)
                reductions <- SingleCellExperiment::reducedDimNames(object)
                cols <- colnames(SummarizedExperiment::colData(object))
                records <- tryCatch(sclet_get_state(object)$states$records,
                    error = function(e) list())
                n_records <- sum(vapply(records, length, integer(1L)))
                ident <- tryCatch(as.character(ActiveIdent(object)),
                    error = function(e) character())
                paste(c(
                    sprintf("%s: %d genes x %d cells", args$name, nrow(object), ncol(object)),
                    sprintf("Expression matrices (assays): %s",
                        if (length(assays)) paste(assays, collapse = ", ") else "none"),
                    sprintf("Coordinates for plots (reductions): %s",
                        if (length(reductions)) paste(reductions, collapse = ", ") else "none"),
                    sprintf("Sample information columns: %s",
                        if (length(cols)) paste(utils::head(cols, 12L), collapse = ", ") else "none"),
                    sprintf("Current clustering: %s",
                        if (length(ident)) paste0(length(unique(ident)), " groups") else "none yet"),
                    sprintf("Recorded analyses: %d state records", n_records),
                    "Next: call list_actions to see what can run, then check_analysis after a step."
                ), collapse = "\n")
            }),
        tool("next_steps",
            "Aggregate navigator for a session object: status, design audit, all readiness gates and grouped next actions. Returns a short brief plus the full structured summary as next_json.",
            z(name = str("Session object name"),
                max_recommendations = int("Maximum actions per group (default 5)"),
                .required = c("name")),
            function(args) {
                object <- sclet_mcp_get_object(session, args$name)
                n <- Next(object,
                    max_recommendations = as.integer(
                        args$max_recommendations %||% 5L))
                # Recommended actions for this object, so the agent does not
                # scan the full 40+ action catalog on every round.
                ready_labels <- n$recommendation_groups$ready_to_run
                gate_to_action <- c(
                    "differential expression" = "run_de_test",
                    enrichment = "run_enrichment",
                    "batch integration" = "confirm_design / run_integration",
                    "cell-type annotation" = "run_annotation",
                    "trajectory inference" = "run_trajectory",
                    "RNA velocity" = "run_velocity",
                    "cell fate" = "run_fate_analysis",
                    "fate drivers" = "summarize_fate_drivers",
                    "cell-cell communication" = "run_cci",
                    "Milo neighbourhoods" = "run_milo",
                    "rare-cell detection" = "run_rare_cell_detection",
                    "CNV inference" = "run_cnv",
                    "spatial analysis" = "run_spatial",
                    "multimodal (ADT)" = "run_multimodal")
                shortlist <- unique(unname(gate_to_action[ready_labels]))
                shortlist <- shortlist[nzchar(shortlist)]
                if (length(n$recommendation_groups$start_here)) {
                    # This is the agent's registry form of the human
                    # RunBasicWorkflow(sce) first step; keep it as real action
                    # names so a caller can loop over them, not one string.
                    shortlist <- c(
                        "normalize_data", "find_variable_features", "scale_data",
                        "run_pca", "find_neighbors", "find_clusters", "run_umap",
                        shortlist)
                }
                shortlist <- unique(shortlist)
                if (!length(shortlist)) shortlist <- "inspect_ledger"
                paste(c(
                    "Core tools: next_steps, result_data, plot, run_action, check_analysis (all others are [advanced]).",
                    "Preferred loop: next_steps -> result_data/plot -> run_action (or run_r) -> check_analysis -> report",
                    paste0("Recommended actions now (same first pass as human RunBasicWorkflow): ",
                        paste(utils::head(shortlist, 6L), collapse = ", ")),
                    utils::capture.output(print(n)),
                    "shortlist_json:",
                    jsonlite::toJSON(shortlist, auto_unbox = TRUE),
                    "next_json:",
                    jsonlite::toJSON(n, auto_unbox = TRUE,
                        dataframe = "rows", null = "null")), collapse = "\n")
            }),
        tool("result_data",
            "Get a stored result by TASK name (de, enrichment, integration, cnv, communication, fate, ledger). Returns JSON; a missing analysis returns status not_run and the function to run.",
            z(name = str("Session object name"),
                what = str("Task name; call Result(sce) in run_r to list them"),
                id = str("Optional record id"),
                .required = c("name", "what")),
            function(args) {
                object <- sclet_mcp_get_object(session, args$name)
                value <- Result(object, args$what, id = args$id %||% NULL)
                jsonlite::toJSON(value, auto_unbox = TRUE,
                    dataframe = "rows", null = "null")
            }),
        tool("plot",
            "Which Plot(sce, what = ...) call fits this object right now? Returns the R call to run with run_r and the available reductions as JSON; plots themselves are rendered by run_r.",
            z(name = str("Session object name"),
                what = str("Plot task: auto, reduction, group, feature, marker"),
                .required = c("name")),
            function(args) {
                object <- sclet_mcp_get_object(session, args$name)
                reduction <- tryCatch(DefaultReduction(object),
                    error = function(e) NULL)
                what <- args$what %||% "auto"
                call <- switch(as.character(what)[[1L]],
                    feature = 'Plot(sce, what = "feature", features = <your genes>)',
                    marker = 'Plot(sce, what = "marker")',
                    group = 'Plot(sce, what = "group")',
                    sprintf('Plot(sce, reduction = "%s")',
                        reduction %||% "<run RunPCA(sce) first>"))
                paste(c(
                    "Use run_r with this call:", call,
                    "reductions_json:",
                    jsonlite::toJSON(
                        SingleCellExperiment::reducedDimNames(object),
                        auto_unbox = TRUE)), collapse = "\n")
            }),
        tool("list_evidence",
            "List evidence node ids recorded on an object, for use as evidence_refs in report findings. Each id is a real node the claim audit can resolve.",
            z(name = str("Session object name")),
            function(args) {
                object <- sclet_mcp_get_object(session, args$name)
                records <- tryCatch(sclet_get_state(object)$states$records$ai_evidence,
                    error = function(e) list())
                ids <- names(records)
                if (!length(ids)) return("no evidence nodes recorded yet")
                # Evidence nodes store `values`, not `summary$statement`; the
                # old reader printed an empty line for every node. Keep the
                # full node as JSON so an agent can check source, fingerprint,
                # dependency group and parents before citing it (2026-12-11).
                nodes <- unname(lapply(ids, function(id) {
                    rec <- records[[id]]
                    list(id = id,
                        claim_level = rec$claim_level %||% "ungraded",
                        kind = rec$kind %||% "",
                        values = rec$values %||% list(),
                        label = rec$label %||% "",
                        source = rec$source %||% "",
                        parents = rec$parents %||% character(),
                        object_fingerprint = rec$object_fingerprint %||% NA_character_,
                        dependency_group = rec$dependency_group %||% NA_character_,
                        status = rec$status %||% "")
                }))
                paste(c(
                    vapply(nodes, function(n) {
                        sprintf("- %s (%s): %s", n$id, n$claim_level, n$label)
                    }, ""),
                    "evidence_json:",
                    jsonlite::toJSON(nodes, auto_unbox = TRUE, null = "null")
                ), collapse = "\n")
            }),
        tool("run_r",
            paste("Run R code in the session (objects are variables, e.g. `sce`). Any package may be used.",
                "Every call is recorded in the ledger of each object it changes: the code, the declared params,",
                "the object diff (cells/genes, columns, assays, reductions), printed output and time.",
                "Declare the parameters that shape the result (thresholds, resolution, dims, k, seed, reference) in `params`,",
                "and why in `rationale`. Pass `name` to record a step that computes a result without changing the object (e.g. a resolution sweep);",
                "calls that change nothing and name no object are not recorded. A failed call leaves the objects as they were.",
                "Use start_job for steps over a few minutes."),
            z(code = str("R code to evaluate"),
                name = str("Main object this step works on (recorded on it even if the call fails)"),
                rationale = str("Why this step, one sentence"),
                params = any("Named parameters that shape the result, as a JSON object"),
                .required = c("code")),
            function(args) {
                sclet_mcp_format_run(sclet_mcp_run_code(session, args$code, name = args$name,
                    rationale = args$rationale %||% "", params = args$params %||% list()))
            }),
        tool("start_job",
            "Run R code on one object in a background R process (for long steps). Returns a job id; poll job_status, then collect_job records the step and brings the object back.",
            z(code = str("R code; the object is available under `name`"),
                name = str("Session object name"),
                rationale = str("Why this step"),
                params = any("Named parameters that shape the result"),
                .required = c("code", "name")),
            function(args) {
                id <- sclet_mcp_start_job(session, args$code, args$name,
                    args$rationale %||% "", args$params %||% list())
                paste("started", id)
            }),
        tool("job_status", "Status of a background job.",
            z(id = str("Job id")),
            function(args) {
                job <- sclet_mcp_job(session, args$id)
                sprintf("%s: %s, %.0f s", args$id,
                    if (job$proc$is_alive()) "running" else if (isTRUE(job$collected)) "collected" else "finished, not collected",
                    as.numeric(difftime(Sys.time(), job$started, units = "secs")))
            }),
        tool("collect_job", "Collect a finished job: record the step and replace the session object with the result.",
            z(id = str("Job id")),
            function(args) {
                res <- sclet_mcp_collect_job(session, args$id)
                if (!is.null(res$recorded)) sclet_mcp_format_run(res) else paste("job", args$id, res$status)
            }),
        tool("get_ledger",
            "The analysis ledger of an object: recorded code steps (with params and diffs), state records, other records.",
            z(name = str("Session object name")),
            function(args) sclet_mcp_ledger_text(sclet_mcp_get_object(session, args$name))),
        tool("check_analysis",
            "Post-hoc checks on an object's recorded analysis: cells removed without declared thresholds, clusters without parameters, cell-type labels without a reference, failed steps.",
            z(name = str("Session object name")),
            function(args) {
                ch <- CheckAnalysis(sclet_mcp_get_object(session, args$name))
                paste(sprintf("- [%s] %s: %s", ch$status, ch$check, ch$detail), collapse = "\n")
            }),
        tool("check_analysis_data",
            "Structured CheckAnalysis output as JSON (one row per check with check, status and detail), for programmatic filtering by check or status.",
            z(name = str("Session object name")),
            function(args) {
                ch <- CheckAnalysis(sclet_mcp_get_object(session, args$name))
                jsonlite::toJSON(ch, auto_unbox = TRUE, dataframe = "rows", null = "null")
            }),
        tool("report",
            "Record the analysis result on the object and render the report: summary, findings, recorded analyses, the code-step table, checks and the self-check. Each finding is {statement, claim_level, evidence_refs}; claim_level is one of observed/measured/estimated/associated/consistent_with/suggestive/hypothesis (causal is not allowed), and evidence_refs must be ids of evidence nodes on this object, e.g. ev:findallmarkers.",
            z(name = str("Session object name"),
                answer = str("What the analysis established, in a few sentences"),
                findings = any("Optional list of findings: [{statement, claim_level, evidence_refs}] where evidence_refs are evidence node ids on the object, e.g. ev:findallmarkers"),
                .required = c("name", "answer")),
            function(args) {
                object <- sclet_mcp_get_object(session, args$name)
                findings <- args$findings %||% list()
                findings <- lapply(seq_along(findings), function(i) {
                    f <- findings[[i]]
                    # The engine's finding field is `evidence_refs`; this tool
                    # wrote `evidence_ids`, so every citation reached the report
                    # as a missing field and printed as FALSE (2026-12-04, an
                    # external agent's PBMC run). Both names are accepted.
                    refs <- as.character(unlist(f$evidence_refs %||% f$evidence_ids %||% character()))
                    list(id = f$id %||% paste0("f", i), statement = as.character(f$statement %||% ""),
                        claim_level = as.character(f$claim_level %||% "observed"),
                        evidence_refs = refs)
                })
                id <- sclet_mcp_next_id(session, "ai_report_session")
                execution_id <- sclet_mcp_next_id(session, "ai_execution")
                result <- structure(list(task = "session", answer = as.character(args$answer),
                    findings = findings, evidence = list(), warnings = list(),
                    recommendations = list(), proposed_actions = list(),
                    success_criteria = list(), stop_conditions = list(),
                    context = list(fingerprint = GetAnalysisLedger(object)$fingerprint),
                    # The resume door reads round_status and execution_id; without
                    # both, every MCP round reports "unknown" forever (2026-12-11).
                    metadata = list(source = "ServeMCP", round_status = "completed",
                        execution_id = execution_id, plan_id = NA_character_)),
                    class = c("sclet_ai_result", "list"))
                object <- RecordAIResult(object, result, id = id)
                assign(args$name, object, envir = session$env)
                RenderAIReport(object, id = id)
            }),
        tool("run_action",
            "Run one registered sclet action (a tested recipe), validated against the object first. Set dry_run=true to preview without changing anything. Actions available on the object are listed by list_actions.",
            z(name = str("Session object name"), action = str("Registry action name"),
                params = any("Action parameters as a JSON object"),
                rationale = str("Why this step, one sentence (recorded with the execution)"),
                dry_run = aisdk::z_boolean(
                    "Preview only: validate and show what would run; change nothing",
                    default = FALSE),
                include = str("Registry groups to allow; default 'all'. Set to the group named in a refusal to retry."),
                .required = c("name", "action")),
            function(args) {
                object <- sclet_mcp_get_object(session, args$name)
                registry <- AIDefaultExecutionRegistry(object,
                    include = args$include %||% "all")
                plan <- new_sclet_ai_plan(task = args$action,
                    rationale = args$rationale %||% NULL,
                    context_fingerprint = GetAnalysisLedger(object)$fingerprint,
                    actions = list(list(id = "s1", action = args$action,
                        params = args$params %||% list(),
                        description = args$rationale %||% NULL)))
                v <- ValidateAIPlan(plan, object = object, registry = registry, strict = FALSE)
                if (!isTRUE(v$valid)) {
                    errs <- unlist(v$errors)
                    hints <- character()
                    if (base::any(grepl("registry group|not registered", errs, ignore.case = TRUE))) {
                        hints <- c(hints, paste0("MCP fix: call run_action again with ",
                            "include set to the group named above (e.g. ",
                            "include = \"annotation\")."))
                    }
                    if (base::any(grepl("prerequisite", errs, ignore.case = TRUE))) {
                        # Point at the action that actually satisfies the gate
                        # named in the error; a generic "run normalize_data" sent
                        # agents the wrong way when the gate was about clustering
                        # (measured 2026-12-11: identity_levels_insufficient).
                        gate_fix <- function(err) {
                            if (grepl("identity_levels|cluster", err)) {
                                "the object has fewer than two clusters; run find_clusters (or raise cluster_resolution) first, then retry"
                            } else if (grepl("logcounts|normalized|assay_missing", err)) {
                                "run normalize_data first, then retry"
                            } else if (grepl("graph|neighbors", err)) {
                                "run find_neighbors first, then retry"
                            } else if (grepl("reduction|pca|embedding", err)) {
                                "run run_pca first, then retry"
                            } else if (grepl("design_semantics|confirm", err)) {
                                "run confirm_design with the role-to-column map named above, then retry"
                            } else {
                                "satisfy the gate named above on the object, then retry"
                            }
                        }
                        hints <- c(hints, paste0("MCP fix: ",
                            paste(unique(vapply(errs, gate_fix, character(1L))), collapse = "; "),
                            "."))
                    }
                    if (base::any(grepl("fingerprint", errs, ignore.case = TRUE))) {
                        hints <- c(hints, paste0("MCP fix: run_action rebuilds the plan on each ",
                            "call; retry it on the current object. If using a saved plan, ",
                            "re-validate it with run_r."))
                    }
                    return(paste(c("refused:", paste0("- ", errs),
                        if (length(hints)) c("", "Next MCP calls:", paste0("- ", hints))),
                        collapse = "\n"))
                }
                preview <- isTRUE(args$dry_run)
                ex <- ExecuteAIPlan(object, plan, registry, validation = v,
                    dry_run = preview,
                    confirmation = v$confirmation_token)
                if (!preview) assign(args$name, ex$object, envir = session$env)
                # Keep the machine-readable payload: status lines alone used to
                # drop every action result at the MCP boundary (2026-12-11).
                payload <- lapply(ex$results, function(r) {
                    list(id = r$id, action = r$action, status = r$status,
                        params = r$params %||% list(),
                        output = r$output %||% list(),
                        record_ids = r$record_ids %||% character(),
                        attempts = r$attempts %||% NA_integer_,
                        duration_sec = r$duration_sec %||% NA_real_)
                })
                paste(c(
                    sprintf("status: %s%s", ex$status,
                        if (preview) " (dry run; nothing changed)" else ""),
                    vapply(ex$results, function(r) {
                        sprintf("- %s %s %s", r$id, r$action, r$status)
                    }, ""),
                    "results_json:",
                    jsonlite::toJSON(payload, auto_unbox = TRUE, null = "null")
                ), collapse = "\n")
            }),
        tool("set_project_dir",
            "Declare the agent's project directory. Relative paths a step says it wrote (e.g. params list(export = \"results/markers.csv\")) are resolved against it, so check_analysis can tell whether the file exists.",
            z(dir = str("Absolute path to the project directory")),
            function(args) {
                if (!dir.exists(args$dir)) stop("no such directory: ", args$dir)
                session$project_dir <- normalizePath(args$dir)
                paste("project directory:", session$project_dir)
            }),
        tool("list_actions", "List the registered sclet actions that can run on an object, grouped by analysis stage and in the usual order, with each parameter's type or allowed values. A typical first analysis uses the 'core workflow' group top to bottom; pass only these names to run_action.",
            z(name = str("Session object name")),
            function(args) {
                object <- sclet_mcp_get_object(session, args$name)
                registry <- AIDefaultExecutionRegistry(object, include = "all")
                # Grouped, in the order a newcomer meets them. A flat list of 54
                # actions was a wall (measured 2026-12-11).
                groups <- list(
                    "inspect and check" = c("inspect_status", "inspect_ledger",
                        "check_qc", "check_spatial_readiness",
                        "check_multimodal_readiness"),
                    "core workflow (usually in this order)" = c("normalize_data",
                        "find_variable_features", "scale_data", "run_pca",
                        "find_neighbors", "find_clusters", "run_umap"),
                    "clean up" = c("run_doublet_detection", "run_decontx", "run_imputation"),
                    "integration" = c("confirm_design", "run_integration",
                        "compare_integration_routes"),
                    "markers and annotation" = c("run_de_test", "run_annotation",
                        "map_reference_knn", "map_reference_symphony", "run_enrichment"),
                    "fate and velocity" = c("run_trajectory", "run_velocity",
                        "run_cellrank", "run_regvelo", "run_fate_analysis",
                        "confirm_fate_terminal_states", "summarize_fate_drivers"),
                    "communication and abundance" = c("run_cci", "run_milo",
                        "run_sample_embedding", "run_sample_trajectory",
                        "run_sample_trajectory_association"),
                    "programs and regulation" = c("run_geneset_scoring",
                        "run_kegg_scoring", "run_scenic", "run_in_silico_perturbation"),
                    "rare, malignant, spatial" = c("run_rare_cell_detection",
                        "run_cnv_inference", "call_malignant_cells",
                        "classify_malignant_epithelium", "run_spatial_deconvolution",
                        "run_spatial_colocalization", "run_spatial_niche"),
                    "other" = c("run_supercell", "run_perturbation_priority",
                        "run_phenotype_association", "run_multimodal_registration",
                        "summarize_spatial_evidence", "compare_spatial_analyses",
                        "summarize_multimodal_evidence", "compare_multimodal_evidence")
                )
                fmt <- function(key) {
                    action <- registry[[key]]
                    schema <- action$input_schema %||% list()
                    params <- vapply(names(schema), function(param) {
                        value <- schema[[param]]
                        type <- if (is.character(value) && length(value) > 1L) {
                            paste0("one of ", paste(value, collapse = "/"))
                        } else as.character(value)[[1L]]
                        sprintf("%s: %s", param, type)
                    }, character(1L))
                    sprintf("- %s(%s)", key, paste(params, collapse = ", "))
                }
                listed <- unlist(groups)
                rest <- setdiff(names(registry), listed)
                lines <- unlist(lapply(names(groups), function(g) {
                    keys <- intersect(groups[[g]], names(registry))
                    if (!length(keys)) return(NULL)
                    c(sprintf("[%s]", g), vapply(keys, fmt, character(1L)))
                }))
                # Actions the grouping above does not name yet, so a newly
                # registered one is never silently dropped.
                if (length(rest)) {
                    lines <- c(lines, "[not yet grouped]",
                        vapply(rest, fmt, character(1L)))
                }
                paste(lines, collapse = "\n")
            })
    )
}

#' Build sclet's MCP server without starting it
#'
#' @param objects Named list of `SingleCellExperiment` objects to put in the
#'   session.
#' @return An `aisdk.mcp` `McpServer` with sclet's tools and skills registered,
#'   and the session as `attr(, "session")`.
#' @seealso [ServeMCP()]
#' @keywords internal
#' @export
sclet_mcp_server <- function(objects = list()) {
    if (!requireNamespace("aisdk.mcp", quietly = TRUE) ||
        utils::packageVersion("aisdk.mcp") < "0.1.4") {
        stop("ServeMCP() needs aisdk.mcp >= 0.1.4 (earlier versions cannot read a client's ",
            "requests under Rscript). Install it from YuLab-SMU/aisdk.mcp.", call. = FALSE)
    }
    session <- sclet_mcp_new_session(objects)
    server <- aisdk.mcp::create_mcp_server("sclet", as.character(utils::packageVersion("sclet")))
    for (t in sclet_mcp_tools(session)) {
        # One wrapper for every tool: a session outliving an install must say so
        # at the next call instead of failing inside lazy-load. The Tool is an
        # R6 object with locked bindings, so rebuild it rather than assign.
        wrapped <- sclet_mcp_wrap_tool(t, session)
        server$add_tool(wrapped)
    }
    for (s in AISkills()) {
        local({
            skill <- s
            server$add_resource(uri = paste0("sclet://skills/", skill), name = skill,
                description = paste("sclet skill", skill), mime_type = "text/markdown",
                read_fn = function() ReadAISkill(skill))
        })
    }
    attr(server, "session") <- session
    server
}

#' Serve sclet to an external agent over MCP
#'
#' Starts an MCP server on standard input/output with a resident R session.
#' The agent runs any R code with `run_r` -- the package does not limit what can
#' be done -- and every call is recorded in the ledger of the objects it
#' changes: the code, the parameters the agent declared, the object diff (cells
#' and genes before and after, columns, assays, reductions), printed output and
#' time. `check_analysis` reads that record back and reports what a reader needs
#' to know (cells removed without thresholds, labels without a reference, ...),
#' and `report` renders a report whose numbers come from the records. The
#' registered actions remain available as tested recipes through `run_action`;
#' sclet's skills are served as resources and through `read_skill`.
#'
#' Configure the client to launch `Rscript -e 'sclet::ServeMCP()'`.
#'
#' @param objects Named list of `SingleCellExperiment` objects to start with,
#'   or a named character vector of `.rds` paths.
#' @return Does not return until the client disconnects.
#' @seealso [CheckAnalysis()], [RenderAIReport()], [WriteAIAgentInstructions()]
#' @family AI entry points
#' @examples
#' \dontrun{
#' # In the agent's MCP configuration:
#' #   command: Rscript
#' #   args: ["-e", "sclet::ServeMCP()"]
#' # Use a real .rds path from your own project, or make a small one:
#' #   sce_path <- tempfile(fileext = ".rds")
#' #   saveRDS(scuttle::mockSCE(), sce_path)
#' #   sclet::ServeMCP(c(sce = sce_path))
#' }
#' @export
ServeMCP <- function(objects = list()) {
    if (is.character(objects)) {
        objects <- lapply(objects, readRDS)
    }
    server <- sclet_mcp_server(objects)
    server$listen()
    invisible(NULL)
}
