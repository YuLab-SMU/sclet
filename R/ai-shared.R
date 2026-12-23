# Helpers the ledger, the gates and the evidence recorders need.
#
# These seven lived in files that are moving to `sclet.ai` (the executor,
# the planner, the MCP server, the entry points) while the half that stays
# in core calls them. They are data-shape helpers -- a registry row list, a
# plan constructor, a lookup table, a parameter reader -- not engine logic
# (stage 5, 2026-12).

#' Define one explicitly registered AI execution action
#'
#' @param name Stable action name used in plans.
#' @param handler Function receiving `(object, params)` and returning an updated
#'   `SingleCellExperiment` by default.
#' @param description Human-readable action description.
#' @param prerequisites Function receiving `(object, params)` and returning
#'   `TRUE`, `FALSE`, or a character explanation.
#' @param returns Either `"sce"` or `"value"`.
#' @param requires_confirmation Logical. `NULL` (the default) derives it from
#'   `returns`: every registered action measured 2026-10-25 shows
#'   `requires_confirmation == (returns == "sce")` with zero exceptions, so a
#'   SCE-returning action needs confirmation and a value-returning one does
#'   not. Pass an explicit TRUE/FALSE only to override that rule.
#' @param input_schema Optional named parameter schema. Character vectors of
#'   length greater than one are treated as enumerations; scalar values name
#'   primitive types.
#' @param output_schema Optional bounded output schema metadata.
#' @param mutates_object Logical. Whether the handler may modify the SCE.
#' @param allowed_state_types Optional state types the handler may write.
#' @param estimated_cost Optional cost label such as `"low"`, `"medium"`, or `"high"`.
#' @param idempotent Logical. Whether repeating the action is expected to be safe.
#' @param planner_visible Logical. When `FALSE` the action is kept out of the
#'   planner catalog (`available_actions`) while remaining validatable and
#'   executable. Use it for actions whose required input a model cannot supply.
#' @param replaces_object Logical. When `TRUE` the handler returns a DIFFERENT
#'   object (for example, a metacell object) and the previous state records are
#'   not preserved. Such an action must be the only step of its plan.
#' @return An action descriptor.
#' @examples
#' # Register a custom action and put it in a registry.
#' my_action <- AIAction(
#'     name = "count_cells",
#'     handler = function(object, params) ncol(object),
#'     description = "Count the cells on the object",
#'     returns = "value"
#' )
#' registry <- AIExecutionRegistry(list(my_action))
#' names(registry)
#' @export
AIAction <- function(
    name,
    handler,
    description = NULL,
    prerequisites = function(object, params) TRUE,
    returns = c("sce", "value"),
    requires_confirmation = NULL,
    input_schema = list(),
    output_schema = list(),
    mutates_object = NULL,
    allowed_state_types = character(),
    estimated_cost = "low",
    idempotent = FALSE,
    planner_visible = TRUE,
    replaces_object = FALSE
) {
    returns <- match.arg(returns)
    estimated_cost <- match.arg(estimated_cost, c("low", "medium", "high"))
    if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
        stop("`name` must be a single non-empty character string.")
    }
    if (!is.function(handler)) {
        stop("`handler` must be a function.")
    }
    if (!is.function(prerequisites)) {
        stop("`prerequisites` must be a function.")
    }
    if (!is.list(input_schema) || is.null(names(input_schema)) && length(input_schema)) {
        stop("`input_schema` must be a named list.")
    }
    if (!is.list(output_schema)) {
        stop("`output_schema` must be a list.")
    }
    if (is.null(mutates_object)) {
        mutates_object <- identical(returns, "sce")
    }
    # Same derivation as mutates_object: measured across the 51 registered
    # actions (2026-10-25), requires_confirmation tracked returns with ZERO
    # exceptions (every "sce" TRUE, every "value" FALSE). Writing both by hand
    # is how an action ends up contradicting itself (mutating while requiring
    # no confirmation); deriving it removes that class entirely.
    if (is.null(requires_confirmation)) {
        requires_confirmation <- identical(returns, "sce")
    }
    if (!is.logical(mutates_object) || length(mutates_object) != 1L || is.na(mutates_object)) {
        stop("`mutates_object` must be a single non-missing logical value.")
    }
    if (!is.logical(requires_confirmation) || length(requires_confirmation) != 1L || is.na(requires_confirmation)) {
        stop("`requires_confirmation` must be a single non-missing logical value.")
    }
    if (!is.logical(idempotent) || length(idempotent) != 1L || is.na(idempotent)) {
        stop("`idempotent` must be a single non-missing logical value.")
    }
    if (!is.logical(planner_visible) || length(planner_visible) != 1L || is.na(planner_visible)) {
        stop("`planner_visible` must be a single non-missing logical value.")
    }
    if (!is.logical(replaces_object) || length(replaces_object) != 1L || is.na(replaces_object)) {
        stop("`replaces_object` must be a single non-missing logical value.")
    }
    allowed_state_types <- as.character(allowed_state_types)
    descriptor <- list(
        name = name,
        description = description %||% paste("Execute registered action", name),
        handler = handler,
        prerequisites = prerequisites,
        returns = returns,
        requires_confirmation = isTRUE(requires_confirmation),
        input_schema = input_schema,
        output_schema = output_schema,
        mutates_object = isTRUE(mutates_object),
        allowed_state_types = allowed_state_types,
        estimated_cost = estimated_cost,
        idempotent = isTRUE(idempotent),
        replaces_object = isTRUE(replaces_object),
        # FALSE keeps an action out of the PLANNER catalog only. It stays
        # validatable and executable: the driver path (a person or an external
        # agent writing the plan) is a supported route, and an action whose
        # required input is a file path, a matrix or a user's gene set cannot be
        # proposed by a model that has no way to supply it.
        planner_visible = isTRUE(planner_visible)
    )
    class(descriptor) <- c("sclet_ai_action", "list")
    descriptor
}

#' Build an allowlisted AI execution registry
#'
#' An empty registry is the default. Actions are never discovered from the
#' global environment or invoked by name unless explicitly registered here.
#'
#' @param actions Named list of `AIAction()` descriptors.
#' @return An object of class `sclet_ai_execution_registry`.
#' @examples
#' action <- AIAction(
#'     name = "count_cells",
#'     handler = function(object, params) ncol(object),
#'     returns = "value"
#' )
#' registry <- AIExecutionRegistry(list(action))
#' registry[["count_cells"]]$name
#' @export
AIExecutionRegistry <- function(actions = list()) {
    if (is.null(actions)) {
        actions <- list()
    }
    if (!is.list(actions)) {
        stop("`actions` must be a list of AIAction descriptors.")
    }
    normalized <- list()
    for (i in seq_along(actions)) {
        action <- actions[[i]]
        if (!inherits(action, "sclet_ai_action")) {
            if (is.list(action) && is.function(action$handler)) {
                action <- do.call(
                    AIAction,
                    c(
                        list(
                            name = action$name %||% names(actions)[[i]],
                            handler = action$handler
                        ),
                        action[setdiff(names(action), c("name", "handler"))]
                    )
                )
            } else {
                stop("Every execution registry entry must be an AIAction descriptor.")
            }
        }
        name <- action$name
        if (is.null(name) || !nzchar(name)) {
            stop("Every execution action must have a name.")
        }
        if (!is.null(normalized[[name]])) {
            stop("Duplicate execution action: ", name)
        }
        normalized[[name]] <- action
    }
    class(normalized) <- c("sclet_ai_execution_registry", "list")
    normalized
}

sclet_ai_resolve_cellrank_record <- function(object, cellrank_id = NULL) {
    records <- sclet_get_state_records(object, "trajectory")
    is_cellrank <- vapply(records, function(record) {
        identical(as.character(record$status %||% "completed")[[1L]], "completed") &&
            (identical(as.character(record$method %||% ""), "CellRank") ||
                identical(as.character(record$artifacts$analysis_key %||% ""), "cellrank") ||
                identical(tolower(as.character(record$artifacts$analysis_key %||% "")), "cellrank"))
    }, logical(1L))
    ids <- names(records)[is_cellrank]
    if (!length(ids)) {
        return(list(id = NULL, record = NULL, message = paste0(
            "cellrank_record_missing: no completed CellRank trajectory record is available; ",
            "run run_fate_analysis first. Available trajectory records: ",
            if (length(records)) paste(names(records), collapse = ", ") else "(none)"
        )))
    }
    if (!is.null(cellrank_id) && (!is.character(cellrank_id) || length(cellrank_id) != 1L ||
        is.na(cellrank_id) || !nzchar(trimws(cellrank_id)))) {
        return(list(id = NULL, record = NULL, message = paste0(
            "cellrank_id_unknown: cellrank_id must be a single non-empty record id. ",
            "Available CellRank records: ", paste(ids, collapse = ", ")
        )))
    }
    if (!is.null(cellrank_id) && !cellrank_id %in% ids) {
        return(list(id = NULL, record = NULL, message = paste0(
            "cellrank_id_unknown: trajectory record '", cellrank_id,
            "' is not a completed CellRank record. Available CellRank records: ",
            paste(ids, collapse = ", ")
        )))
    }
    id <- if (is.null(cellrank_id)) ids[[1L]] else cellrank_id
    list(id = id, record = records[[id]], message = NULL)
}

sclet_ai_terminal_state_codes <- function(object, record) {
    terminal_state_column <- as.character(record$artifacts$terminal_state_col %||% "")
    if (length(terminal_state_column) != 1L || !nzchar(terminal_state_column)) return(character())
    coldata <- tryCatch(SummarizedExperiment::colData(object), error = function(e) NULL)
    if (is.null(coldata) || !terminal_state_column %in% colnames(coldata)) return(character())
    labels <- as.character(coldata[[terminal_state_column]])
    labels <- unique(labels[!is.na(labels) & nzchar(labels)])
    if (!length(labels)) return(character())
    paste0("cluster_", seq_along(labels))
}

sclet_ai_vector_param <- function(value, type = c("character", "integer")) {
    type <- match.arg(type)
    if (is.list(value)) value <- unlist(value, use.names = FALSE)
    if (type == "character") return(as.character(value))
    ranged <- sclet_ai_range_vector(value)
    if (!is.null(ranged)) return(as.integer(ranged))
    # Untrusted model output can put a non-numeric value (or a type label such
    # as "integer") where an integer vector is expected. A bare as.integer()
    # still returns NA there but emits "NAs introduced by coercion", which
    # duplicates an error the schema check already reports properly
    # ("parameter <x> has invalid type"). Coerce quietly; the invalid value is
    # still rejected downstream by that schema check.
    suppressWarnings(as.integer(value))
}

#' Check an analysis after the fact
#'
#' Reads the code steps recorded by the MCP session (`ServeMCP()`) and the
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
#' @seealso `ServeMCP()`, `RenderAIReport()`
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

#' Construct an analysis plan returned by the R-native AI planner
#'
#' @param task Short planning task identifier.
#' @param actions A list of normalized action steps.
#' @param context_fingerprint Fingerprint of the ledger used to make the plan.
#' @param rationale Optional natural-language planning rationale.
#' @param requires_confirmation Logical. Whether execution requires explicit confirmation.
#' @param ai_result Optional `sclet_ai_result` that produced the plan.
#' @param metadata Additional plan metadata.
#' @param assumptions Optional character vector or list of planning assumptions.
#' @param candidate_routes Optional list of named route descriptors (each with at
#'   minimum `id` and `description`).
#' @param selected_route Optional character naming one element of
#'   `candidate_routes`, or free text when `candidate_routes` is empty.
#' @param success_criteria Optional list of named criterion descriptors.
#' @param risks Optional character vector or list of known risks.
#' @param stop_conditions Optional list of named stop-condition descriptors.
#' @return An object of class `sclet_ai_plan`.
#'
#' @details
#' Exported so that an EXTERNAL agent can drive sclet without the `aisdk`
#' package: the agent reads the shipped skills (`AISkills()` /
#' `ReadAISkill()`), writes the plan itself with this constructor, and hands
#' it to `ValidateAIPlan()` / `ExecuteAIPlan()` -- the same validation,
#' fingerprint binding, ledger recording and evidence registration a
#' provider-written plan gets. The AI provider is only required when the
#' planner itself is a model (`AIPlanAnalysis()`); the engine never is.
#' The plan's `context_fingerprint` must come from
#' `GetAnalysisLedger(object)$fingerprint` for the object the plan will run
#' against, or validation refuses it as stale.
#'
#' @examples
#' # No model is involved: the plan is written by hand (or by an external
#' # agent) and checked by the same validator a model-written plan meets.
#' if (requireNamespace("sclet.ai", quietly = TRUE)) {
#'     sce <- scuttle::mockSCE(ncells = 40, ngenes = 60)
#'     registry <- sclet.ai::AIDefaultExecutionRegistry(sce,
#'         include = c("preprocess", "dimred"))
#'     plan <- new_sclet_ai_plan(
#'         task = "normalise_and_select",
#'         context_fingerprint = GetAnalysisLedger(sce)$fingerprint,
#'         actions = list(
#'             list(id = "s1", action = "normalize_data"),
#'             list(id = "s2", action = "find_variable_features",
#'                  params = list(nfeatures = 30L, method = "scran"),
#'                  depends_on = "s1")
#'         )
#'     )
#'     v <- sclet.ai::ValidateAIPlan(plan, object = sce, registry = registry)
#'     v$valid
#' }
#' # A validation bound to `sce` carries the token ExecuteAIPlan() needs:
#' # ExecuteAIPlan(sce, plan, registry, validation = v, dry_run = FALSE,
#' #     confirmation = v$confirmation_token)
#' @export
new_sclet_ai_plan <- function(
    task = "analysis_plan",
    actions = list(),
    context_fingerprint = NULL,
    rationale = NULL,
    requires_confirmation = TRUE,
    ai_result = NULL,
    metadata = list(),
    assumptions = list(),
    candidate_routes = list(),
    selected_route = NULL,
    success_criteria = list(),
    risks = list(),
    stop_conditions = list()
) {
    if (!is.character(task) || length(task) != 1L || is.na(task) || !nzchar(task)) {
        stop("`task` must be a single non-empty character string.")
    }
    plan <- list(
        plan_id = sclet_ai_plan_id(task),
        task = task,
        rationale = rationale,
        context_fingerprint = context_fingerprint,
        actions = sclet_ai_normalize_plan_actions(actions),
        requires_confirmation = isTRUE(requires_confirmation),
        ai_result = ai_result,
        metadata = metadata,
        assumptions = as.list(assumptions),
        candidate_routes = if (is.null(candidate_routes)) list() else candidate_routes,
        selected_route = selected_route,
        success_criteria = sclet_ai_normalize_success_criteria(success_criteria),
        risks = as.list(risks),
        stop_conditions = sclet_ai_normalize_stop_conditions(stop_conditions)
    )
    class(plan) <- c("sclet_ai_plan", "list")
    plan
}

sclet_ai_clarification_engines <- function() {
    c("CellChat", "CellPhoneDB", "NicheNet")
}

sclet_ai_range_vector <- function(value) {
    if (!is.character(value) || length(value) != 1L || is.na(value)) return(NULL)
    text <- gsub("[[:space:]]+", "", value)
    match <- regmatches(text, regexec("^c?\\(?(-?[0-9]+):(-?[0-9]+)\\)?$", text))[[1L]]
    if (!length(match)) return(NULL)
    from <- suppressWarnings(as.integer(match[[2L]]))
    to <- suppressWarnings(as.integer(match[[3L]]))
    if (is.na(from) || is.na(to) || abs(to - from) > 100000L) return(NULL)
    seq.int(from, to)
}

sclet_ai_plan_id <- function(task = "analysis_plan") {
    stamp <- format(Sys.time(), "%Y%m%d%H%M%S")
    suffix <- paste(sample(c(letters, 0:9), 8L, replace = TRUE), collapse = "")
    paste(c("plan", task, stamp, suffix), collapse = "_")
}

sclet_ai_normalize_plan_actions <- function(actions) {
    if (is.null(actions)) {
        return(list())
    }
    if (!is.list(actions)) {
        actions <- as.list(actions)
    }
    lapply(seq_along(actions), function(i) {
        action <- actions[[i]]
        if (is.character(action) && length(action) == 1L) {
            action <- list(action = action)
        }
        if (!is.list(action)) {
            return(list(
                id = paste0("step_", i),
                action = NULL,
                params = list(),
                depends_on = character(),
                description = as.character(action)[[1L]]
            ))
        }
        name <- action$action %||% action$name %||% action$command
        params <- action$params %||% list()
        if (!is.list(params)) {
            params <- list(value = params)
        }
        # A plan written against the old action vocabulary is normalized to
        # the canonical names before validation (2026-12-12).
        if (!is.null(name)) {
            params <- sclet_ai_action_params_canonical(
                as.character(name)[[1L]], params)
        }
        depends_on <- action$depends_on %||% action$depends %||% character()
        list(
            id = as.character(action$id %||% paste0("step_", i))[[1L]],
            action = if (is.null(name)) NULL else as.character(name)[[1L]],
            params = params,
            depends_on = as.character(depends_on),
            description = action$description %||% action$rationale %||% NULL,
            expected_outputs = action$expected_outputs %||% list(),
            requires_confirmation = if (is.null(action$requires_confirmation)) TRUE else isTRUE(action$requires_confirmation),
            max_retries = sclet_ai_coerce_integer(action$max_retries, default = 0L),
            continue_on_error = if (is.null(action$continue_on_error)) FALSE else isTRUE(action$continue_on_error)
        )
    })
}

sclet_ai_normalize_success_criteria <- function(success_criteria) {
    if (is.null(success_criteria)) {
        return(list())
    }
    if (!is.list(success_criteria)) {
        success_criteria <- as.list(success_criteria)
    }
    lapply(seq_along(success_criteria), function(i) {
        criterion <- success_criteria[[i]]
        if (is.character(criterion) && length(criterion) == 1L) {
            criterion <- list(description = criterion)
        }
        if (!is.list(criterion)) {
            return(list(
                id = paste0("criterion_", i),
                description = as.character(criterion)[[1L]],
                source = "action_output",
                step_id = NULL,
                evidence_id = NULL,
                check = "exists",
                field = NULL,
                value = NULL
            ))
        }
        list(
            id = as.character(criterion$id %||% paste0("criterion_", i))[[1L]],
            description = as.character(criterion$description %||% "")[[1L]],
            source = as.character(criterion$source %||% "action_output")[[1L]],
            step_id = if (is.null(criterion$step_id)) NULL else as.character(criterion$step_id)[[1L]],
            evidence_id = if (is.null(criterion$evidence_id)) NULL else as.character(criterion$evidence_id)[[1L]],
            check = as.character(criterion$check %||% "exists")[[1L]],
            field = if (is.null(criterion$field)) NULL else as.character(criterion$field)[[1L]],
            value = criterion$value
        )
    })
}

sclet_ai_normalize_stop_conditions <- function(stop_conditions) {
    if (is.null(stop_conditions)) {
        return(list())
    }
    if (!is.list(stop_conditions)) {
        stop_conditions <- as.list(stop_conditions)
    }
    lapply(seq_along(stop_conditions), function(i) {
        condition <- stop_conditions[[i]]
        if (is.character(condition) && length(condition) == 1L) {
            condition <- list(description = condition)
        }
        if (!is.list(condition)) {
            return(list(
                id = paste0("stop_condition_", i),
                description = as.character(condition)[[1L]],
                source = "action_output",
                step_id = NULL,
                evidence_id = NULL,
                check = "exists",
                field = NULL,
                value = NULL
            ))
        }
        list(
            id = as.character(condition$id %||% paste0("stop_condition_", i))[[1L]],
            description = as.character(condition$description %||% "")[[1L]],
            source = as.character(condition$source %||% "action_output")[[1L]],
            step_id = if (is.null(condition$step_id)) NULL else as.character(condition$step_id)[[1L]],
            evidence_id = if (is.null(condition$evidence_id)) NULL else as.character(condition$evidence_id)[[1L]],
            check = as.character(condition$check %||% "exists")[[1L]],
            field = if (is.null(condition$field)) NULL else as.character(condition$field)[[1L]],
            value = condition$value
        )
    })
}

sclet_mcp_code_records <- function(object) {
    analyses <- tryCatch(sclet_get_state(object)$cache, error = function(e) list()) %||% list()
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

#' Coerce a possibly-malformed model-supplied value to a single integer
#'
#' Model output is untrusted and may put a non-numeric string, `NA`, or a
#' length-0 value where an integer is expected (e.g. `max_retries`,
#' `ncomponents`). Plain `as.integer()` on such input still returns a
#' value (`NA`) but raises an "NAs introduced by coercion" warning, which
#' pollutes logs during normalization/validation of a plan that is
#' expected to be checked for exactly this kind of malformation. This
#' coerces quietly and substitutes `default` when the result is `NA`.
#'
#' @param value The raw value to coerce.
#' @param default Integer to use when `value` is `NULL`, length-0, or not
#'   coercible to a finite integer.
#' @return A single integer, never `NA`.
sclet_ai_coerce_integer <- function(value, default = 0L) {
    if (is.null(value) || !length(value)) {
        return(as.integer(default))
    }
    coerced <- suppressWarnings(as.integer(value[[1L]]))
    if (is.na(coerced)) {
        return(as.integer(default))
    }
    coerced
}
