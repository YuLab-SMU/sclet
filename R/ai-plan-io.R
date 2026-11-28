#' Write and read an analysis plan as JSON
#'
#' An external agent is usually better at emitting JSON than at writing nested R
#' lists inside a shell command, and a file it writes is easier to keep, diff and
#' re-run than a command line. `WriteAIPlan()` turns a plan into JSON;
#' `ReadAIPlan()` turns JSON (or a path to it) back into a
#' [sclet_ai_plan][ValidateAIPlan] ready for `ValidateAIPlan()`.
#'
#' The round trip keeps what the plan is judged on: action names, `params`
#' (including `"${step_id.output.field}"` references, which stay strings),
#' `depends_on`, `success_criteria`, `stop_conditions` and the context
#' fingerprint. Derived fields (`validation`, `metadata`) are not written: a plan
#' file is a proposal, and the validation belongs to the object it runs against.
#'
#' @param plan A plan (`sclet_ai_plan`) or a compatible list.
#' @param path File to write, or `NULL` to return the JSON text.
#' @param x A path to a JSON plan file, or JSON text.
#' @return `WriteAIPlan()` returns the JSON text, or `path` invisibly when one is
#'   given. `ReadAIPlan()` returns an `sclet_ai_plan`.
#' @seealso [ValidateAIPlan()], [ExecuteAIPlan()], [new_sclet_ai_plan()]
#' @family AI entry points
#' @examples
#' plan <- new_sclet_ai_plan(
#'     task = "external_plan",
#'     actions = list(
#'         list(id = "s1", action = "normalize_data"),
#'         list(id = "s2", action = "run_pca", params = list(ncomponents = 5L),
#'              depends_on = "s1")
#'     )
#' )
#' json <- WriteAIPlan(plan)
#' same <- ReadAIPlan(json)
#' identical(same$actions, plan$actions)
#' @export
WriteAIPlan <- function(plan, path = NULL) {
    if (!is.list(plan) || is.null(plan$actions) || !length(plan$actions)) {
        sclet_ai_error("sclet_ai_plan_unwritable",
            "`plan` must be a plan with at least one action; it has none.")
    }
    keep <- c("plan_id", "task", "rationale", "context_fingerprint",
        "requires_confirmation", "assumptions", "candidate_routes",
        "selected_route", "success_criteria", "risks", "stop_conditions")
    out <- plan[intersect(keep, names(plan))]
    out$actions <- lapply(plan$actions, function(step) {
        step[c("id", "action", "params", "depends_on", "description",
            "expected_outputs", "requires_confirmation", "max_retries",
            "continue_on_error", "on_failure")]
    })
    out <- Filter(Negate(is.null), out)
    json <- as.character(jsonlite::toJSON(out, auto_unbox = TRUE,
        null = "null", na = "null", digits = NA, pretty = TRUE))
    if (is.null(path)) {
        return(json)
    }
    if (!is.character(path) || length(path) != 1L || is.na(path)) {
        sclet_ai_error("sclet_ai_plan_unwritable",
            "`path` must be a single file path or NULL.")
    }
    writeLines(json, path)
    invisible(path)
}

#' @rdname WriteAIPlan
#' @export
ReadAIPlan <- function(x) {
    if (!is.character(x) || !length(x)) {
        sclet_ai_error("sclet_ai_plan_unreadable",
            "`x` must be JSON text or a path to a JSON file.")
    }
    text <- if (length(x) == 1L && !grepl("^\\s*[\\{\\[]", x)) {
        if (!file.exists(x)) {
            sclet_ai_error("sclet_ai_plan_unreadable",
                paste0("No such plan file: ", x))
        }
        readLines(x, warn = FALSE, encoding = "UTF-8")
    } else {
        x
    }
    raw <- tryCatch(
        jsonlite::fromJSON(paste(text, collapse = "\n"),
            simplifyVector = FALSE, simplifyDataFrame = FALSE),
        error = function(e) sclet_ai_error("sclet_ai_plan_unreadable",
            paste0("The plan is not valid JSON: ", conditionMessage(e)))
    )
    if (!is.list(raw)) {
        sclet_ai_error("sclet_ai_plan_unreadable",
            "The plan must be a JSON object with at least an `actions` array.")
    }
    if (is.null(raw$actions) || !length(raw$actions)) {
        sclet_ai_error("sclet_ai_plan_unreadable",
            paste0("The plan has no `actions`. A plan with zero steps performs ",
                "no analysis and is refused (`plan_empty`); write the steps ",
                "instead."))
    }
    new_sclet_ai_plan(
        task = as.character(raw$task %||% raw$plan_id %||% "external_plan")[[1L]],
        actions = raw$actions,
        context_fingerprint = raw$context_fingerprint %||% NULL,
        rationale = raw$rationale %||% NULL,
        requires_confirmation = raw$requires_confirmation %||% TRUE,
        assumptions = raw$assumptions %||% list(),
        candidate_routes = raw$candidate_routes %||% list(),
        selected_route = raw$selected_route %||% NULL,
        success_criteria = raw$success_criteria %||% list(),
        risks = raw$risks %||% list(),
        stop_conditions = raw$stop_conditions %||% list(),
        metadata = list(source = "ReadAIPlan")
    )
}
