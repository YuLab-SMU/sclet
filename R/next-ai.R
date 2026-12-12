#' AI interpretation of the Next() navigator
#'
#' `Next(sce)` is deliberately deterministic and offline: it is the first door
#' in the five-minute path and needs no provider or API key. `NextAI()` is the
#' explicit opt-in layer that hands the navigator's structured result to the
#' configured model and returns an AI reading of what to do next. It never
#' executes an action and never replaces the deterministic result.
#'
#' @param object A `SingleCellExperiment`.
#' @param question Optional question to focus the AI reading.
#' @param navigation An optional precomputed [Next()] result, to avoid running
#'   the readiness gates twice.
#' @param model Optional model passed to `sclet_ai_call()`.
#' @param structured_output Logical; request structured output from the model.
#' @param ... Additional arguments passed to `sclet_ai_call()`.
#' @return The result of `sclet_ai_call()` with an added `navigation` field
#'   (the deterministic `Next()` result) and metadata marking the interface.
#' @export
#' @examples
#' \dontrun{
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
#' ai <- NextAI(sce, "What should I run first?")
#' }
NextAI <- function(object, question = NULL, navigation = NULL, model = NULL,
                   structured_output = TRUE, ...) {
    if (!methods::is(object, "SingleCellExperiment")) {
        stop("`object` must be a SingleCellExperiment.", call. = FALSE)
    }
    nav <- navigation %||% Next(object)
    context <- list(
        interface = "NextAI",
        navigation = nav,
        question = question %||% "What should I do next with this object?"
    )
    system_prompt <- paste(
        "You are interpreting a deterministic sclet navigator.",
        "Use only facts in context$navigation; do not invent an analysis result,",
        "claim a causal effect, or execute an action.",
        "Recommend at most three next steps, ordered, each naming a concrete",
        "sclet function or registered action. Respect the navigator's grouped",
        "actions: Start here beats Ready to run, which beats Needs your input,",
        "which beats Can wait. If a gate says clarification_required, ask the",
        "user instead of guessing a value."
    )
    result <- sclet_ai_call(
        task = as.character(context$question),
        context = context,
        tools = list(),
        model = model,
        system_prompt = system_prompt,
        structured_output = structured_output,
        object = object,
        ...
    )
    result$navigation <- nav
    result$metadata <- utils::modifyList(
        result$metadata %||% list(),
        list(interface = "NextAI", read_only = TRUE,
            actions_executed = FALSE,
            navigation_fingerprint = nav$object_summary %||% list())
    )
    result
}
