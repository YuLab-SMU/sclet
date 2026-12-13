#' One-line onboarding instruction for external AI agents
#'
#' `ai_instruction()` prints a single sentence telling an external agent which
#' shipped document to read in order to configure sclet skills and MCP tools.
#' It is the one command a user needs to give their agent.
#'
#' @return Invisibly, the path to the onboarding document.
#' @seealso [WriteAISkills()], [WriteAIAgentInstructions()], [ServeMCP()],
#'   [sclet-ai-loop], [sclet-recipes]
#' @export
#' @examples
#' ai_instruction()
ai_instruction <- function() {
    path <- system.file("ai", "AGENT-ONBOARDING.md", package = "sclet")
    if (!nzchar(path) || !file.exists(path)) {
        stop("sclet's agent onboarding document is missing; reinstall the package.",
            call. = FALSE)
    }
    cat("Read ", path,
        " and follow it to configure sclet skills and MCP tools.\n", sep = "")
    invisible(path)
}
