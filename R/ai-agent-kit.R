#' Give an external agent sclet's skills
#'
#' sclet ships four skills that teach a coding agent (Claude Code, Codex, Cursor,
#' ...) how to drive the package: the driver contract, the analysis stage order,
#' the provenance rules and the claim vocabulary. They are plain Markdown, and
#' `WriteAISkills()` copies them into a directory in the layout those tools read.
#'
#' The point is that **no provider key is needed for any of this**: the agent is
#' the planner, and [ValidateAIPlan()] / [ExecuteAIPlan()] check its plan and run
#' it under the same guardrails a built-in model faces. See
#' [the entry-point overview][sclet-ai-entry-points] and `?sclet-driver`.
#'
#' @param dir Directory to write into. `NULL` writes under the current working
#'   directory's `.sclet/skills` (a neutral default); the three agent layouts are
#'   printed either way, so the reader can move or symlink them.
#' @param skills Which skills to write; defaults to all of them ([AISkills()]).
#' @param overwrite Replace a file that already exists. Defaults to `FALSE`, so a
#'   local edit is never lost silently.
#' @return The paths written, invisibly.
#' @seealso [AISkills()], [ReadAISkill()], [ReadAIPlan()], [WriteAIPlan()]
#' @family AI entry points
#' @examples
#' dir <- file.path(tempdir(), "sclet-skills")
#' WriteAISkills(dir, overwrite = TRUE)
#' list.files(dir, recursive = TRUE)
#' @export
WriteAISkills <- function(dir = NULL, skills = AISkills(), overwrite = FALSE) {
    if (is.null(dir)) {
        dir <- file.path(getwd(), ".sclet", "skills")
    }
    if (!is.character(dir) || length(dir) != 1L || is.na(dir)) {
        sclet_ai_error("sclet_ai_skills_unwritable",
            "`dir` must be a single directory path or NULL.")
    }
    skills <- as.character(skills)
    unknown <- setdiff(skills, AISkills())
    if (length(unknown)) {
        sclet_ai_error("sclet_ai_skills_unwritable",
            paste0("Unknown skill(s): ", paste(shQuote(unknown), collapse = ", "),
                ". Available: ", paste(shQuote(AISkills()), collapse = ", "), "."))
    }
    written <- character()
    for (skill in skills) {
        source_path <- system.file("skills", skill, "SKILL.md", package = "sclet")
        if (!nzchar(source_path) || !file.exists(source_path)) {
            sclet_ai_error("sclet_ai_skills_unwritable",
                paste0("The installed package does not ship the skill ", shQuote(skill),
                    "; reinstall sclet."))
        }
        target_dir <- file.path(dir, skill)
        dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
        target <- file.path(target_dir, "SKILL.md")
        if (file.exists(target) && !isTRUE(overwrite)) {
            message("keeping existing ", target, " (pass overwrite = TRUE to replace)")
        } else {
            file.copy(source_path, target, overwrite = TRUE)
            written <- c(written, target)
        }
    }
    message("Written: ", length(written), " of ", length(skills), " skill(s) under ", dir)
    message("Where the agent looks for them:")
    message("  Claude Code   .claude/skills/<skill>/SKILL.md")
    message("  Codex         AGENTS.md, or a path you paste into the prompt")
    message("  Cursor        .cursor/rules/<skill>.mdc")
    message("No provider key is needed: the agent writes the plan, sclet validates and runs it.")
    invisible(written)
}
