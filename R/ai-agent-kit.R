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

#' Tell an agent, in the project, that this project analyses single-cell data with sclet
#'
#' A skill only fires if the agent knows it is in play. Asked "analyse this
#' single-cell data" with nothing else, an agent writes Seurat or scanpy code --
#' the skill descriptions cannot help it, because it is not looking for a
#' single-cell package at all. The missing piece is a line in the file the tool
#' reads at start-up: `AGENTS.md` (Codex, this harness) or `CLAUDE.md`
#' (Claude Code).
#'
#' `WriteAIAgentInstructions()` writes that block, between markers so a re-run
#' updates it instead of appending a second copy, and leaves anything else in
#' the file alone.
#'
#' @param dir Project directory. Defaults to the working directory.
#' @param files Instruction files to write. Defaults to `AGENTS.md` and
#'   `CLAUDE.md`; a file that already exists is edited in place.
#' @param skills_dir Where [WriteAISkills()] put the skills, relative to `dir`.
#' @return The paths written, invisibly.
#' @seealso [WriteAISkills()], [AISkills()]
#' @family AI entry points
#' @examples
#' dir <- file.path(tempdir(), "proj")
#' dir.create(dir)
#' WriteAIAgentInstructions(dir)
#' readLines(file.path(dir, "AGENTS.md"))
#' @export
WriteAIAgentInstructions <- function(dir = ".", files = c("AGENTS.md", "CLAUDE.md"),
    skills_dir = ".sclet/skills") {
    if (!is.character(dir) || length(dir) != 1L || is.na(dir)) {
        sclet_ai_error("sclet_ai_instructions_unwritable",
            "`dir` must be a single directory path.")
    }
    if (!dir.exists(dir)) {
        sclet_ai_error("sclet_ai_instructions_unwritable",
            paste0("No such directory: ", dir))
    }
    block <- c(
        "<!-- sclet:begin (written by sclet::WriteAIAgentInstructions(); edit outside the markers) -->",
        "## Single-cell analysis in this project",
        "",
        "This project analyses single-cell data with the R package **sclet**",
        "(`requireNamespace(\"sclet\")`).",
        "",
        "- Do NOT write an ad-hoc Seurat or scanpy pipeline for clustering,",
        "  annotation, integration, trajectory, velocity, cell-cell communication,",
        "  spatial or multimodal work.",
        "- Start here: `list_objects` (or `load_object`) -> `next_steps`. Read",
        "  `read_skill(\"sclet-driver\")` before executing anything; consult",
        "  `sclet-analysis` when choosing a mainline. Use `list_actions` only if",
        "  the `next_steps` shortlist does not name the action you need.",
        paste0("- The shipped copies are `", skills_dir,
            "/sclet-driver/SKILL.md`, then `", skills_dir, "/sclet-analysis/SKILL.md`."),
        "- The preferred MCP loop is `next_steps -> result_data/plot -> run_action",
        "  (or run_r) -> check_analysis -> report`; these are the `[core]` tools.",
        "- If the `sclet` MCP server is connected (`Rscript -e 'sclet::ServeMCP()'`),",
        "  work through it. Choose the execution route by scope: `run_action` for",
        "  one registered recipe (validated), `run_r` for arbitrary R code (recorded",
        "  but not validated), and `ExecuteAIPlan` for a multi-step plan. Prefer the",
        "  registered action when one exists. `run_r` records the code, the declared",
        "  params that shape a result (thresholds, resolution, dims, reference) and",
        "  the `rationale`; finish with `check_analysis` and `report`. Long steps go",
        "  through `start_job`.",
        "- Without the server, work in rounds: write a plan as JSON, validate it with",
        "  `ValidateAIPlan()`, execute with `ExecuteAIPlan()`, close the round with",
        "  `CloseAIRound()`. The driver skill has the exact recipe.",
        "- If you write files, call `set_project_dir` with your project directory first:",
        "  `check_analysis` resolves a step's declared output paths against it.",
        "- Decisions that belong to the user (the annotation reference, which column",
        "  is the batch) are asked, not guessed. Labels without a reference are",
        "  provisional readings of marker genes and are reported as such.",
        "<!-- sclet:end -->"
    )
    written <- character()
    for (file in files) {
        path <- file.path(dir, file)
        existing <- if (file.exists(path)) readLines(path, warn = FALSE) else
            c(paste0("# ", tools::file_path_sans_ext(file), " instructions"), "")
        begin <- grep("^<!-- sclet:begin", existing)
        end <- grep("^<!-- sclet:end -->", existing)
        out <- if (length(begin) && length(end) && begin[[1L]] < end[[1L]]) {
            c(existing[seq_len(begin[[1L]] - 1L)], block,
                existing[seq.int(end[[1L]] + 1L, length(existing))])
        } else {
            c(existing, if (length(existing) && nzchar(existing[[length(existing)]])) "", block)
        }
        writeLines(out, path)
        written <- c(written, path)
    }
    message("Wrote the sclet block into: ", paste(written, collapse = ", "))
    invisible(written)
}
