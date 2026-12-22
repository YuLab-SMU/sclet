# The "Continue" stage: one sclet.ai::RunAIAnalysis() round must hand the next one both
# halves of a previous round (AGENTS.md, "A previous round is TWO records").
#
# Before 2026-11-28 sclet.ai::RunAIAnalysis() recorded `ai_plan_*` and the execution but
# never an `ai_report*` record, so on round 2 the progression judge found no
# report and said "first_round: no previous round", and the previous round's
# warnings never reached the planner. A round whose report was blocked could be
# continued from silently. And `analysis_story$design_confirmations` was empty
# in every planning context although the design gate saw the record.
#
# No model is called: `options(sclet.ai.call = )` returns responses with the
# REAL schema keys (`answer`, `proposed_actions`, `warnings`).

testthat::skip_if_not_installed("sclet.ai")
continue_sce <- function() {
    set.seed(42)
    scuttle::mockSCE(ncells = 20, ngenes = 50)
}

# A planner that always proposes one real, fast step, and records every context
# it was handed (sanitized, i.e. exactly what a provider would receive).
continue_planner <- function(seen, warnings = list()) {
    function(task, context, ...) {
        seen$contexts <- c(seen$contexts, list(context))
        list(
            answer = "normalise the counts",
            proposed_actions = list(list(id = "s1", action = "normalize_data",
                params = list())),
            warnings = warnings
        )
    }
}

test_that("round 2 compares itself with round 1's two records, not 'first_round'", {
    seen <- new.env()
    old <- options(sclet.ai.call = continue_planner(seen))
    on.exit(options(old), add = TRUE)

    r1 <- sclet.ai::RunAIAnalysis(continue_sce(), goal = "normalise the data", confirm = "yes")
    expect_identical(r1$status, "completed")
    expect_identical(r1$report$round_progression$progression_class, "first_round")
    # the round's report is a ledger record of the shape the judge reads
    expect_match(r1$report$report_id, "^ai_report_")
    rec <- sclet:::sclet_get_state(r1$object)$cache[[r1$report$report_id]]
    expect_identical(rec$type, "ai_report")
    expect_identical(rec$params$execution_id, r1$execution$execution_id)
    expect_identical(rec$params$round_status, "completed")
    expect_null(rec$params$continue_blocked)
    expect_true(is.list(rec$artifacts$warnings))
    expect_true("cited_user_decisions" %in% names(rec$summary))

    r2 <- sclet.ai::RunAIAnalysis(r1$object, goal = "normalise the data", confirm = "yes")
    p <- r2$report$round_progression
    expect_false(identical(p$progression_class, "first_round"))
    expect_true(p$progression_class %in%
        c("advanced", "confirmatory", "no_progress", "regressed"))
    # names round 1's records, not merely "some" records
    expect_identical(p$previous_report_id, r1$report$report_id)
    expect_identical(p$previous_execution_id, r1$execution$execution_id)
    # the same step again with the same params is a replay
    expect_identical(p$n_repeated_steps, 1L)
    expect_identical(p$progression_class, "no_progress")
})

test_that("round 1's report warnings reach round 2's planner and its judge", {
    sentinel <- "SENTINEL_W1 doublet rate is high in group_2"
    seen <- new.env()
    prompts <- character()
    real_call <- sclet:::sclet_ai_call
    testthat::local_mocked_bindings(
        sclet_ai_call = function(..., system_prompt = NULL) {
            prompts <<- c(prompts, as.character(system_prompt))
            real_call(..., system_prompt = system_prompt)
        }
    )
    old <- options(sclet.ai.call = continue_planner(seen, warnings = list(sentinel)))
    on.exit(options(old), add = TRUE)

    r1 <- sclet.ai::RunAIAnalysis(continue_sce(), goal = "normalise the data", confirm = "yes")
    rec <- sclet:::sclet_get_state(r1$object)$cache[[r1$report$report_id]]
    # recorded where the judge reads it: artifacts$warnings, a list of strings
    expect_true(sentinel %in% unlist(rec$artifacts$warnings))
    round1_input <- paste(deparse(seen$contexts[[1L]]), collapse = " ")
    expect_false(grepl("SENTINEL_W1", round1_input, fixed = TRUE))

    old2 <- options(sclet.ai.call = continue_planner(seen))
    r2 <- sclet.ai::RunAIAnalysis(r1$object, goal = "normalise the data", confirm = "yes")
    options(old2)
    ctx2 <- seen$contexts[[length(seen$contexts)]]
    prev <- ctx2$analysis_story$previous_round
    expect_identical(prev$report_id, r1$report$report_id)
    expect_identical(prev$status, "completed")
    expect_false(isTRUE(prev$blocked))
    expect_true(sentinel %in% prev$warnings)
    expect_identical(prev$n_warnings, 1L)
    # the planner is told to answer it
    round2_prompt <- prompts[[length(prompts)]]
    expect_match(round2_prompt, "context$analysis_story$previous_round", fixed = TRUE)
    expect_match(round2_prompt, "Respond to EACH of its", fixed = TRUE)
    # and the judge counts it
    expect_identical(r2$report$round_progression$n_warnings, 1L)
    expect_identical(r2$report$round_progression$n_warnings_ignored, 1L)
})

test_that("interpretation warnings and limitations go into the round's report", {
    old <- options(sclet.ai.call = function(task, context, ...) {
        if (identical(task, "analysis_plan")) {
            return(list(answer = "normalise",
                proposed_actions = list(list(id = "s1", action = "normalize_data",
                    params = list()))))
        }
        list(
            answer = "the counts were normalised",
            findings = list(list(statement = "library sizes differ",
                claim_level = "hypothesis",
                limitations = list("SENTINEL_LIM only 20 cells"))),
            warnings = list("SENTINEL_INTERP size factors are unstable")
        )
    })
    on.exit(options(old), add = TRUE)
    r1 <- sclet.ai::RunAIAnalysis(continue_sce(), goal = "normalise the data",
        confirm = "yes", interpret = TRUE)
    expect_null(r1$report$interpretation_error)
    rec <- sclet:::sclet_get_state(r1$object)$cache[[r1$report$report_id]]
    w <- unlist(rec$artifacts$warnings)
    expect_true("SENTINEL_INTERP size factors are unstable" %in% w)
    expect_true("limitation: SENTINEL_LIM only 20 cells" %in% w)
})

test_that("the previous-round block is bounded and passes the strict sanitizer", {
    many <- sprintf("warning %02d %s", 1:11, strrep("x", 200))
    sce <- continue_sce()
    sce <- sclet.ai::RecordAIResult(sce, new_sclet_ai_result(
        task = "report", answer = "driver round",
        warnings = as.list(many),
        metadata = list(provider = "driver", round_status = "completed")
    ), id = "ai_report_round1")
    ctx <- sclet:::sclet_ai_context(sce, target = "planning", detail = "full")
    prev <- ctx$analysis_story$previous_round
    expect_identical(prev$report_id, "ai_report_round1")
    expect_identical(prev$n_warnings, 11L)
    expect_identical(prev$n_warnings_omitted, 3L)
    expect_length(prev$warnings, 8L)
    expect_true(all(nchar(prev$warnings) <= 120L))
    sanitized <- sclet:::sclet_ai_sanitize_context(NULL, ctx, privacy = "strict")
    out <- sanitized$payload$analysis_story$previous_round
    expect_identical(out$warnings, prev$warnings)
    expect_identical(out$n_warnings, 11L)
    expect_false(any(grepl("previous_round", sanitized$policy$redacted_fields,
        fixed = TRUE)))
})

test_that("a blocked round refuses the next round unless force = TRUE", {
    sce <- continue_sce()
    registry <- AIExecutionRegistry(list(
        normalize_data = sclet.ai::AIDefaultExecutionRegistry(sce, include = "preprocess")[["normalize_data"]],
        fail_step = sclet.ai::AIAction(
            name = "fail_step",
            handler = function(object, params) stop("deliberate failure"),
            returns = "sce",
            mutates_object = TRUE,
            allowed_state_types = character()
        )
    ))
    calls <- 0L
    old <- options(sclet.ai.call = function(task, context, ...) {
        calls <<- calls + 1L
        list(answer = "run the failing step",
            proposed_actions = list(list(id = "f1", action = "fail_step", params = list())))
    })
    on.exit(options(old), add = TRUE)

    r1 <- sclet.ai::RunAIAnalysis(sce, goal = "try it", registry = registry, confirm = "yes")
    expect_false(is.null(r1$report$continue_blocked))
    rec <- sclet:::sclet_get_state(r1$object)$cache[[r1$report$report_id]]
    expect_identical(rec$params$continue_blocked, r1$report$continue_blocked)
    expect_true(any(grepl("execution did not complete cleanly",
        unlist(rec$artifacts$warnings), fixed = TRUE)))

    n_before <- calls
    expect_error(
        sclet.ai::RunAIAnalysis(r1$object, goal = "try again", registry = registry, confirm = "yes"),
        class = "sclet_ai_continue_blocked"
    )
    # refused before any model call
    expect_identical(calls, n_before)

    options(sclet.ai.call = function(task, context, ...) {
        calls <<- calls + 1L
        list(answer = "normalise",
            proposed_actions = list(list(id = "s1", action = "normalize_data", params = list())))
    })
    r2 <- sclet.ai::RunAIAnalysis(r1$object, goal = "try again", registry = registry,
        confirm = "yes", force = TRUE)
    expect_identical(r2$status, "completed")
    expect_identical(r2$report$forced_over_blocked, r1$report$report_id)
    expect_null(r2$report$continue_blocked)
    # a clean round unblocks the object again
    r3 <- sclet.ai::RunAIAnalysis(r2$object, goal = "again", registry = registry, confirm = "yes")
    expect_identical(r3$status, "completed")
})

test_that("design confirmations reach the planning context", {
    sce <- ConfirmAIDesignSemantics(continue_sce(),
        design = list(condition = "Treatment"))
    ctx <- sclet:::sclet_ai_context(sce, target = "planning", detail = "full")
    confirmations <- ctx$analysis_story$design_confirmations
    expect_length(confirmations, 1L)
    expect_identical(confirmations[[1L]]$design$condition, "Treatment")
    # and survive the sanitizer on the way to a provider
    seen <- new.env()
    old <- options(sclet.ai.call = continue_planner(seen))
    on.exit(options(old), add = TRUE)
    sclet.ai::AIPlanAnalysis(sce, goal = "normalise the data",
        registry = sclet.ai::AIDefaultExecutionRegistry(sce, include = "preprocess"))
    sent <- seen$contexts[[1L]]$analysis_story$design_confirmations
    expect_length(sent, 1L)
    expect_identical(sent[[1L]]$design$condition, "Treatment")
})

test_that("sclet.ai::RenderAIReport() without an id still renders the analysis, not the round record", {
    # The round record exists now, and it is the newest ai_* record after a round.
    # The default must keep showing the plan/interpretation narrative; the round
    # record stays reachable by naming its id.
    seen <- new.env()
    old <- options(sclet.ai.call = continue_planner(seen))
    on.exit(options(old), add = TRUE)
    r1 <- sclet.ai::RunAIAnalysis(continue_sce(), goal = "normalise the data", confirm = "yes")
    led <- GetAnalysisLedger(r1$object, detail = "full")
    round_id <- r1$report$report_id
    expect_true(round_id %in% names(led$analyses))
    picked <- sclet.ai:::sclet_ai_report_record(led)
    expect_false(identical(as.character(picked$type), "ai_report"))
    named <- sclet.ai:::sclet_ai_report_record(led, id = round_id)
    expect_identical(as.character(named$type), "ai_report")
    # With ONLY a round record present, it is the fallback.
    only <- list(analyses = led$analyses[round_id])
    expect_identical(as.character(sclet.ai:::sclet_ai_report_record(only)$type), "ai_report")
})
