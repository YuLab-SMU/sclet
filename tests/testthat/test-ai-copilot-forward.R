## sclet.ai::sclet_copilot() is the deprecated spelling of sclet.ai::AskAI(). It used to be a
## separate implementation whose model call never contained the user's
## `question` (audit AI-N2, probe7). It now forwards, so the question must reach
## the payload handed to the shared wrapper `sclet_ai_call()`.

testthat::skip_if_not_installed("sclet.ai")
copilot_fixture <- function() scuttle::mockSCE(ncells = 30, ngenes = 50)

reset_copilot_notice <- function() {
    assign("warned", FALSE, envir = sclet.ai:::.sclet_copilot_state)
}

test_that("sclet_copilot forwards the question into the model call", {
    sce <- copilot_fixture()
    reset_copilot_notice()
    seen <- NULL
    answer <- testthat::with_mocked_bindings(
        suppressWarnings(sclet.ai::sclet_copilot(sce, "QUESTION_SENTINEL_42")),
        sclet_ai_call = function(...) {
            seen <<- list(...)
            list(answer = "forwarded answer")
        },
        .package = "sclet"
    )
    expect_identical(answer, "forwarded answer")
    expect_type(answer, "character")
    expect_identical(seen$task, "copilot")
    # the SAME payload sclet.ai::AskAI() builds: the question is inside the system prompt
    expect_true(grepl("QUESTION_SENTINEL_42", seen$system_prompt, fixed = TRUE))
})

test_that("sclet_copilot returns an empty string when the adapter returns no answer", {
    sce <- copilot_fixture()
    reset_copilot_notice()
    out <- testthat::with_mocked_bindings(
        suppressWarnings(sclet.ai::sclet_copilot(sce, "anything")),
        sclet_ai_call = function(...) list(),
        .package = "sclet"
    )
    expect_identical(out, "")
})

test_that("sclet_copilot passes model and structured_output through", {
    sce <- copilot_fixture()
    reset_copilot_notice()
    seen <- NULL
    testthat::with_mocked_bindings(
        suppressWarnings(sclet.ai::sclet_copilot(sce, "q", model = "m:x", structured_output = FALSE)),
        sclet_ai_call = function(...) { seen <<- list(...); list(answer = "a") },
        .package = "sclet"
    )
    expect_identical(seen$model, "m:x")
    expect_false(seen$structured_output)
})

test_that("sclet_copilot is deprecated once per session, not on every call", {
    sce <- copilot_fixture()
    reset_copilot_notice()
    testthat::with_mocked_bindings({
        expect_warning(sclet.ai::sclet_copilot(sce, "q1"), "deprecated")
        expect_warning(sclet.ai::sclet_copilot(sce, "q2"), NA)
    }, sclet_ai_call = function(...) list(answer = "a"), .package = "sclet")
})

test_that("sclet_copilot now refuses an empty question like AskAI", {
    sce <- copilot_fixture()
    reset_copilot_notice()
    expect_error(suppressWarnings(sclet.ai::sclet_copilot(sce, "  ")), "non-empty")
})
