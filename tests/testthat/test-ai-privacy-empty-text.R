# A zero-length character field in a context must not crash the sanitizer.
#
# check_integration_readiness() returns `questions = character(0)` when the design
# is already confirmed (status "ready_for_diagnostic"). sclet.ai::AIInvestigate(design = ...)
# put that straight into the context, and sclet_ai_payload_bound_text() indexed
# `[[1L]]` into the empty vector: "subscript out of bounds", from inside the
# privacy layer, for a perfectly ordinary call (found 2026-11-28 while testing
# AIInvestigate's diagnostics).

testthat::skip_if_not_installed("sclet.ai")
test_that("an empty text field is dropped, not an error", {
    out <- sclet:::sclet_ai_sanitize_context(NULL,
        list(questions = character(), status = "ready_for_diagnostic"),
        privacy = "standard", user_consent = FALSE)
    expect_false("questions" %in% names(out$payload))
    expect_identical(out$payload$status, "ready_for_diagnostic")
})

test_that("a non-empty sibling of an empty text field survives", {
    out <- sclet:::sclet_ai_sanitize_context(NULL,
        list(questions = character(), n_cells = 120),
        privacy = "standard", user_consent = FALSE)
    # `n_*` counts are on the value allowlist (a made-up key like `a` is not).
    expect_equal(out$payload$n_cells, 120)
})

test_that("the bound text helper itself returns an empty vector for empty input", {
    expect_identical(sclet:::sclet_ai_payload_bound_text(character()), character())
    expect_identical(sclet:::sclet_ai_payload_bound_text(NULL), character())
    expect_identical(sclet:::sclet_ai_payload_bound_text("plain text"), "plain text")
})
