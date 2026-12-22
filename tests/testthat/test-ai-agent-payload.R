## -- the outbound door keeps planning-critical, already-anonymised fields ---

testthat::skip_if_not_installed("sclet.ai")
agent_payload_clustered_sce <- function() {
    sce <- scuttle::mockSCE(ncells = 40, ngenes = 80)
    sce <- sclet::NormalizeData(sce)
    sce <- sclet::RunPCA(sce)
    sce <- sclet::FindNeighbors(sce, dims = 1:10)
    sce <- sclet::FindClusters(sce, resolution = 0.5)
    ConfirmAIDesignSemantics(sce, design = list(condition = "Treatment"))
}

agent_payload_report_sce <- function(answer) {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    result <- list(
        task = "copilot",
        answer = answer,
        findings = list(),
        evidence = list(),
        warnings = list(),
        recommendations = list(),
        proposed_actions = list(),
        success_criteria = list(),
        stop_conditions = list(),
        context = list(fingerprint = "example"),
        metadata = list(provider = "example")
    )
    class(result) <- c("sclet_ai_result", "list")
    sclet.ai::RecordAIResult(sce, result, id = "ai_report_example")
}

test_that("ledger payload keeps the planning-critical fields under standard privacy", {
    sce <- agent_payload_clustered_sce()
    out <- sclet.ai::GetAIAgentPayload(sce, what = "ledger", detail = "full")

    expect_identical(out$what, "ledger")
    payload <- out$payload
    expect_true(nzchar(payload$fingerprint))

    record_key <- "clustering::louvain_clusters"
    expect_true(record_key %in% names(payload$analyses))
    ## n_clusters = 1 is a shape fact, not a cell cohort below the threshold.
    expect_identical(payload$analyses[[record_key]]$summary$n_clusters, 1L)

    codes <- payload$capabilities$identity_levels$codes
    expect_gt(length(codes), 0L)
    expect_true(all(vapply(
        codes,
        function(code) grepl("^group_[0-9]+$", code$code),
        logical(1L)
    )))

    contrast_levels <- unlist(lapply(
        payload$capabilities$contrast_levels$columns,
        `[[`,
        "levels"
    ))
    expect_true(all(c("negative", "positive") %in% contrast_levels))

    ## A state id is not a cluster label: it must survive as its own string.
    expect_identical(payload$active_states$clustering, "louvain_clusters")

    expect_false(out$policy$requires_user_consent)
})

test_that("profile payload keeps the design vocabulary and the privacy contract", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    out <- sclet.ai::GetAIAgentPayload(sce, what = "profile")

    expect_identical(out$what, "profile")
    design <- out$payload$design
    expect_true("subject" %in% names(design))
    expect_identical(design$condition$column, "Treatment")

    privacy <- out$payload$privacy
    expect_true("cell_identifiers_included" %in% names(privacy))
    expect_false(privacy$cell_identifiers_included)
    expect_true("metadata_values_included" %in% names(privacy))
    expect_false(privacy$metadata_values_included)

    expect_false(out$policy$requires_user_consent)
    expect_false(any(grepl(
        "design\\.(subject|condition)|privacy\\.",
        out$policy$redacted_fields
    )))
})

test_that("report payload is not truncated and always requires consent", {
    answer <- paste(rep("a finding sentence that must survive whole.", 20),
        collapse = " ")
    sce <- agent_payload_report_sce(answer)
    out <- sclet.ai::GetAIAgentPayload(sce, what = "report", record_id = "ai_report_example")

    expect_identical(out$what, "report")
    expect_match(out$payload$report, "ai_report_example", fixed = TRUE)
    ## 20 sentences overflow the 500-character text bound; all of them arrive.
    expect_gt(nchar(out$payload$report), 500L)
    expect_match(out$payload$report, answer, fixed = TRUE)

    expect_true(out$policy$requires_user_consent)
    expect_true(any(grepl("review", out$policy$warnings, fixed = TRUE)))
    expect_match(out$policy$payload_fingerprint, "^sclet-ai-payload-[0-9a-f]{16}$")
})

test_that("an aggregate character value cannot carry a private path", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
    sce <- sclet:::sclet_set_analysis_state(
        sce, "integration", "harmony_1", "harmony",
        summary = list(status = "completed", method = "/home/user/secret.txt")
    )
    out <- sclet.ai::GetAIAgentPayload(sce, what = "ledger", detail = "full")

    serialized <- paste(utils::capture.output(dput(out$payload)), collapse = " ")
    expect_false(grepl("/home/user/secret.txt", serialized, fixed = TRUE))
    expect_true(any(grepl(
        "summary.method",
        out$policy$redacted_fields,
        fixed = TRUE
    )))
    expect_true(any(grepl(
        "secret or private path",
        out$policy$warnings,
        fixed = TRUE
    )))
})

test_that("strict privacy still refuses unknown outbound fields", {
    expect_error(
        sclet:::sclet_ai_sanitize_context(
            NULL,
            list(dataset = list(n_cells = 20L), unclassified = "value"),
            privacy = "strict"
        ),
        class = "sclet_ai_privacy_error"
    )
})

test_that("an analysis record's type, inputs and artifacts survive the scanner", {
    # Adding a field to a record must not make the whole ledger payload
    # un-sendable: the record's own structural fields are allowlisted
    # (2026-12-05, after `runtime` and then `analyses.<id>.type` were refused).
    sce <- sclet::NormalizeData(scuttle::mockSCE(ncells = 40, ngenes = 20))
    sce <- sclet::RunPCA(sce, n_pcs = 3)
    payload <- sclet.ai::GetAIAgentPayload(sce, what = "ledger", detail = "full")
    expect_true(length(payload$payload$analyses) > 0L)
    expect_false(any(grepl("Unknown outbound payload field",
        payload$privacy$warnings)))
    expect_false(any(grepl("Unknown outbound payload field", payload$privacy$warnings)))
})
