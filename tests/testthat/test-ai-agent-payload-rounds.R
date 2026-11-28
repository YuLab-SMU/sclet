# An external agent that resumes a round needs two things it should not have to
# assemble itself: the previous round (which is TWO records) and the list of
# actions this object can run.

payload_object <- function() {
    set.seed(7)
    scuttle::mockSCE(ncells = 20, ngenes = 50)
}

test_that("previous_round says so on the first round", {
    sce <- payload_object()
    out <- GetAIAgentPayload(sce, what = "previous_round")
    expect_identical(out$what, "previous_round")
    expect_null(out$payload$previous_round)
    expect_identical(out$payload$status, "first_round")
})

test_that("previous_round hands over the round's status, warnings and ids", {
    seen <- new.env()
    old <- options(sclet.ai.call = function(task, context, ...) {
        list(answer = "normalise",
            proposed_actions = list(list(id = "s1", action = "normalize_data",
                params = list())),
            warnings = list("the counts look ambient-heavy"))
    })
    on.exit(options(old), add = TRUE)
    r1 <- RunAIAnalysis(payload_object(), goal = "normalise the data", confirm = "yes")
    expect_identical(r1$status, "completed")
    out <- GetAIAgentPayload(r1$object, what = "previous_round")
    prev <- out$payload$previous_round
    expect_false(is.null(prev))
    # The engine pairs the two records; none of this is for the agent to find.
    expect_true(nzchar(prev$report_id %||% ""))
    expect_true(nzchar(prev$execution_id %||% ""))
    expect_identical(prev$status, "completed")
    expect_true(length(prev$warnings) >= 1L)
})

test_that("registry lists what this object can run, with parameter names", {
    sce <- payload_object()
    out <- GetAIAgentPayload(sce, what = "registry")
    payload <- out$payload
    expect_identical(payload$n_actions, length(payload$actions))
    names_all <- vapply(payload$actions, function(a) a$action, "")
    expect_true("normalize_data" %in% names_all)
    expect_true("run_pca" %in% names_all)
    pca <- payload$actions[[which(names_all == "run_pca")]]
    expect_true("ncomponents" %in% pca$params)
    # Bounded: a description is clipped, not the whole skill text.
    expect_lte(max(nchar(vapply(payload$actions, function(a) a$description, ""))), 160L)
})

test_that("registry payload contains no result labels of the object", {
    sce <- payload_object()
    sce$cluster <- rep(c("SECRET_LABEL_A", "SECRET_LABEL_B"), length.out = ncol(sce))
    ActiveIdent(sce) <- "cluster"
    out <- GetAIAgentPayload(sce, what = "registry")
    expect_false(grepl("SECRET_LABEL", paste(unlist(out$payload), collapse = " ")))
})
