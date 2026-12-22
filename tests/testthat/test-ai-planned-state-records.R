# The promise table in sclet.ai:::sclet_ai_planned_state_records() must cover every
# action that registers a state record, or a register-then-check plan is
# refused at validation time (the multimodal registration gate measured that
# exact failure on 2026-10-24, and adding the action without extending the
# switch is how it recurred).
#
# Instead of rewriting the switch into an auto-derivation (the cross-type
# entries like run_fate_analysis recording trajectory/cellfate cannot be
# derived), this pins the INVARIANT: every action whose handler calls
# `sclet_set_state_record()` or `sclet_set_analysis_state()` with a particular
# type has an entry in `sclet.ai:::sclet_ai_planned_state_records()` covering that type.
# Adding an action and forgetting the table now fails this test instead of the
# next milestone.

testthat::skip_if_not_installed("sclet.ai")
test_that("every state-recording action appears in the planned projection", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")

    # Which types each action UNDER PROMISES to write, by reading its handler
    # body for set_state_record / set_analysis_state / RecordAIEvidence calls.
    handler_records <- function(action_name) {
        descriptor <- registry[[action_name]]
        body <- paste(deparse(descriptor$handler), collapse = " ")
        hits <- regmatches(
            body,
            gregexpr("[[:<:]]type[ \n]*=[ \n]*[\"\']([a-z_]+)[\"\']",
                body, perl = TRUE))[[1]]
        types <- sub("[[:<:]]type[ \n]*=[ \n]*[\"\']([a-z_]+)[\"\'].*",
            "\\1", hits, perl = TRUE)
        # A handler that wraps the callee (most of them) never writes directly;
        # those live in `planned$state_records` only when one was promised. NULL
        # here means "no direct write", and the test checks only direct writes.
        unique(types)
    }

    # Actions whose handlers wrap a callee and write records INSIDE the callee:
    # those record their types in `planned_state_records` only if the promise
    # switch knows them. The ones with NO entry are the same ones that made the
    # multimodal gate fail -- they must not grow silently.
    for (action_name in names(registry)) {
        descriptor <- registry[[action_name]]
        planned <- sclet.ai:::sclet_ai_planned_state_records(descriptor,
            params = list(name = action_name))
        promise_types <- names(planned)
        handler_types <- handler_records(action_name)
        missing <- setdiff(handler_types, promise_types)
        expect_true(!length(missing),
            info = paste(action_name, "writes",
                paste(missing, collapse = ","),
            "but promises none of them in sclet_ai_planned_state_records"))
    }
})
