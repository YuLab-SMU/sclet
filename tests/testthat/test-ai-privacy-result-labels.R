## F6 (backlog 2026-11-28): the privacy scanner could not see the object. Both
## `sclet.ai:::sclet_ai_tool()` and `sclet_ai_call()` passed `object = NULL`, so a payload
## was judged by key names and value shapes only, never by what a string IS. A
## cluster or annotation label planted in a field that happens to pass the
## allowlist (a record's free-text-ish summary field) went out verbatim.
##
## The value-level net: any payload leaf string that EQUALS a result label of the
## object (active-identity levels, levels of columns the identity determines or
## sclet recorded as analysis output) is replaced, minus the levels of every
## other colData column (design levels stay visible). Sentinel labels below
## appear nowhere else on the object and do not collide with mockSCE()'s design
## levels (treat1/treat2, positive/negative, G0/G1/S/G2M).

testthat::skip_if_not_installed("sclet.ai")
rl_sce <- function(seed = 11L) {
    set.seed(seed)
    sce <- scuttle::mockSCE(ncells = 60, ngenes = 120)
    clusters <- sample(rep(c("CLUS_ALPHA", "CLUS_BETA", "CLUS_GAMMA", "CLUS_DELTA"), 15L))
    sce$cluster <- clusters
    sclet::ActiveIdent(sce) <- "cluster"
    sce$cell_type <- ifelse(clusters %in% c("CLUS_ALPHA", "CLUS_BETA"),
        "T_CELL_SECRET", "B_CELL_SECRET")
    ## A recorded annotation whose summary carries label text in fields the
    ## name-based scan lets through (`top_population` is not a deny-listed name).
    sclet:::sclet_set_state_record(sce, type = "clustering", id = "fx", active = TRUE,
        value = list(method = "fx", summary = list(
            n = 3L,
            top_population = "T_CELL_SECRET",
            dominant_arm = "treat1",
            member_values = c("CLUS_ALPHA", "plain_text")
        )))
}

rl_text <- function(x) paste(utils::capture.output(dput(x)), collapse = "")

test_that("the result-label set is identity + derived + output levels, minus design levels", {
    sce <- rl_sce()
    labels <- sclet:::sclet_ai_result_labels(sce)
    expect_true(all(c("CLUS_ALPHA", "CLUS_BETA", "CLUS_GAMMA", "CLUS_DELTA",
        "T_CELL_SECRET", "B_CELL_SECRET") %in% labels))
    ## Design levels are not result labels.
    expect_false(any(c("treat1", "treat2", "positive", "negative", "G1") %in% labels))
    expect_false(any(is.na(labels)) || any(!nzchar(labels)))

    ## Set difference: a design level that coincides with a label stays visible.
    clash <- sce
    clash$Treatment <- rep(c("CLUS_ALPHA", "other_arm"), length.out = ncol(clash))
    expect_false("CLUS_ALPHA" %in% sclet:::sclet_ai_result_labels(clash))
    expect_true("CLUS_BETA" %in% sclet:::sclet_ai_result_labels(clash))
})

test_that("a sentinel label in a recorded summary is redacted when the object is known (and only then)", {
    sce <- rl_sce()
    ctx <- GetAnalysisLedger(sce, detail = "full")

    ## Control: without an object the scanner has only names and shapes to go on,
    ## and the labels pass. This is the defect, and it is what the net removes.
    blind <- sclet:::sclet_ai_sanitize_context(NULL, ctx, "standard")
    expect_true(grepl("T_CELL_SECRET", rl_text(blind$payload), fixed = TRUE))
    expect_true(grepl("CLUS_ALPHA", rl_text(blind$payload), fixed = TRUE))

    sighted <- sclet:::sclet_ai_sanitize_context(sce, ctx, "standard")
    txt <- rl_text(sighted$payload)
    for (s in c("T_CELL_SECRET", "B_CELL_SECRET", "CLUS_ALPHA", "CLUS_BETA"))
        expect_false(grepl(s, txt, fixed = TRUE), info = s)
    summary <- sighted$payload$state_records$clustering$fx$summary
    ## Redaction is not destruction: the shape, the number and the other values stay.
    expect_identical(summary$n, 3L)
    expect_identical(summary$member_values[[2L]], "plain_text")
    expect_length(summary$member_values, 2L)
    expect_identical(summary$top_population, "[REDACTED_RESULT_LABEL]")

    ## The message names the PATH and the RULE, never the label.
    expect_true("state_records.clustering.fx.summary.top_population" %in%
        sighted$policy$redacted_fields)
    warned <- grep("result_label", sighted$policy$warnings, value = TRUE, fixed = TRUE)
    expect_gte(length(warned), 2L)
    expect_true(any(grepl("state_records.clustering.fx.summary.top_population", warned, fixed = TRUE)))
    expect_false(grepl("T_CELL_SECRET|CLUS_ALPHA", paste(sighted$policy$warnings, collapse = " ")))
    expect_false(isTRUE(sighted$policy$requires_user_consent))
})

test_that("the same string is KEPT when it is a design level", {
    sce <- rl_sce()
    ctx <- GetAnalysisLedger(sce, detail = "full")
    sighted <- sclet:::sclet_ai_sanitize_context(sce, ctx, "standard")
    ## `dominant_arm = "treat1"` is a level of the design column Treatment.
    expect_identical(
        sighted$payload$state_records$clustering$fx$summary$dominant_arm, "treat1")
    ## And design levels in contrast_levels are intact for the planner.
    columns <- vapply(sighted$payload$capabilities$contrast_levels$columns,
        `[[`, character(1), "column")
    treat <- sighted$payload$capabilities$contrast_levels$columns[[which(columns == "Treatment")]]
    expect_identical(treat$levels, c("treat1", "treat2"))

    ## A label that is ALSO a level of a design column is not redacted.
    clash <- sce
    clash$Mutation_Status <- rep(c("CLUS_ALPHA", "wild_type"), length.out = ncol(clash))
    out <- sclet:::sclet_ai_sanitize_context(clash, GetAnalysisLedger(clash, detail = "full"), "standard")
    expect_identical(out$payload$state_records$clustering$fx$summary$member_values[[1L]], "CLUS_ALPHA")
})

test_that("an identity label as a leaf string under values / findings is redacted; substrings are not", {
    sce <- rl_sce()
    context <- list(
        schema_version = "1.0",
        analyses = list(r1 = list(
            type = "annotation",
            summary = list(
                values = c("CLUS_GAMMA", "kept_value"),
                findings = list(list(statement = "x", values = "CLUS_DELTA"))
            )
        )),
        warnings = list()
    )
    blind <- sclet:::sclet_ai_sanitize_context(NULL, context, "standard")
    expect_true(grepl("CLUS_GAMMA", rl_text(blind$payload), fixed = TRUE))

    out <- sclet:::sclet_ai_sanitize_context(sce, context, "standard")
    txt <- rl_text(out$payload)
    expect_false(grepl("CLUS_GAMMA", txt, fixed = TRUE))
    expect_false(grepl("CLUS_DELTA", txt, fixed = TRUE))
    expect_true(grepl("kept_value", txt, fixed = TRUE))
    expect_true(any(grepl("analyses.r1.summary", out$policy$redacted_fields, fixed = TRUE)))

    ## Exact whole-string match only: the label inside a longer string, or in
    ## another case, is not what this rule judges.
    longer <- list(schema_version = "1.0", analyses = list(r1 = list(
        type = "annotation", summary = list(values = c("CLUS_GAMMA cells", "clus_gamma")))))
    kept <- sclet:::sclet_ai_sanitize_context(sce, longer, "standard")
    expect_identical(unlist(kept$payload$analyses$r1$summary$values), c("CLUS_GAMMA cells", "clus_gamma"))
})

test_that("tool results are screened with the object the registry was built from", {
    sce <- rl_sce()
    tools <- sclet.ai:::sclet_ai_tool_registry(sce)
    expect_s4_class(attr(tools, "sclet_object"), "SingleCellExperiment")
    sentinels <- c("T_CELL_SECRET", "B_CELL_SECRET", "CLUS_ALPHA", "CLUS_BETA")
    for (tool in names(tools)) {
        args <- if (tool == "get_ledger") list(detail = "full") else list()
        result <- tryCatch(sclet.ai:::sclet_ai_call_tools(tools, tool, args), error = function(e) NULL)
        txt <- rl_text(result)
        for (s in sentinels) expect_false(grepl(s, txt, fixed = TRUE), info = paste(tool, s))
    }
    ledger <- sclet.ai:::sclet_ai_call_tools(tools, "get_ledger", list(detail = "full"))
    expect_identical(ledger$state_records$clustering$fx$summary$n, 3L)
    expect_identical(ledger$state_records$clustering$fx$summary$dominant_arm, "treat1")

    ## The record fetched by its own tool is screened too.
    record <- sclet.ai:::sclet_ai_call_tools(tools, "get_analysis_record", list(type = "clustering"))
    expect_false(grepl("T_CELL_SECRET", rl_text(record), fixed = TRUE))

    ## A bare tool (no registry, no object) behaves as before.
    bare <- sclet.ai:::sclet_ai_tool("echo", "d",
        function() list(summary = list(top_population = "T_CELL_SECRET")))
    expect_identical(bare$handler()$summary$top_population, "T_CELL_SECRET")

    ## The documented escape hatch still returns the raw record.
    old <- options(sclet.ai.enforce_privacy = FALSE)
    on.exit(options(old), add = TRUE)
    raw <- sclet.ai:::sclet_ai_call_tools(tools, "get_ledger", list(detail = "full"))
    expect_true(grepl("T_CELL_SECRET", rl_text(raw), fixed = TRUE))
})

test_that("sclet_ai_call screens the context with an explicit or registry-derived object", {
    sce <- rl_sce()
    ctx <- GetAnalysisLedger(sce, detail = "full")
    seen <- NULL
    old <- options(sclet.ai.call = function(task, context, ...) {
        seen <<- context
        list(answer = "ok", findings = list(), recommendations = list())
    })
    on.exit(options(old), add = TRUE)

    ## No object, no tools: unchanged behaviour (the control).
    sclet:::sclet_ai_call(task = "t", context = ctx)
    expect_true(grepl("T_CELL_SECRET", rl_text(seen), fixed = TRUE))

    ## Explicit object.
    sclet:::sclet_ai_call(task = "t", context = ctx, object = sce)
    expect_false(grepl("T_CELL_SECRET|CLUS_ALPHA", rl_text(seen)))

    ## Object taken from the registry, which is how every AI* entry point calls it.
    sclet:::sclet_ai_call(task = "t", context = ctx, tools = sclet.ai:::sclet_ai_tool_registry(sce))
    expect_false(grepl("T_CELL_SECRET|CLUS_ALPHA", rl_text(seen)))
})

test_that("GetAIAgentPayload hands the object to the scanner", {
    sce <- rl_sce()
    out <- sclet.ai::GetAIAgentPayload(sce, what = "ledger", detail = "full")
    expect_false(grepl("T_CELL_SECRET|CLUS_ALPHA|CLUS_GAMMA", rl_text(out$payload)))
    expect_true(any(grepl("result_label", out$policy$warnings, fixed = TRUE)))
    expect_identical(out$payload$state_records$clustering$fx$summary$dominant_arm, "treat1")
})

test_that("a user-confirmed design column that is the active identity stays visible", {
    sce <- rl_sce()
    sce$arm <- ifelse(sce$cluster %in% c("CLUS_ALPHA", "CLUS_BETA"), "ARM_CTRL", "ARM_STIM")
    sclet::ActiveIdent(sce) <- "arm"
    sce <- ConfirmAIDesignSemantics(sce, design = list(condition = "arm"))
    labels <- sclet:::sclet_ai_result_labels(sce)
    expect_false(any(c("ARM_CTRL", "ARM_STIM") %in% labels))
    block <- sclet:::sclet_ai_build_contrast_levels(sce)
    expect_true("arm" %in% vapply(block$columns, `[[`, character(1), "column"))
})

test_that("an object that cannot be read does not break sanitization", {
    sce <- rl_sce()
    ctx <- GetAnalysisLedger(sce)
    testthat::local_mocked_bindings(
        # measured: sclet_ai_result_labels is defined and called only in core
        sclet_ai_result_labels = function(object, ...) stop("boom"),
        .package = "sclet"
    )
    out <- sclet:::sclet_ai_sanitize_context(sce, ctx, "standard")
    expect_true(any(grepl("Result-label screening was unavailable", out$policy$warnings, fixed = TRUE)))
    expect_true(nzchar(out$payload$fingerprint))
})
