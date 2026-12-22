
testthat::skip_if_not_installed("sclet.ai")
test_that("milo accepts a design confirmed earlier in the same plan", {
    # Found by sclet-benchmark-ai's offline execution sweep (2026-10-27): the
    # canonical round is `confirm_design` -> `run_milo`, and it could never
    # validate. Milo's gate called sclet_ai_find_design_confirmation() and
    # returned design_semantics_not_confirmed when that found nothing -- but a
    # confirmation written by a LATER step does not exist at validation time.
    # run_integration already accepted the promise (`planned$design_confirmed`);
    # milo's gate did not, so the two gates disagreed on the same rule.
    skip_if_not_installed("miloR")
    skip_if_not_installed("edgeR")

    set.seed(1)
    sce <- scuttle::mockSCE(ncells = 120, ngenes = 400)
    sce <- sclet::NormalizeData(sce)
    cd <- SummarizedExperiment::colData(sce)
    cd$donor <- rep(paste0("d", 1:3), each = 40)
    # ONE condition per donor: a donor split across both conditions leaves no
    # residual degrees of freedom under ~ 0 + condition.
    cd$condition <- rep(c("ctrl", "ctrl", "stim"), each = 40)
    SummarizedExperiment::colData(sce) <- cd
    sce <- sclet::RunPCA(sce, n_pcs = 10)

    registry <- sclet.ai::AIDefaultExecutionRegistry(sce, include = "all")
    with_design <- list(plan_id = "milo_design", task = "da", actions = list(
        list(id = "s1", action = "run_pca", params = list()),
        list(id = "s2", action = "confirm_design",
            params = list(specimen = "donor", condition = "condition")),
        list(id = "s3", action = "run_milo",
            params = list(sample_col = "donor", condition_col = "condition",
                contrasts = "stim - ctrl", name = "milo_design"),
            depends_on = "s2")))

    validation <- sclet.ai::ValidateAIPlan(with_design, object = sce,
        registry = registry, strict = TRUE)
    expect_true(validation$valid)

    # Without the confirm_design step the same plan is still refused: the gate
    # must not have been loosened into "milo never checks the design".
    no_design <- with_design
    no_design$plan_id <- "milo_no_design"
    no_design$actions <- list(
        list(id = "s1", action = "run_pca", params = list()),
        list(id = "s2", action = "run_milo",
            params = list(sample_col = "donor", condition_col = "condition",
                contrasts = "stim - ctrl", name = "milo_no_design"),
            depends_on = "s1"))
    # A prerequisites failure RAISES under strict validation rather than
    # returning valid = FALSE (measured here, 2026-10-27).
    refused <- tryCatch(sclet.ai::ValidateAIPlan(no_design, object = sce,
        registry = registry, strict = TRUE), error = function(e) e)
    expect_s3_class(refused, "error")
    expect_match(conditionMessage(refused), "design_semantics_not_confirmed")
})
