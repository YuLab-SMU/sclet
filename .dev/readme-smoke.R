#!/usr/bin/env Rscript
# README quickstart smoke test. Runs against the INSTALLED sclet (the one in
# R_LIBS_USER, populated by the install step of release-check.sh), not the source
# tree, so it tests what would actually ship.
#
# The README's full quickstart calls four optional packages that the package
# itself only Suggests. Check them explicitly and fail with one clear message
# rather than letting a missing backend surface as an obscure downstream error.
# The analysis path below mirrors vignettes/getting-started.Rmd but is standalone
# and uses no external data, so it stays offline and fast.

fail <- function(...) {
    message("FAIL: ", ...)
    quit(save = "no", status = 1L, runLast = FALSE)
}

needed <- c("DropletUtils", "presto", "clusterProfiler", "org.Hs.eg.db")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
    fail("README quickstart needs optional packages that are not installed: ",
         paste(missing, collapse = ", "),
         ". Install them with BiocManager::install(c(\"",
         paste(missing, collapse = "\", \""), "\")).")
}

tryCatch({
    suppressPackageStartupMessages(library(sclet))
    set.seed(1)
    sce <- scuttle::mockSCE(ncells = 60, ngenes = 50)
    sce <- RunBasicWorkflow(sce, n_features = 50, n_pcs = 5, verbose = FALSE)
    invisible(Status(sce))
    invisible(PipelineSummary(sce))
    stopifnot(length(unique(as.character(ActiveIdent(sce)))) >= 1L)
    cat("PASS: README quickstart smoke test (installed sclet ",
        as.character(utils::packageVersion("sclet")), ")\n", sep = "")
}, error = function(e) {
    fail(conditionMessage(e))
})
