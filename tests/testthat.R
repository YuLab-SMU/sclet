# This file is part of the standard setup for testthat.
# It is recommended that you do not modify it.
#
# Where should you do additional test configuration?
# Learn more about the roles of various files in:
# * https://r-pkgs.org/testing-design.html#sec-tests-files-overview
# * https://testthat.r-lib.org/articles/special-files.html

library(testthat)
library(sclet)
# The AI entry points moved to the optional `sclet.ai` package (stage 5 of the
# 2026-12 redesign). This suite still exercises them end to end, so it attaches
# that package when it is installed; without it, the AI-layer tests skip rather
# than fail (they are written with `skip_if_not_installed()` where it matters).
if (requireNamespace("sclet.ai", quietly = TRUE)) {
    library(sclet.ai)
}

test_check("sclet")
