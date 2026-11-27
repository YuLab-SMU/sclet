# An environment spec is only worth its hash if pip can satisfy it. basilisk's
# venv backend turns every single `=` into `==` and hands the result to pip, so a
# conda-style channel name that is not a PyPI project (`pytorch`) makes the whole
# environment unbuildable -- silently, until someone builds it. (This basilisk
# folds `pip =` entries into `@packages`, so that slot holds every requirement.)

pip_requirement <- function(pin) sub("([^=])=([^=])", "\\1==\\2", pin)

test_that("no environment pins a PyPI placeholder or a conda-only package name", {
    # PyPI's `pytorch` is a placeholder (only 0.1.2 and 1.0.2 exist), and
    # `pytorch-cuda` is a conda metapackage; the installable name is `torch`.
    conda_only <- c("pytorch", "pytorch-cuda", "cudatoolkit")
    for (envname in sclet_env_names()) {
        env <- sclet_env_entry(envname)$env
        reqs <- pip_requirement(env@packages)
        reqs <- reqs[!grepl("^python==", reqs)]
        names_only <- sub("[=<>!~].*$", "", reqs)
        expect_false(
            any(names_only %in% conda_only),
            info = paste(envname, "pins", paste(intersect(names_only, conda_only), collapse = ", "))
        )
    }
})

test_that("the RegVelo environment asks pip for torch, at the version RegVelo was built against", {
    env <- sclet_env_entry("sclet_regvelo_env")$env
    reqs <- pip_requirement(env@packages)
    expect_true("torch==2.5.1" %in% reqs)
    expect_false(any(grepl("^pytorch==", reqs)))
})

test_that("every pinned requirement is pinned exactly, in the form basilisk accepts", {
    # basilisk checks `[^=<>]==[0-9]` on every entry after rewriting `=` to `==`.
    for (envname in sclet_env_names()) {
        env <- sclet_env_entry(envname)$env
        reqs <- pip_requirement(env@packages)
        expect_true(all(grepl("[^=<>]==[0-9]", reqs)), info = envname)
    }
})
