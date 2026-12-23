## The installer is exercised with every installer call mocked, so no test here
## touches the network or writes to a library.

test_that("sclet_backends() is derived from DESCRIPTION", {
    backends <- sclet_backends()
    expect_s3_class(backends, "data.frame")
    expect_identical(names(backends), c("package", "source", "spec", "note"))
    expect_false(anyDuplicated(backends$package) > 0L)

    ## An installed DESCRIPTION re-wraps its fields, so a version constraint can
    ## straddle a line break; a parser that splits on newlines first produces
    ## entries such as "3.0.0)". Every name must be a syntactically valid
    ## package name.
    expect_true(all(grepl("^[A-Za-z][A-Za-z0-9.]*[A-Za-z0-9]$", backends$package)))

    ## the same set, extracted independently of the parser under test
    desc <- read.dcf(system.file("DESCRIPTION", package = "sclet"))
    names_in <- function(name) {
        if (!name %in% colnames(desc)) return(character())
        value <- gsub("\\s+", " ", desc[[1L, name]])
        value <- gsub("\\([^)]*\\)", "", value)
        parts <- trimws(strsplit(value, ",")[[1L]])
        parts[nzchar(parts)]
    }
    expect_setequal(backends$package, c(names_in("Suggests"), names_in("Enhances")))
    expect_true(all(c("testthat", "miloR", "CellChat", "Seurat", "rmarkdown") %in%
        backends$package))

    ## every Remotes entry that is an *optional* package is a GitHub source,
    ## with the spec the installer needs
    remotes <- names_in("Remotes")
    repo <- sub("^.*/", "", remotes)
    optional <- c(names_in("Suggests"), names_in("Enhances"))
    optional_remotes <- remotes[repo %in% optional]
    expect_gt(length(optional_remotes), 0L)
    for (r in optional_remotes) {
        pkg <- sub("^.*/", "", r)
        row <- backends[backends$package == pkg, ]
        expect_identical(row$source, "GitHub")
        expect_identical(row$spec, r)
    }
    ## the Remotes entries that belong to Imports are hard dependencies, not
    ## backends, so they must not appear here
    expect_false(any(repo[!repo %in% optional] %in% backends$package))
    ## The two satellites are optional GitHub packages declared without a
    ## Remotes entry (Remotes would force them on every install), so they have
    ## a local spec map instead.
    satellites <- c(sclet.ai = "YuLab-SMU/sclet.ai",
        sclet.backends = "YuLab-SMU/sclet.backends")
    for (pkg in names(satellites)) {
        row <- backends[backends$package == pkg, ]
        expect_identical(row$source, "GitHub")
        expect_identical(row$spec, satellites[[pkg]])
    }
    ## and everything else comes from a repository
    from_repo <- !backends$package %in% c(repo, names(satellites))
    expect_true(all(grepl("^CRAN/Bioconductor$", backends$source[from_repo])))
    expect_true(all(grepl("/", backends$spec[backends$source == "GitHub"], fixed = TRUE)))
})

test_that("the notes only claim what was verified", {
    backends <- sclet_backends()
    ## the packages that have no CRAN/Bioconductor entry at all
    github_only <- c("CellChat", "ALRA", "Augur", "scPAS", "symphony", "ggbump",
        "nichenetr")
    expect_true(all(github_only %in% backends$package))
    expect_true(all(grepl("GitHub only", backends$note[match(github_only, backends$package)])))
    expect_match(sclet_backends()$note[sclet_backends()$package == "infercnv"],
        "JAGS")
    ## a package with nothing to say has NA, not an empty string
    expect_true(all(is.na(backends$note[backends$package == "miloR"])))
})

test_that("sclet_install_backend() refuses an unknown package and an unwritable lib", {
    expect_error(sclet_install_backend("not_a_backend", confirm = FALSE),
        "not an optional backend")
    expect_error(sclet_install_backend("miloR", lib = file.path(tempdir(), "nope"),
        confirm = FALSE), "Cannot write to library")
    expect_error(sclet_install_backend(c("miloR", "SingleR"), confirm = FALSE),
        "single package name")
})

test_that("pak is used when it is installed, with the declared spec", {
    skip_if_not_installed("pak")
    seen <- NULL
    local_mocked_bindings(
        pkg_install = function(pkg, lib, ask, ...) {
            seen <<- list(pkg = pkg, lib = lib, ask = ask)
            invisible(NULL)
        },
        .package = "pak")

    lib <- tempfile("lib-")
    dir.create(lib)
    version <- sclet_install_backend("miloR", lib = lib, confirm = FALSE)
    expect_identical(seen$pkg, "miloR")
    expect_identical(seen$lib, lib)
    expect_false(seen$ask)
    ## miloR is installed here, so the post-install check passes and the
    ## installed version comes back
    expect_s3_class(version, "package_version")

    sclet_install_backend("CellChat", lib = lib, confirm = FALSE)
    expect_identical(seen$pkg, "jinworks/CellChat")
})

test_that("without pak, BiocManager and remotes take the two sources", {
    real_req <- base::requireNamespace
    local_mocked_bindings(
        requireNamespace = function(package, ...) {
            if (identical(package, "pak")) return(FALSE)
            real_req(package, ...)
        },
        .package = "base")
    called <- NULL
    local_mocked_bindings(
        install = function(pkgs, lib, update, ask, ...) {
            called <<- list(fn = "BiocManager", pkg = pkgs, lib = lib)
            invisible(NULL)
        },
        .package = "BiocManager")
    local_mocked_bindings(
        install_github = function(repo, lib, upgrade, ...) {
            called <<- list(fn = "remotes", pkg = repo, lib = lib)
            invisible(NULL)
        },
        .package = "remotes")

    lib <- tempfile("lib-")
    dir.create(lib)
    sclet_install_backend("miloR", lib = lib, confirm = FALSE)
    expect_identical(called$fn, "BiocManager")
    expect_identical(called$pkg, "miloR")

    sclet_install_backend("CellChat", lib = lib, confirm = FALSE)
    expect_identical(called$fn, "remotes")
    expect_identical(called$pkg, "jinworks/CellChat")
})

test_that("a declined prompt installs nothing", {
    skip_if_not_installed("pak")
    called <- FALSE
    local_mocked_bindings(
        pkg_install = function(...) {
            called <<- TRUE
            invisible(NULL)
        },
        .package = "pak")
    local_mocked_bindings(menu = function(...) 2L, .package = "utils")

    lib <- tempfile("lib-")
    dir.create(lib)
    expect_null(sclet_install_backend("miloR", lib = lib, confirm = TRUE))
    expect_false(called)
})
