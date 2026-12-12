# Pure "is it installed?" probe that does NOT load the namespace (2026-12-13).
# requireNamespace() loads the package just to answer the question, which made
# Next() cold-start load 130+ namespaces.
sclet_pkg_installed <- function(package) {
    if (!length(package) || is.na(package)) return(FALSE)
    unname(isTRUE(yulab.utils::is.installed(as.character(package)[[1L]])))
}
