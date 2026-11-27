## Build the cached bookdown data in one local entry point (`make data`).
## Run from this directory (data-raw/); output goes to ../data.
##
## The book only consumes the saved objects. The Python-backed steps (velocity,
## CellRank, scVI) are far too heavy to repeat on every render, which is also why
## the book is rendered locally rather than by CI.
##
## Not in this list on purpose:
##   - pancreas.R             needs `pancreas_sub.rda` supplied by hand (see its header)
##   - cell2location-paired.R heavy; run it only when the spatial deconvolution
##                            cache has to change: source("cell2location-paired.R")
##   - the PBMC object itself is built inside the chapters (no script, no cache)

scripts <- c(
    "pbmc-scvi.R",
    "hermann-sperm-velo.R",
    "hermann-sperm-dynamics.R",
    "visium-dlpfc-spatial.R",
    "scenic-refs.R"
)

missing <- scripts[!file.exists(scripts)]
if (length(missing)) {
    stop("data-raw script(s) not found, run from data-raw/: ",
        paste(missing, collapse = ", "), call. = FALSE)
}

for (script in scripts) {
    message("=== Running ", script, " ===")
    source(script, local = new.env(parent = globalenv()))
}
