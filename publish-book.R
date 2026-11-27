# Publish a local full render to the gh-pages checkout, without pushing.
#
# Usage (from bookdown/):  Rscript publish-book.R _book_full docs
#
# The book is rendered locally because the full render needs the Python
# environments and cached data that a CI runner does not have. This script is the
# other half: it turns `_book_full/` into a commit on the gh-pages checkout
# (`docs/`), and stops there so that the push is a decision, not a side effect.

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args) >= 1L) args[[1L]] else "_book_full"
dst <- if (length(args) >= 2L) args[[2L]] else "docs"

fail <- function(...) {
    message("publish-book: ", ...)
    quit(status = 1L)
}

if (!file.exists(file.path(src, "index.html"))) {
    fail("no ", src, "/index.html -- run `make gitbook` first")
}
if (!dir.exists(file.path(dst, ".git")) && !file.exists(file.path(dst, ".git"))) {
    fail(dst, " is not a git checkout; it must be the gh-pages worktree")
}
branch <- system2("git", c("-C", dst, "branch", "--show-current"), stdout = TRUE)
if (!identical(branch, "gh-pages")) {
    fail(dst, " is on branch '", branch, "', not gh-pages")
}

# A render older than its sources is a render of something else.
sources <- list.files(".", pattern = "\\.[Rr]md$|^_bookdown\\.yml$|^_output\\.yaml$",
    full.names = TRUE)
rendered <- file.mtime(file.path(src, "index.html"))
stale <- sources[file.mtime(sources) > rendered]
if (length(stale)) {
    fail("the render predates: ", paste(basename(stale), collapse = ", "),
        " -- run `make gitbook` again")
}

# Refuse to publish a book with an error chunk in it.
html <- list.files(src, pattern = "\\.html$", full.names = TRUE)
bad <- Filter(function(f) any(grepl("## Error", readLines(f, warn = FALSE), fixed = TRUE)), html)
if (length(bad)) {
    fail("error output in: ", paste(basename(bad), collapse = ", "))
}

# Replace the published tree, keeping what belongs to the checkout, not the book.
keep <- c(".git", ".nojekyll", "CNAME", "sclet_cache")
old <- setdiff(list.files(dst, all.files = TRUE, no.. = TRUE), keep)
unlink(file.path(dst, old), recursive = TRUE)
new <- list.files(src, all.files = TRUE, no.. = TRUE)
ok <- file.copy(file.path(src, new), dst, recursive = TRUE)
if (!all(ok)) fail("copying failed for: ", paste(new[!ok], collapse = ", "))
if (!file.exists(file.path(dst, ".nojekyll"))) file.create(file.path(dst, ".nojekyll"))

sclet <- tryCatch(as.character(utils::packageVersion("sclet")), error = function(e) "unknown")
commit <- suppressWarnings(tryCatch(
    system2("git", c("-C", "..", "rev-parse", "--short", "HEAD"),
        stdout = TRUE, stderr = FALSE),
    error = function(e) character()
))
commit <- if (length(commit) && nzchar(commit[[1L]])) commit[[1L]] else "no commit"
system2("git", c("-C", dst, "add", "-A"))
status <- system2("git", c("-C", dst, "status", "--short"), stdout = TRUE)
if (!length(status)) {
    message("publish-book: nothing changed; the published book already matches this render")
    quit(status = 0L)
}
msg <- sprintf("deploy: local full render (sclet %s, %s)", sclet, commit)
system2("git", c("-C", dst, "commit", "-q", "-m", shQuote(msg)))
message("publish-book: committed in ", dst, ": ", msg)
message("publish-book: NOT pushed. To publish: git -C ", dst, " push origin gh-pages")
