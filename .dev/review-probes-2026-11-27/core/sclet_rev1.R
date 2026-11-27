suppressMessages(devtools::load_all(".", quiet=TRUE))
ns <- asNamespace("sclet")
ex <- getNamespaceExports("sclet")
cat("exports:", length(ex), "\n")
fns <- ex[vapply(ex, function(n) exists(n, ns) && is.function(get(n, ns)), logical(1))]
cat("function exports:", length(fns), "\n")
run <- sort(grep("^Run", fns, value=TRUE)); cat("Run*:", length(run), "\n")
first <- vapply(run, function(f) names(formals(get(f, ns)))[1] %||% "", "")
print(table(first))
cat("sce-first:", paste(names(first)[first=="sce"], collapse=", "), "\n")
# record id arg
idarg <- vapply(run, function(f){ a <- names(formals(get(f, ns))); paste(intersect(c("name","id","record_id","state_id"),a), collapse="+")}, "")
print(table(idarg))
cat("id users:", paste(names(idarg)[idarg=="id"], collapse=", "), "\n")
cat("none:", paste(names(idarg)[idarg==""], collapse=", "), "\n")
allf <- lapply(fns, function(f) names(formals(get(f, ns)))); names(allf) <- fns
pat <- function(p) { hits <- names(allf)[vapply(allf, function(a) any(a %in% p), logical(1))]; hits }
for (grp in list(c("assay","assay_name","assay_use","assay.type","layer","use_assay","assay_type"),
                 c("group","group.by","group_by","group_col","groupby","cluster_key","cluster_col","ident","label_col","clusters","cluster"),
                 c("reduction","use.dimred","dimred","use_dimred","reduction_use","embedding"),
                 c("sample_col","sample","sample_key","samples"))) {
  cat("----\n")
  for (p in grp) { h <- pat(p); if (length(h)) cat(sprintf("%-12s %3d  %s\n", p, length(h), paste(head(h,8), collapse=", "))) }
}
cat("---- dup-normalized args\n")
for (f in fns) { a <- allf[[f]]; n <- gsub("[._]","",tolower(a)); d <- a[duplicated(n)|duplicated(n,fromLast=TRUE)]; if(length(d)) cat(f, ":", d, "\n") }
gates <- sort(grep("^check_.*readiness$", fns, value=TRUE)); cat("gates", length(gates), "\n")
getters <- grep("^(get|has)_", fns, value=TRUE); cat("get/has:", length(getters), "\n")
# get_ with id param but has_ without
for (g in grep("^get_", fns, value=TRUE)) { h <- sub("^get_","has_",g); if (h %in% fns) { gi <- "id" %in% allf[[g]]; hi <- "id" %in% allf[[h]]; if (gi != hi) cat("id mismatch:", g, gi, h, hi, "\n") } }
dep <- fns[vapply(fns, function(f) any(grepl("\\.Deprecated|lifecycle::deprecate|deprecat", deparse(body(get(f, ns))), ignore.case=TRUE)), logical(1))]
cat("deprecated-in-body:", paste(dep, collapse=", "), "\n")
