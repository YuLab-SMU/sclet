suppressMessages(devtools::load_all(".", quiet=TRUE))
x <- readRDS("/tmp/sclet_rev_milo.rds"); obj <- x$obj
samples <- colnames(get_milo(obj)$artifacts$nhood_counts)
adj <- data.frame(n = c(5, 90, 12, 40, 3, 70, 22, 8)); rownames(adj) <- samples
adj_rev <- adj[rev(samples), , drop=FALSE]
a1 <- get_sample_embedding(RunSampleEmbedding(obj, normalization="log_cpm", adjust=adj))$artifacts$embedding$PC1
a2 <- get_sample_embedding(RunSampleEmbedding(obj, normalization="log_cpm", adjust=adj_rev))$artifacts$embedding$PC1
cat("same covariate, rows reordered by name -> |cor(PC1)|:", round(abs(cor(a1,a2)),3), " no error\n")
# association by name check for comparison
cat("sample order:", samples, "\n")
# n_nhoods_dropped_nonfinite after adjust: attr lost
r <- sclet:::sclet_sample_residuals(matrix(c(1:9,0,0,0)+0, 4, 3, dimnames=list(NULL,c("a","b","c"))), "log_cpm")
attr(r, "n_dropped_nonfinite") <- 3L
r2 <- sclet:::sclet_adjust_sample_residuals(r, data.frame(z=c(1,5,2)))
cat("attr after adjust:", format(attr(r2, "n_dropped_nonfinite")), "\n")
