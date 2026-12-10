
#' Annotate a gene table and open it as a report
#'
#' Appends gene summary information to the input gene data frame and opens the
#' result in various formats.
#' @param gene a data frame of genes (e.g., marker genes, DE genes)
#' @param gene_col column of the 'gene' that contains gene IDs
#' @param orgDb OrgDb package name used for ID conversion when `keyType` is not `ENTREZID`
#' @param keyType ID type of the gene IDs
#' @param cluster_col column to cluster genes (optional)
#' @param output one of 'html', 'pdf', 'png', 'md', 'csv' or 'data.frame'
#' @param browse whether open the output file
#' @return output file path
#' @importFrom fanyi gene_summary
#' @importFrom tinytable tt
#' @importFrom tinytable group_tt
#' @importFrom tinytable style_tt
#' @importFrom tinytable save_tt
#' @importFrom yulab.utils show_in_excel
#' @importFrom yulab.utils o
#' @examples 
#' \dontrun{
#' # A marker table like the one RunDEtest() returns. The package does not ship
#' # pbmc.markers, so build a small one here.
#' topn <- data.frame(
#'     gene = c("CD3D", "MS4A1", "LYZ", "NKG7", "CD3D", "MS4A1"),
#'     cluster = c("1", "1", "2", "2", "3", "3"),
#'     avg_log2FC = c(2.1, 1.8, 2.4, 1.6, 2.0, 1.9),
#'     stringsAsFactors = FALSE
#' )
#'
#' gene_summary_table(topn, gene_col = "gene", keyType = "SYMBOL")
#'
#' gene_summary_table(topn, gene_col = "gene", cluster_col = "cluster",
#'     keyType = "SYMBOL")
#' }
#' @export
gene_summary_table <- function(gene, gene_col = "gene", orgDb = "org.Hs.eg.db", keyType = "SYMBOL", cluster_col, output = "html", browse = TRUE) {
    
    message(yulab.utils:::pkg_ref("fanyi"))

    output <- match.arg(output, c("html", "csv", "pdf", "png", "md", "data.frame"))

    if (!is.data.frame(gene)) {
        gene <- data.frame(gene = as.character(gene), stringsAsFactors = FALSE)
    }

    if (!gene_col %in% colnames(gene)) {
        stop("Column '", gene_col, "' not found in input gene table.")
    }

    gene[[gene_col]] <- sub("\\.\\d", "", gene[[gene_col]])

    if (keyType != "ENTREZID") {
        if (!requireNamespace(orgDb, quietly = TRUE)) {
             stop("Package '", orgDb, "' is needed for this function to work. Please install it.")
        }
        g <- clusterProfiler::bitr(
            gene[[gene_col]], 
            fromType = keyType, 
            toType = 'ENTREZID', 
            OrgDb = orgDb
        )
        gid <- g$ENTREZID
        gene <- merge(gene, g, by.x = gene_col, by.y=keyType, all.x=TRUE)
        eid <- 'ENTREZID'
    } else {
        gid <- gene[[gene_col]]
        eid <- gene_col
    }
    
    gs <- fanyi::gene_summary(gid)
    gs <- as.data.frame(gs, stringsAsFactors = FALSE)

    if (nrow(gs) == 0) {
        gs <- data.frame(
            uid = character(),
            name = character(),
            description = character(),
            summary = character(),
            stringsAsFactors = FALSE
        )
    }

    if (!"uid" %in% colnames(gs)) {
        candidate_id_cols <- intersect(
            c("ENTREZID", "entrezid", "entrez", "gene_id", "geneid", "id"),
            colnames(gs)
        )

        if (length(candidate_id_cols) > 0) {
            colnames(gs)[match(candidate_id_cols[1], colnames(gs))] <- "uid"
        } else if (nrow(gs) == length(gid)) {
            gs$uid <- as.character(gid)
        } else if (!is.null(rownames(gs)) && all(nzchar(rownames(gs)))) {
            gs$uid <- rownames(gs)
        } else {
            stop("Unable to identify gene ID column in `fanyi::gene_summary()` result.")
        }
    }

    gs$uid <- as.character(gs$uid)
    g2 <- merge(gene, gs, by.x = eid, by.y = "uid", all.x = TRUE)

    if (output == "data.frame") {
        return(g2)
    }

    if (output == "csv") {
        return(show_in_excel(g2))
    }

    outfile <- tempfile(fileext = sprintf(".%s", output))

    width <- rep(1, ncol(g2))
    width[length(width)] <- 4

    res <- tt(g2, width=width) 
    
    if (!missing(cluster_col)) {
        cls <- g2[[cluster_col]]
        g2 <- g2[order(cls),]
        rownames(g2) <- NULL
    
        cls <- g2[[cluster_col]]
        idx <- which(!duplicated(cls)) |>
            setNames(cls[!duplicated(cls)])

        group_idx <- idx + cumsum(rep(1, length(idx))) -1 

        j <- which(names(g2) == cluster_col)
        res <- tt(g2[, -j], width=width[-1]) |>
            group_tt(i = as.list(idx)) |> 
            style_tt(i = group_idx, background='grey', color='white', fontsize=1.2)
    }

    save_tt(res, outfile, overwrite=TRUE)

    o(outfile)
    invisible(outfile)
}

