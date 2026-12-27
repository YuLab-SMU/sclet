#' Run Cell-Cell Communication analysis
#' 
#' This function acts as a unified entry point for different cell-cell communication (CCI) 
#' methods (e.g., CellChat). It delegates to the specific backend method and stores a 
#' standardized `cci_interactions` data frame in the `SingleCellExperiment` object.
#'
#' @title RunCCI
#' @param object A SingleCellExperiment object.
#' @param method Character, the CCI method to use: `"CellChat"`, `"CellPhoneDB"`
#' or `"NicheNet"`.
#' @param keep_object Logical, whether to store the original backend object (e.g., CellChat object) 
#' in the metadata. Defaults to `FALSE` to prevent the `SingleCellExperiment` object from becoming too large.
#' Only the CellChat backend keeps a backend object; `keep_object = TRUE` with
#' `method = "CellPhoneDB"` or `"NicheNet"` is an error rather than being
#' silently ignored.
#' @param ... Arguments passed to the specific backend (e.g., `RunCellChat`).
#' @return A SingleCellExperiment object with CCI results stored in the metadata.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the CellChat package
#' sce <- RunCCI(sce, method = "CellChat")
#' }
RunCCI <- function(object, method = c("CellChat", "CellPhoneDB", "NicheNet"), keep_object = FALSE, ...) {
    method <- match.arg(method)
    if (isTRUE(keep_object) && method != "CellChat") {
        stop(
            "`keep_object = TRUE` is only supported for method = \"CellChat\"; ",
            method, " does not keep a backend object. Use `keep_object = FALSE`, ",
            "or call the backend function directly.",
            call. = FALSE
        )
    }
    if (method == "CellChat") {
        # Force return="sce" for RunCCI to maintain standard SCE workflow
        args <- list(...)
        if (is.null(args$return)) {
            args$return <- "sce"
        }
        return(do.call(RunCellChat, c(list(sce = object, keep_object = keep_object), args)))
    } else if (method == "CellPhoneDB") {
        return(RunCellPhoneDB(object, ...))
    } else if (method == "NicheNet") {
        return(RunNicheNet(object, ...))
    }
}

# CellChat calls methods::as(object, "dgCMatrix"). DelayedMatrix (as produced by
# Read10X(backend_dir=) and TENxPBMCData) has no such method, so convert once
# here and keep dimnames. Ordinary sparse/dense matrices pass through.
sclet_cci_cellchat_matrix <- function(data) {
    if (methods::is(data, "dgCMatrix") || is.matrix(data)) {
        return(data)
    }
    dense <- as.matrix(data)
    out <- methods::as(dense, "dgCMatrix")
    dimnames(out) <- dimnames(dense)
    out
}

#' Run CellChat communication analysis
#' 
#' https://htmlpreview.github.io/?https://github.com/jinworks/CellChat/blob/master/tutorial/CellChat-vignette.html#c-starting-from-a-singlecellexperiment-object
#' 
#' @title RunCellChat
#' @param sce A SingleCellExperiment object.
#' @param group_by Grouping variable used for communication analysis. If `NULL`,
#' sclet resolves it from `ActiveIdent(sce)`. When the active identity is
#' `colLabels`, sclet uses a temporary metadata column derived from
#' `SingleCellExperiment::colLabels(sce)`.
#' @param group Deprecated alias of `group_by`.
#' @param assay the name of assay. If NULL, sclet resolves it from the
#' selected `layer`.
#' @param assay_name Deprecated alias of `assay`.
#' @param layer layer used for communication analysis. If NULL, use
#' `DefaultLayer(sce)`.
#' @param species one of human, mouse
#' @param db_item one of  "all", "except Non-protein","Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact" and "Non-protein Signaling"
#' @param type one of  "triMean", "truncatedMean", "thresholdedMean", "median"
#' @param trim the fraction (0 to 0.25) of observations to be trimmed from each end of x before the mean is computed
#' @param min.cells min cells to filter
#' @param name communication record id. Defaults to `"cellchat"`.
#' @param return one of `"cellchat"`, `"sce"` or `"both"`
#' @param keep_object Logical, whether to store the complete CellChat object in the SCE metadata. Defaults to FALSE.
#' @return by default a CellChat object; if `return = "sce"`, returns the
#' updated SingleCellExperiment; if `return = "both"`, returns a list with both
#' @importFrom SummarizedExperiment assay
#' @importFrom SummarizedExperiment assayNames
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the CellChat package
#' sce <- RunCellChat(sce, group_by = "Treatment", min.cells = 5)
#' }
RunCellChat <- function(sce, group_by = NULL,
                        assay = NULL,
                        layer = NULL,
                        species = "human",
                        db_item = c("Secreted Signaling"),
                        type = "triMean",
                        trim = 0.1,
                        min.cells = 10,
                        name = "cellchat",
                        return = c("cellchat", "sce", "both"),
                        keep_object = FALSE,
                        group = NULL, assay_name = NULL) {
    group_by <- sclet_resolve_arg_alias(group_by, group,
        "group", "group_by", "RunCellChat",
        missing(group_by), !missing(group))
    assay <- sclet_resolve_arg_alias(assay, assay_name,
        "assay_name", "assay", "RunCellChat",
        missing(assay), !missing(assay_name))

    if (!requireNamespace("CellChat", quietly = TRUE)) {
        stop("Package 'CellChat' is needed for this function to work. Please install it.")
    }

    species <- match.arg(species, c("human", "mouse", "zebrafish"))
    db_item <- match.arg(db_item, c("all", "except Non-protein",
                                    "Secreted Signaling", "ECM-Receptor", 
                                    "Cell-Cell Contact" , "Non-protein Signaling"))
    return <- match.arg(return)
    type <- match.arg(type, c("triMean", "truncatedMean", "thresholdedMean", "median"))

    if(! "logcounts" %in% assayNames(sce)){
        sce <- NormalizeData(sce)
    }

    source <- sclet_resolve_expression_source(
        object = sce,
        layer = layer,
        assay = assay,
        prefer_nonscaled = TRUE,
        context = "CellChat analysis"
    )
    assay <- source$assay
    data <- sclet_cci_cellchat_matrix(assay(sce, assay))
    meta <- as.data.frame(colData(sce))
    resolved_group <- sclet_resolve_group_column(sce, meta = meta, group = group_by)
    meta <- resolved_group$meta
    group_by <- resolved_group$group

    cellchat_obj <- CellChat::createCellChat(object = data,
                                             meta = meta,
                                             group.by = group_by)


    db <- switch(species,
        human = CellChat::CellChatDB.human,
        mouse = CellChat::CellChatDB.mouse,
        zebrafish = CellChat::CellChatDB.zebrafish
    )

    if (db_item == "all"){
        db.use <- db
    } else if(db_item == "except Non-protein"){
        db.use <- CellChat::subsetDB(db)
    } else {
        db.use <- CellChat::subsetDB(db, search = db_item, key = "annotation")
    }


    cellchat_obj@DB <- db.use
    cellchat_obj <- CellChat::subsetData(cellchat_obj)

    cellchat_obj <- CellChat::identifyOverExpressedGenes(cellchat_obj)
    cellchat_obj <- CellChat::identifyOverExpressedInteractions(cellchat_obj)


    cellchat_obj <- CellChat::computeCommunProb(cellchat_obj, type = type)
    cellchat_obj <- CellChat::filterCommunication(cellchat_obj, min.cells = min.cells)

    cellchat_obj <- CellChat::computeCommunProbPathway(cellchat_obj)
    cellchat_obj <- CellChat::aggregateNet(cellchat_obj)

    # Extract standard CCI interactions dataframe
    df <- CellChat::subsetCommunication(cellchat_obj)
    cci_interactions <- data.frame(
        source_group = df$source,
        target_group = df$target,
        ligand = df$ligand,
        receptor = df$receptor,
        pathway = df$pathway_name,
        probability = df$prob,
        p_value = df$pval,
        method = "CellChat",
        stringsAsFactors = FALSE
    )

    sce <- sclet_cache_put(
        sce,
        sclet_analysis_key("cellchat", name),
        list(
            id = name,
            method = "CellChat",
            object = if (keep_object) cellchat_obj else NULL,
            interactions = cci_interactions,
            group = group_by,
            assay = assay,
            layer = source$layer,
            species = species,
            db_item = db_item,
            params = list(
                type = type,
                trim = trim,
                min.cells = min.cells
            )
        )
    )
    sce <- sclet_set_analysis_state(
        object = sce,
        type = "communication",
        id = name,
        method = "CellChat",
        inputs = list(
            assay = assay,
            layer = source$layer,
            group = group_by
        ),
        # The result itself belongs in the record: a record that carries only
        # an engine name leaves the answer in the compatibility table, and the
        # two then disagree the moment one is rewritten (2026-12 redesign).
        artifacts = list(
            analysis_key = "cellchat",
            interactions = cci_interactions,
            object = if (keep_object) cellchat_obj else NULL
        ),
        params = list(
            species = species,
            db_item = db_item,
            type = type,
            trim = trim,
            min.cells = min.cells
        ),
        summary = list(
            n_groups = length(unique(meta[[group_by]]))
        ),
        active = TRUE
    )
    sce <- sclet_log_command(
        sce,
        "RunCellChat",
        params = list(
            group = group_by,
            assay_name = assay,
            layer = source$layer,
            species = species,
            db_item = db_item,
            type = type,
            trim = trim,
            min.cells = min.cells,
            name = name
        ),
        outputs = list(
            analysis = "communication",
            communication = name
        )
    )

    if (identical(return, "sce")) {
        return(sce)
    }
    if (identical(return, "both")) {
        return(list(
            sce = sce,
            cellchat = cellchat_obj
        ))
    }

    attr(cellchat_obj, "sce") <- sce
    return(cellchat_obj)
}

# Gene names for CellPhoneDB. Returns the matrix (rows renamed, duplicates
# summed when IDs had to be mapped) and the names to hand to Python.
sclet_cci_gene_symbols <- function(sce, mat) {
    ids <- rownames(mat) %||% character()
    ensembl <- length(ids) > 0L && mean(grepl("^ENS[A-Z]*G[0-9]+", ids)) > 0.9
    rd <- SummarizedExperiment::rowData(sce)
    column <- intersect(c("Symbol", "symbol", "SYMBOL", "gene_name"), colnames(rd))
    if (!ensembl || !length(column)) {
        return(list(matrix = mat, genes = ids, n_input = length(ids), n_collapsed = 0L))
    }
    symbols <- as.character(rd[[column[[1L]]]])
    keep <- !is.na(symbols) & nzchar(symbols)
    mat <- mat[keep, , drop = FALSE]
    symbols <- symbols[keep]
    if (!anyDuplicated(symbols)) {
        rownames(mat) <- symbols
        return(list(matrix = mat, genes = symbols, n_input = length(ids), n_collapsed = 0L))
    }
    # Sum duplicate symbols: CellPhoneDB has one row per symbol. The indicator
    # matrix is (symbol x gene), so the product is (symbol x cell).
    indicator <- Matrix::sparse.model.matrix(~ 0 + factor(symbols, levels = unique(symbols)))
    collapsed <- as(Matrix::t(indicator) %*% as(mat, "dgCMatrix"), "CsparseMatrix")
    rownames(collapsed) <- unique(symbols)
    colnames(collapsed) <- colnames(mat)
    list(matrix = collapsed, genes = rownames(collapsed), n_input = length(ids),
        n_collapsed = length(ids) - length(unique(symbols)))
}

#' Run CellPhoneDB communication analysis
#' 
#' @title RunCellPhoneDB
#' @param sce A SingleCellExperiment object.
#' @param group Grouping variable used for communication analysis. If `NULL`,
#' sclet resolves it from `ActiveIdent(sce)`.
#' @param assay_name the name of assay. If NULL, sclet resolves it from the selected `layer`.
#' @param layer layer used for communication analysis. If NULL, use `DefaultLayer(sce)`.
#' @param species one of human, mouse. CellPhoneDB is primarily designed for human, but sclet can map mouse genes.
#' @param name communication record id. Defaults to `"cellphonedb"`.
#' @param threads Number of threads to use. Defaults to 4.
#' @param iterations Number of iterations for statistical analysis. Defaults to 1000.
#' @param pvalue P-value threshold. Defaults to 0.05.
#' @param engine Execution engine: `"pywork"` (default, detached
#'   file-contract job via the pywork package; requires `pywork` installed)
#'   or `"basilisk"` (in-process reticulate callback, kept as a fallback
#'   during migration). The pywork path writes an mtx counts directory and
#'   meta CSV into the job dir instead of streaming matrices through
#'   reticulate.
#' @param ... Additional parameters.
#' @return A SingleCellExperiment object with updated CCI state.
#' @importFrom SummarizedExperiment assay
#' @importFrom SummarizedExperiment assayNames
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the reticulate package and the CellPhoneDB Python environment
#' sce <- RunCellPhoneDB(sce, group = "Treatment", iterations = 100)
#' }
RunCellPhoneDB <- function(sce, group = NULL,
                           assay_name = NULL,
                           layer = NULL,
                           species = "human",
                           name = "cellphonedb",
                           threads = 4,
                           iterations = 1000,
                           pvalue = 0.05,
                           engine = c("pywork", "basilisk"),
                           ...) {
    engine <- match.arg(engine)
    if (identical(engine, "pywork") &&
        !requireNamespace("pywork", quietly = TRUE)) {
        stop("engine = \"pywork\" requires the 'pywork' package.", call. = FALSE)
    }

    species <- match.arg(species, c("human", "mouse"))
    
    if(! "logcounts" %in% assayNames(sce)){
        sce <- NormalizeData(sce)
    }

    source <- sclet_resolve_expression_source(
        object = sce,
        layer = layer,
        assay = assay_name,
        prefer_nonscaled = TRUE,
        context = "CellPhoneDB analysis"
    )
    assay_name <- source$assay
    
    meta <- as.data.frame(colData(sce))
    resolved_group <- sclet_resolve_group_column(sce, meta = meta, group = group)
    meta <- resolved_group$meta
    group <- resolved_group$group

    # Prepare inputs for Python
    # CellPhoneDB requires a meta.txt (cell, cell_type) and counts.txt (gene, cell)
    # We will pass these via basilisk and anndata
    
    mat <- assay(sce, assay_name)
    # CellPhoneDB matches its curated complex table by gene SYMBOL. A 10x object
    # read by read10xCounts() carries Ensembl IDs as row names, so every gene was
    # filtered out and the Python side died with "All counts filtered"
    # (2026-12-04, first run on such an object). Use the symbol column when the
    # row names are IDs, summing duplicate symbols.
    mapped <- sclet_cci_gene_symbols(sce, mat)
    mat <- mapped$matrix
    gene_names <- mapped$genes
    if (mapped$n_collapsed) {
        message("Mapped ", mapped$n_input, " feature IDs to ", length(gene_names),
            " gene symbols for CellPhoneDB (", mapped$n_collapsed, " duplicates summed)")
    }

    # If mouse, we ideally need ortholog mapping, but for simplicity we will just uppercase for now
    # Note: A robust ortholog mapping should be implemented here for production
    if (species == "mouse") {
        gene_names <- toupper(gene_names)
        rownames(mat) <- gene_names
    }
    
    cell_meta <- data.frame(
        cell = colnames(mat),
        cell_type = as.character(meta[[group]]),
        stringsAsFactors = FALSE
    )
    
    # Execute Python CellPhoneDB via basilisk or the pywork job engine
    if (identical(engine, "pywork")) {
        message("Running CellPhoneDB via pywork (detached job)...")
        res_list <- sclet_pywork_cpidb(
            mat = mat,
            gene_names = gene_names,
            cell_meta = cell_meta,
            species = species,
            threads = threads,
            iterations = iterations,
            pvalue = pvalue,
            ...
        )
    } else {
    message("Running CellPhoneDB via basilisk...")
    message("(First run will take several minutes to set up the Python environment)")
    res_list <- sclet_basilisk_run(
        "sclet_cellphonedb_env",
        function(mat, gene_names, cell_meta, threads, iterations, pvalue) {
        if (!requireNamespace("reticulate", quietly = TRUE)) {
            stop("Package 'reticulate' is needed for this function to work. Please install it.")
        }
        
        # Using tempdir for CPDB outputs
        out_dir <- tempfile(pattern = "cpdb_out")
        dir.create(out_dir)
        out_dir <- normalizePath(out_dir, winslash = "/", mustWork = FALSE)
        
        write_counts_csv <- function(x, genes, file) {
            con <- file(file, open = "wt")
            on.exit(close(con), add = TRUE)

            writeLines(
                paste(c("", colnames(x)), collapse = ","),
                con = con
            )

            for (i in seq_len(nrow(x))) {
                values <- as.vector(x[i, , drop = TRUE])
                writeLines(
                    paste(c(genes[i], values), collapse = ","),
                    con = con
                )
            }
        }

        # Write inputs
        counts_file <- file.path(out_dir, "counts.csv")
        meta_file <- file.path(out_dir, "meta.csv")

        # CellPhoneDB consumes a dense CSV file, but we can stream rows to disk
        # instead of materializing the full expression matrix in memory first.
        write_counts_csv(mat, gene_names, counts_file)
        utils::write.csv(cell_meta, meta_file, row.names = FALSE, quote = FALSE)
        
        # Python execution
        reticulate::py_run_string(paste0("
import os
import pandas as pd
from cellphonedb.utils import db_utils
from cellphonedb.src.core.methods import cpdb_statistical_analysis_method

cpdb_out_dir = '", out_dir, "'
meta_file = os.path.join(cpdb_out_dir, 'meta.csv')
counts_file = os.path.join(cpdb_out_dir, 'counts.csv')

cpdb_dir = os.path.join(os.path.expanduser('~'), '.cpdb')
db_version = 'v5.0.0'
db_file_path = os.path.join(cpdb_dir, 'cellphonedb.zip')

if not os.path.exists(db_file_path):
    print('Downloading CellPhoneDB database...')
    db_utils.download_database(cpdb_dir, db_version)

cpdb_statistical_analysis_method.call(
    cpdb_file_path=db_file_path,
    meta_file_path=meta_file,
    counts_file_path=counts_file,
    counts_data='hgnc_symbol',
    output_path=cpdb_out_dir,
    threads=", threads, ",
    iterations=", iterations, ",
    pvalue=", pvalue, ",
    output_suffix='sclet'
)

# Read results
pvals_path = os.path.join(cpdb_out_dir, 'statistical_analysis_pvalues_sclet.txt')
means_path = os.path.join(cpdb_out_dir, 'statistical_analysis_means_sclet.txt')

if os.path.exists(pvals_path) and os.path.exists(means_path):
    pvals_df = pd.read_csv(pvals_path, sep='\t')
    means_df = pd.read_csv(means_path, sep='\t')
else:
    pvals_df = pd.DataFrame()
    means_df = pd.DataFrame()
        "))
        
        # Retrieve results
        pvals <- reticulate::py$pvals_df
        means <- reticulate::py$means_df
        
        list(pvalues = pvals, means = means)
    },
        mat = mat,
        gene_names = gene_names,
        cell_meta = cell_meta,
        threads = threads,
        iterations = iterations,
        pvalue = pvalue
    )
    }
    
    # Parse results into standard format
    pvals <- res_list$pvalues
    means <- res_list$means
    
    if (is.null(pvals) || nrow(pvals) == 0) {
        stop("CellPhoneDB failed to produce valid output.")
    }
    
    # Extract cell pair columns
    pair_cols <- grep("\\|", colnames(pvals), value = TRUE)
    
    interactions_list <- list()
    for (pair in pair_cols) {
        cells <- strsplit(pair, "\\|")[[1]]
        source_cell <- cells[1]
        target_cell <- cells[2]
        
        sub_pvals <- pvals[[pair]]
        sub_means <- means[[pair]]
        
        valid_idx <- which(sub_pvals <= pvalue)
        if (length(valid_idx) > 0) {
            
            ligand_val <- if ("gene_a" %in% names(pvals)) {
                ifelse(is.na(pvals$gene_a[valid_idx]) | pvals$gene_a[valid_idx] == "", pvals$partner_a[valid_idx], pvals$gene_a[valid_idx])
            } else {
                pvals$interacting_pair[valid_idx]
            }
            
            receptor_val <- if ("gene_b" %in% names(pvals)) {
                ifelse(is.na(pvals$gene_b[valid_idx]) | pvals$gene_b[valid_idx] == "", pvals$partner_b[valid_idx], pvals$gene_b[valid_idx])
            } else {
                pvals$interacting_pair[valid_idx]
            }
            
            interactions_list[[pair]] <- data.frame(
                source_group = source_cell,
                target_group = target_cell,
                ligand = ligand_val,
                receptor = receptor_val,
                pathway = pvals$interacting_pair[valid_idx],
                probability = sub_means[valid_idx],
                p_value = sub_pvals[valid_idx],
                method = "CellPhoneDB",
                stringsAsFactors = FALSE
            )
        }
    }
    
    if (length(interactions_list) > 0) {
        cci_interactions <- do.call(rbind, interactions_list)
        rownames(cci_interactions) <- NULL
    } else {
        cci_interactions <- data.frame()
    }
    
    # Set state
    # Which CellPhoneDB, in which environment: the record names the method, this
    # names the interpreter and its package versions.
    sce <- sclet_record_env_provenance(sce, "sclet_cellphonedb_env")
    sce <- sclet_cache_put(
        sce,
        sclet_analysis_key("cellphonedb", name),
        list(
            id = name,
            method = "CellPhoneDB",
            object = NULL,
            interactions = cci_interactions,
            group = group,
            assay = assay_name,
            layer = source$layer,
            species = species,
            params = list(
                threads = threads,
                iterations = iterations,
                pvalue = pvalue
            )
        )
    )
    
    sce <- sclet_set_analysis_state(
        object = sce,
        type = "communication",
        id = name,
        method = "CellPhoneDB",
        inputs = list(
            assay = assay_name,
            layer = source$layer,
            group = group
        ),
        artifacts = list(
            analysis_key = "cellphonedb",
            interactions = cci_interactions
        ),
        params = list(
            species = species,
            threads = threads,
            iterations = iterations,
            pvalue = pvalue,
            engine = engine
        ),
        summary = list(
            n_groups = length(unique(meta[[group]]))
        ),
        active = TRUE
    )
    
    return(sce)
}

#' Run NicheNet communication analysis
#' 
#' @title RunNicheNet
#' @param sce A SingleCellExperiment object.
#' @param group Grouping variable used for communication analysis. If `NULL`, sclet resolves it from `ActiveIdent(sce)`.
#' @param receiver Character, name of the receiver cell group.
#' @param sender Character or character vector, name(s) of sender cell groups. Defaults to `"all"`.
#' @param genes_oi Character vector of genes of interest in the receiver. If `NULL`, the function will use `scran::findMarkers` to find DEGs for the receiver cluster vs others.
#' @param ligand_target_matrix NicheNet ligand-target matrix. Required.
#' @param lr_network NicheNet ligand-receptor network. Required.
#' @param weighted_networks NicheNet weighted networks. Required.
#' @param assay_name the name of assay. If NULL, sclet resolves it from the selected `layer`.
#' @param layer layer used for communication analysis. If NULL, use `DefaultLayer(sce)`.
#' @param name communication record id. Defaults to `"nichenet"`.
#' @param top_n_ligands Number of top ligands to extract. Defaults to 20.
#' @param exprs_pct Numeric, threshold for percentage of expressing cells to consider a gene expressed. Defaults to 0.10.
#' @return A SingleCellExperiment object with updated CCI state.
#' @importFrom SummarizedExperiment assay
#' @importFrom SummarizedExperiment assayNames
#' @importFrom utils head
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the nichenetr package and the pre-built NicheNet model matrices
#' # (download them from the NicheNet repo, see the nichenetr vignette)
#' ligand_target_matrix <- readRDS("ligand_target_matrix.rds")
#' lr_network <- readRDS("lr_network.rds")
#' weighted_networks <- readRDS("weighted_networks.rds")
#' sce <- RunNicheNet(sce, receiver = "treat1", sender = "treat2",
#'                    ligand_target_matrix = ligand_target_matrix,
#'                    lr_network = lr_network,
#'                    weighted_networks = weighted_networks)
#' }
RunNicheNet <- function(sce, group = NULL,
                        receiver,
                        sender = "all",
                        genes_oi = NULL,
                        ligand_target_matrix,
                        lr_network,
                        weighted_networks,
                        assay_name = NULL,
                        layer = NULL,
                        name = "nichenet",
                        top_n_ligands = 20,
                        exprs_pct = 0.10) {

    if (!requireNamespace("nichenetr", quietly = TRUE)) {
        stop("Package 'nichenetr' is needed for this function. Please install it.")
    }

    if (missing(ligand_target_matrix) || missing(lr_network) || missing(weighted_networks)) {
        stop("NicheNet requires prior models: ligand_target_matrix, lr_network, and weighted_networks. Please provide them.")
    }

    if(! "logcounts" %in% assayNames(sce)){
        sce <- NormalizeData(sce)
    }

    source <- sclet_resolve_expression_source(
        object = sce,
        layer = layer,
        assay = assay_name,
        prefer_nonscaled = TRUE,
        context = "NicheNet analysis"
    )
    assay_name <- source$assay

    meta <- as.data.frame(colData(sce))
    resolved_group <- sclet_resolve_group_column(sce, meta = meta, group = group)
    meta <- resolved_group$meta
    group <- resolved_group$group

    exprs_mat <- assay(sce, assay_name)
    
    # Identify sender and receiver cells
    if (!receiver %in% meta[[group]]) {
        stop("Receiver cluster not found in group column.")
    }
    receiver_cells <- colnames(sce)[meta[[group]] == receiver]
    
    if (length(sender) == 1 && sender == "all") {
        sender_cells <- colnames(sce)
    } else {
        missing_senders <- setdiff(sender, meta[[group]])
        if (length(missing_senders) > 0) {
            stop("Sender clusters not found: ", paste(missing_senders, collapse = ", "))
        }
        sender_cells <- colnames(sce)[meta[[group]] %in% sender]
    }

    # Define expressed genes
    expressed_genes_receiver <- rownames(exprs_mat)[sclet_matrix_rowMeans(exprs_mat[, receiver_cells, drop=FALSE] > 0) >= as.numeric(exprs_pct)]
    expressed_genes_sender <- rownames(exprs_mat)[sclet_matrix_rowMeans(exprs_mat[, sender_cells, drop=FALSE] > 0) >= as.numeric(exprs_pct)]
    background_expressed_genes <- expressed_genes_receiver

    # Define genes of interest
    if (is.null(genes_oi)) {
        if (!requireNamespace("scran", quietly = TRUE)) {
            stop("Package 'scran' is needed to automatically find marker genes. Please install it or provide 'genes_oi'.")
        }
        message("Automatically finding marker genes for receiver: ", receiver)
        markers <- scran::findMarkers(exprs_mat, meta[[group]], pval.type = "any")
        receiver_markers <- markers[[receiver]]
        genes_oi <- rownames(receiver_markers)[receiver_markers$FDR < 0.05 & receiver_markers$summary.logFC > 0.25]
    }
    
    if (length(genes_oi) == 0) {
        stop("No genes of interest found. NicheNet requires a valid gene set of interest.")
    }

    # Extract ligands and receptors
    ligands <- lr_network$from
    receptors <- lr_network$to
    
    expressed_ligands <- intersect(ligands, expressed_genes_sender)
    expressed_receptors <- intersect(receptors, expressed_genes_receiver)
    
    lr_network_expressed <- lr_network[lr_network$from %in% expressed_ligands & lr_network$to %in% expressed_receptors, ]
    potential_ligands <- unique(lr_network_expressed$from)
    
    if (length(potential_ligands) == 0) {
        stop("No potential ligands expressed in sender cells matching receptors in receiver cells.")
    }

    # Predict ligand activities
    message("Predicting ligand activities...")
    ligand_activities <- nichenetr::predict_ligand_activities(
        geneset = genes_oi,
        background_expressed_genes = background_expressed_genes,
        ligand_target_matrix = ligand_target_matrix,
        potential_ligands = potential_ligands
    )
    
    # Sort and get top ligands
    ligand_activities <- ligand_activities[order(ligand_activities$pearson, decreasing = TRUE), ]
    top_ligands <- head(ligand_activities$test_ligand, top_n_ligands)

    # Get ligand-receptor links
    message("Getting weighted ligand-receptor links...")
    lr_links <- nichenetr::get_weighted_ligand_receptor_links(
        best_upstream_ligands = top_ligands,
        expressed_receptors = expressed_receptors,
        lr_network = lr_network,
        weighted_networks_lr_sig = weighted_networks$lr_sig
    )
    
    # Format into standard interactions dataframe
    if (is.null(lr_links) || nrow(lr_links) == 0) {
        warning("NicheNet found no ligand-receptor pairs in this object. ",
            "Check that the gene names match the NicheNet network and that ",
            "the sender/receiver groups are labelled; the result is empty ",
            "rather than wrong.", call. = FALSE)
        cci_interactions <- data.frame()
    } else {
        # lr_links usually has format: from, to, weight
        df <- as.data.frame(lr_links)
        
        # Merge with pearson score from activities
        df <- merge(df, ligand_activities[, c("test_ligand", "pearson")], by.x = "from", by.y = "test_ligand", all.x = TRUE)
        
        sender_str <- paste(sender, collapse = ",")
        
        cci_interactions <- data.frame(
            source_group = sender_str,
            target_group = receiver,
            ligand = as.character(df$from),
            receptor = as.character(df$to),
            pathway = NA_character_,
            probability = df$pearson, # Use Pearson correlation as probability/score
            p_value = NA_real_,
            method = "NicheNet",
            stringsAsFactors = FALSE
        )
        
        # Sort by pearson score
        cci_interactions <- cci_interactions[order(cci_interactions$probability, decreasing = TRUE), ]
        rownames(cci_interactions) <- NULL
    }

    # Set state
    sce <- sclet_cache_put(
        sce,
        sclet_analysis_key("nichenet", name),
        list(
            id = name,
            method = "NicheNet",
            object = NULL,
            interactions = cci_interactions,
            group = group,
            assay = assay_name,
            layer = source$layer,
            params = list(
                receiver = receiver,
                sender = sender,
                top_n_ligands = top_n_ligands,
                exprs_pct = exprs_pct
            )
        )
    )
    
    sce <- sclet_set_analysis_state(
        object = sce,
        type = "communication",
        id = name,
        method = "NicheNet",
        inputs = list(
            assay = assay_name,
            layer = source$layer,
            group = group
        ),
        artifacts = list(
            analysis_key = "nichenet",
            interactions = cci_interactions
        ),
        params = list(
            receiver = receiver,
            sender = sender,
            top_n_ligands = top_n_ligands
        ),
        summary = list(
            n_interactions = nrow(cci_interactions)
        ),
        active = TRUE
    )
    
    return(sce)
}
