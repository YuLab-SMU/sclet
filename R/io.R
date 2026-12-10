#' read 10x single cell expression matrix folder
#' 
#' @title Read10X
#' @param data.dir directory of the data
#' @param backend backend of the data, default is "memory", support "HDF5"
#' @param backend_dir Persistent directory for the HDF5 backing store when
#'   `backend = "HDF5"`. Without it the backing files live in a session temp
#'   directory and a saved/reloaded object will point at missing data.
#' @param ... additional parameters passed to 'DropletUtils::read10xCounts()'
#' @return a 'SingleCellExperiment' object
#' @importFrom scuttle uniquifyFeatureNames
#' @importFrom SummarizedExperiment rowData
#' @importFrom SummarizedExperiment colData
#' @export
#' @examples
#' \dontrun{
#' # needs the 'DropletUtils' Suggests package
#' sce <- Read10X("/path/to/10x/filtered_feature_bc_matrix")
#' dim(sce)
#' }
Read10X <- function(data.dir, backend = c("memory", "HDF5"), backend_dir = NULL, ...) {
    if (!requireNamespace("DropletUtils", quietly = TRUE)) {
        stop("Package 'DropletUtils' is needed for Read10X(). Please install it.", call. = FALSE)
    }
    backend <- match.arg(backend)
    
    if (backend == "HDF5") {
        if (!requireNamespace("HDF5Array", quietly = TRUE)) {
            stop("Package 'HDF5Array' is needed for Read10X(backend = 'HDF5'). Please install it.", call. = FALSE)
        }
        if (is.null(backend_dir)) {
            warning("Read10X(backend = 'HDF5'): the backing files are in a ",
                "session temp directory; pass backend_dir for a persistent ",
                "object that can be saved and reloaded.", call. = FALSE)
            hdf5_dir <- tempfile()
        } else {
            hdf5_dir <- path.expand(as.character(backend_dir)[[1L]])
            if (dir.exists(hdf5_dir)) {
                stop("HDF5 backend directory already exists: ", hdf5_dir,
                    ". Choose a new path.", call. = FALSE)
            }
            dir.create(dirname(hdf5_dir), recursive = TRUE, showWarnings = FALSE)
        }
        # Currently DropletUtils::read10xCounts returns a DelayedArray if type="HDF5" is specified,
        # but that usually requires an HDF5 file, not a directory of MTX.
        # However, we can read into memory and then realize to HDF5, 
        # OR if the input is already an HDF5 file (10x .h5), we can read it directly.
        
        # Check if data.dir is a directory or a file
        if (dir.exists(data.dir)) {
            # It's a directory (MTX), read as sparse then write to HDF5
            # Since user wants HDF5 for big data, we should try to avoid full memory load if possible.
            # But DropletUtils::read10xCounts for directory loads into memory (sparse).
            # We will convert it immediately to HDF5-backed.
            sce <- DropletUtils::read10xCounts(samples = data.dir, ...)
            
            # Convert to HDF5Backed
            sce <- HDF5Array::saveHDF5SummarizedExperiment(sce, dir = hdf5_dir)
            
        } else if (file.exists(data.dir) && grepl("\\.h5$", data.dir)) {
            # It's an HDF5 file
            # DropletUtils can read 10x h5 directly, but returns sparse matrix by default unless specified?
            # Actually DropletUtils::read10xCounts supports .h5
            # To get on-disk, we might need to use HDF5Array::HDF5Array or similar,
            # but standard workflow is often read -> saveHDF5.
            
            sce <- DropletUtils::read10xCounts(samples = data.dir, ...)
            sce <- HDF5Array::saveHDF5SummarizedExperiment(sce, dir = hdf5_dir)
        } else {
             sce <- DropletUtils::read10xCounts(samples = data.dir, ...)
             sce <- HDF5Array::saveHDF5SummarizedExperiment(sce, dir = hdf5_dir)
        }
        
    } else {
        sce <- DropletUtils::read10xCounts(samples = data.dir, ...)
    }

    rownames(sce) <- scuttle::uniquifyFeatureNames(
        rowData(sce)$ID, rowData(sce)$Symbol)

    sce <- QCMetrics(sce)

    return(sce)
}
