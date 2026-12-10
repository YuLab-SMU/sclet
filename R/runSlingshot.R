#' Run Slingshot Trajectory Analysis
#' 
#' Runs Slingshot on a SingleCellExperiment object with specified clustering and dimensionality reduction.
#' 
#' @param sce A SingleCellExperiment object.
#' @param group The name of the column in colData(sce) containing cluster labels.
#' @param reduction The name of the reduced dimension method in reducedDims(sce) (e.g., "UMAP" or "PCA").
#' @param start_cluster Optional. The starting cluster for trajectory inference. Default is NULL.
#' @param end_cluster Optional. The ending cluster for trajectory inference. Default is NULL.
#' @param reverse A logical value indicating whether to reverse the pseudotime. Default is FALSE.
#' @param align_start A logical value indicating whether to align the starting pseudotime values at the maximum pseudotime. Default is FALSE.
#' @param seed Random seed for reproducibility.
#' @param name trajectory record id. Defaults to `"slingshot"`.
#' 
#' @importFrom SingleCellExperiment colData reducedDims
#' @importFrom graphics plot lines
#' @return A SingleCellExperiment object with added pseudotime information in colData.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs the slingshot package
#' sce <- RunSlingshot(sce, group = "Treatment", reduction = "PCA")
#' }
RunSlingshot <- function(
    sce,
    group,
    reduction = "UMAP",
    start_cluster = NULL,
    end_cluster = NULL,
    reverse = FALSE,
    align_start = FALSE,
    seed = 2025,
    name = "slingshot"){
  
  if (!requireNamespace("slingshot", quietly = TRUE)) {
      stop("Package 'slingshot' is needed for this function to work. Please install it.")
  }

  reduction <- match.arg(reduction, c("UMAP", "PCA", "tSNE"))
  
  ## check the type of data
  if (!is(sce, "SingleCellExperiment")) {
    stop("The input must be a SingleCellExperiment object.")
  }
  
  ## check the cluster result in sce obj
  if (!group %in% colnames(colData(sce))) {
    stop("The specified cluster column does not exist in colData(sce).")
  }
  
  ## check the reduction result in sce obj
  if (!reduction %in% names(reducedDims(sce))) {
    stop("The specified reduction method does not exist in reducedDims(sce).")
  }

  ## run slingshot
  saved_rng <- sclet_save_rng()
  on.exit(sclet_restore_rng(saved_rng), add = TRUE)
  set.seed(seed)
  prev_state <- sclet_get_state(sce)
  
  sce <- slingshot::slingshot(data = sce, clusterLabels = group, 
                              reducedDim = reduction, start.clus = start_cluster, 
                              end.clus = end_cluster)
  sce <- sclet_restore_state(sce, prev_state)
  
  ## reverse the pseudotime and align the start_cell to the maximum if necessary
  slingpseudotime_cols <- grep("^slingPseudotime", colnames(colData(sce)), value = TRUE)
  
  df <- as.data.frame(slingshot::slingPseudotime(sce))
  colnames(df) <- slingpseudotime_cols
  
  if (isTRUE(reverse)){
    if (isTRUE(align_start)){
      df <- apply(df, 2, function(x) max(x, na.rm = TRUE) - x)
    }
    else{
      df <- max(df, na.rm = TRUE) - df
    }
  }
  colData(sce)[, slingpseudotime_cols] <- df
  
  ssds <- slingshot::SlingshotDataSet(sce) 
  
  colData(sce)$slingPseudotime <- as.data.frame(slingshot::slingPseudotime(ssds))
  colData(sce)$slingBranchID <- slingshot::slingBranchID(ssds)
  sce <- sclet_set_analysis(
    sce,
    "trajectory",
    list(
      method = "slingshot",
      reduction = reduction,
      group = group,
      start_cluster = start_cluster,
      end_cluster = end_cluster,
      reverse = reverse,
      align_start = align_start,
      pseudotime_cols = slingpseudotime_cols,
      dataset = ssds,
      ordering = sce$slingshot
    )
  )
  sce <- sclet_set_analysis_state(
    object = sce,
    type = "trajectory",
    id = name,
    method = "slingshot",
    inputs = list(
      reduction = reduction,
      group = group
    ),
    artifacts = list(
      analysis_key = "trajectory",
      pseudotime_cols = slingpseudotime_cols,
      branch_col = "slingBranchID"
    ),
    params = list(
      start_cluster = start_cluster,
      end_cluster = end_cluster,
      reverse = reverse,
      align_start = align_start,
      seed = seed
    ),
    summary = list(
      n_lineages = ncol(slingshot::slingPseudotime(ssds))
    ),
    active = TRUE
  )
  sce <- sclet_log_command(
    sce,
    "RunSlingshot",
    params = list(
      group = group,
      reduction = reduction,
      start_cluster = start_cluster,
      end_cluster = end_cluster,
      reverse = reverse,
      align_start = align_start,
      seed = seed,
      name = name
    ),
    outputs = list(
      analysis = "trajectory",
      trajectory = name
    )
  )
  sce$slingshot <- NULL
  
  return(sce)
}

