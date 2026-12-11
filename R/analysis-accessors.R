#' Access trajectory analysis results
#'
#' @title get_trajectory
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected trajectory record
#' @param id optional trajectory record id. If NULL, use the active trajectory record.
#' @return the full trajectory analysis record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "trajectory", method = "slingshot")
#' state <- list(states = list(active = list(trajectory = "run1"),
#'     records = list(trajectory = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_trajectory(sce)$method
get_trajectory <- function(object, element = NULL, id = NULL) {
    sclet_get_analysis_by_type(object,
        type = "trajectory",
        default_method = "slingshot",
        element = element, id = id)
}

#' Check whether trajectory results are available
#'
#' @title has_trajectory
#' @param object a SingleCellExperiment object
#' @param id optional trajectory record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "trajectory", method = "slingshot")
#' state <- list(states = list(active = list(trajectory = "run1"),
#'     records = list(trajectory = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_trajectory(sce)
has_trajectory <- function(object, id = NULL) {
    !is.null(get_trajectory(object, id = id))
}

#' Access milo analysis results
#'
#' @title get_milo
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected milo record
#' @param milo_id optional milo record id. If NULL, use the active milo record.
#' @param id Deprecated alias of `milo_id`.
#' @return the full milo analysis record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "milo", method = "miloR")
#' state <- list(states = list(active = list(milo = "run1"),
#'     records = list(milo = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_milo(sce)$method
get_milo <- function(object, element = NULL, milo_id = NULL, id = NULL) {
    milo_id <- sclet_resolve_arg_alias(milo_id, id,
        "id", "milo_id", "get_milo",
        missing(milo_id), !missing(id))
    sclet_get_analysis_by_type(object,
        type = "milo",
        default_method = "miloR", method = "miloR", analysis_key = "milo",
        element = element, id = milo_id)
}

#' Check whether milo results are available
#'
#' @title has_milo
#' @param object a SingleCellExperiment object
#' @param milo_id optional milo record id
#' @param id Deprecated alias of `milo_id`
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "milo", method = "miloR")
#' state <- list(states = list(active = list(milo = "run1"),
#'     records = list(milo = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_milo(sce)
has_milo <- function(object, milo_id = NULL, id = NULL) {
    milo_id <- sclet_resolve_arg_alias(milo_id, id,
        "id", "milo_id", "has_milo",
        missing(milo_id), !missing(id))
    !is.null(get_milo(object, milo_id = milo_id))
}

#' Access the sample-level embedding built from Milo neighbourhood counts
#'
#' @title get_sample_embedding
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected
#'   `sample_embedding` record
#' @param id optional record id. If NULL, use the active one.
#' @return the full record, a selected element, or `NULL`
#' @seealso [RunSampleEmbedding()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "sample_embedding",
#'     method = "miloR::nhoodCounts/pca")
#' state <- list(states = list(active = list(sample_embedding = "run1"),
#'     records = list(sample_embedding = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_sample_embedding(sce)$method
get_sample_embedding <- function(object, element = NULL, id = NULL) {
    sclet_get_analysis_by_type(object,
        type = "sample_embedding",
        # State records only: the sample-level functions do not write the legacy
        # `analyses` slot, so there is nothing there to merge.
        legacy_key = NULL,
        default_method = "miloR::nhoodCounts/pca",
        element = element, id = id)
}

#' Check whether a sample-level embedding is available
#'
#' @title has_sample_embedding
#' @param object a SingleCellExperiment object
#' @param id optional record id
#' @return logical
#' @seealso [RunSampleEmbedding()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "sample_embedding",
#'     method = "miloR::nhoodCounts/pca")
#' state <- list(states = list(active = list(sample_embedding = "run1"),
#'     records = list(sample_embedding = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_sample_embedding(sce)
has_sample_embedding <- function(object, id = NULL) {
    !is.null(get_sample_embedding(object, id = id))
}

#' Access the stability grid of a sample-level embedding
#'
#' @title get_sample_embedding_stability
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected record
#' @param id optional record id. If NULL, use the active one.
#' @return the full record, a selected element, or `NULL`
#' @seealso [RunSampleEmbeddingStability()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "sample_embedding_stability",
#'     method = "miloR::makeNhoods/resample")
#' state <- list(states = list(active = list(sample_embedding_stability = "run1"),
#'     records = list(sample_embedding_stability = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_sample_embedding_stability(sce)$method
get_sample_embedding_stability <- function(object, element = NULL, id = NULL) {
    sclet_get_analysis_by_type(object,
        type = "sample_embedding_stability",
        # State records only: the sample-level functions do not write the legacy
        # `analyses` slot, so there is nothing there to merge.
        legacy_key = NULL,
        default_method = "miloR::makeNhoods/resample",
        element = element, id = id)
}

#' Check whether a sample-embedding stability grid is available
#'
#' @title has_sample_embedding_stability
#' @param object a SingleCellExperiment object
#' @param id optional record id
#' @return logical
#' @seealso [RunSampleEmbeddingStability()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "sample_embedding_stability",
#'     method = "miloR::makeNhoods/resample")
#' state <- list(states = list(active = list(sample_embedding_stability = "run1"),
#'     records = list(sample_embedding_stability = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_sample_embedding_stability(sce)
has_sample_embedding_stability <- function(object, id = NULL) {
    !is.null(get_sample_embedding_stability(object, id = id))
}

#' Access the trajectory fitted through the samples
#'
#' @title get_sample_trajectory
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected record
#' @param id optional record id. If NULL, use the active one.
#' @return the full record, a selected element, or `NULL`
#' @seealso [RunSampleTrajectory()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "sample_trajectory",
#'     method = "slingshot::slingshot")
#' state <- list(states = list(active = list(sample_trajectory = "run1"),
#'     records = list(sample_trajectory = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_sample_trajectory(sce)$method
get_sample_trajectory <- function(object, element = NULL, id = NULL) {
    sclet_get_analysis_by_type(object,
        type = "sample_trajectory",
        # State records only: the sample-level functions do not write the legacy
        # `analyses` slot, so there is nothing there to merge.
        legacy_key = NULL,
        default_method = "slingshot::slingshot",
        element = element, id = id)
}

#' Check whether a sample-level trajectory is available
#'
#' @title has_sample_trajectory
#' @param object a SingleCellExperiment object
#' @param id optional record id
#' @return logical
#' @seealso [RunSampleTrajectory()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "sample_trajectory",
#'     method = "slingshot::slingshot")
#' state <- list(states = list(active = list(sample_trajectory = "run1"),
#'     records = list(sample_trajectory = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_sample_trajectory(sce)
has_sample_trajectory <- function(object, id = NULL) {
    !is.null(get_sample_trajectory(object, id = id))
}

#' Access the association between a sample trajectory and an external variable
#'
#' @title get_sample_trajectory_association
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected record
#' @param id optional record id. If NULL, use the active one.
#' @return the full record, a selected element, or `NULL`
#' @seealso [RunSampleTrajectoryAssociation()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "sample_trajectory_association",
#'     method = "partial.spearman.correlation")
#' state <- list(states = list(active = list(sample_trajectory_association = "run1"),
#'     records = list(sample_trajectory_association = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_sample_trajectory_association(sce)$method
get_sample_trajectory_association <- function(object, element = NULL, id = NULL) {
    sclet_get_analysis_by_type(object,
        type = "sample_trajectory_association",
        # State records only: the sample-level functions do not write the legacy
        # `analyses` slot, so there is nothing there to merge.
        legacy_key = NULL,
        default_method = "partial.spearman.correlation",
        element = element, id = id)
}

#' Check whether a trajectory association is available
#'
#' @title has_sample_trajectory_association
#' @param object a SingleCellExperiment object
#' @param id optional record id
#' @return logical
#' @seealso [RunSampleTrajectoryAssociation()]
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "sample_trajectory_association",
#'     method = "partial.spearman.correlation")
#' state <- list(states = list(active = list(sample_trajectory_association = "run1"),
#'     records = list(sample_trajectory_association = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_sample_trajectory_association(sce)
has_sample_trajectory_association <- function(object, id = NULL) {
    !is.null(get_sample_trajectory_association(object, id = id))
}

#' Access SuperCell analysis results
#'
#' @title get_supercell
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected SuperCell record
#' @param id optional aggregation record id. If NULL, use the active aggregation record.
#' @return the full SuperCell analysis record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "aggregation", method = "SuperCell::SCimplify")
#' state <- list(states = list(active = list(aggregation = "run1"),
#'     records = list(aggregation = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_supercell(sce)$method
get_supercell <- function(object, element = NULL, id = NULL) {
    sclet_get_analysis_by_type(object,
        type = "aggregation",
        legacy_key = "supercell", legacy_state_type = "supercell",
        default_id = "supercell", default_method = "SuperCell::SCimplify",
        method = "SuperCell::SCimplify", analysis_key = "supercell",
        element = element, id = id)
}

#' Check whether SuperCell results are available
#'
#' @title has_supercell
#' @param object a SingleCellExperiment object
#' @param id optional aggregation record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "aggregation", method = "SuperCell::SCimplify")
#' state <- list(states = list(active = list(aggregation = "run1"),
#'     records = list(aggregation = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_supercell(sce)
has_supercell <- function(object, id = NULL) {
    !is.null(get_supercell(object, id = id))
}

#' Access CellChat analysis results
#'
#' @title get_cellchat
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected CellChat record
#' @param cellchat_id optional communication record id. If NULL, use the active communication record.
#' @param id Deprecated alias of `cellchat_id`.
#' @return the full CellChat record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "communication", method = "CellChat")
#' state <- list(states = list(active = list(communication = "run1"),
#'     records = list(communication = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_cellchat(sce)$method
get_cellchat <- function(object, element = NULL, cellchat_id = NULL, id = NULL) {
    cellchat_id <- sclet_resolve_arg_alias(cellchat_id, id,
        "id", "cellchat_id", "get_cellchat",
        missing(cellchat_id), !missing(id))
    requested_id <- cellchat_id
    if (is.null(cellchat_id)) {
        cellchat_id <- sclet_get_active_state(object, "communication")
    }
    result <- NULL
    if (!is.null(cellchat_id)) {
        candidate <- sclet_get_state_record(object, "communication", id = cellchat_id)
        if (!is.null(candidate) && (identical(candidate$method, "CellChat") ||
            identical(candidate$artifacts$analysis_key, "cellchat"))) {
            result <- candidate
        }
    }
    analysis <- sclet_legacy_analysis(object, "cellchat",
        "cellchat", requested_id, cellchat_id)
    result <- sclet_normalize_analysis_record(
        type = "communication",
        id = if (is.null(cellchat_id)) "cellchat" else cellchat_id,
        record = result,
        analysis = analysis,
        default_method = "CellChat"
    )
    extract_analysis_element(sclet_analysis_record(result, "communication"), element)
}

#' Check whether CellChat results are available
#'
#' @title has_cellchat
#' @param object a SingleCellExperiment object
#' @param cellchat_id optional communication record id
#' @param id Deprecated alias of `cellchat_id`
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "communication", method = "CellChat")
#' state <- list(states = list(active = list(communication = "run1"),
#'     records = list(communication = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_cellchat(sce)
has_cellchat <- function(object, cellchat_id = NULL, id = NULL) {
    cellchat_id <- sclet_resolve_arg_alias(cellchat_id, id,
        "id", "cellchat_id", "has_cellchat",
        missing(cellchat_id), !missing(id))
    !is.null(get_cellchat(object, cellchat_id = cellchat_id))
}

#' Access CellPhoneDB analysis results
#'
#' @title get_cellphonedb
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected CellPhoneDB record
#' @param id optional communication record id. If NULL, use the active communication record.
#' @return the full CellPhoneDB record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "communication", method = "CellPhoneDB")
#' state <- list(states = list(active = list(communication = "run1"),
#'     records = list(communication = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_cellphonedb(sce)$method
get_cellphonedb <- function(object, element = NULL, id = NULL) {
    requested_id <- id
    if (is.null(id)) {
        id <- sclet_get_active_state(object, "communication")
    }
    result <- NULL
    if (!is.null(id)) {
        candidate <- sclet_get_state_record(object, "communication", id = id)
        if (!is.null(candidate) && (identical(candidate$method, "CellPhoneDB") ||
            identical(candidate$artifacts$analysis_key, "cellphonedb"))) {
            result <- candidate
        }
    }
    analysis <- sclet_legacy_analysis(object, "cellphonedb",
        "cellphonedb", requested_id, id)
    result <- sclet_normalize_analysis_record(
        type = "communication",
        id = if (is.null(id)) "cellphonedb" else id,
        record = result,
        analysis = analysis,
        default_method = "CellPhoneDB"
    )
    extract_analysis_element(result, element)
}

#' Check whether CellPhoneDB results are available
#'
#' @title has_cellphonedb
#' @param object a SingleCellExperiment object
#' @param id optional communication record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "communication", method = "CellPhoneDB")
#' state <- list(states = list(active = list(communication = "run1"),
#'     records = list(communication = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_cellphonedb(sce)
has_cellphonedb <- function(object, id = NULL) {
    !is.null(get_cellphonedb(object, id = id))
}

#' Access NicheNet analysis results
#'
#' @title get_nichenet
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected NicheNet record
#' @param id optional communication record id. If NULL, use the active communication record.
#' @return the full NicheNet record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "communication", method = "NicheNet")
#' state <- list(states = list(active = list(communication = "run1"),
#'     records = list(communication = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_nichenet(sce)$method
get_nichenet <- function(object, element = NULL, id = NULL) {
    requested_id <- id
    if (is.null(id)) {
        id <- sclet_get_active_state(object, "communication")
    }
    result <- NULL
    if (!is.null(id)) {
        candidate <- sclet_get_state_record(object, "communication", id = id)
        if (!is.null(candidate) && (identical(candidate$method, "NicheNet") ||
            identical(candidate$artifacts$analysis_key, "nichenet"))) {
            result <- candidate
        }
    }
    analysis <- sclet_legacy_analysis(object, "nichenet",
        "nichenet", requested_id, id)
    result <- sclet_normalize_analysis_record(
        type = "communication",
        id = if (is.null(id)) "nichenet" else id,
        record = result,
        analysis = analysis,
        default_method = "NicheNet"
    )
    extract_analysis_element(result, element)
}

#' Check whether NicheNet results are available
#'
#' @title has_nichenet
#' @param object a SingleCellExperiment object
#' @param id optional communication record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "communication", method = "NicheNet")
#' state <- list(states = list(active = list(communication = "run1"),
#'     records = list(communication = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_nichenet(sce)
has_nichenet <- function(object, id = NULL) {
    !is.null(get_nichenet(object, id = id))
}

#' Access standard Cell-Cell Communication (CCI) interactions
#'
#' @title get_cci
#' @param object a SingleCellExperiment object
#' @param id optional communication record id. If NULL, use the active communication record.
#' @return a data.frame containing standardized CCI interactions, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' interactions <- data.frame(source = "alpha", target = "beta",
#'     ligand = "L1", receptor = "R1")
#' record <- list(id = "run1", type = "communication", method = "CellChat",
#'     interactions = interactions)
#' state <- list(states = list(active = list(communication = "run1"),
#'     records = list(communication = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' nrow(get_cci(sce))
get_cci <- function(object, id = NULL) {
    if (is.null(id)) {
        id <- sclet_get_active_state(object, "communication")
    }
    if (is.null(id)) return(NULL)
    
    record <- sclet_get_state_record(object, "communication", id = id)
    if (is.null(record)) return(NULL)
    
    if (identical(record$method, "CellChat") || identical(record$artifacts$analysis_key, "cellchat")) {
        return(get_cellchat(object, element = "interactions", cellchat_id = id))
    }
    
    if (identical(record$method, "CellPhoneDB") || identical(record$artifacts$analysis_key, "cellphonedb")) {
        return(get_cellphonedb(object, element = "interactions", id = id))
    }

    if (identical(record$method, "NicheNet") || identical(record$artifacts$analysis_key, "nichenet")) {
        return(get_nichenet(object, element = "interactions", id = id))
    }
    
    # Placeholder for other methods
    return(NULL)
}

#' Check whether standardized CCI results are available
#'
#' @title has_cci
#' @param object a SingleCellExperiment object
#' @param id optional communication record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' interactions <- data.frame(source = "alpha", target = "beta",
#'     ligand = "L1", receptor = "R1")
#' record <- list(id = "run1", type = "communication", method = "CellChat",
#'     interactions = interactions)
#' state <- list(states = list(active = list(communication = "run1"),
#'     records = list(communication = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_cci(sce)
has_cci <- function(object, id = NULL) {
    !is.null(get_cci(object, id = id))
}

#' Access annotation state records
#'
#' @title get_annotation
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected annotation record
#' @param id optional annotation record id. If NULL, use the active annotation record.
#' @return the full annotation state record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$SingleR_labels <- rep(c("alpha", "beta"), length.out = 20)
#' get_annotation(sce)$summary$n_labels
get_annotation <- function(object, element = NULL, id = NULL) {
    requested_id <- id
    if (is.null(id)) {
        id <- sclet_get_active_state(object, "annotation")
    }
    result <- NULL
    if (!is.null(id)) {
        result <- sclet_get_state_record(object, "annotation", id = id)
    }
    # The colData-derived SingleR record stands in only when the caller named
    # no id, or named that record's own id ("singler"). A typo'd id is "no such
    # record", not a SingleR record -- has_annotation(sce, id = "typo") was TRUE.
    if (is.null(result) && (is.null(requested_id) || identical(requested_id, "singler"))) {
        cd <- SummarizedExperiment::colData(object)
        if ("SingleR_labels" %in% colnames(cd)) {
            result <- list(
                id = "singler",
                type = "annotation",
                method = "SingleR",
                artifacts = list(
                    labels_col = "SingleR_labels",
                    pruned_labels_col = if ("SingleR_pruned.labels" %in% colnames(cd)) "SingleR_pruned.labels" else NULL
                ),
                summary = list(
                    n_labels = length(unique(cd$SingleR_labels))
                )
            )
        }
    }
    extract_analysis_element(result, element)
}

#' Access malignant-cell call records
#'
#' @title get_malignancy
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected record
#' @param id optional record id. If NULL, the active malignancy record. An id
#'   that does not exist gives `NULL`.
#' @return the full record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "malignant", type = "malignancy",
#'     method = "four-state malignant-cell call", summary = list(n_malignant = 3L))
#' state <- list(states = list(active = list(malignancy = "malignant"),
#'     records = list(malignancy = list(malignant = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_malignancy(sce)$method
#' get_malignancy(sce, element = "n_malignant")
get_malignancy <- function(object, element = NULL, id = NULL) {
    # Records come from the state registry, written by both
    # ClassifyMalignantEpithelium() and CallMalignantCells(). The legacy
    # `analyses$malignancy` slot holds ClassifyMalignantEpithelium()'s whole
    # result list (labels, scores, warnings, ...) -- it is not keyed by id, so
    # it can only stand in as supplementary fields of the active record.
    sclet_get_analysis_by_type(object, "malignancy", element = element, id = id)
}

#' Check whether a malignant-cell call is available
#'
#' @title has_malignancy
#' @param object a SingleCellExperiment object
#' @param id optional record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' has_malignancy(sce)
has_malignancy <- function(object, id = NULL) {
    !is.null(get_malignancy(object, id = id))
}

#' Access annotation state records
#'
#' @title has_annotation
#' @param object a SingleCellExperiment object
#' @param id optional annotation record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$SingleR_labels <- rep(c("alpha", "beta"), length.out = 20)
#' has_annotation(sce)
has_annotation <- function(object, id = NULL) {
    !is.null(get_annotation(object, id = id))
}

#' Access mapping state records
#'
#' @title get_mapping
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected mapping record
#' @param id optional mapping record id. If NULL, use the active mapping record.
#' @return the full mapping state record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$SingleR_labels <- rep(c("alpha", "beta"), length.out = 20)
#' get_mapping(sce)$artifacts$mapping_type
get_mapping <- function(object, element = NULL, id = NULL) {
    requested_id <- id
    if (is.null(id)) {
        id <- sclet_get_active_state(object, "mapping")
    }
    result <- NULL
    if (!is.null(id)) {
        result <- sclet_get_state_record(object, "mapping", id = id)
    }
    # see get_annotation(): the SingleR stand-in answers "no id" and "singler" only
    if (is.null(result) && (is.null(requested_id) || identical(requested_id, "singler"))) {
        cd <- SummarizedExperiment::colData(object)
        if ("SingleR_labels" %in% colnames(cd)) {
            result <- list(
                id = "singler",
                type = "mapping",
                method = "SingleR",
                inputs = list(
                    mode = "label_transfer"
                ),
                artifacts = list(
                    labels_col = "SingleR_labels",
                    pruned_labels_col = if ("SingleR_pruned.labels" %in% colnames(cd)) "SingleR_pruned.labels" else NULL,
                    mapping_type = "reference_mapping"
                ),
                summary = list(
                    n_labels = length(unique(cd$SingleR_labels))
                )
            )
        }
    }
    extract_analysis_element(result, element)
}

#' Check whether mapping results are available
#'
#' @title has_mapping
#' @param object a SingleCellExperiment object
#' @param id optional mapping record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$SingleR_labels <- rep(c("alpha", "beta"), length.out = 20)
#' has_mapping(sce)
has_mapping <- function(object, id = NULL) {
    !is.null(get_mapping(object, id = id))
}

extract_analysis_element <- function(result, element = NULL) {
    if (is.null(result)) {
        return(NULL)
    }
    if (is.null(element)) {
        return(result)
    }
    if (!is.character(element) || length(element) != 1L || is.na(element) || !nzchar(element)) {
        sclet_accessor_stop("sclet_element_invalid",
            "`element` must be a single non-empty character string.")
    }
    sections <- c("artifacts", "summary", "params", "inputs")
    # An explicit path ("params$method", "summary$n_clusters") is the way to
    # name one place when a bare name occurs in several.
    if (grepl("$", element, fixed = TRUE)) {
        value <- result
        for (part in strsplit(element, "$", fixed = TRUE)[[1]]) {
            value <- sclet_list_element(value, part)
            if (is.null(value)) {
                break
            }
        }
        if (is.null(value)) {
            sclet_stop_element(result, element)
        }
        return(value)
    }
    # A record keeps most of its content one level down, in named sections.
    # `get_sample_embedding(sce, element = "embedding")` is the question a
    # caller has; "$artifacts$embedding" is where this package happens to put
    # the answer. Making the caller spell that out leaks the internal layout
    # into every script that reads a result.
    #
    # Rule: the record's own field and the four sections are all candidates.
    #   * none has it             -> error naming what is available (a typo'd
    #                                element used to return NULL silently);
    #   * one place has it        -> that value;
    #   * several, same value     -> that value (no real ambiguity);
    #   * several, different      -> error listing the places. `element =
    #                                "method"` therefore never silently answers
    #                                with the record-level method when the
    #                                caller meant `params$method`; say
    #                                `"params$method"` or read the record.
    found <- list()
    top <- sclet_list_element(result, element)
    if (!is.null(top)) {
        found[["record"]] <- top
    }
    for (section in sections) {
        value <- sclet_list_element(sclet_list_element(result, section), element)
        if (!is.null(value)) {
            found[[section]] <- value
        }
    }
    if (length(found) == 0L) {
        sclet_stop_element(result, element)
    }
    distinct <- !duplicated(found)
    if (sum(distinct) > 1L) {
        places <- ifelse(names(found) == "record", "the record itself", names(found))
        sclet_accessor_stop("sclet_element_ambiguous", paste0(
            "Element '", element, "' is ambiguous: it exists in ",
            paste(places, collapse = ", "), " with different values. ",
            "Name one, e.g. element = \"", setdiff(names(found), "record")[[1L]], "$", element,
            "\", or read the record and pick it yourself."
        ))
    }
    found[[1L]]
}

# Element-lookup errors carry a class, so a caller can catch "no such element"
# apart from "ambiguous element" (and both apart from any other failure)
# without matching message text. All inherit `sclet_accessor_error`.
sclet_accessor_stop <- function(class, message) {
    stop(structure(
        class = c(class, "sclet_accessor_error", "error", "condition"),
        list(message = message, call = NULL)
    ))
}

sclet_list_element <- function(x, name) {
    if (is.list(x) && name %in% names(x)) {
        x[[name]]
    } else {
        NULL
    }
}

sclet_stop_element <- function(result, element) {
    sections <- c("artifacts", "summary", "params", "inputs")
    section_keys <- vapply(sections, function(section) {
        value <- sclet_list_element(result, section)
        if (is.list(value) && length(names(value))) {
            paste0(section, ": ", paste(names(value), collapse = ", "))
        } else {
            NA_character_
        }
    }, character(1))
    sclet_accessor_stop("sclet_element_not_found", paste0(
        "Element '", element, "' not found in this record. Top-level fields: ",
        paste(names(result), collapse = ", "), ". Section keys -- ",
        paste(section_keys[!is.na(section_keys)], collapse = "; "), "."
    ))
}

# The legacy `analyses` record to stand in for the one the caller asked for.
#
# Returns the legacy record when standing in is honest, and NULL when it is not.
# Standing in is honest when:
#   * the caller named no id (they want "the" record for this analysis), or
#   * the id they named is the active one, or
#   * the id they named IS the legacy record's own id -- the legacy slot holds a
#     single record and does not index by id, so a caller who read the id off
#     that record and passed it back must still get it.
#
# It is NOT honest when they named some other id and no record by that id
# exists: the answer is "there is no such record", and returning a different one
# is worse than returning NULL, because `has_<type>(sce, id = "typo")` then
# reports TRUE and the caller reads a record it never asked for. Measured
# 2026-10-22: `get_velocity(sce, id = "typo")` returned the record whose id is
# "velocity", and `has_velocity(sce, id = "typo")` returned TRUE.
# One resolution, ten analysis getters.
#
# Every `get_<analysis>()` does the same four things: take the active record of
# a state type unless an id is given, fall back to the legacy analysis record,
# normalise both into one shape, and extract the requested element. Written out
# it is ~20 lines per getter, and a fix to the resolution had to be made in ten
# places (measured 2026-10-26: `requested_id <- id` appeared 10 times).
#
# Four knobs, because the getters genuinely differ on four things:
#   * `type`        the state type to read ("aggregation" for SuperCell).
#   * `legacy_key`  the LEGACY ANALYSIS key, which is not always the state type
#                   (SuperCell reads state type "aggregation" but analysis key
#                   "supercell"; CellRank reads "trajectory" but "cellrank").
#   * `default_id`  the record id used when none is active ("supercell",
#                   "cellrank", or the type itself).
#   * `method` / `analysis_key`  optional filters, for a getter that accepts
#                   only one backend's records (milo, CellRank, SuperCell).
#                   NULL means "whatever is active".
# `default_method` may be a function: `get_geneset_scoring()` derives it from
# the record it found, so the caller passes `function(record) ...`.
sclet_get_analysis_by_type <- function(object, type, legacy_key = type,
                                       legacy_state_type = type,
                                       default_id = NULL, default_method = NULL,
                                       method = NULL, analysis_key = NULL,
                                       element = NULL, id = NULL) {
    default_id <- default_id %||% type
    requested_id <- id
    if (is.null(id)) {
        id <- sclet_get_active_state(object, type)
    }
    result <- NULL
    if (!is.null(id)) {
        candidate <- sclet_get_state_record(object, type, id = id)
        accepts <- is.null(method) && is.null(analysis_key)
        if (!accepts && !is.null(candidate)) {
            accepts <- (!is.null(method) && identical(candidate$method, method)) ||
                (!is.null(analysis_key) &&
                 identical(candidate$artifacts$analysis_key, analysis_key))
        }
        if (accepts) {
            result <- candidate
        }
    }
    # `legacy_state_type` is separate from `type`: `sclet_legacy_analysis()`
    # compares the resolved id against the ACTIVE id of a state type, and
    # SuperCell overrides both of the two places that name its type.
    # `type = "aggregation"` (where its records live), `legacy_key` and
    # `legacy_state_type` are both "supercell" -- but "supercell" is NOT a
    # registered state type, so the active-record branch of
    # `sclet_legacy_analysis()` silently never fires for it and the fallback
    # only ever matches on the analysis id. That is the original getter's
    # behaviour, preserved verbatim: passing `type` here would let an
    # aggregation-passed id resolve via the active branch and change the
    # result (measured 2026-10-26).
    analysis <- sclet_legacy_analysis(object, legacy_state_type, legacy_key,
        requested_id, id)
    resolved_method <- if (is.function(default_method)) {
        default_method(result)
    } else {
        default_method
    }
    result <- sclet_normalize_analysis_record(
        type = type,
        id = if (is.null(id)) default_id else id,
        record = result,
        analysis = analysis,
        default_method = resolved_method
    )
    extract_analysis_element(sclet_analysis_record(result, type), element)
}

sclet_legacy_analysis <- function(object, state_type, legacy_key, requested_id, resolved_id) {
    if (is.null(legacy_key)) {
        return(NULL)
    }
    # Namespaced keys ("<engine>::<id>") keep every run; fall back to the bare
    # engine key for objects written before that change.
    analysis <- tryCatch({
        value <- NULL
        if (!is.null(requested_id)) {
            value <- sclet_get_analysis(object, sclet_analysis_key(legacy_key, requested_id))
        }
        if (is.null(value)) {
            value <- sclet_get_analysis(object, legacy_key, engine = legacy_key)
        }
        value
    }, error = function(e) NULL)
    if (is.null(analysis)) {
        return(NULL)
    }
    if (is.null(requested_id)) {
        return(analysis)
    }
    active <- tryCatch(sclet_get_active_state(object, state_type), error = function(e) NULL)
    if (!is.null(active) && identical(as.character(resolved_id), as.character(active))) {
        return(analysis)
    }
    legacy_id <- tryCatch(analysis$id, error = function(e) NULL)
    if (!is.null(legacy_id) && length(legacy_id) == 1L &&
        identical(as.character(legacy_id), as.character(requested_id))) {
        return(analysis)
    }
    NULL
}

sclet_normalize_analysis_record <- function(type, id, record = NULL, analysis = NULL, default_method = NULL) {
    if (is.null(record) && is.null(analysis)) {
        return(NULL)
    }

    result <- record
    if (is.null(result)) {
        result <- list()
    }

    if (!is.null(analysis)) {
        for (nm in names(analysis)) {
            if (is.null(result[[nm]])) {
                result[[nm]] <- analysis[[nm]]
            }
        }
    }

    if (is.null(result$id)) {
        result$id <- id
    }
    if (is.null(result$type)) {
        result$type <- type
    }
    if (is.null(result$method) && !is.null(default_method)) {
        result$method <- default_method
    }
    if (is.null(result$inputs)) {
        result$inputs <- list()
    }
    if (is.null(result$artifacts)) {
        result$artifacts <- list()
    }
    if (is.null(result$summary)) {
        result$summary <- list()
    }

    result
}

#' Access batch correction results
#'
#' @title get_batch
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the stored batch record
#' @return the full batch record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "batchcorrect", type = "batch", method = "BatchRemover")
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(batch = record))
#' get_batch(sce)$method
get_batch <- function(object, element = NULL) {
    result <- sclet_normalize_analysis_record(
        type = "batch",
        id = "batchcorrect",
        analysis = sclet_get_analysis(object, "batch")
    )
    extract_analysis_element(result, element)
}

#' Check whether batch correction results are available
#'
#' @title has_batch
#' @param object a SingleCellExperiment object
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "batchcorrect", type = "batch", method = "BatchRemover")
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(batch = record))
#' has_batch(sce)
has_batch <- function(object) {
    !is.null(get_batch(object))
}

#' Access integration state records
#'
#' @title get_integration
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected integration record
#' @param id optional integration record id. If NULL, use the active integration record.
#' @return the full integration state record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "batchcorrect", type = "batch", method = "BatchRemover",
#'     artifacts = list(layer = "corrected"))
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(batch = record))
#' get_integration(sce)$artifacts$layer
get_integration <- function(object, element = NULL, id = NULL) {
    if (is.null(id)) {
        id <- sclet_get_active_state(object, "integration")
    }
    result <- NULL
    if (!is.null(id)) {
        result <- sclet_get_state_record(object, "integration", id = id)
    }
    if (is.null(result)) {
        batch <- get_batch(object)
        if (is.null(id) && !is.null(batch)) {
            result <- sclet_normalize_analysis_record(
                type = "integration",
                id = "batchcorrect",
                analysis = batch,
                default_method = batch$method
            )
            result$type <- "integration"
            result$artifacts <- utils::modifyList(
                list(layer = "corrected", analysis_key = "batch"),
                result$artifacts
            )
            if (is.null(result$summary$n_hvg) && !is.null(batch$hvg_n)) {
                result$summary$n_hvg <- batch$hvg_n
            }
        }
    }
    extract_analysis_element(sclet_analysis_record(result, "integration"), element)
}

#' Check whether integration results are available
#'
#' @title has_integration
#' @param object a SingleCellExperiment object
#' @param id optional integration record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "batchcorrect", type = "batch", method = "BatchRemover",
#'     artifacts = list(layer = "corrected"))
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(batch = record))
#' has_integration(sce)
has_integration <- function(object, id = NULL) {
    !is.null(get_integration(object, id = id))
}

#' Access highly variable feature metadata
#'
#' @title get_hvg
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the stored HVG record
#' @return the full HVG record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' sce <- FindVariableFeatures(sce, n_features = 20)
#' get_hvg(sce)$n
get_hvg <- function(object, element = NULL) {
    rd <- SummarizedExperiment::rowData(object)
    result <- list(
        n = sclet_get_hvg_nfeatures(object),
        method = sclet_get_hvg_method(object),
        rowData_cols = sclet_get_hvg_cols(object)
    )
    if (!is.null(result$rowData_cols)) {
        result$rowData <- rd[, result$rowData_cols, drop = FALSE]
    }
    state <- sclet_get_state(object)
    if (!is.null(state$features$hvg$selected)) {
        result$selected <- state$features$hvg$selected
    }
    if (all(vapply(result, is.null, logical(1)))) {
        return(NULL)
    }
    extract_analysis_element(sclet_analysis_record(result, "hvg"), element)
}

#' Check whether HVG metadata are available
#'
#' @title has_hvg
#' @param object a SingleCellExperiment object
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- NormalizeData(sce)
#' sce <- FindVariableFeatures(sce, n_features = 20)
#' has_hvg(sce)
has_hvg <- function(object) {
    !is.null(get_hvg(object))
}

#' Access graph registry entries
#'
#' @title get_graph
#' @param object a SingleCellExperiment object
#' @param name graph name; if NULL, use the active graph
#' @param element optional element name to extract from the stored graph record
#' @return the full graph record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RunPCA(sce, n_pcs = 5)
#' sce <- FindNeighbors(sce, dims = 1:5)
#' get_graph(sce)$name
get_graph <- function(object, name = NULL, element = NULL) {
    state <- sclet_get_state(object)
    if (is.null(name)) {
        name <- sclet_get_active_graph(object)
    }
    result <- NULL
    if (!is.null(name)) {
        result <- state$graphs[[name]]
    }
    if (is.null(result) && identical(name, "knn_graph")) {
        result <- sclet_get_legacy_graph_entry(object, name)
    }
    if (!is.null(result) && is.null(result$name)) {
        result$name <- name
    }
    extract_analysis_element(sclet_analysis_record(result, "graph"), element)
}

#' Check whether graph results are available
#'
#' @title has_graph
#' @param object a SingleCellExperiment object
#' @param name graph name; if NULL, use the active graph
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' sce <- RunPCA(sce, n_pcs = 5)
#' sce <- FindNeighbors(sce, dims = 1:5)
#' has_graph(sce)
has_graph <- function(object, name = NULL) {
    !is.null(get_graph(object, name = name))
}


summarize_analysis_context_record <- function(record) {
    if (is.null(record)) {
        return(NULL)
    }
    keep <- intersect(c("id", "type", "method", "inputs", "artifacts", "summary"), names(record))
    record[keep]
}

#' Access the current analysis context
#'
#' @title get_analysis_context
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the context summary
#' @return a lightweight summary of the current active view and active analysis records
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$SingleR_labels <- rep(c("alpha", "beta"), length.out = 20)
#' names(get_analysis_context(sce)$records)
get_analysis_context <- function(object, element = NULL) {
    records <- list(
        integration = summarize_analysis_context_record(get_integration(object)),
        annotation = summarize_analysis_context_record(get_annotation(object)),
        mapping = summarize_analysis_context_record(get_mapping(object)),
        trajectory = summarize_analysis_context_record(get_trajectory(object)),
        communication = summarize_analysis_context_record(get_cellchat(object)),
        milo = summarize_analysis_context_record(get_milo(object)),
        aggregation = summarize_analysis_context_record(get_supercell(object)),
        velocity = summarize_analysis_context_record(get_velocity(object)),
        scenic = summarize_analysis_context_record(get_scenic(object)),
        geneset_scoring = summarize_analysis_context_record(get_geneset_scoring(object)),
        cellrank = summarize_analysis_context_record(get_cellrank(object)),
        spatial = summarize_analysis_context_record(get_spatial(object)),
        perturbation = summarize_analysis_context_record(get_perturbation(object))
    )
    records <- records[!vapply(records, is.null, logical(1))]

    result <- list(
        active = list(
            assay = DefaultAssay(object),
            layer = DefaultLayer(object),
            reduction = DefaultReduction(object),
            graph = DefaultGraph(object),
            ident = ActiveIdent(object)
        ),
        records = records
    )

    extract_analysis_element(result, element)
}

#' Access RNA velocity analysis results
#'
#' @title get_velocity
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected velocity record
#' @param id optional velocity record id. If NULL, use the active velocity record.
#' @return the full velocity analysis record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "velocity", method = "velociraptor::scvelo")
#' state <- list(states = list(active = list(velocity = "run1"),
#'     records = list(velocity = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_velocity(sce)$method
get_velocity <- function(object, element = NULL, id = NULL) {
    sclet_get_analysis_by_type(object,
        type = "velocity",
        default_method = "velociraptor::scvelo",
        element = element, id = id)
}

#' Check whether velocity results are available
#'
#' @title has_velocity
#' @param object a SingleCellExperiment object
#' @param id optional velocity record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "velocity", method = "velociraptor::scvelo")
#' state <- list(states = list(active = list(velocity = "run1"),
#'     records = list(velocity = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_velocity(sce)
has_velocity <- function(object, id = NULL) {
    !is.null(get_velocity(object, id = id))
}

#' Access pySCENIC analysis results
#'
#' @title get_scenic
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected scenic record
#' @param id optional scenic record id. If NULL, use the active scenic record.
#' @return the full scenic analysis record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "scenic", method = "pySCENIC")
#' state <- list(states = list(active = list(scenic = "run1"),
#'     records = list(scenic = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_scenic(sce)$method
get_scenic <- function(object, element = NULL, id = NULL) {
    sclet_get_analysis_by_type(object,
        type = "scenic",
        default_method = "pySCENIC",
        element = element, id = id)
}

#' Check whether SCENIC results are available
#'
#' @title has_scenic
#' @param object a SingleCellExperiment object
#' @param id optional scenic record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "scenic", method = "pySCENIC")
#' state <- list(states = list(active = list(scenic = "run1"),
#'     records = list(scenic = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_scenic(sce)
has_scenic <- function(object, id = NULL) {
    !is.null(get_scenic(object, id = id))
}

#' Access gene set scoring analysis results
#'
#' @title get_geneset_scoring
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract from the selected geneset_scoring record
#' @param id optional geneset_scoring record id. If NULL, use the active geneset_scoring record.
#' @return the full geneset_scoring analysis record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$Score_sigA <- seq_len(20)
#' record <- list(id = "Score", type = "geneset_scoring", method = "UCell",
#'     artifacts = list(storage = "colData", score_columns = "Score_sigA"))
#' state <- list(states = list(active = list(geneset_scoring = "Score"),
#'     records = list(geneset_scoring = list(Score = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_geneset_scoring(sce)$method
get_geneset_scoring <- function(object, element = NULL, id = NULL) {
    sclet_get_analysis_by_type(object,
        type = "geneset_scoring",
        default_method = function(record) if (!is.null(record$method)) record$method else NULL,
        element = element, id = id)
}

#' Check whether gene set scoring results are available
#'
#' @title has_geneset_scoring
#' @param object a SingleCellExperiment object
#' @param id optional geneset_scoring record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$Score_sigA <- seq_len(20)
#' record <- list(id = "Score", type = "geneset_scoring", method = "UCell",
#'     artifacts = list(storage = "colData", score_columns = "Score_sigA"))
#' state <- list(states = list(active = list(geneset_scoring = "Score"),
#'     records = list(geneset_scoring = list(Score = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_geneset_scoring(sce)
has_geneset_scoring <- function(object, id = NULL) {
    !is.null(get_geneset_scoring(object, id = id))
}

#' Access CellRank analysis results
#'
#' @title get_cellrank
#' @param object a SingleCellExperiment object
#' @param element optional element name
#' @param id optional cellrank record id
#' @return the full cellrank analysis record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "trajectory", method = "CellRank")
#' state <- list(states = list(active = list(trajectory = "run1"),
#'     records = list(trajectory = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_cellrank(sce)$method
get_cellrank <- function(object, element = NULL, id = NULL) {
    sclet_get_analysis_by_type(object,
        type = "trajectory",
        legacy_key = "cellrank",
        default_id = "cellrank", default_method = "CellRank",
        method = "CellRank", analysis_key = "cellrank",
        element = element, id = id)
}

#' Check whether CellRank results are available
#'
#' @title has_cellrank
#' @param object a SingleCellExperiment object
#' @param id optional cellrank record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "trajectory", method = "CellRank")
#' state <- list(states = list(active = list(trajectory = "run1"),
#'     records = list(trajectory = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_cellrank(sce)
has_cellrank <- function(object, id = NULL) {
    !is.null(get_cellrank(object, id = id))
}

#' Access Spatial Deconvolution analysis results
#'
#' @title get_spatial
#' @param object a SingleCellExperiment object
#' @param element optional element name
#' @param id optional spatial record id
#' @return the full spatial analysis record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "spatial", method = "cell2location")
#' state <- list(states = list(active = list(spatial = "run1"),
#'     records = list(spatial = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_spatial(sce)$method
get_spatial <- function(object, element = NULL, id = NULL) {
    if (is.null(id)) {
        id <- sclet_get_active_state(object, "spatial")
    }
    result <- NULL
    if (!is.null(id)) {
        candidate <- sclet_get_state_record(object, "spatial", id = id)
        if (!is.null(candidate)) {
            result <- candidate
        } else if (id == "spatial_deconv") {
            result <- sclet_get_analysis(object, "spatial_deconv")
        } else if (id == "colocalization") {
            result <- sclet_get_analysis(object, "colocalization")
        } else if (id == "spatial_niche") {
            result <- sclet_get_analysis(object, "spatial_niche")
        }
    } else {
        result <- sclet_get_analysis(object, "spatial_deconv")
    }
    extract_analysis_element(result, element)
}

#' Check whether Spatial Deconvolution results are available
#'
#' @title has_spatial
#' @param object a SingleCellExperiment object
#' @param id optional spatial record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "run1", type = "spatial", method = "cell2location")
#' state <- list(states = list(active = list(spatial = "run1"),
#'     records = list(spatial = list(run1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_spatial(sce)
has_spatial <- function(object, id = NULL) {
    !is.null(get_spatial(object, id = id))
}

#' Access spatial colocalization results
#'
#' @title get_colocalization
#' @param object a SingleCellExperiment object
#' @param element optional element name
#' @return the colocalization record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "colocalization", type = "spatial", method = "SVP")
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(colocalization = record))
#' get_colocalization(sce)$method
get_colocalization <- function(object, element = NULL) {
    result <- sclet_get_analysis(object, "colocalization")
    extract_analysis_element(result, element)
}

#' Check whether colocalization results are available
#'
#' @title has_colocalization
#' @param object a SingleCellExperiment object
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "colocalization", type = "spatial", method = "SVP")
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(colocalization = record))
#' has_colocalization(sce)
has_colocalization <- function(object) {
    !is.null(get_colocalization(object))
}

#' Access spatial niche results
#'
#' @title get_spatial_niche
#' @param object a SingleCellExperiment object
#' @param element optional element name
#' @return the niche record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "spatial_niche", type = "spatial", method = "SVP")
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(spatial_niche = record))
#' get_spatial_niche(sce)$method
get_spatial_niche <- function(object, element = NULL) {
    result <- sclet_get_analysis(object, "spatial_niche")
    extract_analysis_element(result, element)
}

#' Check whether spatial niche results are available
#'
#' @title has_spatial_niche
#' @param object a SingleCellExperiment object
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "spatial_niche", type = "spatial", method = "SVP")
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(spatial_niche = record))
#' has_spatial_niche(sce)
has_spatial_niche <- function(object) {
    !is.null(get_spatial_niche(object))
}

#' Access CellOracle Perturbation analysis results
#'
#' @title get_perturbation
#' @param object a SingleCellExperiment object
#' @param element optional element name
#' @param id optional perturbation record id (e.g. `"celloracle_<gene>"`)
#' @return the full perturbation analysis record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "celloracle_GENE1", type = "perturbation", method = "CellOracle")
#' state <- list(states = list(active = list(perturbation = "celloracle_GENE1"),
#'     records = list(perturbation = list(celloracle_GENE1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' get_perturbation(sce)$method
get_perturbation <- function(object, element = NULL, id = NULL) {
    if (is.null(id)) {
        id <- sclet_get_active_state(object, "perturbation")
    }
    result <- sclet_get_state_record(object, "perturbation", id)
    if (is.null(result)) {
        # Fallback for objects created before the state contract
        result <- sclet_get_analysis(object, "celloracle")
    }
    extract_analysis_element(result, element)
}

#' Check whether CellOracle Perturbation results are available
#'
#' @title has_perturbation
#' @param object a SingleCellExperiment object
#' @param id optional perturbation record id
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "celloracle_GENE1", type = "perturbation", method = "CellOracle")
#' state <- list(states = list(active = list(perturbation = "celloracle_GENE1"),
#'     records = list(perturbation = list(celloracle_GENE1 = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_perturbation(sce)
has_perturbation <- function(object, id = NULL) {
    !is.null(get_perturbation(object, id = id))
}

#' Access perturbation priority analysis results (Augur)
#'
#' @title get_perturbation_priority
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract (e.g. `"AUC"`, `"result"`)
#' @return the full priority record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "augur", type = "priority", method = "Augur",
#'     AUC = data.frame(cell_type = c("alpha", "beta"), auc = c(0.7, 0.4)))
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(augur = record))
#' get_perturbation_priority(sce)$AUC$auc
get_perturbation_priority <- function(object, element = NULL) {
    result <- sclet_get_analysis(object, "augur")
    extract_analysis_element(result, element)
}

#' Check whether perturbation priority results are available
#'
#' @title has_perturbation_priority
#' @param object a SingleCellExperiment object
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "augur", type = "priority", method = "Augur",
#'     AUC = data.frame(cell_type = c("alpha", "beta"), auc = c(0.7, 0.4)))
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(augur = record))
#' has_perturbation_priority(sce)
has_perturbation_priority <- function(object) {
    !is.null(get_perturbation_priority(object))
}

#' Access rare cell detection results
#'
#' @title get_rare_cells
#' @param object a SingleCellExperiment object
#' @param element optional element name to extract
#' @return the full rare cell record, a selected element, or `NULL`
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "rareq", type = "rare_cells", method = "density",
#'     artifacts = list(label_col = "rare_cluster"),
#'     summary = list(n_clusters = 3, n_rare_clusters = 1))
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(rare_cells = record))
#' get_rare_cells(sce)$summary$n_clusters
get_rare_cells <- function(object, element = NULL) {
    result <- sclet_get_analysis(object, "rare_cells")
    extract_analysis_element(result, element)
}

#' Check whether rare cell detection results are available
#'
#' @title has_rare_cells
#' @param object a SingleCellExperiment object
#' @return logical
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' record <- list(id = "rareq", type = "rare_cells", method = "density",
#'     artifacts = list(label_col = "rare_cluster"),
#'     summary = list(n_clusters = 3, n_rare_clusters = 1))
#' S4Vectors::metadata(sce)$sclet <- list(analyses = list(rare_cells = record))
#' has_rare_cells(sce)
has_rare_cells <- function(object) {
    !is.null(get_rare_cells(object))
}

#' Access unified program activity data
#'
#' Resolves a program (signature, pathway, or regulon) from the gene set scoring
#' or SCENIC state records and returns the per-cell activity vector.
#'
#' @title get_program
#' @param object A SingleCellExperiment object.
#' @param program Character. Program name to resolve.
#' @param source One of `"auto"`, `"geneset_scoring"`, or `"scenic"`.
#' @param id Optional analysis record id.
#' @param assay Optional assay name when reading from an altExp.
#' @return A named numeric vector of program activity values.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$Score_sigA <- seq_len(20)
#' record <- list(id = "Score", type = "geneset_scoring", method = "UCell",
#'     artifacts = list(storage = "colData", score_columns = "Score_sigA"))
#' state <- list(states = list(active = list(geneset_scoring = "Score"),
#'     records = list(geneset_scoring = list(Score = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' head(get_program(sce, "sigA"))
get_program <- function(object, program, source = c("auto", "geneset_scoring", "scenic"),
                        id = NULL, assay = NULL) {
    source <- match.arg(source)
    resolved <- sclet_resolve_program_activity(
        object, program = program, source = source, id = id, assay = assay
    )
    resolved$activity
}

#' Check whether a program result is available
#'
#' @title has_program
#' @param object A SingleCellExperiment object.
#' @param program Character. Program name to check.
#' @param source One of `"auto"`, `"geneset_scoring"`, or `"scenic"`.
#' @param id Optional analysis record id.
#' @return logical.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' SummarizedExperiment::colData(sce)$Score_sigA <- seq_len(20)
#' record <- list(id = "Score", type = "geneset_scoring", method = "UCell",
#'     artifacts = list(storage = "colData", score_columns = "Score_sigA"))
#' state <- list(states = list(active = list(geneset_scoring = "Score"),
#'     records = list(geneset_scoring = list(Score = record))))
#' S4Vectors::metadata(sce)$sclet <- state
#' has_program(sce, "sigA")
has_program <- function(object, program, source = c("auto", "geneset_scoring", "scenic"),
                        id = NULL) {
    activity <- tryCatch(
        get_program(object, program = program, source = source, id = id),
        error = function(e) NULL
    )
    !is.null(activity) && length(activity) > 0
}

#' Read a stored analysis result by engine and run id
#'
#' The analysis store keeps one entry per engine run. This is the public door to
#' it: `engine` is the backend (`"cellphonedb"`, `"scenic"`, `"velocity"`, ...)
#' and `id` the record id the run used. Without `id` the newest run of that
#' engine is returned.
#'
#' Scripts and external agents should call this rather than reaching into the
#' internals with `sclet:::`: the key layout has changed once already.
#'
#' @param object A SingleCellExperiment.
#' @param engine Backend name, as used by the run that stored the result.
#' @param id Record id of the run; NULL returns the newest.
#' @return The stored result list, or NULL.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 40)
#' sce <- NormalizeData(sce)
#' GetAnalysisResult(sce, "cellphonedb")
GetAnalysisResult <- function(object, engine, id = NULL) {
    if (!is.character(engine) || length(engine) != 1L || !nzchar(engine)) {
        stop("`engine` must be one backend name.", call. = FALSE)
    }
    key <- if (is.null(id)) engine else sclet_analysis_key(engine, id)
    value <- sclet_get_analysis(object, key, engine = engine)
    value
}

#' List the stored analysis results
#'
#' @param object A SingleCellExperiment.
#' @return A data.frame with `engine`, `id` and `key`.
#' @export
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 40)
#' sce <- NormalizeData(sce)
#' ListAnalysisResults(sce)
ListAnalysisResults <- function(object) {
    keys <- names(sclet_get_state(object)$analyses %||% list())
    if (!is.character(keys) || !length(keys)) {
        return(data.frame(key = character(), engine = character(), id = character(),
            stringsAsFactors = FALSE))
    }
    parts <- strsplit(keys, "::", fixed = TRUE)
    data.frame(
        key = keys,
        engine = vapply(parts, function(p) p[[1L]], character(1L)),
        id = vapply(parts, function(p) if (length(p) > 1L) p[[2L]] else NA_character_,
            character(1L)),
        stringsAsFactors = FALSE)
}
