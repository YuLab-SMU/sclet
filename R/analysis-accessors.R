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
    sclet_record_get(object, "trajectory", id = id, element = element)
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
    sclet_record_get(object, "milo", id = milo_id, element = element,
        method = "miloR", engine = "milo", match = "any")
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
    sclet_record_get(object, "sample_embedding", id = id, element = element)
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
    sclet_record_get(object, "sample_embedding_stability", id = id, element = element)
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
    sclet_record_get(object, "sample_trajectory", id = id, element = element)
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
    sclet_record_get(object, "sample_trajectory_association", id = id, element = element)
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
    sclet_record_get(object, "aggregation", id = id, element = element,
        method = "SuperCell::SCimplify", engine = "supercell", match = "any")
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
    sclet_record_get(object, "communication", id = cellchat_id, element = element,
        method = "CellChat", engine = "cellchat", match = "any")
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
    sclet_record_get(object, "communication", id = id, element = element,
        method = "CellPhoneDB", engine = "cellphonedb", match = "any")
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
    sclet_record_get(object, "communication", id = id, element = element,
        method = "NicheNet", engine = "nichenet", match = "any")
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
    # Ask the communication record what it is, then read it through the door for
    # that engine. A record of no known engine is still returned whole: the
    # point of get_cci() is "the communication result", not "a CellChat result".
    record <- sclet_record_get(object, "communication", id = id)
    if (is.null(record)) {
        return(NULL)
    }
    # Only dispatch when the record actually carries an `interactions`
    # artifact: a communication record that does not is still the answer to
    # "what did the communication analysis find", and must not be an error.
    if (!"interactions" %in% sclet_record_artifacts(record)) {
        return(record)
    }
    key <- record$artifacts$analysis_key %||% tolower(record$method %||% "")
    id <- record$id
    switch(key,
        cellchat = get_cellchat(object, element = "interactions", cellchat_id = id),
        cellphonedb = get_cellphonedb(object, element = "interactions", id = id),
        nichenet = get_nichenet(object, element = "interactions", id = id),
        record                                 # an engine we do not know: the record
    )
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
    sclet_record_get(object, "annotation", id = id, element = element)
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
    # ClassifyMalignantEpithelium() and CallMalignantCells().
    sclet_record_get(object, "malignancy", id = id, element = element)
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
    sclet_record_get(object, "mapping", id = id, element = element)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(batch = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
#' get_batch(sce)$method
get_batch <- function(object, element = NULL) {
    record <- sclet_record_get(object, "integration", id = "batchcorrect")
    if (is.null(record)) {
        return(NULL)
    }
    # Presented under the `batch` label so the printed record says what it is;
    # the storage type is `integration`, like every other integration result.
    record <- sclet_normalize_analysis_record(
        type = "batch",
        id = "batchcorrect",
        record = record
    )
    record$type <- "batch"      # the storage type is integration; the door is batch
    extract_analysis_element(sclet_analysis_record(record, "batch"), element)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(batch = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(batch = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
#' get_integration(sce)$artifacts$layer
get_integration <- function(object, element = NULL, id = NULL) {
    sclet_record_get(object, "integration", id = id, element = element)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(batch = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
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
    record <- sclet_hvg_record(object)
    selected <- record$artifacts$selected %||%
        sclet_get_state(object)$features$hvg$selected
    if (!is.null(selected)) {
        result$selected <- selected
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
    sclet_record_get(object, "velocity", id = id, element = element)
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
    sclet_record_get(object, "scenic", id = id, element = element)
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
    sclet_record_get(object, "geneset_scoring", id = id, element = element)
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
    sclet_record_get(object, "trajectory", id = id, element = element,
        method = "CellRank", engine = "cellrank", match = "any")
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
    sclet_record_get(object, "spatial", id = id, element = element)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(colocalization = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
#' get_colocalization(sce)$method
get_colocalization <- function(object, element = NULL) {
    sclet_record_get(object, "spatial", id = "colocalization", element = element)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(colocalization = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(spatial_niche = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
#' get_spatial_niche(sce)$method
get_spatial_niche <- function(object, element = NULL) {
    sclet_record_get(object, "spatial", id = "spatial_niche", element = element)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(spatial_niche = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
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
    sclet_record_get(object, "perturbation", id = id, element = element)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(augur = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
#' get_perturbation_priority(sce)$AUC$auc
get_perturbation_priority <- function(object, element = NULL) {
    sclet_record_get(object, "priority", element = element)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(augur = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(rare_cells = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
#' get_rare_cells(sce)$summary$n_clusters
get_rare_cells <- function(object, element = NULL) {
    sclet_record_get(object, "rare_cells", element = element)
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
#' S4Vectors::metadata(sce)$sclet <- list(cache = list(rare_cells = record))
#' sce <- upgrade_state(sce, verbose = FALSE)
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
    value <- sclet_cache_get(object, key, engine = engine)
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
    keys <- names(sclet_get_state(object)$cache %||% list())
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
