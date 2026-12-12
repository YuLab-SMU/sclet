# One vocabulary for people and agents (2026-12-12).
# Action schemas publish canonical names; legacy names are still accepted by
# handlers and normalized before validation so older plans keep working.

sclet_ai_action_param_aliases <- list(
    find_variable_features = c(nfeatures = "n_features"),
    run_pca = c(ncomponents = "n_pcs"),
    run_sample_embedding = c(ncomponents = "n_pcs"),
    run_de_test = c(group = "group_by"),
    run_annotation = c(group = "group_by"),
    run_cci = c(group = "group_by"),
    run_milo = c(group = "group_by"),
    run_sample_trajectory = c(group = "group_by"),
    run_trajectory = c(group = "group_by"),
    run_velocity = c(group = "group_by"),
    run_fate_analysis = c(group = "group_by")
)

sclet_ai_action_params_canonical <- function(action, params) {
    aliases <- sclet_ai_action_param_aliases[[action]]
    if (!is.list(params) || is.null(aliases)) {
        return(params)
    }
    for (old in names(aliases)) {
        new <- aliases[[old]]
        if (!is.null(params[[old]]) && is.null(params[[new]])) {
            params[[new]] <- params[[old]]
        }
        if (!is.null(params[[old]])) {
            params[[old]] <- NULL
        }
    }
    params
}

# Handler-side alias reader: canonical first, legacy second.
sclet_ai_param <- function(params, name, old = NULL) {
    if (!is.null(params[[name]])) {
        return(params[[name]])
    }
    if (!is.null(old)) params[[old]] else NULL
}
