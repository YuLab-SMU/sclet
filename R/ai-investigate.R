# Read-only AI investigation facade for advanced analysis questions

# The question -> deterministic-diagnostic map.
#
# `AIInvestigate()` used to run `check_integration_readiness()` for EVERY
# question, so "can I run a trajectory?" was answered with facts about batch
# design (roadmap P1: "按问题目标调用对应 deterministic diagnostics"). The map
# below is the whole routing rule: one regular expression per exported
# `check_<name>_readiness()` function, matched case-insensitively against the
# question. It is derived from what each check's own documentation says it
# covers, and it is deliberately a keyword list, not a classifier: a reader can
# see why a check ran, and a miss costs one cheap extra call, not a wrong answer.
#
# Notes on the entries:
# * `rare_cell` covers doublets too (`check_rare_cell_readiness()` reports the
#   `RunDoubletFinder()` inputs).
# * There is NO readiness check for ambient RNA / decontamination, so those
#   words are not routed anywhere; such a question falls through to the default
#   battery rather than to an unrelated check.
# * `integration` is also the pattern of the design-clarification gate
#   (`sclet_ai_question_requires_design()`): a question about batch, condition,
#   sample, subject, patient or donor asks for design semantics. `trajectory`,
#   `root` and `reference` used to be on that gate; they now route to their own
#   checks instead of raising the integration questions.
# * Abbreviations that collide with ordinary words (`DE`, `GO`) are matched
#   case-SENSITIVELY through the `(?-i:...)` group.
sclet_ai_investigate_check_map <- function() {
    c(
        integration = paste0(
            "batch|integrat|harmony|fastmnn|\\bmnn\\b|combat|scvi|bbknn|condition|",
            "sample|subject|patient|donor|\\bdesign|",
            "\u6279\u6b21|\u6574\u5408|\u6761\u4ef6|\u6837\u672c|\u75c5\u4eba|\u4f9b\u4f53"
        ),
        annotation = paste0(
            "annotat|cell[- ]?types?|\\blabels?\\b|reference|singler|celldex|",
            "\u6ce8\u91ca|\u7ec6\u80de\u7c7b\u578b|\u53c2\u8003"
        ),
        de = paste0(
            "differential(ly)? expressi|(?-i:\\bDEGs?\\b)|(?-i:\\bDE\\b)|marker|",
            "contrast|up-?regulat|down-?regulat|\u5dee\u5f02\u8868\u8fbe|\u6807\u5fd7\u57fa\u56e0"
        ),
        enrichment = paste0(
            "enrich|pathway|gene set|gsea|kegg|(?-i:\\bGO\\b)|\u5bcc\u96c6|\u901a\u8def"
        ),
        trajectory = paste0(
            "trajector|pseudotime|lineage|differentiation|branch|slingshot|monocle|",
            "\\broot|\u8f68\u8ff9|\u62df\u65f6\u5e8f|\u8c31\u7cfb|\u5206\u5316"
        ),
        velocity = "velocit|spliced|scvelo|regvelo|\u901f\u7387|\u901f\u5ea6",
        fate = "\\bfate|cellrank|terminal state|absorption|\u547d\u8fd0|\u7ec8\u672b",
        fate_drivers = "driver gene|fate driver|lineage driver|drivers of|\u9a71\u52a8\u57fa\u56e0",
        spatial = paste0(
            "spatial|visium|xenium|merfish|slide-?seq|\\bspots?\\b|niche|colocali[sz]|",
            "deconvol|cell2location|\u7a7a\u95f4"
        ),
        multimodal = paste0(
            "multi-?modal|modalit|\\badt\\b|cite-?seq|\\batac\\b|chromatin|multiome|\\bwnn\\b|",
            "surface protein|\u591a\u6a21\u6001|\u86cb\u767d|\u67d3\u8272\u8d28"
        ),
        milo = paste0(
            "\\bmilo|abundance|neighbou?rhood|composition|proportion|",
            "\u4e30\u5ea6|\u90bb\u57df|\u7ec4\u6210"
        ),
        communication = paste0(
            "communicat|cell[- ]cell|intercellular|ligand|receptor|cellchat|cellphonedb|",
            "nichenet|crosstalk|\u901a\u8baf|\u914d\u4f53|\u53d7\u4f53"
        ),
        cnv = paste0(
            "\\bcnvs?\\b|copy[- ]number|infercnv|malignan|tumou?r|cancer|aneuploid|",
            "\u62f7\u8d1d\u6570|\u6076\u6027|\u80bf\u7624"
        ),
        rare_cell = paste0(
            "\\brare|doublet|multiplet|small population|minor population|low[- ]abundance|",
            "scdblfinder|\u7a00\u6709|\u53cc\u7ec6\u80de"
        )
    )
}

# The battery that runs when no keyword matches: the checks that are cheap
# (milliseconds, measured) and apply to ANY single-cell object -- the grouping
# and design semantics every downstream analysis starts from. It always
# contains `integration`, which is what the facade ran for every question
# before the map existed. `scope = "advanced"` additionally runs the two cheap
# checks of the advanced analyses (a trajectory-ready embedding/grouping and the
# rare-cell/doublet inputs); `check_cnv_readiness()` (seconds: it probes
# inferCNV/JAGS) and `check_communication_readiness()` are never defaults.
sclet_ai_investigate_default_checks <- function(scope = "diagnosis") {
    core <- c("integration", "annotation", "de")
    if (identical(scope, "advanced")) {
        return(c(core, "trajectory", "rare_cell"))
    }
    core
}

# Which checks a question selects. Returns the check names (without the
# `check_`/`_readiness` affixes, in map order), and why they were chosen:
# "keyword" (the question matched the map), "design" (nothing matched but the
# caller supplied `design`, which only the integration check reads) or "default"
# (the default battery for `scope`).
sclet_ai_investigate_select_checks <- function(question, design_supplied = FALSE, scope = "diagnosis") {
    map <- sclet_ai_investigate_check_map()
    hit <- vapply(
        map,
        function(pattern) grepl(pattern, question, ignore.case = TRUE, perl = TRUE),
        logical(1L)
    )
    keyword <- names(map)[hit]
    # A user-supplied design is evidence about the experiment whatever the
    # question says, and it was always checked: keep checking it.
    selected <- unique(c(keyword, if (isTRUE(design_supplied)) "integration"))
    selected <- names(map)[names(map) %in% selected]
    basis <- if (length(keyword)) {
        "keyword"
    } else if (length(selected)) {
        "design"
    } else {
        selected <- sclet_ai_investigate_default_checks(scope)
        "default"
    }
    list(checks = selected, basis = basis)
}

# Run one `check_<name>_readiness()`. `design` is handed only to the checks
# that take it (`integration`, `annotation`); a failing check is reported as
# `not_available` with its reason rather than aborting the investigation.
sclet_ai_investigate_run_check <- function(object, name, design = NULL) {
    fn <- get(paste0("check_", name, "_readiness"), mode = "function")
    args <- list(object)
    if (!is.null(design) && "design" %in% names(formals(fn))) {
        args$design <- design
    }
    tryCatch(
        do.call(fn, args),
        error = function(e) list(status = "not_available", reason = conditionMessage(e))
    )
}

# The design-clarification gate fires for questions that name design semantics
# (the `integration` entry of the map).
sclet_ai_question_requires_design <- function(question) {
    grepl(
        sclet_ai_investigate_check_map()[["integration"]],
        question,
        ignore.case = TRUE,
        perl = TRUE
    )
}

sclet_ai_investigate_design <- function(object, design = NULL, question = NULL) {
    if (!is.null(design)) {
        return(list(
            status = "user_supplied",
            design = design,
            clarification_required = FALSE
        ))
    }
    if (is.null(design) && !is.null(question) && !sclet_ai_question_requires_design(question)) {
        return(list(
            status = "not_required",
            design = NULL,
            clarification_required = FALSE
        ))
    }
    readiness <- tryCatch(check_integration_readiness(object), error = function(e) NULL)
    if (!is.null(readiness) && identical(readiness$status, "clarification_required")) {
        return(list(
            status = "clarification_required",
            design = readiness$design,
            questions = readiness$questions,
            blocked_actions = readiness$blocked_actions,
            clarification_required = TRUE
        ))
    }
    list(
        status = "not_supplied",
        design = NULL,
        clarification_required = FALSE
    )
}

sclet_ai_investigate_context <- function(object, question, design, scope, design_status = NULL) {
    profile <- if (exists("GetAIProfile", mode = "function", inherits = TRUE)) {
        tryCatch(GetAIProfile(object), error = function(e) NULL)
    } else NULL
    ledger <- GetAnalysisLedger(
        object,
        detail = "summary",
        include_artifacts = FALSE,
        include_data = FALSE
    )
    selection <- sclet_ai_investigate_select_checks(
        question,
        design_supplied = identical(design_status, "user_supplied"),
        scope = scope
    )
    diagnostics <- lapply(
        selection$checks,
        function(name) sclet_ai_investigate_run_check(object, name, design = design)
    )
    names(diagnostics) <- paste0(selection$checks, "_readiness")
    unavailable <- names(diagnostics)[vapply(
        diagnostics,
        function(d) identical(d$status, "not_available"),
        logical(1L)
    )]
    list(
        schema_version = "advanced-investigation-1.0",
        question = question,
        scope = scope,
        design = design,
        profile = profile,
        ledger = ledger,
        diagnostics = diagnostics,
        diagnostics_run = names(diagnostics),
        diagnostics_basis = selection$basis,
        diagnostics_unavailable = unavailable,
        execution = list(
            allowed = FALSE,
            mutation = FALSE,
            actions_executed = FALSE
        ),
        privacy = list(
            complete_matrix_included = FALSE,
            assay_values_included = FALSE,
            metadata_values_included = FALSE,
            raw_identifiers_included = FALSE
        )
    )
}

#' Investigate an advanced single-cell analysis question without executing actions
#'
#' `AIInvestigate()` is the read-only, question-driven investigation of a
#' dataset-specific scientific question; it is not a planner, it does not run
#' or propose an executable plan, and it records nothing in the ledger. It
#' combines a bounded dataset profile, the analysis ledger, and the deterministic
#' `check_*_readiness()` diagnostics that the question calls for, and it never
#' changes the `SingleCellExperiment`. Use [AskAI()] for a plain question about
#' the ledger, [AIReviewQC()] for a QC review, [AIRecommendNextStep()] for
#' proposed actions, and [AIExplainAnalysis()] to explain a recorded analysis;
#' the decision table is in [the entry-point overview][sclet-ai-entry-points].
#'
#' @details
#' ## Which diagnostics ground the answer
#'
#' The deterministic leg is chosen from the question, with no model call. Each
#' exported `check_<name>_readiness()` has a keyword pattern, matched
#' case-insensitively against `question`; every check whose pattern matches is
#' run, and its result is handed to the model under `diagnostics$<name>_readiness`
#' (the full list is `context$diagnostics_run`). The map, one line per check:
#'
#' | check | matched by (English; Chinese equivalents are included) |
#' |---|---|
#' | `integration` | batch, integrat-, harmony, fastMNN, ComBat, scVI, BBKNN, condition, sample, subject, patient, donor, design |
#' | `annotation` | annotat-, cell type, label, reference, SingleR, celldex |
#' | `de` | differential expression, DE, DEG, marker, contrast, up/down-regulat- |
#' | `enrichment` | enrich-, pathway, gene set, GSEA, KEGG, GO |
#' | `trajectory` | trajector-, pseudotime, lineage, differentiation, branch, Slingshot, Monocle, root |
#' | `velocity` | velocit-, spliced, scVelo, RegVelo |
#' | `fate` | fate, CellRank, terminal state, absorption |
#' | `fate_drivers` | driver gene, fate driver, lineage driver |
#' | `spatial` | spatial, Visium, Xenium, MERFISH, Slide-seq, spot, niche, colocalization, deconvolution |
#' | `multimodal` | multimodal, modality, ADT, CITE-seq, ATAC, chromatin, multiome, WNN, surface protein |
#' | `milo` | Milo, abundance, neighbourhood, composition, proportion |
#' | `communication` | communication, cell-cell, ligand, receptor, CellChat, CellPhoneDB, NicheNet |
#' | `cnv` | CNV, copy number, inferCNV, malignant, tumour, cancer, aneuploid |
#' | `rare_cell` | rare, doublet, multiplet, small/minor population |
#'
#' A user-supplied `design` always adds the `integration` check, so the design
#' you state is checked whatever the question says. When no keyword matches,
#' a default battery of the cheap, object-agnostic checks runs instead of
#' nothing: `integration`, `annotation` and `de`, plus `trajectory` and
#' `rare_cell` for `scope = "advanced"`. `check_cnv_readiness()` and
#' `check_communication_readiness()` are never defaults (they probe optional
#' packages and take seconds). There is no readiness check for ambient RNA or
#' doublet decontamination, so such words route nowhere and a question about them
#' gets the default battery.
#'
#' The checks that ran are reported in `result$metadata$diagnostics_run`
#' (e.g. `"trajectory_readiness"`), why they were chosen in
#' `result$metadata$diagnostics_basis` (`"keyword"`, `"design"` or
#' `"default"`), and any that could not be evaluated in
#' `result$metadata$diagnostics_unavailable`. A reader can therefore see what
#' the answer was grounded on, and that a domain absent from `diagnostics_run`
#' was not examined.
#'
#' Questions that name design semantics (the `integration` words above) and
#' arrive without a `design` raise the `clarification_required` warning when the
#' object's design is unresolved.
#'
#' @param object A `SingleCellExperiment` object.
#' @param question A single non-empty scientific question.
#' @param design Optional named list describing sample, batch, condition or
#'   subject semantics supplied by the user. It is passed to the checks that
#'   take a design (`integration`, `annotation`).
#' @param scope Investigation scope. It selects the default battery when the
#'   question matches no keyword (`"advanced"` adds the trajectory and rare-cell
#'   checks); `"diagnosis"` and `"report"` use the core battery.
#' @param model Optional aisdk model; omitted uses the configured default.
#' @param structured_output Logical; request structured provider output.
#' @param fallback_on_structure_error Logical; retain a normalized answer if
#'   structured output is unavailable.
#' @param ... Additional adapter arguments.
#' @return A read-only `sclet_ai_result`. Its `metadata` carries `interface`,
#'   `scope`, `read_only`, `actions_executed`, `clarification_required`,
#'   `diagnostics_run`, `diagnostics_basis` and `diagnostics_unavailable`.
#' @family AI entry points
#' @seealso [the entry-point overview][sclet-ai-entry-points]
#' @examples
#' sce <- scuttle::mockSCE(ncells = 20, ngenes = 50)
#' \dontrun{
#' # needs a provider API key
#' AIInvestigate(sce, "Which analyses are missing for this dataset?")
#' }
#' @export
AIInvestigate <- function(
    object,
    question,
    design = NULL,
    scope = c("diagnosis", "advanced", "report"),
    model = NULL,
    structured_output = TRUE,
    fallback_on_structure_error = TRUE,
    ...
) {
    if (!inherits(object, "SingleCellExperiment")) {
        stop("object must be a SingleCellExperiment", call. = FALSE)
    }
    if (!is.character(question) || length(question) != 1L || is.na(question) || !nzchar(trimws(question))) {
        stop("question must be one non-empty character string", call. = FALSE)
    }
    scope <- match.arg(scope)
    design_state <- sclet_ai_investigate_design(object, design, question = question)
    context <- sclet_ai_investigate_context(
        object,
        question = question,
        design = design_state$design,
        scope = scope,
        design_status = design_state$status
    )
    system_prompt <- paste(
        "You are investigating an advanced single-cell analysis question.",
        "Use only deterministic facts in the supplied profile, ledger, and diagnostics.",
        "`context$diagnostics_run` names the readiness checks that were run for this",
        "question; make no claim about a domain that is not listed there.",
        "Do not execute actions, invent metadata semantics, or claim causal effects.",
        "Return findings with evidence references, missing evidence, alternative explanations,",
        "and candidate routes. If design semantics are missing, return clarification_required.",
        sep = " "
    )
    result <- sclet_ai_call(
        task = question,
        context = context,
        tools = list(),
        model = model,
        system_prompt = system_prompt,
        structured_output = structured_output,
        fallback_on_structure_error = fallback_on_structure_error,
        ...
    )
    result$metadata <- utils::modifyList(
        result$metadata %||% list(),
        list(
            interface = "AIInvestigate",
            scope = scope,
            read_only = TRUE,
            actions_executed = FALSE,
            clarification_required = isTRUE(design_state$clarification_required),
            diagnostics_run = context$diagnostics_run,
            diagnostics_basis = context$diagnostics_basis,
            diagnostics_unavailable = context$diagnostics_unavailable
        )
    )
    if (isTRUE(design_state$clarification_required)) {
        result$warnings <- c(
            result$warnings,
            list(list(
                code = "clarification_required",
                questions = design_state$questions,
                blocked_actions = design_state$blocked_actions
            ))
        )
    }
    validate_sclet_ai_result(result)
    result <- sclet_ai_annotate_result_ceiling(object, result)
    result
}
