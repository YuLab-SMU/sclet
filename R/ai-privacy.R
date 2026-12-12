sclet_ai_payload_policy <- function(
    object,
    context,
    privacy = c("strict", "standard", "local")
) {
    privacy <- match.arg(privacy)
    scan <- sclet_ai_payload_scan(
        object = object,
        context = context,
        privacy = privacy,
        user_consent = FALSE
    )
    sclet_ai_payload_policy_from_scan(scan)
}

sclet_ai_sanitize_context <- function(
    object,
    context,
    privacy = c("strict", "standard", "local"),
    user_consent = FALSE
) {
    privacy <- match.arg(privacy)
    if (length(user_consent) != 1L || is.na(user_consent)) {
        stop("user_consent must be a single non-missing logical value")
    }
    scan <- sclet_ai_payload_scan(
        object = object,
        context = context,
        privacy = privacy,
        user_consent = isTRUE(user_consent)
    )
    list(
        payload = scan$payload,
        policy = sclet_ai_payload_policy_from_scan(scan)
    )
}

sclet_ai_payload_policy_from_scan <- function(scan) {
    payload <- sclet_ai_payload_canonical(scan$payload)
    serialized <- paste(utils::capture.output(dput(payload)), collapse = "")
    estimated_tokens <- max(
        1L,
        as.integer(ceiling(nchar(serialized, type = "bytes") / 4))
    )
    fingerprint <- sclet_ai_fingerprint(payload)
    list(
        allowed_fields = sort(unique(scan$allowed_fields)),
        redacted_fields = sort(unique(scan$redacted_fields)),
        aggregation_threshold = 10L,
        estimated_tokens = estimated_tokens,
        requires_user_consent = isTRUE(scan$requires_user_consent),
        warnings = unique(scan$warnings),
        payload_fingerprint = sub(
            "^sclet-ai-",
            "sclet-ai-payload-",
            fingerprint
        )
    )
}

sclet_ai_payload_scan <- function(
    object,
    context,
    privacy,
    user_consent = FALSE
) {
    state <- new.env(parent = emptyenv())
    state$allowed_fields <- character()
    state$redacted_fields <- character()
    state$warnings <- character()
    state$requires_user_consent <- FALSE

    # The value-level net: with the object in hand the scanner can judge a
    # string by what it IS, not only by the name of the field it sits in.
    # Without an object (NULL) behaviour is exactly the name/shape scan.
    result_labels <- character()
    if (inherits(object, "SingleCellExperiment")) {
        result_labels <- tryCatch(
            sclet_ai_result_labels(object),
            error = function(e) {
                state$warnings <- c(state$warnings, paste0(
                    "Result-label screening was unavailable (",
                    conditionMessage(e), "); only field names and value ",
                    "shapes were checked"
                ))
                character()
            }
        )
    }

    add_allowed <- function(path) {
        if (nzchar(path)) {
            state$allowed_fields <- c(state$allowed_fields, path)
        }
    }
    add_redacted <- function(path, reason, consent = FALSE) {
        if (nzchar(path)) {
            state$redacted_fields <- c(state$redacted_fields, path)
        }
        if (isTRUE(consent)) {
            state$requires_user_consent <- TRUE
        }
        warning <- paste0("Redacted ", if (nzchar(path)) path else "context", ": ", reason)
        state$warnings <- c(state$warnings, warning)
    }
    unknown_field <- function(path) {
        if (identical(privacy, "strict")) {
            condition <- structure(
                list(message = paste0("Unknown outbound payload field: ", path)),
                class = c("sclet_ai_privacy_error", "error", "condition")
            )
            stop(condition)
        }
        add_redacted(path, "field is not allowlisted", consent = !identical(privacy, "local"))
        NULL
    }

    visit <- function(
        value,
        path = "",
        name = "",
        depth = 0L,
        parent_kind = "container"
    ) {
        if (depth > 8L) {
            add_redacted(path, "maximum nesting depth", consent = TRUE)
            return(NULL)
        }

        kind <- sclet_ai_payload_field_kind(name, path)
        if (identical(kind, "deny")) {
            add_redacted(path, sclet_ai_payload_deny_reason(name, path))
            return(NULL)
        }
        if (identical(kind, "metadata")) {
            add_redacted(path, "unconfirmed metadata values", consent = TRUE)
            return(NULL)
        }
        # A count-named field (n_donors, subject_count) escapes the deny rules
        # because it names a NUMBER. Where the exemption is what saved the name
        # (it WOULD be denied as `n_donors_text`), a string, factor or list
        # under it is not a count and gets no such pass. Schema-like fields such
        # as `input_schema$n_top = "integer"` do not hit a deny rule and are
        # unaffected.
        if (identical(kind, "aggregate") && sclet_ai_name_is_count(name) &&
            !is.null(value) && !(is.numeric(value) || is.logical(value)) &&
            !is.null(sclet_ai_privacy_deny_rule(name, ignore_count = TRUE))) {
            add_redacted(path, "count-named field holds a non-numeric value")
            return(NULL)
        }
        if (identical(kind, "unknown") &&
            depth >= 2L &&
            (identical(parent_kind, "aggregate") || identical(parent_kind, "container")) &&
            (is.numeric(value) || is.logical(value) || is.null(value) || is.list(value) ||
                (is.character(value) && length(value) <= 12L))) {
            kind <- "aggregate"
        }

        if (is.null(value)) {
            if (identical(kind, "unknown") && nzchar(path)) {
                return(unknown_field(path))
            }
            add_allowed(path)
            return(NULL)
        }
        if (is.matrix(value) || inherits(value, "Matrix") ||
            inherits(value, "DelayedMatrix") || isS4(value)) {
            add_redacted(path, "matrix or object values are never outbound")
            return(NULL)
        }
        if (is.environment(value) || is.function(value) || is.language(value)) {
            add_redacted(path, "unsupported value type")
            return(NULL)
        }
        if (is.data.frame(value)) {
            if (identical(kind, "unknown")) {
                return(unknown_field(path))
            }
            columns <- names(value)
            safe_columns <- columns[
                !vapply(
                    columns,
                    function(column) identical(
                        sclet_ai_payload_field_kind(column, path),
                        "deny"
                    ),
                    logical(1L)
                )
            ]
            result <- list(
                n_rows = as.integer(nrow(value)),
                n_columns = as.integer(ncol(value)),
                columns = safe_columns
            )
            add_allowed(path)
            return(result)
        }
        if (is.list(value)) {
            if (identical(kind, "unknown") && !isTRUE(user_consent)) {
                return(unknown_field(path))
            }
            if (is.null(names(value)) || any(!nzchar(names(value)))) {
                if (length(value) == 0L && !identical(kind, "unknown")) {
                    add_allowed(path)
                    return(value)
                }
                if (identical(kind, "unknown")) {
                    return(unknown_field(path))
                }
                # An unnamed list under an already-allowlisted field name is
                # not necessarily unbounded free-form data: when every element
                # is itself a list, this is a bounded array of structurally
                # known records (e.g. analysis_story$timeline, user_decisions,
                # design_confirmations, conflicts), and each element already
                # has its own field names that `visit()` can check. Recurse
                # into each element under the parent's own `name`/`kind`
                # rather than redacting the whole array; a scalar-only
                # unnamed list (truly unbounded free text/numbers) still hits
                # the redaction below.
                if (length(value) && all(vapply(value, is.list, logical(1L)))) {
                    result <- lapply(seq_along(value), function(index) {
                        visit(
                            value[[index]],
                            path,
                            name,
                            depth + 1L,
                            parent_kind = kind
                        )
                    })
                    keep <- !vapply(result, is.null, logical(1L))
                    result <- result[keep]
                    if (!length(result)) {
                        return(NULL)
                    }
                    add_allowed(path)
                    return(unname(result))
                }
                add_redacted(path, "unnamed nested values are not bounded")
                return(NULL)
            }
            result <- lapply(seq_along(value), function(index) {
                child_name <- names(value)[[index]]
                child_path <- sclet_ai_payload_path(path, child_name)
                visit(
                    value[[index]],
                    child_path,
                    child_name,
                    depth + 1L,
                    parent_kind = kind
                )
            })
            names(result) <- names(value)
            keep <- !vapply(result, is.null, logical(1L))
            result <- result[keep]
            if (!length(result)) {
                return(NULL)
            }
            add_allowed(path)
            result
        } else if (is.atomic(value)) {
            if (identical(kind, "unknown") &&
                !(identical(privacy, "local") && isTRUE(user_consent))) {
                return(unknown_field(path))
            }
            result <- sclet_ai_payload_atomic(
                value = value,
                kind = kind,
                name = name,
                path = path,
                add_redacted = add_redacted,
                add_allowed = add_allowed,
                result_labels = result_labels
            )
            result
        } else {
            add_redacted(path, "unsupported value type")
            NULL
        }
    }

    if (!is.list(context)) {
        context <- list(context = context)
    }
    payload <- visit(context, path = "", name = "", depth = 0L)
    if (is.null(payload)) {
        payload <- list()
    }
    list(
        payload = payload,
        allowed_fields = state$allowed_fields,
        redacted_fields = state$redacted_fields,
        warnings = state$warnings,
        requires_user_consent = state$requires_user_consent
    )
}

# The strings that are analysis RESULTS of `object`, for the scanner to refuse
# as leaf values: the levels of the active identity, of every column withheld
# from `contrast_levels` (determined by the identity, or recorded as an analysis
# output), MINUS every level of any other colData column -- design columns,
# confirmed or ordinary. The subtraction is a set difference, so a design level
# that coincides with a label stays visible: a planner that cannot read the
# levels of `condition` has to invent them (AGENTS.md). Empty strings and NA are
# not labels. A result column that is not character/factor/logical (scores,
# pseudotime) carries no labels, while the identity is read whatever its type
# (cluster ids are often integers) and a design column of any type protects the
# levels it has. A column with more than `max_levels` distinct values
# is not a label set and is skipped on both sides.
sclet_ai_result_labels <- function(object, max_levels = 10000L) {
    coldata <- SummarizedExperiment::colData(object)
    ident_column <- tryCatch(ActiveIdent(object), error = function(e) NULL)
    if (is.null(ident_column) || !nzchar(ident_column)) ident_column <- NULL
    withheld <- sclet_ai_build_contrast_levels(object)$withheld
    # A column the user confirmed as a design column is design even when it is
    # the active identity (explicit designation wins, as in contrast_levels).
    confirmed <- sclet_ai_confirmed_design_columns(object)
    result_columns <- setdiff(
        intersect(colnames(coldata), unique(c(ident_column, withheld))),
        confirmed
    )
    levels_of <- function(column, always = FALSE) {
        v <- coldata[[column]]
        if (!always && !(is.character(v) || is.factor(v) || is.logical(v))) {
            return(character())
        }
        u <- unique(as.character(v))
        u <- u[!is.na(u) & nzchar(u)]
        if (length(u) > max_levels) character() else u
    }
    labels <- unlist(lapply(result_columns, levels_of, always = FALSE), use.names = FALSE)
    ident_values <- tryCatch(as.character(Idents(object)), error = function(e) NULL)
    if (length(ident_values) && !isTRUE(ident_column %in% confirmed) &&
        length(unique(ident_values)) <= max_levels) {
        labels <- c(labels, ident_values[!is.na(ident_values) & nzchar(ident_values)])
    }
    design <- unlist(
        lapply(setdiff(colnames(coldata), result_columns), levels_of, always = TRUE),
        use.names = FALSE
    )
    setdiff(unique(labels), design)
}

sclet_ai_payload_atomic <- function(
    value,
    kind,
    name,
    path,
    add_redacted,
    add_allowed,
    result_labels = character()
) {
    if (identical(kind, "group")) {
        if (all(grepl("^group_[0-9]+$", as.character(value)))) {
            result <- unname(as.character(value))
            add_allowed(path)
            return(result)
        }
        counts <- table(as.character(value), useNA = "no")
        if (!length(counts) || any(counts < 10L)) {
            add_redacted(path, "group labels do not meet the aggregation threshold")
            return(NULL)
        }
        labels <- setNames(
            paste0("group_", seq_along(counts)),
            names(counts)
        )
        result <- unname(unname(labels[as.character(value)]))
        add_allowed(path)
        return(result)
    }

    if (sclet_ai_payload_is_count_field(name) &&
        is.numeric(value) && length(value)) {
        keep <- !is.na(value) & value >= 10
        if (!any(keep)) {
            add_redacted(path, "aggregate count is below the privacy threshold")
            return(NULL)
        }
        if (any(!keep)) {
            add_redacted(path, "some aggregate counts are below the privacy threshold")
        }
        result <- unname(value[keep])
        add_allowed(path)
        return(result)
    }

    if (is.character(value)) {
        # Every character kind is screened here, aggregate included: a private
        # path that becomes visible with a record's `inputs` or `summary` must
        # not reach the provider just because the field name is allowlisted.
        if (sclet_ai_payload_contains_secret_or_path(value)) {
            add_redacted(path, "secret or private path detected")
            return(NULL)
        }
        # A string that IS a result label of the object (a cluster name, an
        # annotation, a malignancy call) is an analysis result whatever field
        # it sits in. Exact whole-string match only: no substring, no case
        # folding, no minimum length -- a rule that skipped "short" labels would
        # hide exactly the one-letter cluster names. The label is never echoed;
        # the element becomes a placeholder so the vector keeps its shape.
        if (length(result_labels)) {
            hit <- !is.na(value) & value %in% result_labels
            if (any(hit)) {
                value[hit] <- "[REDACTED_RESULT_LABEL]"
                add_redacted(path, paste0(
                    "string value equals a result label of the object ",
                    "(rule 'result_label'; ", sum(hit), " element(s))"
                ))
            }
        }
        if (identical(kind, "text")) {
            result <- sclet_ai_payload_bound_text(value)
            if (!length(result) || !nzchar(result[[1L]])) {
                add_redacted(path, "empty or unsafe text")
                return(NULL)
            }
            add_allowed(path)
            return(result)
        }
        if (identical(kind, "name") || identical(kind, "aggregate") ||
            identical(kind, "local")) {
            result <- sclet_ai_payload_bound_character(value)
            add_allowed(path)
            return(result)
        }
        add_redacted(path, "raw character values are not outbound")
        return(NULL)
    }

    if (is.factor(value)) {
        add_redacted(path, "factor levels may contain raw identifiers")
        return(NULL)
    }
    if (length(value) > 32L) {
        result <- list(
            kind = "bounded_vector",
            class = class(value),
            length = as.integer(length(value)),
            truncated = TRUE
        )
    } else {
        result <- unname(value)
    }
    add_allowed(path)
    result
}

# A field NAME of the form n_<what>, <what>_count or num_<what> is an aggregate
# count: `n_donors` says how many donors there were, not who they were. These
# are classified BEFORE the deny rules, so a count of a sensitive thing is
# allowed while the thing itself (`donor`, `donor_id`, `patient`) stays denied.
# `donor_n` is deliberately NOT a count form: use `n_donors` or `donor_count`.
# Values under a count-named field must still be numeric or logical (see
# `sclet_ai_payload_scan()`): a count name never lets a string through.
sclet_ai_name_is_count <- function(name) {
    grepl("^n_[a-z0-9_]+$|_count$|^num_[a-z0-9_]+$", tolower(name), perl = TRUE)
}

# The deny rules, in the order they are reported. Each is a label plus a regex
# on the lower-cased name; `note` is matched as a WORD (`note`, `notes`,
# `note_text`, `release_note`, camelCase `noteText`/`releaseNote`), so
# `noted_fraction` and `denoted` are not refused. Explanatory text belongs in a
# field named `guidance`, not `note`. With `evidence = TRUE` the path/file rule
# is a substring match (the evidence gate has always been stricter there) and
# the prompt/instruction rule does not apply.
sclet_ai_privacy_deny_rules <- function(evidence = FALSE) {
    list(
        credential_or_secret = "token|api[_-]?key|secret|password|credential|authorization|private[_-]?key|access[_-]?key",
        prompt_or_instruction = if (!evidence) "prompt|instruction|local[_-]?summary",
        local_path_or_file = if (evidence) "path|file" else
            "(^|[_-])path($|[_-])|(^|[_-])file($|[_-])",
        raw_identifier = "barcode|cell[_-]?(id|name)|gene[_-]?(id|name)|patient|subject|donor|sample[_-]?id",
        clinical = "clinical",
        free_text_note_or_comment = "(^|[_.-])notes?($|[_.-])|comment"
    )
}

# The deny rule that matches a field name, or NULL. Returns list(rule, token):
# the rule label and the substring that matched, so a refusal can say WHY.
# Counts (`sclet_ai_name_is_count()`) are never denied by name, unless
# `ignore_count = TRUE` asks what the name WOULD match without that exemption.
sclet_ai_privacy_deny_rule <- function(name, evidence = FALSE, ignore_count = FALSE) {
    if (is.null(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
        return(NULL)
    }
    field <- tolower(name)
    if (!isTRUE(ignore_count) && sclet_ai_name_is_count(field)) {
        return(NULL)
    }
    rules <- sclet_ai_privacy_deny_rules(evidence)
    for (rule in names(rules)) {
        pattern <- rules[[rule]]
        if (is.null(pattern)) next
        m <- regexpr(pattern, field, perl = TRUE)
        if (m > 0L) {
            token <- gsub("^[_.-]+|[_.-]+$", "", regmatches(field, m))
            return(list(rule = rule, token = token))
        }
    }
    # camelCase note (`noteText`, `releaseNote`) is invisible after tolower().
    if (grepl("^notes?(?=[A-Z])|(?<=[a-z0-9])Notes?(?=$|[A-Z])", name, perl = TRUE)) {
        return(list(rule = "free_text_note_or_comment", token = "note"))
    }
    NULL
}

sclet_ai_payload_field_kind <- function(name, path) {
    field <- tolower(if (nzchar(name)) name else path)
    if (!nzchar(field)) {
        return("container")
    }
    # Structural flags and counts describe the payload itself, not its
    # contents: as metadata they vanished (privacy.metadata_values_included),
    # and as a group label n_clusters = 4 looked like a group too small to
    # report. They must be classified before both checks.
    if (grepl("_included$|_required$|^requires_user_consent$", field, perl = TRUE) ||
        sclet_ai_name_is_count(field) ||
        grepl(
            "^n_(clusters?|levels?|steps?|omitted|columns?|rows?|genes?|features?|cells?|samples?)$",
            field,
            perl = TRUE
        )) {
        return("aggregate")
    }
    # A compound agent-facing key ("clustering::louvain_clusters") is a ledger
    # record key, not a column of group labels; the "clusters" token used to
    # make the whole record invisible.
    if (grepl("::", field, fixed = TRUE)) {
        return("container")
    }
    # A design role name (condition/subject/batch/sample) is the user's own
    # vocabulary for a colData column, not an identifier; only real secrets
    # below it still hit the deny rule, which stays first for every other path.
    if (grepl("(^|\\.)design\\.[^.]+$", path, perl = TRUE)) {
        return("aggregate")
    }
    if (!is.null(sclet_ai_privacy_deny_rule(if (nzchar(name)) name else path))) {
        return("deny")
    }
    if (grepl("coldata|metadata[_-]?values|raw[_-]?metadata", field, perl = TRUE)) {
        return("metadata")
    }
    # active_states values are state record ids (one string per analysis type),
    # never cluster labels, so the group-label machinery does not apply.
    if (grepl("^active_states\\.[^.]+$", path, perl = TRUE)) {
        return("aggregate")
    }
    # State records are bucketed by state type and keyed by record id
    # ("state_records.clustering.louvain_clusters"): a "cluster" token there
    # names the record, not a column of group labels, so its fields fall through
    # to the ordinary per-field classification instead of being unknown.
    if (grepl("^state_records\\.[^.]+(\\.[^.]+)?$", path, perl = TRUE)) {
        return("container")
    }
    if (grepl("group|cluster", field, perl = TRUE) &&
        grepl("label|labels|groups?|clusters?|classes?", field, perl = TRUE) &&
        !grepl("count|size|number|composition", field, perl = TRUE) &&
        !grepl("(input|output)[_-]?schema", path, perl = TRUE)) {
        return("group")
    }
    # NextAI passes the deterministic navigator through intact; its fields are
    # already bounded, aggregate summaries produced by Next() itself.
    if (identical(field, "navigation") ||
        grepl("^navigation\\.", path, perl = TRUE) ||
        identical(field, "interface")) {
        return("aggregate")
    }
    if (grepl("goal|question|objective|user[_-]?request", field, perl = TRUE)) {
        return("text")
    }
    if (grepl(
        "assay|layer|reduction|graph|modality|(^|[_-])features?($|[_-])|hvg|feature[_-]?name|software|version|method|algorithm|parameter|(^|[_-])params?($|[_-])|status|state|schema|available|dimension|(^|[_-])type($|[_-])|^inputs$|^artifacts$|^outputs$|(^|[_-])class($|[_-])|summary|aggregate|count|number|composition|qc|diagnostic|profile|ledger|dataset|design|semantic|candidate|candidates|column|requested|scope|parents|claim[_-]?level|evidence|kind|source|uncertainty|privacy|execution|actions?[_-]?executed|capabilit|structure|cost|threshold|min[_-]?pct|sparse|values?[_-]?included|raw[_-]?values?[_-]?included|n[_-]?(cells?|genes?|samples?|features?|clusters?|groups?|commands?)|last[_-]?command|(^|[_-])(active([_-]?(view|states))?|analyses|health|state[_-]?records|workflows|lineage|blocked[_-]?actions|quality[_-]?checks|warnings|fingerprint|capabilities|analysis[_-]?story|analysis[_-]?type|timeline|n[_-]?steps|unordered[_-]?steps|user[_-]?decisions|conflicts|depends[_-]?on|created[_-]?at|confirmed[_-]?at|installed[_-]?at|built[_-]?at|reason|gap|key|keys|stop[_-]?conditions?|human[_-]?confirmations|confirmed|role|preview|steps?|duration[_-]?sec|description|requires[_-]?confirmation|mutates[_-]?object|idempotent|returns|actions|report[_-]?id|execution[_-]?id|previous[_-]?round|blocked|unexplored|planned|declined|unmentioned|runtime|platform|deps|recorded[_-]?at|R)($|[_-])",
        field,
        perl = TRUE
    )) {
        return("aggregate")
    }
    if (grepl("^names?$|^id$|^label$", field, perl = TRUE)) {
        return("name")
    }
    "unknown"
}

# One sentence naming the rule that denied a field and the substring it matched,
# e.g. `credential or secret field (rule 'credential_or_secret' matched 'token')`.
sclet_ai_payload_deny_reason <- function(name, path) {
    hit <- sclet_ai_privacy_deny_rule(if (nzchar(name)) name else path)
    if (is.null(hit)) {
        return("sensitive field")
    }
    label <- switch(hit$rule,
        credential_or_secret = "credential or secret field",
        prompt_or_instruction = "prompt or instruction text",
        local_path_or_file = "local path or file reference",
        raw_identifier = "raw identifier field",
        clinical = "clinical field",
        free_text_note_or_comment = "free-text note or comment field (put explanatory text in `guidance`)",
        "sensitive field"
    )
    paste0(label, " (rule '", hit$rule, "' matched '", hit$token, "')")
}

sclet_ai_payload_is_count_field <- function(name) {
    name <- tolower(name)
    # n_clusters/n_levels/n_steps are shape facts, not per-cell counts: there
    # is no cell cohort to hide, so the aggregation threshold does not apply and
    # n_clusters = 4 must survive.
    if (grepl("^n_(clusters?|levels?|steps?|omitted)$", name, perl = TRUE)) {
        return(FALSE)
    }
    grepl(
        "group|cluster|celltype|sample[_-]?(composition|counts?)|condition",
        name,
        perl = TRUE
    ) && grepl("count|size|number|n[_-]?|composition", name, perl = TRUE)
}

sclet_ai_payload_path <- function(parent, child) {
    if (!nzchar(parent)) child else paste(parent, child, sep = ".")
}

sclet_ai_payload_contains_secret_or_path <- function(value) {
    any(grepl(
        "(?i)(DEEPSEEK_API_KEY|[A-Z][A-Z0-9_]*(API[_-]?KEY|TOKEN|SECRET))\\s*[:=]\\s*[^[:space:]]+|bearer\\s+[A-Za-z0-9._-]+|(^|[[:space:]])(~[/\\\\]|/home/|/Users/|/tmp/|[A-Za-z]:[/\\\\])",
        as.character(value),
        perl = TRUE
    ))
}

sclet_ai_payload_bound_text <- function(value) {
    # A zero-length value (e.g. `questions = character(0)` from a readiness check
    # that is already ready) used to die here with "subscript out of bounds",
    # which made AIInvestigate(design = ...) crash. The caller treats a zero-length
    # result as "empty or unsafe text" and drops the field.
    if (!length(value)) {
        return(character())
    }
    value <- as.character(value)[[1L]]
    value <- gsub("(?i)(DEEPSEEK_API_KEY|[A-Z][A-Z0-9_]*(API[_-]?KEY|TOKEN|SECRET))\\s*[:=]\\s*[^[:space:]]+", "[REDACTED]", value, perl = TRUE)
    value <- gsub("(^|[[:space:]])(~[/\\\\]|/home/|/Users/|/tmp/|[A-Za-z]:[/\\\\])[^[:space:]]+", "\\1[REDACTED_PATH]", value, perl = TRUE)
    long <- nchar(value) > 500L
    long[is.na(long)] <- FALSE
    out <- substr(value, 1L, 500L)
    if (long) out <- paste0(out, "... [truncated]")
    out
}

sclet_ai_payload_bound_character <- function(value) {
    value <- as.character(value)
    long <- nchar(value) > 120L
    long[is.na(long)] <- FALSE
    out <- substr(value, 1L, 120L)
    if (any(long)) out[long] <- paste0(out[long], "... [truncated]")
    unname(out)
}

sclet_ai_payload_canonical <- function(value) {
    if (is.list(value)) {
        if (!length(value)) {
            return(list())
        }
        if (!is.null(names(value))) {
            value <- value[order(names(value))]
            names(value) <- names(value)[order(names(value))]
        }
        return(lapply(value, sclet_ai_payload_canonical))
    }
    if (is.atomic(value)) {
        return(unname(value))
    }
    value
}
