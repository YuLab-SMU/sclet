## R2.5 (audit AI-N5): the deny list matches NAME SUBSTRINGS, so `n_donors` (a
## count) was refused with the same anonymous message as `donor_id` (an
## identifier), and `noted_fraction` was refused for containing "note". The
## classification is now: counts first, then deny rules with `note` as a word;
## and a refusal names the field path and the rule.
##
## What must NOT change is pinned alongside: barcodes, patient ids and free text
## never reach the payload, whatever the field is called.

test_that("counts are classified before the deny rules", {
    is_count <- sclet:::sclet_ai_name_is_count
    for (nm in c("n_donors", "n_patients", "n_barcodes", "subject_count",
        "donor_count", "num_subjects", "n_cells", "n_levels", "N_Donors")) {
        expect_true(is_count(nm), info = nm)
        expect_null(sclet:::sclet_ai_privacy_deny_rule(nm), info = nm)
        expect_null(sclet:::sclet_ai_privacy_deny_rule(nm, evidence = TRUE), info = nm)
    }
    # bare identifiers, and `donor_n` (not a count form), stay denied
    for (nm in c("donor", "donor_id", "patient", "patient_id", "subject_id",
        "donor_n", "barcode", "cell_id", "sample_id")) {
        expect_false(is_count(nm), info = nm)
        expect_false(is.null(sclet:::sclet_ai_privacy_deny_rule(nm)), info = nm)
    }
})

test_that("`note` is matched as a word", {
    rule <- sclet:::sclet_ai_privacy_deny_rule
    for (nm in c("note", "notes", "note_text", "release_note", "clinical_note",
        "noteText", "releaseNote", "Notes", "NOTE")) {
        expect_identical(rule(nm)$rule,
            if (grepl("clinical", nm)) "clinical" else "free_text_note_or_comment",
            info = nm)
    }
    for (nm in c("noted_fraction", "denoted", "annotation", "keynote_score")) {
        expect_null(rule(nm), info = nm)
        expect_null(rule(nm, evidence = TRUE), info = nm)
    }
})

test_that("the matched rule and token are reported", {
    hit <- sclet:::sclet_ai_privacy_deny_rule("my_donor_id")
    expect_identical(hit$rule, "raw_identifier")
    expect_identical(hit$token, "donor")
    expect_identical(sclet:::sclet_ai_privacy_deny_rule("api_key")$rule, "credential_or_secret")
    expect_identical(sclet:::sclet_ai_privacy_deny_rule("local_path")$rule, "local_path_or_file")
    # payload path rule is word-bounded, the evidence rule is a substring rule
    expect_null(sclet:::sclet_ai_privacy_deny_rule("pathway_genes_up"))
    expect_identical(sclet:::sclet_ai_privacy_deny_rule("pathway_up", evidence = TRUE)$rule,
        "local_path_or_file")
})

test_that("the outbound payload allows counts and noted_fraction, with the VALUES intact", {
    context <- list(dataset = list(
        n_donors = 3L, subject_count = 4L, num_batches = 2L, noted_fraction = 0.25))
    for (privacy in c("standard", "strict")) {
        result <- sclet:::sclet_ai_sanitize_context(NULL, context, privacy)
        expect_identical(result$payload$dataset$n_donors, 3L, info = privacy)
        expect_identical(result$payload$dataset$subject_count, 4L, info = privacy)
        expect_identical(result$payload$dataset$num_batches, 2L, info = privacy)
        expect_identical(result$payload$dataset$noted_fraction, 0.25, info = privacy)
        expect_length(result$policy$redacted_fields, 0L)
    }
})

test_that("barcodes, patient ids and free text never reach the payload", {
    context <- list(dataset = list(
        n_cells = 20L,
        donor = "SENTINEL_DONOR_7",
        donor_id = "SENTINEL_DONOR_8",
        patient = "SENTINEL_PATIENT_1",
        patient_name = "SENTINEL_PATIENT_2",
        subject_id = "SENTINEL_SUBJECT",
        barcode = "SENTINEL_BARCODE_AAACCTG-1",
        cell_id = "SENTINEL_CELLID",
        note = "SENTINEL_NOTE_TEXT",
        notes = "SENTINEL_NOTES_TEXT",
        note_text = "SENTINEL_FREE_TEXT",
        noteText = "SENTINEL_CAMEL_NOTE",
        releaseNote = "SENTINEL_CAMEL_RELEASE",
        comment = "SENTINEL_COMMENT",
        # a count NAME does not let a string through
        n_donors_text = "SENTINEL_COUNT_STRING",
        subject_count = "SENTINEL_COUNT_STRING_2",
        n_barcodes = list(first = "SENTINEL_COUNT_LIST")
    ))
    for (privacy in c("standard", "strict")) {
        result <- sclet:::sclet_ai_sanitize_context(NULL, context, privacy)
        serialized <- paste(utils::capture.output(dput(result$payload)), collapse = " ")
        expect_false(grepl("SENTINEL", serialized, fixed = TRUE), info = privacy)
        expect_identical(result$payload$dataset$n_cells, 20L, info = privacy)
        # ...and not through the policy's own bookkeeping either
        policy_text <- paste(unlist(result$policy), collapse = " ")
        expect_false(grepl("SENTINEL", policy_text, fixed = TRUE), info = privacy)
    }
})

test_that("a redaction names the field path and the rule that matched", {
    result <- sclet:::sclet_ai_sanitize_context(
        NULL,
        list(dataset = list(n_cells = 20L, donor_id = "SENTINEL_X", note = "SENTINEL_Y")),
        "standard")
    w <- result$policy$warnings
    donor <- w[grepl("dataset.donor_id", w, fixed = TRUE)]
    expect_length(donor, 1L)
    expect_match(donor, "raw_identifier", fixed = TRUE)
    expect_match(donor, "matched 'donor'", fixed = TRUE)
    note <- w[grepl("dataset.note", w, fixed = TRUE)]
    expect_match(note, "free_text_note_or_comment", fixed = TRUE)
    expect_match(note, "guidance", fixed = TRUE)
    expect_false(any(grepl("SENTINEL", w, fixed = TRUE)))
})

test_that("evidence values: counts pass, identifiers are refused with a named reason", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    node <- function(values, id = "ev:names") {
        list(id = id, kind = "deterministic_summary", values = values)
    }
    # probe4: n_donors used to be refused
    out <- RecordAIEvidence(sce, node(list(n_donors = 3, subject_count = 4L,
        noted_fraction = 0.5, n_pathways = 12L)))
    v <- sclet:::sclet_ai_evidence_get_all(out)[["ev:names"]]$values
    expect_identical(v$n_donors, 3)
    expect_identical(v$subject_count, 4L)
    expect_identical(v$noted_fraction, 0.5)
    expect_identical(v$n_pathways, 12L)

    err <- tryCatch(RecordAIEvidence(sce, node(list(donor_id = 3))), error = function(e) e)
    msg <- conditionMessage(err)
    expect_match(msg, "unbounded or private values", fixed = TRUE)
    expect_match(msg, "values.donor_id", fixed = TRUE)
    expect_match(msg, "raw_identifier", fixed = TRUE)
    expect_match(msg, "'donor'", fixed = TRUE)

    err <- tryCatch(RecordAIEvidence(sce, node(list(stats = list(note = 1)))),
        error = function(e) e)
    expect_match(conditionMessage(err), "values.stats.note", fixed = TRUE)
    expect_match(conditionMessage(err), "free_text_note_or_comment", fixed = TRUE)
})

test_that("evidence still refuses barcodes, patient ids and free text, without echoing them", {
    sce <- scuttle::mockSCE(ncells = 20, ngenes = 30)
    node <- function(values) list(id = "ev:leak", kind = "deterministic_summary", values = values)
    for (values in list(
        list(top_cell = "SENTINEL_BARCODE_AAACCTG-1"),
        list(label = "SENTINEL_PATIENT_17"),
        list(summary_text = "SENTINEL free text about the patient"),
        list(n_donors = "SENTINEL_COUNT_STRING"),
        list(donor = "SENTINEL_D", n = 1),
        list(patient_id = 7),
        list(barcode = 1),
        list(note = 1)
    )) {
        err <- tryCatch(RecordAIEvidence(sce, node(values)), error = function(e) e)
        expect_s3_class(err, "error")
        expect_match(conditionMessage(err), "unbounded or private values", fixed = TRUE)
        expect_false(grepl("SENTINEL", conditionMessage(err), fixed = TRUE),
            info = paste(names(values), collapse = ","))
    }
    expect_length(sclet:::sclet_ai_evidence_get_all(sce), 0L)
    # coded labels remain the only accepted strings
    ok <- RecordAIEvidence(sce, node(list(top_group = "group_3")))
    expect_identical(sclet:::sclet_ai_evidence_get_all(ok)[["ev:leak"]]$values$top_group, "group_3")
})
