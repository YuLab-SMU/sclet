# A skill fires only if the agent knows it is in play. The project instruction
# file is what puts it in play; these tests pin that it is written, idempotent,
# and does not touch the rest of a file the user already has.

testthat::skip_if_not_installed("sclet.ai")
test_that("both instruction files get the block, and only one block", {
    dir <- withr::local_tempdir()
    written <- suppressMessages(sclet.ai::WriteAIAgentInstructions(dir))
    expect_setequal(basename(written), c("AGENTS.md", "CLAUDE.md"))
    for (f in written) {
        lines <- readLines(f)
        expect_length(grep("^<!-- sclet:begin", lines), 1L)
        expect_length(grep("^<!-- sclet:end -->", lines), 1L)
        expect_true(any(grepl("sclet-driver/SKILL.md", lines, fixed = TRUE)))
        expect_true(any(grepl("Do NOT write an ad-hoc Seurat", lines, fixed = TRUE)))
        expect_true(any(grepl("Start here: ", lines, fixed = TRUE)))
        expect_true(any(grepl("`next_steps`", lines, fixed = TRUE)))
        expect_true(any(grepl("list_objects", lines, fixed = TRUE)))
        expect_true(any(grepl("read_skill", lines, fixed = TRUE)))
    }
    suppressMessages(sclet.ai::WriteAIAgentInstructions(dir))
    expect_length(grep("^<!-- sclet:begin", readLines(file.path(dir, "AGENTS.md"))), 1L)
})

test_that("a user's own AGENTS.md keeps its content", {
    dir <- withr::local_tempdir()
    path <- file.path(dir, "AGENTS.md")
    writeLines(c("# my project", "", "Deploy with make.", ""), path)
    suppressMessages(sclet.ai::WriteAIAgentInstructions(dir))
    lines <- readLines(path)
    expect_identical(lines[[1L]], "# my project")
    expect_true("Deploy with make." %in% lines)
    expect_true(any(grepl("sclet:begin", lines)))
})

test_that("the skills directory can be pointed elsewhere", {
    dir <- withr::local_tempdir()
    suppressMessages(sclet.ai::WriteAIAgentInstructions(dir, files = "AGENTS.md",
        skills_dir = "tools/skills"))
    expect_true(any(grepl("tools/skills/sclet-driver/SKILL.md",
        readLines(file.path(dir, "AGENTS.md")), fixed = TRUE)))
})

test_that("a missing directory is refused", {
    expect_error(sclet.ai::WriteAIAgentInstructions(file.path(tempdir(), "does-not-exist")),
        "No such directory", class = "sclet_ai_instructions_unwritable")
})
