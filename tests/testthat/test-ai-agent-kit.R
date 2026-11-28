ReadAISkill_path <- function(skill) {
    system.file("skills", skill, "SKILL.md", package = "sclet")
}

# An external agent needs the skills as files, in a layout its tool reads.
# WriteAISkills() is the one command that puts them there.

test_that("all four skills are written where the agent can read them", {
    dir <- file.path(withr::local_tempdir(), "skills")
    written <- suppressMessages(WriteAISkills(dir))
    expect_length(written, length(AISkills()))
    for (skill in AISkills()) {
        path <- file.path(dir, skill, "SKILL.md")
        expect_true(file.exists(path), info = skill)
        # The content is the shipped text, not a stub.
        expect_identical(readLines(path), readLines(ReadAISkill_path(skill)))
    }
})

test_that("an existing file is kept unless overwrite is asked for", {
    dir <- file.path(withr::local_tempdir(), "skills")
    suppressMessages(WriteAISkills(dir))
    target <- file.path(dir, "sclet-driver", "SKILL.md")
    writeLines("my local edit", target)
    expect_message(WriteAISkills(dir), "keeping existing")
    expect_identical(readLines(target), "my local edit")
    suppressMessages(WriteAISkills(dir, overwrite = TRUE))
    expect_false(identical(readLines(target), "my local edit"))
})

test_that("an unknown skill is refused with the names that exist", {
    expect_error(WriteAISkills(file.path(withr::local_tempdir(), "x"), skills = "nope"),
        "Unknown skill\\(s\\): 'nope'", class = "sclet_ai_skills_unwritable")
})

test_that("the neutral default is .sclet/skills under the working directory", {
    old <- setwd(withr::local_tempdir())
    on.exit(setwd(old), add = TRUE)
    suppressMessages(WriteAISkills())
    expect_true(file.exists(file.path(".sclet", "skills", "sclet-driver", "SKILL.md")))
})
