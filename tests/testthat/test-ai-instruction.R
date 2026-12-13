test_that("ai_instruction points to a real shipped document", {
    out <- capture.output(path <- ai_instruction())
    expect_true(any(grepl("Read .*AGENT-ONBOARDING.md", out)))
    expect_true(file.exists(path))
    txt <- readLines(path, warn = FALSE)
    expect_true(any(grepl("WriteAISkills", txt, fixed = TRUE)))
    expect_true(any(grepl("ServeMCP", txt, fixed = TRUE)))
    expect_true(any(grepl("next_steps", txt, fixed = TRUE)))
})
