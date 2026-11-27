## Fixtures for the Python-environment tests (test-env-*.R).
##
## Nothing here builds or imports a real environment. A one-entry fake registry
## replaces `sclet_env_registry()` (the single table every environment lookup
## derives from), and `fake_env_python()` writes a shell script that stands in
## for a venv interpreter.

fake_env_registry <- function(envname = "sclet_fake_env",
                              modules = c("fakemod_a", "fakemod_b")) {
    env <- basilisk::BasiliskEnvironment(
        envname = envname,
        pkgname = "sclet",
        packages = "python=3.10"
    )
    entry <- stats::setNames(list(list(env = env, modules = modules)), envname)
    function() entry
}

## A stand-in interpreter at `<path>/bin/python3`. It receives
## `<script> <module>...` exactly as `sclet_env_import_check()` calls a real one,
## ignores the script, and prints one SCLET_OK / SCLET_FAIL line per module.
## Modules named in `fail` fail with the message "ImportError: <name> is broken".
## It also records what the loader environment looked like to `<path>/seen.txt`.
fake_env_python <- function(path, fail = character()) {
    dir.create(file.path(path, "bin"), recursive = TRUE, showWarnings = FALSE)
    py <- file.path(path, "bin", "python3")
    writeLines(c(
        "#!/bin/sh",
        "shift",
        sprintf("printf '%%s|%%s|%%s' \"$LD_LIBRARY_PATH\" \"$PYTHONHOME\" \"$PYTHONPATH\" > %s",
            shQuote(file.path(path, "seen.txt"))),
        "for m in \"$@\"; do",
        sprintf("  case \" %s \" in", paste(fail, collapse = " ")),
        "    *\" $m \"*) printf 'SCLET_FAIL\\t%s\\tImportError: %s is broken\\n' \"$m\" \"$m\" ;;",
        "    *) printf 'SCLET_OK\\t%s\\n' \"$m\" ;;",
        "  esac",
        "done"
    ), py)
    Sys.chmod(py, "755")
    invisible(py)
}
