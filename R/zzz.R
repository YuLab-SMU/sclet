# There is deliberately no `.onLoad()`. An earlier version rebound basilisk's own
# `obtainEnvironmentPath()` here so sclet's environments resolved to a
# version-free path; that also removed basilisk's build-on-first-use and needed
# `unlockBinding()` on a foreign namespace. The path is now passed to basilisk
# as a plain directory by `sclet_basilisk_run()` (see R/basilisk.R), so nothing
# in another package is modified.

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(yulab.utils::yulab_msg(pkgname))
  # The AI entry points live in the optional `sclet.ai` package (stage 5). Say so
  # only when it is not installed; a user who has it does not need the advert,
  # and a user who does not should not be pointed at functions they cannot call.
  # `system.file(package = )` asks the library where it is WITHOUT loading it.
  # `requireNamespace()` would load sclet.ai -- and with it the whole planner --
  # in every session, which is exactly what splitting the package out is meant
  # to avoid (measured 2026-12-21: the check itself populated the catalogue hook
  # and made `available_actions` non-empty with the AI layer "absent").
  if (!nzchar(system.file(package = "sclet.ai"))) {
    packageStartupMessage(
      "AI-assisted analysis is available in the optional 'sclet.ai' package: ",
      "install.packages('sclet.ai', repos = NULL, type = 'source') or ",
      "remotes::install_github('YuLab-SMU/sclet.ai')"
    )
  }
}
