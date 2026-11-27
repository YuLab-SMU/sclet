# There is deliberately no `.onLoad()`. An earlier version rebound basilisk's own
# `obtainEnvironmentPath()` here so sclet's environments resolved to a
# version-free path; that also removed basilisk's build-on-first-use and needed
# `unlockBinding()` on a foreign namespace. The path is now passed to basilisk
# as a plain directory by `sclet_basilisk_run()` (see R/basilisk.R), so nothing
# in another package is modified.

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(yulab.utils::yulab_msg(pkgname))
  packageStartupMessage(
    "AI-assisted analysis: scletAI(object, \"cluster the cells\") ",
    "(needs the optional 'aisdk' package and a provider key); ",
    "?scletAI, ?RunAIAnalysis, ?AskAI"
  )
}
