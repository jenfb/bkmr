.onAttach <- function(libname, pkgname) {
  packageStartupMessage("For guided examples, go to 'https://jenfb.github.io/bkmr/overview.html'")
  
  if (Sys.Date() < as.Date("2028-01-15")) {
    packageStartupMessage("")
    packageStartupMessage(
      "Important update: The BKMR variable-selection code has been corrected in versions after 0.2.2 to address a bug that could lead to underestimating the posterior probability of the null model, in which no exposures are selected. This correction is expected to have the greatest impact on null or weak-signal datasets. In datasets with strong evidence that at least one exposure should be included, the correction may have little effect on the substantive conclusions. See the GitHub issue for additional details (https://github.com/jenfb/bkmr/issues/43)."
    )
  }
}

release_questions <- function() {
  c(
    "Have you updated the vignette and posted to GitHub?"
  )
}