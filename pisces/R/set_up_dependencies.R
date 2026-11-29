getScriptPath <- function() {
  cmd.args <- commandArgs()
  m <- regexpr("(?<=^--file=).+", cmd.args, pe = TRUE)
  script.dir <- dirname(regmatches(cmd.args, m))
  if (length(script.dir) == 0) 
    stop("can't determine script dir: please call the script with Rscript")
  if (length(script.dir) > 1) 
    stop("can't determine script dir: more than one '--file' argument detected")
  return(script.dir)
}
script.dir <- getScriptPath()
setwd(script.dir)
renv::settings$use.cache(FALSE, persist = TRUE)
renv::consent(provided = TRUE)
renv::install("BiocManager")
options(repos = BiocManager::repositories())
# renv::hydrate() only links packages that already exist in a system library,
# so a clean install (e.g. the Docker image) ends up without tximport/DESeq2.
# Install the packages declared by the R sources from CRAN/Bioconductor instead.
packages <- unique(renv::dependencies()$Package)
message("Installing R packages: ", paste(packages, collapse = ", "))
renv::install(packages)
# Writing the lockfile is optional housekeeping; package installation has
# already succeeded at this point. Some Bioconductor setups fail renv's
# snapshot pre-flight validation (e.g. "required package(s) not installed:
# BiocVersion"), which should not make pisces_dependencies fail.
tryCatch(
  renv::snapshot(prompt = FALSE),
  error = function(e) {
    message("Could not write renv.lock (continuing): ", conditionMessage(e))
  }
)