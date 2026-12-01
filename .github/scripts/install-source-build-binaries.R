repos = c(
  rayrender = "https://tylermorganwall.r-universe.dev",
  CRAN = "https://cran.r-universe.dev"
)
binary_type = .Platform$pkgType
stopifnot(identical(binary_type, "linux.binary.resolute-x86_64"))
options(install.packages.check.source = "no")
fields = c("Depends", "Imports", "LinkingTo")

# Don't let Remotes or an R-universe source fallback enter this job.
index = available.packages(
  repos = repos, type = binary_type, fields = "Built",
  filters = c("R_version", "OS_type", "subarch")
)
minor = paste(R.version$major, strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1],
              sep = "[.]")
built = grepl(paste0("^R ", minor, "[.][0-9]+; .*; unix$"), index[, "Built"])
index = index[built & !is.na(index[, "Built"]), , drop = FALSE]
index = index[!duplicated(index[, "Package"]), , drop = FALSE]

desc = read.dcf("DESCRIPTION", fields = fields)[1, ]
roots = strsplit(paste(na.omit(desc), collapse = ","), ",", fixed = TRUE)[[1]]
roots = sub("[[:space:]]+.*$", "", trimws(roots))
base_packages = rownames(installed.packages(priority = c("base", "recommended")))
roots = setdiff(c(roots, "knitr", "rmarkdown"), c("R", base_packages))

closure = tools::package_dependencies(roots, db = index, which = fields,
                                      recursive = TRUE)
packages = setdiff(unique(c(roots, unlist(closure))), c("R", base_packages))
missing = setdiff(packages, rownames(index))
if (length(missing)) {
  stop("No matching R-universe Linux binaries for: ", paste(missing, collapse = ", "))
}
stopifnot(!any(c("rayrender", "rayshader", "libopenusd", "ptexr", "openvdbr") %in% packages))

install.packages(packages, repos = repos, type = binary_type, available = index,
                 dependencies = FALSE)
installed = installed.packages(lib.loc = .libPaths()[1])
stopifnot(all(packages %in% rownames(installed)))
stopifnot(all(installed[packages, "Version"] == index[packages, "Version"]))
message("Installed ", length(packages), " Linux binary dependencies.")
