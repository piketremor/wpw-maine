## Install all packages needed for WPW analysis v2
## Run once on OSC before submitting the SLURM job:
##   module load R/4.4.1-gnu12.3
##   Rscript analysis/install_packages.R

pkgs_cran <- c(
  "tidyverse", "plyr", "MASS", "nlme", "VSURF", "randomForest",
  "pROC", "caret", "sf", "terra", "performance", "argparse",
  "remotes", "tigris", "scales"
)

install.packages(pkgs_cran,
                 repos    = "https://cloud.r-project.org",
                 lib      = Sys.getenv("R_LIBS_USER"),
                 dependencies = TRUE)

## MEForLab (Premer 2026) — water surplus function
remotes::install_github("piketremor/MEForLab")

cat("All packages installed.\n")
cat("MEForLab version: ", as.character(packageVersion("MEForLab")), "\n")
