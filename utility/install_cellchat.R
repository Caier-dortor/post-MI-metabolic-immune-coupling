# Install CellChat on R 4.5.0
cat("=== Installing CellChat ===\n")
cat("R version:", R.version.string, "\n")

# Step 1: Install remotes
if (!require("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = "https://cran.r-project.org")
}
library(remotes)
cat("remotes OK\n")

# Step 2: Install Bioconductor
if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cran.r-project.org")
}
BiocManager::install(version = "3.22", update = FALSE, ask = FALSE)
cat("BiocManager OK\n")

# Step 3: Install NMF
if (!require("NMF", quietly = TRUE)) {
  install.packages("NMF", repos = "https://cran.r-project.org")
}
cat("NMF OK\n")

# Step 4: Install CellChat
Sys.setenv(R_REMOTES_NO_ERRORS_FROM_WARNINGS = "TRUE")
remotes::install_github("sqjin/CellChat", upgrade = "never")
cat("CellChat installation attempted\n")

# Step 5: Verify
if (require("CellChat", character.only = TRUE)) {
  cat("SUCCESS: CellChat", as.character(packageVersion("CellChat")), "loaded\n")
} else {
  cat("WARNING: CellChat did not load - checking if installed\n")
  print(installed.packages()[grep("CellChat", installed.packages()[, "Package"]), ])
}
