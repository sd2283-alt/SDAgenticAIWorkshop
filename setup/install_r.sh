#!/usr/bin/env bash
# Install R 4.6 (Posit build) plus the R packages for the Greenwald 2024 project.
# Run once per Codespace:  bash setup/install_r.sh
# Why Posit: CRAN's Debian repo signing key expired Nov 15, 2026, so apt rejects it.
set -euo pipefail

R_VER=4.6.0
# Use sudo only when not already root (some containers have no sudo).
SUDO=""; [[ $(id -u) -ne 0 ]] && SUDO="sudo"
if ! command -v R >/dev/null 2>&1; then
  echo ">> Installing system libraries"
  $SUDO apt-get update -y
  $SUDO apt-get install -y gdebi-core libcurl4-openssl-dev libssl-dev libxml2-dev \
    libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev \
    libtiff5-dev libjpeg-dev libhdf5-dev libglpk-dev libmagick++-dev

  echo ">> Installing R ${R_VER} from Posit"
  curl -fsSL -o /tmp/r.deb "https://cdn.posit.co/r/debian-12/pkgs/r-${R_VER}_1_amd64.deb"
  $SUDO gdebi -n /tmp/r.deb
  $SUDO ln -sf /opt/R/${R_VER}/bin/R /usr/local/bin/R
  $SUDO ln -sf /opt/R/${R_VER}/bin/Rscript /usr/local/bin/Rscript
  rm /tmp/r.deb
fi
R --version | head -1

echo ">> Installing R packages (binaries from Posit Package Manager; ~10-20 min)"
Rscript - <<'EOF'
options(repos = c(CRAN = "https://packagemanager.posit.co/cran/__linux__/bookworm/latest"),
        Ncpus = parallel::detectCores())
pkgs <- c("Seurat", "hdf5r", "Matrix", "data.table", "tidyverse", "patchwork",
          "jsonlite", "png", "pheatmap", "RColorBrewer", "BiocManager",
          "IRkernel", "rmarkdown", "knitr")
need <- setdiff(pkgs, rownames(installed.packages()))
if (length(need)) install.packages(need)
IRkernel::installspec(user = TRUE)   # lets Jupyter notebooks run R
writeLines(capture.output(sessionInfo()), "setup/sessionInfo_install.txt")
cat("Done. Packages:", paste(pkgs, collapse = ", "), "\n")
EOF
