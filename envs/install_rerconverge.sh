#!/bin/bash
# Installs RERconverge from GitHub into the 'rer' environment (0.3.0 was used); the Makevars line sets C++14 for newer RcppArmadillo.
# Usage: conda activate rer && bash envs/install_rerconverge.sh
set -eu
mkdir -p ~/.R
grep -q "CXX11STD = -std=gnu++14" ~/.R/Makevars 2>/dev/null || echo 'CXX11STD = -std=gnu++14' >> ~/.R/Makevars
Rscript -e 'devtools::install_github("nclark-lab/RERconverge", upgrade = "never")'
Rscript -e 'library(RERconverge); cat("RERconverge", as.character(packageVersion("RERconverge")), "is installed\n")'
