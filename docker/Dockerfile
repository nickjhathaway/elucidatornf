# syntax=docker/dockerfile:1
# The elucidator image (elucidator, SeekDeep, PathWeaver, conda tools, R, quarto) plus the R packages used by
# bin/running_music_decomp_pf.R and bin/running_instaprism_deconvolution_pf.R
ARG ELUCIDATOR_VERSION=develop
FROM ghcr.io/nickjhathaway/elucidator:${ELUCIDATOR_VERSION}

ARG CPU_COUNT=15

# the base image defaults to a non-root user
USER root

# Ensure C++14 minimum for R package compilation (needed for newer RcppArmadillo with presto for some reason)
RUN mkdir -p /root/.R && printf 'CXX11STD = -std=gnu++14\nCXX14STD = -std=gnu++14\n' > /root/.R/Makevars

COPY install_packages.R /opt/install_packages.R
# CRAN + Bioconductor packages; BiocManager::repositories() follows the base image's Bioconductor version.
# presto is optional for Seurat but makes FindAllMarkers much faster
RUN Rscript -e " \
      source('/opt/install_packages.R'); \
      install_cran(c( \
        'optparse', 'validate', 'readr', 'dplyr', 'tidyr', 'tibble', 'Matrix', \
        'Seurat', 'presto', 'Biobase', 'SingleCellExperiment', \
        'TOAST', 'MCMCpack', 'nnls', 'caret', 'NMF', 'pheatmap', 'abind', 'pbapply' \
      ), ncpus = ${CPU_COUNT}, \
      repos = c(BiocManager::repositories(), satijalab = 'https://satijalab.r-universe.dev'))" && \
    rm -rf /tmp/downloaded_packages /tmp/Rtmp*

# GITHUB_PAT (optional build secret) lifts install_github's 60/hr unauthenticated API limit; never stored in the image
RUN --mount=type=secret,id=GITHUB_PAT,env=GITHUB_PAT \
    Rscript -e " \
      source('/opt/install_packages.R'); \
      options(repos = BiocManager::repositories()); \
      install_github(c('xuranw/MuSiC', 'humengying0907/InstaPrism'))" && \
    rm -rf /tmp/downloaded_packages /tmp/Rtmp* /root/.local/share/R

# fail the build if anything the scripts load is missing or broken
RUN Rscript -e "for (p in c('optparse', 'validate', 'readr', 'dplyr', 'tidyr', 'tibble', 'Matrix', 'Seurat', 'presto', \
      'Biobase', 'SingleCellExperiment', 'MuSiC', 'InstaPrism')) library(p, character.only = TRUE)"

# back to the base image's default user
USER ubuntu
