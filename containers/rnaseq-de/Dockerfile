# One image for every R step in the pipeline: tximport, DESeq2, enrichment and
# the R Markdown report.
#
# Four separate BioContainers would mean roughly 7 GB of pulls, and no single
# one of them carries apeglm, pheatmap, rmarkdown and testthat together — the
# stock bioconductor-deseq2 image has none of those four. Building one image
# also pins every R package in a single lockfile rather than inheriting
# whatever four upstream images happened to be built with.

FROM mambaorg/micromamba:1.5.8

LABEL org.opencontainers.image.title="rnaseq-de" \
      org.opencontainers.image.description="R environment for RNA-seq differential expression and reporting" \
      org.opencontainers.image.source="https://github.com/Manjusha166/rna-sequencenf" \
      org.opencontainers.image.licenses="MIT"

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml

RUN micromamba install -y -n base -f /tmp/environment.yml \
    && micromamba clean --all --yes \
    && rm -rf /opt/conda/pkgs

# Nextflow runs the script directly rather than through an interactive shell, so
# the environment has to be on PATH without micromamba activation.
ENV PATH="/opt/conda/bin:$PATH"

# R writes to the home directory for user libraries and temporary files. Tasks
# run as the host user, who has no home inside the container, so point these at
# a writable location.
ENV HOME=/tmp \
    R_LIBS_USER=/tmp/R \
    XDG_CACHE_HOME=/tmp/.cache

CMD ["R", "--no-save"]
