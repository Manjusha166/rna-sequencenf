# Shortcuts for the commands used most often. Run `make` to list them.

.PHONY: help test run pytest testthat nf-test lint stub clean clean-docker image

NXF_OPTS ?= -Xms500M -Xmx1500M
export NXF_OPTS

help:
	@echo "rna-sequencenf"
	@echo
	@echo "  make test          run the pipeline on the bundled test data"
	@echo "  make stub          structural check, no containers, seconds"
	@echo "  make run           run on the development samplesheet"
	@echo "  make pytest        unit tests for the GTF parser"
	@echo "  make testthat      unit tests for the design logic"
	@echo "  make nf-test       module, validation and pipeline tests"
	@echo "  make lint          the checks CI runs"
	@echo "  make image         build the R container"
	@echo "  make clean         remove results and Nextflow work files"
	@echo "  make clean-docker  reclaim Docker disk space"

test:
	nextflow run . -profile test,docker

# No docker profile: -stub-run executes each stub block, and with containers
# enabled it does so inside the container, which would require the locally built
# rnaseq-de image. The stubs are plain shell, so the host runs them in seconds.
#
# --outdir matters: without it the stub inherits results_test from the test
# profile and drops empty placeholder files on top of real results.
stub:
	nextflow run . -profile test -stub-run --outdir stub_results

run:
	nextflow run . -profile docker,laptop -resume

pytest:
	python3 -m pytest tests/python/ -v

testthat:
	BIN_DIR=$(CURDIR)/bin Rscript -e 'library(testthat); test_dir("tests/R/testthat", reporter="summary", stop_on_failure=TRUE)'

nf-test:
	nf-test test tests/

lint:
	ruff check bin/ tests/python/
	ruff format --check bin/ tests/python/
	nextflow config -profile test,docker > /dev/null && echo "config ok"

image:
	docker build -t rnaseq-de:0.1.0 containers/rnaseq-de

clean:
	rm -rf results results_test stub_results .nextflow* work
	nextflow clean -f -before $$(nextflow log -q | tail -1) 2>/dev/null || true

# The WSL virtual disk grows but never shrinks on its own. After this, run
# `wsl --manage Ubuntu-22.04 --set-sparse true` from Windows to reclaim it.
clean-docker:
	docker system prune -f
	docker builder prune -f
