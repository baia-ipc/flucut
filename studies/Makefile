# The evaluations of flucut: their environment and their tests.
#
#   make env    create the environment of envs/analysis.yml at STUDIES_ENV
#   make test   the tests of lib/, of every evaluation and of the trimmer
#               benchmark (../benchmark/trimmers)

# outside the repository, beside the datasets and the results
STUDIES_ENV ?= $(abspath ../../.conda/studies)
STUDIES_PYTHON ?= $(if $(wildcard $(STUDIES_ENV)/bin/python),$(STUDIES_ENV)/bin/python,python3)

.PHONY: env test

env:
	mamba env create -y -q -p $(STUDIES_ENV) -f envs/analysis.yml

test:
	PYTHONPATH=lib:../eval-tools/irma-before-after:../eval-tools/predictions-eval:../eval-tools/amplicon-classifier:../eval-tools/deletion-reads \
	  $(STUDIES_PYTHON) -m pytest -q -p no:cacheprovider lib/tests \
	  */tests ../benchmark/trimmers/tests
