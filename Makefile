PYTHON ?= python3

.PHONY: help test test-hifiasm test-graph test-panacus test-vcf syntax

help:
	@printf '%s\n' \
	  'make test          Run all dependency-free repository checks' \
	  'make test-hifiasm Run the mock hifiasm workflow test' \
	  'make test-graph    Validate graph manifests and membership' \
	  'make test-panacus  Validate packaged Panacus results' \
	  'make test-vcf      Validate the PanScan genotype merge' \
	  'make syntax        Check Bash and Python syntax'

test: syntax test-hifiasm test-graph test-panacus test-vcf

test-hifiasm:
	workflows/02_hifiasm_assembly/tests/test_workflow.sh

test-graph:
	$(PYTHON) -m unittest discover -s workflows/03_graph_construction/tests -v

test-panacus:
	$(PYTHON) -m unittest discover -s workflows/04_pangenome_growth/tests -v

test-vcf:
	$(PYTHON) -m unittest discover -s workflows/05_vcf_comparison/tests -v

syntax:
	bash -n workflows/02_hifiasm_assembly/scripts/*.sh workflows/02_hifiasm_assembly/tests/*.sh
	bash -n workflows/03_graph_construction/scripts/*.sh
	bash -n workflows/04_pangenome_growth/scripts/*.sh
	@for script in workflows/05_vcf_comparison/scripts/*.sh; do bash -n "$$script" || exit; done
	$(PYTHON) -m compileall -q workflows/01_read_processing workflows/03_graph_construction/scripts workflows/04_pangenome_growth/scripts workflows/05_vcf_comparison/scripts figures/scripts
