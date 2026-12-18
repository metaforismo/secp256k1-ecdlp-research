SHELL := /bin/bash
VENV ?= .venv
PY := $(VENV)/bin/python

.PHONY: help venv install test report paper lean reproduce clean clean-paper

help:
	@echo "Targets:"
	@echo "  venv        Create the Python virtual environment (.venv) with uv"
	@echo "  install     Install the package (editable) plus test extras into .venv"
	@echo "  test        Run the pytest verification suite"
	@echo "  report      Run the reproducible experiment report (ecdlp_lab.report)"
	@echo "  reproduce   venv + test + report, in sequence"
	@echo "  paper       Build the paper PDF with tectonic (paper/main.tex)"
	@echo "  lean        Build the Lean formalization package (formal/)"
	@echo "  clean       Remove build artifacts (.venv, caches, paper aux, Lean build)"

venv:
	uv venv --python 3.14 $(VENV)

install: venv
	uv pip install -p $(VENV) -e ".[test]"

test: install
	$(PY) -m pytest -q

report: install
	$(PY) -m ecdlp_lab.report

reproduce: test report

paper:
	cd paper && tectonic main.tex

lean:
	cd formal && lake build

clean:
	rm -rf $(VENV) .pytest_cache src/*.egg-info
	rm -rf paper/*.aux paper/*.log paper/*.out paper/*.toc paper/.tectonic
	rm -rf formal/.lake

clean-paper:
	rm -f paper/*.aux paper/*.log paper/*.out paper/*.toc
