SHELL := /bin/bash

.PHONY: all paper clean clean-paper

all: paper

paper:
	tectonic main.tex

clean: clean-paper
	rm -rf .tectonic

clean-paper:
	rm -f main.aux main.log main.out main.toc main.bbl main.blg main.pdf
