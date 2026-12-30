# One command per script, named after its folder:
#   make astro-print
#   make astro-print FILE=photo.tif
#   make astro-print FILE=photo.tif ARGS="--auto --paper matte"
#   make build            standalone programs for this computer, in build/
#   make build-windows    the .exe files, made by GitHub on a Windows computer, in build/windows/
# New scripts are found by themselves. With uv the packages are installed automatically, otherwise python3 is used.

SCRIPTS := $(filter-out tests/% tools/% build/%,$(wildcard */[A-Z]*.py))
NAMES   := $(sort $(patsubst %/,%,$(dir $(SCRIPTS))))
RUN     ?= $(if $(shell command -v uv 2>/dev/null),uv run,python3)
FILE    ?=
ARGS    ?=
# the shell does not expand ~ inside FILE=~/photo.tif
PHOTO    = $(if $(filter ~/%,$(firstword $(FILE))),$(patsubst ~/%,$(HOME)/%,$(FILE)),$(FILE))

.DEFAULT_GOAL := help
.PHONY: help build build-windows $(NAMES)

help:
	@echo "Usage: make <script> [FILE=photo] [ARGS=\"options\"]"
	@echo
	@for n in $(NAMES); do echo "  make $$n"; done
	@echo
	@echo "Options of a script: make <script> ARGS=--help"
	@echo
	@echo "  make build           standalone programs for this computer, in build/"
	@echo "  make build-windows   .exe files for Windows, in build/windows/ (needs gh, builds what is on GitHub)"

build:
	uv run --python 3.12 --group build tools/build.py

build-windows:
	uv run --no-project --python 3.12 tools/build_windows.py

$(NAMES):
	$(RUN) $(firstword $(filter $@/%,$(SCRIPTS))) $(if $(FILE),"$(PHOTO)") $(ARGS)
