# One command per script, named after its folder:
#   make astro-print
#   make astro-print FILE=photo.tif
#   make astro-print FILE=photo.tif ARGS="--auto --paper matte"
# New scripts are found by themselves. With uv the packages are installed automatically, otherwise python3 is used.

SCRIPTS := $(filter-out tests/%,$(wildcard */[A-Z]*.py))
NAMES   := $(sort $(patsubst %/,%,$(dir $(SCRIPTS))))
RUN     ?= $(if $(shell command -v uv 2>/dev/null),uv run,python3)
FILE    ?=
ARGS    ?=
# the shell does not expand ~ inside FILE=~/photo.tif
PHOTO    = $(if $(filter ~/%,$(firstword $(FILE))),$(patsubst ~/%,$(HOME)/%,$(FILE)),$(FILE))

.DEFAULT_GOAL := help
.PHONY: help $(NAMES)

help:
	@echo "Usage: make <script> [FILE=photo] [ARGS=\"options\"]"
	@echo
	@for n in $(NAMES); do echo "  make $$n"; done
	@echo
	@echo "Options of a script: make <script> ARGS=--help"

$(NAMES):
	$(RUN) $(firstword $(filter $@/%,$(SCRIPTS))) $(if $(FILE),"$(PHOTO)") $(ARGS)
