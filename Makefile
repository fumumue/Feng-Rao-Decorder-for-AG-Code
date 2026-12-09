# Repository-level build entry point
# The maintained unified runner and the standalone Newton preprocessing tool
# keep their own local build rules; this file delegates to them.

.PHONY: all unified bbgs-newton test test-bbgs clean help

all: unified

unified:
	$(MAKE) -C ag_frvote_external_api $(if $(filter undefined,$(origin OPENMP)),,OPENMP=$(OPENMP))

bbgs-newton:
	$(MAKE) -C bbgs_newton_release

test: test-bbgs

test-bbgs:
	$(MAKE) -C bbgs_newton_release test

clean:
	$(MAKE) -C ag_frvote_external_api clean
	$(MAKE) -C bbgs_newton_release clean

help:
	@echo 'make             Build the unified AG/classical-code runner'
	@echo 'make bbgs-newton Build the standalone BBGS Newton tool'
	@echo 'make test        Run available repository-level tests'
	@echo 'make clean       Remove generated executables'
	@echo 'make OPENMP=     Build the unified runner without OpenMP'
