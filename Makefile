JULIA ?= julia

# `| tee` returns tee's status, which would hide a failing suite; pipefail keeps it a gate.
SHELL := /bin/bash

JOBS ?= auto
TEST_LOG ?= test-run.log
# Every file in test/quality/ and test/strict/ is a gate, except the shared exemption list.
QUALITY := $(filter-out exemptions,$(basename $(notdir $(wildcard test/quality/*.jl))))
STRICT := $(basename $(notdir $(wildcard test/strict/*.jl)))
ifeq ($(and $(QUALITY),$(STRICT)),)
$(error no gate files found in test/quality/ or test/strict/)
endif
RUNIC_VERSION ?= 1

.PHONY: test test-serial quality strict trim trim-exe benchmark format deps update help

help: ## Show this help
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | sort | awk 'BEGIN {FS = ":.*?## "}; {printf "\033[36m%-14s\033[0m %s\n", $$1, $$2}'

test: ## Run the ordinary suite in parallel (log: test-run.log)
	set -o pipefail; $(JULIA) --project=test test/runtests.jl $(if $(filter auto,$(JOBS)),,--jobs=$(JOBS)) 2>&1 | tee $(TEST_LOG)

test-serial: ## Run the ordinary suite on one worker, for debugging
	set -o pipefail; $(JULIA) --project=test test/runtests.jl --jobs=1 2>&1 | tee $(TEST_LOG)

# One gate: `make quality/jet`, `make strict/golden`. CI runs each gate this way.
quality/%:
	@echo "== $*"
	$(JULIA) --project=test test/quality/$*.jl

strict/%:
	@echo "== $*"
	$(JULIA) --project=test/strict test/strict/$*.jl

quality: ## Run every static contract in test/quality/ (one: make quality/<name>)
	@set -e; for f in $(QUALITY); do $(MAKE) --no-print-directory quality/$$f; done

strict: ## Run the StrictMode gates in test/strict/ (one: make strict/<name>)
	$(JULIA) --project=test/strict -e 'using Pkg; Pkg.instantiate()'
	@set -e; for f in $(STRICT); do $(MAKE) --no-print-directory strict/$$f; done

trim: ## Record the suite's public calls and compile them with --trim=safe (TrimTrace)
	$(JULIA) --project=test -e 'using Pkg; Pkg.instantiate()'
	$(JULIA) --project=@trimtrace -e 'using Pkg; Pkg.add("TrimTrace"); Pkg.develop(path=".")'
	$(JULIA) --project=@trimtrace -e 'using TrimTrace, PIMC; \
	    allow = isfile("test/trim-allow.txt") ? "test/trim-allow.txt" : String[]; \
	    r = record_and_check(PIMC; allow); display(r); passed(r) || exit(1)'

trim-exe: ## Build examples/trim/main.jl with juliac --trim=safe and run it
	$(JULIA) --project=examples/trim -e 'using Pkg; Pkg.instantiate()'
	$(JULIA) --project=@juliac -e 'using Pkg; Pkg.add("JuliaC")' >/dev/null
	rm -rf build/trim
	$(JULIA) --project=@juliac -e 'using JuliaC; JuliaC.main(ARGS)' -- \
	    --output-exe pimc_trim --bundle build/trim --trim=safe --experimental \
	    --project examples/trim examples/trim/main.jl
	./build/trim/bin/pimc_trim

benchmark: ## Run the runtime benchmarks and print a summary
	$(JULIA) --project=benchmark benchmark/run.jl

format: ## Format sources, tests, benchmarks, workloads and examples with Runic
	$(JULIA) --project=@runic -e 'using Pkg; Pkg.add(name="Runic", version="$(RUNIC_VERSION)")' >/dev/null
	$(JULIA) --project=@runic -m Runic --inplace src/ test/ benchmark/ workloads/ examples/

deps: ## Instantiate the workspace (package, test, examples, benchmark)
	$(JULIA) --project -e 'using Pkg; Pkg.instantiate()'

update: ## Update the workspace
	$(JULIA) --project -e 'using Pkg; Pkg.update()'
