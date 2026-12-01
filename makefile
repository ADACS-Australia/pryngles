.DEFAULT_GOAL := help
.PHONY: help test test-regression docs docs-autobuild docs-clean lock lock-check lock-upgrade _require-uv

# Python selection: PYTHON=... on the command line wins; otherwise use the
# already-active conda/venv environment; otherwise a local .venv; otherwise python3.
ifneq ($(or $(CONDA_PREFIX),$(VIRTUAL_ENV)),)
PYTHON ?= python3
else ifneq ($(wildcard .venv/bin/python),)
PYTHON ?= .venv/bin/python
else
PYTHON ?= python3
endif

UV ?= uv

help: ## Show this help
	@echo "Usage: make <target> [PYTHON=/path/to/python]"
	@echo "Python in use: $(PYTHON)"
	@echo
	@grep -E '^[a-zA-Z_-]+:.*## ' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  %-16s %s\n", $$1, $$2}'

test: ## Run the test suite
	$(PYTHON) -m pytest

test-regression: ## Run the regression tests
	$(PYTHON) -m pytest --regression

# docs and docs-autobuild need docs dependencies installed first: pip install --group docs -e .
docs: ## Build the HTML docs into docs/_build
	rm -rf docs/_build
	$(PYTHON) -m sphinx.cmd.build -M html docs docs/_build

docs-autobuild: ## Serve docs locally with auto-rebuild on changes (http://127.0.0.1:8000)
	$(PYTHON) -m sphinx_autobuild docs docs/_build/html --watch src

docs-clean: ## Remove built docs
	rm -rf docs/_build

# The targets below need uv. They only read/write uv.lock; they do not create
# or modify any environment. CI checks the lock with `uv sync --locked`, so run
# `make lock` after editing dependencies in pyproject.toml. Different uv
# versions can produce slightly different lockfiles (see CI for the version used).
lock: _require-uv ## Update uv.lock to match pyproject.toml (keeps existing pins)
	$(UV) lock

lock-check: _require-uv ## Check uv.lock is up to date with pyproject.toml (what CI checks)
	$(UV) lock --check

lock-upgrade: _require-uv ## Upgrade ALL dependencies in uv.lock to the newest allowed versions
	$(UV) lock --upgrade

_require-uv:
	@command -v $(UV) >/dev/null 2>&1 || { echo "error: '$(UV)' not found; this target needs uv (https://docs.astral.sh/uv/)" >&2; exit 1; }
