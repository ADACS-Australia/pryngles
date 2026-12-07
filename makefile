.DEFAULT_GOAL := help
.PHONY: help test test-regression docs docs-autobuild docs-clean clean lock lock-check lock-upgrade _require-uv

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
	@awk -F':.*## ' '/^[a-zA-Z_-]+:.*## /{printf "  %-16s %s\n", $$1, $$2} /^## /{sub(/^## ?/, ""); printf "  %-16s %s\n", "", $$0}' $(MAKEFILE_LIST)

# Lines starting with "## " directly under a target are shown by `make help`.
.PHONY: install
install: ## Install the package (editable, with dev+docs deps) into the detected environment
##   - active conda/venv, or explicit PYTHON=...: pip install into it (uv pip if it has no pip)
##   - else uv sync, if uv is available
##   - else create .venv and pip install
##   (pip needs to be >= 25.1 for --group)
ifneq ($(or $(CONDA_PREFIX),$(VIRTUAL_ENV),$(filter command line environment,$(origin PYTHON))),)
	@if $(PYTHON) -m pip --version >/dev/null 2>&1; then \
		$(PYTHON) -m pip install --group dev --group docs -e . || { echo "hint: pip --group needs pip>=25.1 (python -m pip install -U pip)" >&2; exit 1; }; \
	else \
		echo "$(PYTHON) has no pip (uv-created venv?), using uv pip"; \
		$(UV) pip install --python $(PYTHON) --group dev --group docs -e . || { echo "error: $(PYTHON) has no pip and uv failed or is not installed" >&2; exit 1; }; \
	fi
else ifneq ($(shell command -v $(UV) 2>/dev/null),)
	$(UV) sync --locked --group docs
else
	test -x .venv/bin/python || python3 -m venv .venv
	.venv/bin/python -m pip install -U pip
	.venv/bin/python -m pip install --group dev --group docs -e .
endif

test: ## Run the test suite
	$(PYTHON) -m pytest

test-regression: ## Run the regression tests
	$(PYTHON) -m pytest --regression

# docs and docs-autobuild need docs dependencies installed first: pip install --group docs -e .
docs: ## Build the HTML docs into docs/_build
	rm -rf docs/_build
	$(PYTHON) -m sphinx.cmd.build -M html docs docs/_build -W --keep-going

docs-autobuild: ## Serve docs locally with auto-rebuild on changes (http://127.0.0.1:8000)
	$(PYTHON) -m sphinx_autobuild docs docs/_build/html --watch src

docs-clean: ## Remove built docs
	rm -rf docs/_build

clean: docs-clean ## Remove build artifacts, the compiled extension and caches (keeps .venv)
	rm -rf build dist src/*.egg-info src/pryngles/*.so .pytest_cache .ruff_cache .coverage
	find src tests -name __pycache__ -prune -exec rm -rf {} +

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

# Releasing. The version is read from src/pryngles/version.py.
# With uv available we use uv build / uv publish; otherwise python -m build and
# twine, which must be installed (python -m pip install build twine).
HAVE_UV := $(shell command -v $(UV) 2>/dev/null)
.PHONY: build release release-test _require-build-tools _require-clean-tree

build: ## Build the sdist and wheel into dist/ (old dist/ and build/ are removed first)
ifndef HAVE_UV
build: _require-build-tools
endif
	rm -rf dist build
ifdef HAVE_UV
	$(UV) build
else
	$(PYTHON) -m build
	$(PYTHON) -m twine check dist/*
endif

release: _require-clean-tree build ## Build and upload to PyPI (uv publish if uv is available, else twine)
##   - uv: set UV_PUBLISH_TOKEN to a PyPI API token
##   - twine: prompts for credentials, or reads ~/.pypirc
##   - refuses to run if tracked files have uncommitted changes
	@echo "Uploading $$(grep '^version' src/pryngles/version.py) to PyPI"
ifdef HAVE_UV
	$(UV) publish
else
	$(PYTHON) -m twine upload dist/*
endif

release-test: _require-clean-tree build ## Build and upload to TestPyPI (same rules as release)
	@echo "Uploading $$(grep '^version' src/pryngles/version.py) to TestPyPI"
ifdef HAVE_UV
	$(UV) publish --publish-url https://test.pypi.org/legacy/
else
	$(PYTHON) -m twine upload --repository testpypi dist/*
endif

_require-build-tools:
	@for p in build twine; do $(PYTHON) -m pip show -q $$p >/dev/null 2>&1 || { echo "error: '$$p' is not installed for $(PYTHON); run: $(PYTHON) -m pip install build twine" >&2; exit 1; }; done

_require-clean-tree:
	@git diff --quiet && git diff --cached --quiet || { echo "error: working tree is not clean (or not a git repository); commit or stash your changes before releasing" >&2; exit 1; }
