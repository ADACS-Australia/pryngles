.DEFAULT_GOAL := help
.PHONY: help install test test-regression docs docs-autobuild docs-clean clean build release release-test \
        uv-install uv-test uv-test-regression uv-docs uv-docs-autobuild uv-lock uv-lock-check uv-lock-upgrade \
        uv-build uv-release uv-release-test _require-clean-tree

# Targets without a prefix use whatever Python is first on PATH (an activated
# venv or conda env) with pip. Targets prefixed with "uv-" use uv and ignore PYTHON.
PYTHON ?= python3
SPHINX_ARGS = -M html docs docs/_build -W --keep-going

help: ## Show this help
	@echo "Usage: make <target> [PYTHON=/path/to/python]    (Python in use: $(PYTHON))"
	@awk -F':.*## ' '/^[a-zA-Z_-]+:.*## /{printf "  %-20s %s\n", $$1, $$2}' $(MAKEFILE_LIST)

# ---- pip / any Python ------------------------------------------------------

install: ## pip install the package (editable) with dev and docs deps (pip >= 25.1)
	$(PYTHON) -m pip install --group dev --group docs -e .

test: ## Run the test suite
	$(PYTHON) -m pytest

test-regression: ## Run the regression tests
	$(PYTHON) -m pytest --regression

docs: ## Build the HTML docs into docs/_build
	rm -rf docs/_build
	$(PYTHON) -m sphinx.cmd.build $(SPHINX_ARGS)

docs-autobuild: ## Serve the docs with auto-rebuild (http://127.0.0.1:8000)
	$(PYTHON) -m sphinx_autobuild docs docs/_build/html --watch src

docs-clean: ## Remove built docs
	rm -rf docs/_build

clean: docs-clean ## Remove build artifacts, the compiled extension and caches
	rm -rf build dist src/*.egg-info src/pryngles/*.so .pytest_cache .ruff_cache .coverage
	find src tests -name __pycache__ -prune -exec rm -rf {} +

build: ## Build the sdist and wheel into dist/ (needs: pip install build twine)
	rm -rf dist build
	$(PYTHON) -m build
	$(PYTHON) -m twine check dist/*

release: _require-clean-tree build ## Upload to PyPI with twine (prompts, or reads ~/.pypirc)
	$(PYTHON) -m twine upload dist/*

release-test: _require-clean-tree build ## Upload to TestPyPI with twine
	$(PYTHON) -m twine upload --repository testpypi dist/*

# ---- uv --------------------------------------------------------------------
# uv-lock* only read/write uv.lock. CI checks it with `uv sync --locked`, so run
# `make uv-lock` after editing dependencies in pyproject.toml.

uv-install: ## uv sync: create/update .venv with dev and docs deps
	uv sync --locked --group docs

uv-test: ## Run the test suite with uv
	uv run --locked pytest

uv-test-regression: ## Run the regression tests with uv
	uv run --locked pytest --regression

uv-docs: ## Build the HTML docs with uv
	rm -rf docs/_build
	uv run --locked --group docs sphinx-build $(SPHINX_ARGS)

uv-docs-autobuild: ## Serve the docs with auto-rebuild, with uv
	uv run --locked --group docs sphinx-autobuild docs docs/_build/html --watch src

uv-lock: ## Update uv.lock to match pyproject.toml (keeps existing pins)
	uv lock

uv-lock-check: ## Check uv.lock is up to date (what CI checks)
	uv lock --check

uv-lock-upgrade: ## Upgrade ALL dependencies in uv.lock
	uv lock --upgrade

uv-build: ## Build the sdist and wheel into dist/ with uv
	rm -rf dist build
	uv build

uv-release: _require-clean-tree uv-build ## Upload to PyPI with uv (set UV_PUBLISH_TOKEN)
	uv publish

uv-release-test: _require-clean-tree uv-build ## Upload to TestPyPI with uv (set UV_PUBLISH_TOKEN)
	uv publish --publish-url https://test.pypi.org/legacy/

_require-clean-tree:
	@git diff --quiet && git diff --cached --quiet || { echo "error: working tree is not clean; commit or stash first" >&2; exit 1; }
