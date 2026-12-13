.PHONY: install test lint figures clean

install:
	python -m pip install -e ".[dev]"

test:
	python -m pytest -q

lint:
	ruff check ngsqc tests scripts

figures:
	python scripts/make_figures.py

clean:
	rm -rf data results.json .pytest_cache .ruff_cache
