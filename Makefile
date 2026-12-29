PYTHON ?= python3
export SOURCE_DATE_EPOCH ?= 1798502400
export OPENBLAS_NUM_THREADS = 1
.PHONY: papers check

papers:
	set -e; cd paper; for name in elementary toroidal-queens; do \
	  for run in 1 2; do pdflatex -halt-on-error -interaction=nonstopmode "$$name.tex" >"$$name.build" || { tail -30 "$$name.build"; exit 1; }; done; \
	  if grep -E 'Warning|Overfull|Underfull|^!' "$$name.build"; then exit 1; fi; \
	  grep 'Output written' "$$name.build"; \
	done

check:
	$(PYTHON) experiments/check_files.py
	$(PYTHON) experiments/explicit_queens.py --quick
	$(PYTHON) experiments/interpolate.py
	$(PYTHON) experiments/verify_partial.py experiments/partial.csv
	$(PYTHON) experiments/compare.py | diff -u experiments/compare.csv -
	$(PYTHON) experiments/sample.py report experiments/samples.csv | diff -u experiments/samples_report.csv -
	$(PYTHON) experiments/check_coefficients.py --fifth | diff -u experiments/check_coefficients.out -
	$(PYTHON) experiments/six.py --sympy | diff -u experiments/six.out -
	@echo "All checks passed."
