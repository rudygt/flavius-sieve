PYTHON ?= python3
.PHONY: check numeric formal large
check: numeric formal
numeric:
	@$(PYTHON) -B -c "import sys; sys.exit(not __debug__)"
	@set -e; for name in flavius scale sums; do \
		out=$$($(PYTHON) -B checks/$$name.py); \
		printf '%s\n' "$$out" | diff -u checks/$$name.log -; \
		printf '%s\n' "$$out"; \
	done
	@test "$$(head -n 11 checks/scale.log)" = "$$(head -n 11 checks/error.log)" \
		|| { echo "checks/error.log does not start with the table in checks/scale.log" >&2; exit 1; }
formal:
	cd lean && lean -t 0 -DwarningAsError=true Crossings.lean
large:
	@set -e; dir=$$(mktemp -d); trap 'rm -rf "$$dir"' EXIT; \
	$(CC) -O2 -ffp-contract=off -o "$$dir/error" checks/error.c -lm; \
	"$$dir/error" > "$$dir/out"; \
	diff -u checks/error.log "$$dir/out"; \
	cat "$$dir/out"
