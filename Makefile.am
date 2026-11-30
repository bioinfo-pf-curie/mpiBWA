SUBDIRS = src .

TESTS = tests/integration.sh
TESTS_ENVIRONMENT = MPIBWA_TEST_SRCDIR="$(abs_top_srcdir)" MPIBWA_TEST_BUILDDIR="$(abs_top_builddir)"

.PHONY: test
test: all
	$(MAKE) check

EXTRA_DIST = docs examples README.md CHANGELOG tests/integration.sh tests/Makefile tests/normalize.awk tests/README.md
