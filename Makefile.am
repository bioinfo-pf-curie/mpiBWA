SUBDIRS = src .
AUTOMAKE_OPTIONS = subdir-objects

check_PROGRAMS = tests/test-gather tests/test-reduce tests/test-bcast \
	tests/test-transfer tests/test-window tests/test-empty-index tests/test-pread \
	tests/test-chunk-offsets
tests_test_gather_SOURCES = tests/test-gather.c
tests_test_reduce_SOURCES = tests/test-reduce.c
tests_test_bcast_SOURCES = tests/test-bcast.c
tests_test_transfer_SOURCES = tests/test-transfer.c
tests_test_window_SOURCES = tests/test-window.c
tests_test_empty_index_SOURCES = tests/test-empty-index.c
tests_test_pread_SOURCES = tests/test-pread.c
tests_test_chunk_offsets_SOURCES = tests/test-chunk-offsets.c
tests_test_gather_LDADD = src/libbwa.a
tests_test_reduce_LDADD = src/libbwa.a
tests_test_bcast_LDADD = src/libbwa.a
tests_test_transfer_LDADD = src/libbwa.a
tests_test_window_LDADD = src/libbwa.a
tests_test_empty_index_LDADD = src/libbwa.a
tests_test_pread_LDADD = src/libbwa.a
tests_test_chunk_offsets_LDADD = src/libbwa.a

TESTS = tests/mpi-helpers.sh tests/integration.sh
TESTS_ENVIRONMENT = MPIBWA_TEST_SRCDIR="$(abs_top_srcdir)" MPIBWA_TEST_BUILDDIR="$(abs_top_builddir)"

.PHONY: test
test: all
	$(MAKE) check

EXTRA_DIST = docs examples README.md CHANGELOG tests/environment.yml tests/mpi-helpers.sh tests/integration.sh tests/Makefile tests/normalize.awk tests/trimmed-signatures.awk tests/README.md
