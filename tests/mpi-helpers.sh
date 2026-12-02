#!/bin/sh
set -eu

if ! command -v "${MPIEXEC:-mpirun}" >/dev/null 2>&1; then
    echo "SKIP: mpirun is required; set MPIEXEC to its executable path."
    exit 77
fi

work=$(mktemp -d "${TMPDIR:-/tmp}/mpibwa-mpi-helpers-XXXXXX")
cleanup() {
    if [ "${success:-no}" = yes ] && [ -z "${MPIBWA_TEST_KEEP:-}" ]; then
        rm -rf -- "$work"
    else
        echo "Test outputs retained at $work"
    fi
}
trap cleanup EXIT
trap 'exit 1' HUP INT TERM

for test in gather reduce bcast transfer window chunk-offsets; do
    timeout "${MPIBWA_TEST_TIMEOUT:-180}" "${MPIEXEC:-mpirun}" -n 4 \
        "$MPIBWA_TEST_BUILDDIR/tests/test-$test"
done

printf '0123456789abcdefghijklmnopqrstuvwxyz' > "$work/read-input"
timeout "${MPIBWA_TEST_TIMEOUT:-180}" "${MPIEXEC:-mpirun}" -n 4 \
    "$MPIBWA_TEST_BUILDDIR/tests/test-pread" "$work/read-input"

# These tests must abort for the expected reason, not just fail for any reason.
if timeout "${MPIBWA_TEST_TIMEOUT:-180}" "${MPIEXEC:-mpirun}" -n 4 \
    "$MPIBWA_TEST_BUILDDIR/tests/test-reduce" overflow > "$work/overflow.log" 2>&1; then
    echo "FAIL: overflowing reduction was accepted"
    exit 1
fi
grep -Eq 'size_t MPI reduction exceeds (uint64_t|local size_t)' "$work/overflow.log"
echo "PASS reduction overflow rejected"

: > "$work/empty-index.map"
if timeout "${MPIBWA_TEST_TIMEOUT:-180}" "${MPIEXEC:-mpirun}" -n 4 \
    "$MPIBWA_TEST_BUILDDIR/tests/test-empty-index" "$work/empty-index.map" > "$work/empty-index.log" 2>&1; then
    echo "FAIL: empty index was accepted"
    exit 1
fi
grep -q 'has an unsupported size' "$work/empty-index.log"
echo "PASS empty shared index rejected"
success=yes
