#!/bin/sh
set -eu

if ! command -v "${BWA:-bwa}" >/dev/null 2>&1 || ! command -v "${MPIEXEC:-mpirun}" >/dev/null 2>&1; then
    echo "SKIP: BWA-MEM and mpirun are required; set BWA and MPIEXEC to their executable paths."
    exit 77
fi

work=$(mktemp -d "${TMPDIR:-/tmp}/mpibwa-integration-XXXXXX")
echo "Test directory: $work"
success=no
cleanup() {
    if [ "$success" = yes ] && [ -z "${MPIBWA_TEST_KEEP:-}" ]; then
        rm -rf -- "$work"
    else
        echo "Test outputs retained at $work"
    fi
}
trap cleanup EXIT
trap 'exit 1' HUP INT TERM

"${MAKE:-make}" -f "$MPIBWA_TEST_SRCDIR/tests/Makefile" \
    SOURCE="$MPIBWA_TEST_SRCDIR" BUILD="$MPIBWA_TEST_BUILDDIR" WORK="$work"
success=yes
