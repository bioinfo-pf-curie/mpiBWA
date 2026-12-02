# Integration tests

The suite uses the bundled example reference and FASTQ files and compares
mpiBWA's alignment records with original BWA-MEM. It exercises paired-end,
trimmed, single-end, SAM, BGZF, small-input, and fixmate paths.
It also runs both binaries with shared index memory and multiple chunks.
All outputs are compared with a one-rank core-mode run using the same chunk
size. For trimmed reads, the test also checks that every input mate has exactly
one primary record and compares mapping signatures with MAPQ at least 30.
Two two-rank tiny-input cases use `-K 500` to cover a final chunk boundary.

Prerequisites: GNU Make, Bash, `awk`, `sort`, `gzip`, `timeout`, MPI
(`mpirun`), and original BWA 0.7.19 (`bwa`) available on `PATH`. Run from the build
directory:

```sh
make test
```

`make check` also runs the suite. If `bwa` or `mpirun` is missing, Automake
reports the suite as skipped. Use the BWA version appropriate for your mpiBWA
version; different BWA versions can legitimately produce different alignments.
`make check` additionally runs focused MPI helper tests with four ranks. These
exercise gathers, reductions (including overflow), broadcasts, point-to-point
transfers, chunk-window claims, and rejection of an empty shared index. They
also exercise FASTQ read partitions with multiple threads, including inputs
shorter than the thread count. They require `mpirun` but do not require BWA.
Comparisons ignore SAM headers and record order. The fixmate
check compares mpiBWAByChr output from one and multiple ranks because BWA-MEM
does not provide mpiBWA's `-f` option. Two additional small-input checks use
one rank and 16 threads to exercise the original stress-test configuration.

Optional environment variables:

- `BWA` and `MPIEXEC`: paths to the BWA and MPI launcher executables.
- `MPIBWA_TEST_RANKS` and `MPIBWA_TEST_THREADS`: default to 2 and 4.
- `MPIBWA_TEST_TIMEOUT`: timeout in seconds for each command (default 180).
- `MPIBWA_TEST_KEEP`: set to retain temporary output after success. Output is
  always retained on failure, and its location is printed in the test log.

To run within a conda environment using a separately installed BWA:

```sh
conda run -n mpimarkdup-mpi env BWA=/path/to/bwa make test
```
