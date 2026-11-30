# Integration tests

The suite uses the bundled example reference and FASTQ files and compares
mpiBWA's alignment records with original BWA-MEM. It exercises paired-end,
trimmed, single-end, SAM, BGZF, small-input, and fixmate paths.

Prerequisites: GNU Make, Bash, `awk`, `sort`, `gzip`, `timeout`, MPI
(`mpirun`), and original BWA (`bwa`) available on `PATH`. Run from the build
directory:

```sh
make test
```

`make check` also runs the suite. If `bwa` or `mpirun` is missing, Automake
reports the suite as skipped. Use the BWA version appropriate for your mpiBWA
version; different BWA versions can legitimately produce different alignments.
Comparisons ignore SAM headers, record order, and the `MQ` tag. The fixmate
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
