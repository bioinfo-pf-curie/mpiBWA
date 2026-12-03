# Tests

> **Local GRCh38 adaptation:** `tests/Makefile` currently expects the
> three-chromosome GRCh38 FASTA and its BWA index in
> `examples/data/grch38-three-chromosomes.tar.gz`. It expects chromosomes
> named `chr19`, `chr20`, and `chr21`; the original bundled reference is not
> used. This large archive is local data and is not included in the repository.
> The sequences are 10 Mb GRCh38 windows selected using the bundled reads:
> chr19:20,000,001–30,000,000, chr20:30,000,001–40,000,000, and
> chr21:10,000,001–20,000,000 (1-based inclusive). Their FASTA coordinates
> start at 1, so they are not whole chromosomes or genome-coordinate references.
>
> To repeat the run, use BWA 0.7.19 and allow extra time, for example:
>
> ```sh
> conda run -n mpibwamem-mpi env BWA=/tmp/opencode/bwa-0.7.19/bwa \
>   TMPDIR=/tmp/opencode MPIBWA_TEST_KEEP=1 MPIBWA_TEST_TIMEOUT=1800 make check
> ```

`make check` runs two suites: the MPI helper tests and the alignment
integration tests. The helpers test individual operations; the integration
suite exercises the executables and compares their output with a reference.

## Requirements and running the tests

Build mpiBWA first using the [installation instructions](../docs/INSTALL.md).
From the build directory, run:

```sh
make check
```

`make test` is also available: it builds the project and then runs
`make check`. The tests require GNU Make, Bash, `awk`, `sort`, `gzip`, `timeout`,
an MPI launcher (`mpirun` by default), and an MPI implementation that supports
`MPI_THREAD_MULTIPLE`. The integration suite additionally needs **BWA-MEM
0.7.19** for its reference alignments. Other BWA versions can legitimately
produce different results.

The [`environment.yml`](environment.yml) file exports the tested
Linux 64-bit Conda environment without a machine-specific prefix. Create it
with `conda env create -f tests/environment.yml` from the repository root. It does
not include BWA-MEM or Valgrind; install those separately if needed.

For example, using the `mpibwamem-mpi` Conda environment and an existing
BWA 0.7.19 installation:

```sh
conda run -n mpibwamem-mpi env BWA=/path/to/bwa \
  MPIBWA_TEST_RANKS=4 MPIBWA_TEST_THREADS=2 make check
```

The integration suite is skipped if BWA or the MPI launcher is unavailable.
The MPI helper suite requires the launcher but not BWA; it is skipped if the
launcher is unavailable. Automake reports each suite as `PASS`, `FAIL`, or
`SKIP`. To run only the helper suite, from the build directory use:

```sh
make check TESTS=tests/mpi-helpers.sh
```

### Options

| Environment variable | Purpose | Default |
|---|---|---|
| `BWA` | BWA-MEM executable path or command name | `bwa` |
| `MPIEXEC` | MPI launcher path or command name | `mpirun` |
| `MPIBWA_TEST_RANKS` | Rank count for configurable integration cases | `2` |
| `MPIBWA_TEST_THREADS` | Threads per rank for configurable integration cases | `4` |
| `MPIBWA_TEST_TIMEOUT` | Timeout in seconds for each test command | `180` |
| `MPIBWA_TEST_KEEP` | Set to a nonempty value to retain successful-run output | unset |
| `TMPDIR` | Parent directory for temporary test output | `/tmp` |

The helper tests always use **four ranks**, regardless of
`MPIBWA_TEST_RANKS`. Some integration cases deliberately use fixed settings:
their one-rank references, the 2-rank 4-thread paired cases, the two-rank
boundary cases, and the 1-rank 16-thread stress cases. The MPI launcher must
be able to start the required number of ranks.

Each suite prints its temporary directory. Successful output is deleted unless
`MPIBWA_TEST_KEEP` is set; failed-run output is retained. The build directory's
`test-suite.log` summarizes failures, and the retained directory contains
individual command logs and outputs.

## Alignment integration suite

`tests/integration.sh` invokes `tests/Makefile`. The suite extracts the bundled
small reference from `examples/data/hg19.small.tar.gz`, builds its index with
`mpiBWAIdx`, and uses the bundled single-end, paired-end and trimmed FASTQ
files. A ten-read input is created from the first 40 FASTQ lines.

### Comparison method

`tests/normalize.awk` rejects SAM records with fewer than 11 fields, removes
header lines, and sorts optional tags **within each record**. The caller then
sorts the normalized records before comparing them. Thus these checks compare
alignment content but **do not check SAM header content, output record order,
or optional-tag order**. BGZF cases first verify gzip integrity and decompress
the output.

Most alignment cases compare against BWA-MEM 0.7.19. The shared-memory
multi-chunk and `-K 500` cases instead compare against a one-rank mpiBWA
reference using the same chunk size. Changing chunk size can change
tie-breaking among equally scoring alignments, so a default-chunk BWA output
is not necessarily an appropriate reference for those cases.

### Cases

| Cases | What they exercise and check |
|---|---|
| `mpi-paired`, `chr-paired` | Untrimmed paired-end input and SAM output from `mpiBWA` and `mpiBWAByChr`, compared with BWA-MEM. |
| `mpi-paired-2r4t`, `chr-paired-2r4t` | The paired-end SAM comparison with BWA-MEM, explicitly using two MPI ranks and four threads per rank for both binaries. |
| `mpi-xb`, `chr-xb` | Paired-end output with `-u`, compared with BWA-MEM; the reference must contain an `XB:Z:` tag. |
| `mpi-paired-bgzf`, `chr-paired-bgzf` | Untrimmed paired-end BGZF output, gzip integrity and alignment comparison with BWA-MEM. |
| `mpi-trimmed`, `chr-trimmed` | Trimmed paired-end BGZF output, gzip integrity and alignment comparison with BWA-MEM. |
| `mpi-single-sam`, `chr-single-sam` | Single-end SAM output from both binaries, compared with BWA-MEM. |
| `mpi-single-bgzf`, `chr-single-bgzf` | Single-end BGZF output, gzip integrity and alignment comparison with BWA-MEM. |
| `mpi-shared-multichunk`, `chr-shared-multichunk` | Single-end reads with `-z shared -K 50000`, compared with a one-rank core-memory run using the same chunk size. |
| `mpi-shared-paired`, `chr-shared-paired` | Untrimmed paired-end reads in shared-memory multi-chunk mode, compared with the matching one-rank core-mode reference. |
| `mpi-shared-trimmed`, `chr-shared-trimmed` | Trimmed paired-end reads in shared-memory multi-chunk mode, compared with the matching one-rank reference. These also check that every input mate has exactly one primary record and compare mapping signatures for records with MAPQ at least 30. |
| `mpi-tiny`, `chr-tiny` | Ten-read single-end BGZF output from both binaries, compared with BWA-MEM. |
| `mpi-tiny-boundary`, `chr-tiny-boundary` | Ten reads with `-K 500 -z shared`, using two ranks and two threads per rank. They cover a final chunk boundary and compare with a one-rank run using the same settings. |
| `stress-mpi`, `stress-chr` | Ten-read BGZF runs with one rank and 16 threads, compared with BWA-MEM. |
| `fixmate-one`, `fixmate-multi` | `mpiBWAByChr -f` output at one and the configured rank count. The test checks the record count, normalized rank consistency and absence of duplicate `MQ` tags. BWA-MEM has no equivalent mpiBWA `-f` option. With `MPIBWA_TEST_RANKS=1`, both runs use one rank. |
| `alt-overlong` | `mpiBWAIdx` must reject an overlong ALT sequence name with the expected error. |

For `mpiBWAByChr`, the tests combine the chromosome and unmapped output files
before normalizing and sorting them. The suite uses a fixed test dataset and
does not establish reproducibility for every dataset, rank count or platform.

## MPI helper suite

`tests/mpi-helpers.sh` runs the following compiled tests with four MPI ranks:

| Test | What it checks |
|---|---|
| `test-gather` | `size_t` all-gather, including zero elements and values near the local size limit. |
| `test-reduce` | Root-only and all-rank checked sums, including a boundary value. A separate invocation must abort with the expected message on overflow. |
| `test-bcast` | Broadcasts with zero elements, a nonzero root, values near the local size limit and array sizes around the batch boundary. |
| `test-transfer` | Point-to-point transfers from multiple ranks, including zero elements and batch-boundary sizes. |
| `test-window` | Four ranks claim 4,000 chunk indices; the test checks that each index occurs exactly once. |
| `test-chunk-offsets` | Global sequence offsets for single and paired chunk counts, including a zero-count chunk, an empty list and the `INT64_MAX` boundary where representable. |
| `test-pread` | FASTQ read partitions with 1, 2, 3, 4 and 8 threads, including uneven and shorter-than-thread-count inputs; it also checks that bytes outside the requested range are unchanged. |
| `test-empty-index` | An empty shared-index file must be rejected with the expected error. |

For expected-failure tests, the runner checks the error message as well as a
nonzero exit, so an unrelated failure is not counted as success. The helper
tests do not replace multi-node testing or memory and thread sanitizers.
