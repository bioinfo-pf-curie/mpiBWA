# Integration suite; invoked by integration.sh from the project build directory.
SHELL := /bin/bash
.SHELLFLAGS := -eu -o pipefail -c
.NOTPARALLEL:
.DEFAULT_GOAL := all

BWA ?= bwa
MPIEXEC ?= mpirun
MPIBWA_TEST_RANKS ?= 2
MPIBWA_TEST_THREADS ?= 4
MPIBWA_TEST_TIMEOUT ?= 180
R1 := $(SOURCE)/examples/data/HCC1187C_R1_10K.fastq
R2 := $(SOURCE)/examples/data/HCC1187C_R2_10K.fastq
T1 := $(SOURCE)/examples/data/HCC1187C_R1_10K_TRIM.fastq
T2 := $(SOURCE)/examples/data/HCC1187C_R2_10K_TRIM.fastq
REF := $(WORK)/grch38.fa
TINY := $(WORK)/tiny.fastq
NORMALIZE := $(SOURCE)/tests/normalize.awk
TRIM_SIGNATURES := $(SOURCE)/tests/trimmed-signatures.awk
MPIBWA := $(BUILD)/src/mpiBWA
BYCHR := $(BUILD)/src/mpiBWAByChr
IDX := $(BUILD)/src/mpiBWAIdx
export LC_ALL := C

$(WORK)/index.ok:
	tar -xzf "$(SOURCE)/examples/data/grch38-three-chromosomes.tar.gz" -C "$(WORK)"
	head -n 40 "$(R1)" > "$(TINY)"
	timeout "$(MPIBWA_TEST_TIMEOUT)" "$(IDX)" "$(REF)" > "$(WORK)/index.log" 2>&1
	touch "$@"

# Build normalized BWA references, sorting records and optional tags.
define REFERENCE
$(WORK)/bwa-$(1).norm: $(WORK)/index.ok
	timeout "$$(MPIBWA_TEST_TIMEOUT)" "$$(BWA)" mem -t "$$(MPIBWA_TEST_THREADS)" "$$(REF)" $(2) > "$$(WORK)/bwa-$(1).sam" 2> "$$(WORK)/bwa-$(1).log"
	awk -f "$$(NORMALIZE)" "$$(WORK)/bwa-$(1).sam" | sort > "$$@"
endef
$(eval $(call REFERENCE,paired,"$(R1)" "$(R2)"))
$(eval $(call REFERENCE,trimmed,"$(T1)" "$(T2)"))
$(eval $(call REFERENCE,single,"$(R1)"))
$(eval $(call REFERENCE,tiny,"$(TINY)"))
$(WORK)/bwa-xb.norm: $(WORK)/index.ok
	timeout "$(MPIBWA_TEST_TIMEOUT)" "$(BWA)" mem -u -t "$(MPIBWA_TEST_THREADS)" "$(REF)" "$(R1)" "$(R2)" > "$(WORK)/bwa-xb.sam" 2> "$(WORK)/bwa-xb.log"
	awk -f "$(NORMALIZE)" "$(WORK)/bwa-xb.sam" | sort > "$@"
	grep -q 'XB:Z:' "$(WORK)/bwa-xb.sam"

# Match chunking when checking shared-memory mode: changing chunk size can
# change BWA's choice among equally scoring alignments.
$(WORK)/bwa-core-multichunk.norm: $(WORK)/index.ok
	mkdir -p "$(WORK)/core-multichunk"
	timeout "$(MPIBWA_TEST_TIMEOUT)" "$(MPIEXEC)" -n 1 "$(MPIBWA)" mem -t "$(MPIBWA_TEST_THREADS)" -z core -K 50000 -o "$(WORK)/core-multichunk/output" "$(REF)" "$(R1)" > "$(WORK)/core-multichunk.log" 2>&1
	awk -f "$(NORMALIZE)" "$(WORK)/core-multichunk/output.sam" | sort > "$@"

# Compare paired and trimmed shared mode against a one-rank core-mode run.
define CORE_PAIRED_REFERENCE
$(WORK)/bwa-core-$(1)-multichunk.norm: $(WORK)/index.ok
	mkdir -p "$$(WORK)/core-$(1)-multichunk"
	timeout "$$(MPIBWA_TEST_TIMEOUT)" "$$(MPIEXEC)" -n 1 "$$(MPIBWA)" mem -t "$$(MPIBWA_TEST_THREADS)" -z core -K 50000 -o "$$(WORK)/core-$(1)-multichunk/output" "$$(REF)" $(2) > "$$(WORK)/core-$(1)-multichunk.log" 2>&1
	awk -f "$$(NORMALIZE)" "$$(WORK)/core-$(1)-multichunk/output.sam" | sort > "$$@"
	test "$$$$(wc -l < "$$@")" -ge $(3)
endef
$(eval $(call CORE_PAIRED_REFERENCE,paired,"$(R1)" "$(R2)",20000))
$(eval $(call CORE_PAIRED_REFERENCE,trimmed,"$(T1)" "$(T2)",19206))

# Verify every primary mate, high-confidence mappings, and exact normalized
# records against the one-rank reference.
$(WORK)/trimmed-input.ids:
	{ awk 'NR % 4 == 1 { sub(/^@/, "", $$1); print $$1 "\t1" }' "$(T1)"; \
	  awk 'NR % 4 == 1 { sub(/^@/, "", $$1); print $$1 "\t2" }' "$(T2)"; } | sort > "$@"

$(WORK)/trimmed-core.high: $(WORK)/bwa-core-trimmed-multichunk.norm
	awk -v mode=high -f "$(TRIM_SIGNATURES)" "$<" | sort > "$@"
	test "$$(wc -l < "$@")" -gt 0

define TRIM_SHARED_CASE
CASE_TARGETS += $(WORK)/$(1).ok
$(WORK)/$(1).ok: $(WORK)/trimmed-input.ids $(WORK)/trimmed-core.high
	mkdir -p "$$(WORK)/$(1)"
	timeout "$$(MPIBWA_TEST_TIMEOUT)" "$$(MPIEXEC)" -n "$$(MPIBWA_TEST_RANKS)" "$(2)" mem -t "$$(MPIBWA_TEST_THREADS)" -z shared -K 50000 -o "$$(WORK)/$(1)/output" "$$(REF)" "$$(T1)" "$$(T2)" > "$$(WORK)/$(1).log" 2>&1
	cat $(3) | awk -v mode=ids -f "$$(TRIM_SIGNATURES)" | sort > "$$(WORK)/$(1).ids"
	cmp "$$(WORK)/trimmed-input.ids" "$$(WORK)/$(1).ids"
	cat $(3) | awk -v mode=high -f "$$(TRIM_SIGNATURES)" | sort > "$$(WORK)/$(1).high"
	cmp "$$(WORK)/trimmed-core.high" "$$(WORK)/$(1).high"
	cat $(3) | awk -f "$$(NORMALIZE)" | sort > "$$(WORK)/$(1).norm"
	cmp "$$(WORK)/bwa-core-trimmed-multichunk.norm" "$$(WORK)/$(1).norm"
	@echo "PASS $(1): primary mates and normalized alignments"
	touch "$$@"
endef

# Reproduce a final read that closes the last chunk exactly. Compare using the
# same chunk size because alignment tie-breaking can vary with chunking.
$(WORK)/bwa-tiny-boundary.norm: $(WORK)/index.ok
	mkdir -p "$(WORK)/tiny-boundary-reference"
	timeout "$(MPIBWA_TEST_TIMEOUT)" "$(MPIEXEC)" -n 1 "$(MPIBWA)" mem -t 2 -K 500 -z shared -o "$(WORK)/tiny-boundary-reference/output" "$(REF)" "$(TINY)" > "$(WORK)/tiny-boundary-reference.log" 2>&1
	awk -f "$(NORMALIZE)" "$(WORK)/tiny-boundary-reference/output.sam" | sort > "$@"
	test "$$(wc -l < "$@")" -eq 10

# $(1) label, $(2) program, $(3) inputs, $(4) flags, $(5) reference,
# $(6) output files, $(7) ranks, $(8) threads.
define CASE
CASE_TARGETS += $(WORK)/$(1).ok
$(WORK)/$(1).ok: $(WORK)/bwa-$(5).norm
	mkdir -p "$$(WORK)/$(1)"
	timeout "$$(MPIBWA_TEST_TIMEOUT)" "$$(MPIEXEC)" -n "$(7)" "$(2)" mem -t "$(8)" $(4) -o "$$(WORK)/$(1)/output" "$$(REF)" $(3) > "$$(WORK)/$(1).log" 2>&1
	$(if $(findstring -g,$(4)),gzip -t "$$(WORK)/$(1)"/*.gz)
	$(if $(findstring -g,$(4)),gzip -cd $(6),cat $(6)) | awk -f "$$(NORMALIZE)" | sort > "$$(WORK)/$(1).norm"
	cmp "$$(WORK)/bwa-$(5).norm" "$$(WORK)/$(1).norm"
	@echo "PASS $(1): $$$$(wc -l < "$$(WORK)/$(1).norm") records"
	touch "$$@"
endef
$(eval $(call CASE,mpi-paired,$(MPIBWA),"$(R1)" "$(R2)",,paired,"$(WORK)/mpi-paired/output.sam",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,mpi-xb,$(MPIBWA),"$(R1)" "$(R2)",-u,xb,"$(WORK)/mpi-xb/output.sam",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,chr-xb,$(BYCHR),"$(R1)" "$(R2)",-u,xb,"$(WORK)/chr-xb/chr19.sam" "$(WORK)/chr-xb/chr20.sam" "$(WORK)/chr-xb/chr21.sam" "$(WORK)/chr-xb/unmapped.sam",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,mpi-paired-bgzf,$(MPIBWA),"$(R1)" "$(R2)",-g,paired,"$(WORK)/mpi-paired-bgzf/output.gz",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,mpi-trimmed,$(MPIBWA),"$(T1)" "$(T2)",-g,trimmed,"$(WORK)/mpi-trimmed/output.gz",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,chr-paired,$(BYCHR),"$(R1)" "$(R2)",,paired,"$(WORK)/chr-paired/chr19.sam" "$(WORK)/chr-paired/chr20.sam" "$(WORK)/chr-paired/chr21.sam" "$(WORK)/chr-paired/unmapped.sam",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,mpi-paired-2r4t,$(MPIBWA),"$(R1)" "$(R2)",,paired,"$(WORK)/mpi-paired-2r4t/output.sam",2,4))
$(eval $(call CASE,chr-paired-2r4t,$(BYCHR),"$(R1)" "$(R2)",,paired,"$(WORK)/chr-paired-2r4t/chr19.sam" "$(WORK)/chr-paired-2r4t/chr20.sam" "$(WORK)/chr-paired-2r4t/chr21.sam" "$(WORK)/chr-paired-2r4t/unmapped.sam",2,4))
$(eval $(call CASE,chr-paired-bgzf,$(BYCHR),"$(R1)" "$(R2)",-g,paired,"$(WORK)/chr-paired-bgzf/chr19.gz" "$(WORK)/chr-paired-bgzf/chr20.gz" "$(WORK)/chr-paired-bgzf/chr21.gz" "$(WORK)/chr-paired-bgzf/unmapped.gz",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,chr-trimmed,$(BYCHR),"$(T1)" "$(T2)",-g,trimmed,"$(WORK)/chr-trimmed/chr19.gz" "$(WORK)/chr-trimmed/chr20.gz" "$(WORK)/chr-trimmed/chr21.gz" "$(WORK)/chr-trimmed/unmapped.gz",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,chr-single-bgzf,$(BYCHR),"$(R1)",-g,single,"$(WORK)/chr-single-bgzf/chr19.gz" "$(WORK)/chr-single-bgzf/chr20.gz" "$(WORK)/chr-single-bgzf/chr21.gz" "$(WORK)/chr-single-bgzf/unmapped.gz",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,chr-single-sam,$(BYCHR),"$(R1)",,single,"$(WORK)/chr-single-sam/chr19.sam" "$(WORK)/chr-single-sam/chr20.sam" "$(WORK)/chr-single-sam/chr21.sam" "$(WORK)/chr-single-sam/unmapped.sam",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,mpi-single-sam,$(MPIBWA),"$(R1)",,single,"$(WORK)/mpi-single-sam/output.sam",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,mpi-single-bgzf,$(MPIBWA),"$(R1)",-g,single,"$(WORK)/mpi-single-bgzf/output.gz",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
# Force several chunks so multiple ranks access the shared index concurrently.
$(eval $(call CASE,mpi-shared-multichunk,$(MPIBWA),"$(R1)",-z shared -K 50000,core-multichunk,"$(WORK)/mpi-shared-multichunk/output.sam",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,chr-shared-multichunk,$(BYCHR),"$(R1)",-z shared -K 50000,core-multichunk,"$(WORK)/chr-shared-multichunk/chr19.sam" "$(WORK)/chr-shared-multichunk/chr20.sam" "$(WORK)/chr-shared-multichunk/chr21.sam" "$(WORK)/chr-shared-multichunk/unmapped.sam",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,mpi-shared-paired,$(MPIBWA),"$(R1)" "$(R2)",-z shared -K 50000,core-paired-multichunk,"$(WORK)/mpi-shared-paired/output.sam",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,chr-shared-paired,$(BYCHR),"$(R1)" "$(R2)",-z shared -K 50000,core-paired-multichunk,"$(WORK)/chr-shared-paired/chr19.sam" "$(WORK)/chr-shared-paired/chr20.sam" "$(WORK)/chr-shared-paired/chr21.sam" "$(WORK)/chr-shared-paired/unmapped.sam",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call TRIM_SHARED_CASE,mpi-shared-trimmed,$(MPIBWA),"$(WORK)/mpi-shared-trimmed/output.sam"))
$(eval $(call TRIM_SHARED_CASE,chr-shared-trimmed,$(BYCHR),"$(WORK)/chr-shared-trimmed/chr19.sam" "$(WORK)/chr-shared-trimmed/chr20.sam" "$(WORK)/chr-shared-trimmed/chr21.sam" "$(WORK)/chr-shared-trimmed/unmapped.sam"))
$(eval $(call CASE,mpi-tiny,$(MPIBWA),"$(TINY)",-g,tiny,"$(WORK)/mpi-tiny/output.gz",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,chr-tiny,$(BYCHR),"$(TINY)",-g,tiny,"$(WORK)/chr-tiny/chr19.gz" "$(WORK)/chr-tiny/chr20.gz" "$(WORK)/chr-tiny/chr21.gz" "$(WORK)/chr-tiny/unmapped.gz",$(MPIBWA_TEST_RANKS),$(MPIBWA_TEST_THREADS)))
$(eval $(call CASE,mpi-tiny-boundary,$(MPIBWA),"$(TINY)",-K 500 -z shared,tiny-boundary,"$(WORK)/mpi-tiny-boundary/output.sam",2,2))
$(eval $(call CASE,chr-tiny-boundary,$(BYCHR),"$(TINY)",-K 500 -z shared,tiny-boundary,"$(WORK)/chr-tiny-boundary/chr19.sam" "$(WORK)/chr-tiny-boundary/chr20.sam" "$(WORK)/chr-tiny-boundary/chr21.sam" "$(WORK)/chr-tiny-boundary/unmapped.sam",2,2))
$(eval $(call CASE,stress-mpi,$(MPIBWA),"$(TINY)",-g,tiny,"$(WORK)/stress-mpi/output.gz",1,16))
$(eval $(call CASE,stress-chr,$(BYCHR),"$(TINY)",-g,tiny,"$(WORK)/stress-chr/chr19.gz" "$(WORK)/stress-chr/chr20.gz" "$(WORK)/stress-chr/chr21.gz" "$(WORK)/stress-chr/unmapped.gz",1,16))

# BWA does not have -f. Check fixmate output across rank counts and ensure
# that both runs have the expected total number of alignment records.
$(WORK)/fixmate-one.norm: $(WORK)/bwa-paired.norm
	mkdir -p "$(WORK)/fixmate-one"
	timeout "$(MPIBWA_TEST_TIMEOUT)" "$(MPIEXEC)" -n 1 "$(BYCHR)" mem -t "$(MPIBWA_TEST_THREADS)" -f -o "$(WORK)/fixmate-one/output" "$(REF)" "$(R1)" "$(R2)" > "$(WORK)/fixmate-one.log" 2>&1
	cat "$(WORK)/fixmate-one/chr19.sam" "$(WORK)/fixmate-one/chr20.sam" "$(WORK)/fixmate-one/chr21.sam" "$(WORK)/fixmate-one/unmapped.sam" | awk -f "$(NORMALIZE)" | sort > "$@"
	test "$$(wc -l < "$@")" -eq "$$(wc -l < "$(WORK)/bwa-paired.norm")"

$(WORK)/fixmate-multi.ok: $(WORK)/fixmate-one.norm
	mkdir -p "$(WORK)/fixmate-multi"
	timeout "$(MPIBWA_TEST_TIMEOUT)" "$(MPIEXEC)" -n "$(MPIBWA_TEST_RANKS)" "$(BYCHR)" mem -t "$(MPIBWA_TEST_THREADS)" -f -o "$(WORK)/fixmate-multi/output" "$(REF)" "$(R1)" "$(R2)" > "$(WORK)/fixmate-multi.log" 2>&1
	cat "$(WORK)/fixmate-multi/chr19.sam" "$(WORK)/fixmate-multi/chr20.sam" "$(WORK)/fixmate-multi/chr21.sam" "$(WORK)/fixmate-multi/unmapped.sam" | awk -f "$(NORMALIZE)" | sort > "$(WORK)/fixmate-multi.norm"
	cmp "$(WORK)/fixmate-one.norm" "$(WORK)/fixmate-multi.norm"
	awk -F '\t' '!/^@/ { n=0; for (i=12; i<=NF; i++) if ($$i ~ /^MQ:/) n++; if (n>1) exit 1 }' "$(WORK)/fixmate-multi/chr19.sam" "$(WORK)/fixmate-multi/chr20.sam" "$(WORK)/fixmate-multi/chr21.sam" "$(WORK)/fixmate-multi/unmapped.sam"
	@echo "PASS fixmate rank consistency"
	touch "$@"

$(WORK)/alt-overlong.ok: $(WORK)/index.ok
	mkdir -p "$(WORK)/alt-overlong"
	for ext in ann amb bwt pac sa; do ln -s "$(REF).$$ext" "$(WORK)/alt-overlong/ref.$$ext"; done
	awk 'BEGIN { for (i=0; i<1100; i++) printf "A"; print "" }' > "$(WORK)/alt-overlong/ref.alt"
	if timeout "$(MPIBWA_TEST_TIMEOUT)" "$(IDX)" "$(WORK)/alt-overlong/ref" > "$(WORK)/alt-overlong.log" 2>&1; then echo "Expected an error for the overlong ALT name"; exit 1; fi
	grep -q 'sequence name longer than' "$(WORK)/alt-overlong.log"
	@echo "PASS overlong ALT name"
	touch "$@"

.PHONY: all
all: $(CASE_TARGETS) $(WORK)/fixmate-multi.ok $(WORK)/alt-overlong.ok
	@echo "All integration checks passed."
