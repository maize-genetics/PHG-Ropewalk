# Tests

Run everything with:

```
make test
```

from the repository root. This builds `phg-ropewalk` and the unit-test programs below, then runs them,
`run_integration.sh` and `run_asmqc.sh`. Every program prints `N passed, M failed` and exits non-zero
on a failure. For an AddressSanitizer build: `make clean && make asan=1 test`.

## Unit tests (no index files, no CLI)

| program | module | what it covers |
|---|---|---|
| `test_ps4g.c` | `ps4g.c` | gamete table, event accumulator (deduplication, no cap on the gamete set, 64-bit arena offsets), BED label reader, PS4G / `.npy` writers; two gameteSets in one bin stay two rows; `--npy-binary` |
| `test_hitcount.c` | `hitcount.c` | the atomic counter behind `--target-hits`, including a multi-threaded add test |
| `test_lift.c` | `lift.c` | the lift reference-position index, `--anchor-dist-npy` ternary/distance block, per-segment judgement of spliced (`chain`) reads |
| `test_pairing.c` | `pairing.c` | paired-end helpers: mate names, insert-size estimate, pair resolution (incl. the rescue median over more than 64 projections), event gametes, concordant hits, chain pairing |
| `test_extract.c` | `isa.c`, `snap.c`, lift projection | in-memory FM-index: `isa` entry points, extraction at every boundary and on both strands, `.isa` round trip, reference->assembly projection, the snap aligner |
| `test_errprof.c` | `errprof.c` | error-profile statistics (mixture fits on known histograms) |
| `test_edstats.c` | `edstats.c` | `--ed-stats` summaries, histograms, the `uint8` `.npy` header |
| `test_asmqc.c` | `asmqc.c` | gap cost, the ksw2 alignment against an independent DP, SNP-density classes, alignment of planted events, the anchor hash table (helpers are static, so the source is included) |

## End-to-end scripts

**`run_integration.sh`** builds the tiny pangenome in `docs/examples/` (the fixture of
`docs/examples/run.sh`) and several purpose-built fixtures, and runs the CLI end to end. Sections:

1-3 refmap TSV (golden rows), `--ps4g`/`--npy`/`--npy-binary`, `--label-bed`; 4 `--target-hits`
(at least the target, a prefix of the input, an early stop; the exact overshoot depends on scheduling
and is not checked); 5 `--lift`, `chain`, PAV anchoring; 6 `chain --anchor-dist-npy`; 7-10 chain
(contigs, `--support=best`, SA-sampling independence, `--dup-count`); 11-14 `--paired` for refmap, mem,
chain, sw; 15 `build-extract-index` (and its old name `isa`) + `extract` (incl. `--lift`, a simulated pangenome when numpy is available);
16 error-profile / span filters and edit mode; 17 `--ed-stats` / `--ed-hist`; 18 read filters and the
GRITS flag set; 19 locate paths (sorted hits, `--original-hit-order`, `--filter-early`, `--no-tsv`);
20 index loading with `-t` (regular file, process substitution, truncated file); 21 more than 256
located hits; 22 scale: 100- and 300-assembly fixtures (lift anchors in every assembly, PLACED
carriers, PS4G gamete sets, `--ed-stats`) — these fail if anything is capped at 64 or 256 copies.
Then, if `valgrind` is installed, a memory-safety pass over the main paths.

A `python3` with `numpy` enables deeper `.npy` checks (`verify_ps4g_npy.py`, the extract fixtures
`simulate_pangenome.py` / `check_extract_*.py`); without it those are skipped with a `SKIP:` note,
not failed. Same for `valgrind`.

**`run_asmqc.sh`** runs `asmqc` (lift mode), `asmqc-fa` and `asmqc-idx` on a synthetic
reference/assembly pair with planted events (`make_asmqc_fixture.py`: SNPs, small indels, a
replacement, large indels, an inversion, a translocation, a solo LTR), checks the QC table,
`--variants`, `--chains` and `--gvcf` (`check_asmqc_gvcf.py`), and smoke-tests
`scripts/asmqc_summary.py`.

Fixture generators: `make_pe_fixture.py`, `make_err_fixture.py`, `make_edit_fixture.py`,
`make_homology_fixture.py`, `make_asmqc_fixture.py`, `simulate_pangenome.py`.

Outputs land in `test/output/`, `test/tmp/` and `test/tmp_asmqc/` (gitignored); `make clean` removes
them along with the build artifacts.
