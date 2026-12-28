# PHG-Ropewalk releases

PHG-Ropewalk's own release notes. [`NEWS.md`](NEWS.md) is Heng Li's upstream ropebwt3 changelog, kept unchanged; it
ends at ropebwt3 3.10, the version PHG-Ropewalk is based on. How a release is made: [below](#making-a-release).

## PHG-Ropewalk 1.0 (2026-12-28)

First release (tag `phg-ropewalk-1.0`). `phg-ropewalk version` prints `PHG-Ropewalk 1.0 (based on ropebwt3 3.10-r281)`.

**Added over ropebwt3 3.10** (all original ropebwt3 commands are still there; [README](README.md), [docs](docs/README.md)):

- `lift`: anchors from every assembly to the reference ([docs/lift.md](docs/lift.md)).
- `refmap`: read placement on the reference through the pangenome, with PS4G and npy matrices for GRITS, paired-end
  reads (`--paired`), the GRITS read filters, and `--ed-stats` ([docs/refmap.md](docs/refmap.md)). Hits are sorted by
  default, so output no longer depends on the `ssa -s` rate; `--original-hit-order` reproduces the earlier order byte
  for byte; `--no-tsv` skips the per-read table for matrix-only runs. Joint locating of all copies and placing
  identical reads once cut CPU time 2-8 times on maize, grape and Tripsacum ([docs/refmap-speed.md](docs/refmap-speed.md)).
- `chain`: colinear chaining of SMEMs for RNA-seq, with PAV breakpoint anchoring and PS4G/npy output ([docs/chain.md](docs/chain.md)).
- `build-extract-index` and `extract`: sequence by coordinate straight from the index, optionally translated through
  the lift ([docs/extract.md](docs/extract.md)).
- `asmqc-fa`, `asmqc-idx`, `asmqc`: assembly QC against the reference, SNP/indel gVCFs (`--gvcf`, with ASM_Start /
  ASM_End), and the false-SNP-run screen in `scripts/genic-prescreen/` ([docs/variant-calls.md](docs/variant-calls.md),
  [docs/asmqc-guide.md](docs/asmqc-guide.md)).
- Panels above 64 assemblies: `lift`, PS4G gamete sets, `--paired` rescue and `--ed-stats` no longer stop at 64 (or 256)
  copies; tested on synthetic 100- and 300-assembly panels.
- Documentation (a page per command, [docs/tour.md](docs/tour.md) on a toy pangenome) and a Claude Code skill with
  index build, check and extension scripts ([.claude/skills/phg-ropewalk/](.claude/skills/phg-ropewalk/SKILL.md)).

**Coming from ropebwt3-phg.** The project is now PHG-Ropewalk, at <https://github.com/maize-genetics/PHG-Ropewalk>.
The command `ropebwt3` is now `phg-ropewalk`, with no `ropebwt3` binary, symlink or alias: update scripts (a `sed`
line is in the [README](README.md)). `isa` is now `build-extract-index` and `asmqc-idx --isa` is now
`--extract-index`; both old names still work as undocumented aliases. Other subcommands, options, file formats
and file names (including `.fmd.isa`) are unchanged, and existing indexes and lifts still work. The skill scripts
read `PHG_ROPEWALK` (`ROPEBWT3` still works).

**Known limitations.**

- Lift files built before the 64-assembly fix, on panels of more than 64 assemblies (88-assembly maize, 112-assembly
  cassava), lack anchors: rebuild them; results made with them change if re-run. Panels of 64 or fewer are unaffected.
- `asmqc-idx` works on whole assemblies only (no region); calls come only from chains on the matching chromosome, so
  contig-level assemblies without chromosome names get none ([docs/variant-calls.md](docs/variant-calls.md),
  [docs/asmqc-guide.md](docs/asmqc-guide.md)).
- Not there yet: multi-sample VCF or GWAS formats, one `extract` call for all assemblies, an allele-sharing query
  ([docs/tour.md](docs/tour.md)). `--ed-stats` is slow (5.3x the refmap wall time, measured before the speed work; [docs/refmap.md](docs/refmap.md)).
- Locating is still the largest share of `refmap` time (55-70%); `refmap --walk` and `--kmer` are deprecated.

**Build.** `git clone https://github.com/maize-genetics/PHG-Ropewalk && cd PHG-Ropewalk && make` (gcc and zlib;
`make omp=0` without OpenMP); `make test` runs the tests. x86-64 and ARM both build.

## Making a release

1. Set `PRW_VERSION` in `rb3priv.h` (the only place the version is defined).
2. Add a `## PHG-Ropewalk <version> (<date>)` entry at the top of this file, and update the version in the README
   ("The current release is ...").
3. Merge `develop` into `master`. On pull requests into `master`, CI checks that the three agree.
4. On the push to `master`, `.github/workflows/release.yml` builds and tests, then creates the annotated tag
   `phg-ropewalk-<version>` and a GitHub release with this file's entry as its notes (plus a Linux x86-64 binary).
   If the tag already exists it does nothing, so merges without a version bump never release again.
