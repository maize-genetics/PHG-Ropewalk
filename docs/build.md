# Building a pangenome index: `build`, `ssa`, `.len.gz`, `merge`, `check_index.sh`

This page covers making the index that every other command reads, adding genomes to it later, and checking
it. For scale: 88 maize genome assemblies (196.0 Gb in total, 2.2 Gb on average) compress 18.5-fold to a 10.6 GB
BWT file, and another 17.1 GB of support files allow fast access to the pangenome
([measured sizes](#measured-run-times-memory-and-disk)). The lift file, which most of the added commands also need,
has its own page: [lift.md](lift.md).

## What an index is

An index is a set of files with one common name (`pan` below). Keep them together and never mix files from
two builds.

| File | What it is | Made by | Needed by |
|---|---|---|---|
| `pan.fmr` | dynamic BWT: genomes can be added to it | `build -bo` | `build -i` (adding genomes) |
| `pan.fmd` | static BWT used for searching (faster to load; can be memory-mapped with `-M`) | `build -do`, or `build -i pan.fmr -do` | every search command |
| `pan.fmd.ssa` | turns a match into a position (a sampled suffix array) | `ssa` | anything that reports positions: `refmap`, `chain`, `lift`, `build-extract-index`, `extract`, `asmqc-idx`, `sw` PAF, `mem -p` |
| `pan.fmd.len.gz` | contig names and lengths, tab-separated, gzipped, **in the order the genomes were added** | a one-line script (below) | the same commands as `.ssa` |
| `pan.k50_s200.lift` | anchors from every assembly to the reference | `lift` ([lift.md](lift.md)) | `refmap`, `chain --lift`, `asmqc`, `extract --lift` |
| `pan.fmd.isa` (optional) | position lookup that lets `extract` jump to any position of any genome (a sampled inverse suffix array) | `build-extract-index` ([extract.md](extract.md); old name `isa`) | `extract`, `asmqc-idx` (both rebuild it in memory at the start of every run if absent) |

Each contig is stored on both strands, so contig *i* (0-based, in `.len.gz` order) is sequence 2*i* in the BWT
and its reverse complement is 2*i*+1.

## Naming rules (read before building)

- **One FASTA per assembly, contigs named `<Assembly>_<contig>`** (for example `B73_chr1`, `Oh43_chr1`). Every
  command treats the text before the first `_` as the assembly (also called taxon or gamete), so assembly
  names must not contain `_`.
- **The reference is chosen by name prefix** (`--ref-prefix=B73`): every contig whose name starts with that text
  is reference. No other assembly name may start with the reference's name (`B73` and `B73x` cannot share an
  index).
- **An assembly cannot be removed from an index**, only added. Screen candidates first with `asmqc-fa`
  ([asmqc-guide.md](asmqc-guide.md)).
- Sequence lines may contain only `A`, `C`, `G`, `T` and `N` (either case). Other IUPAC codes or stray text stop
  the build part-way; the skill's `build_index.sh` checks for this before it starts.

## Step by step

```sh
# 1. rename contigs to <Assembly>_<contig> (one file per assembly; headers like ">chr1 ...")
for a in B73 Oh43 Mo17; do sed "s/^>\([^[:space:]]*\).*/>${a}_\1/" $a.fa > ${a}_renamed.fa; done

# 2. BWT: all at once ...
phg-ropewalk build -t 16 -do pan.fmd B73_renamed.fa Oh43_renamed.fa Mo17_renamed.fa
#    ... or one assembly at a time (lets a stopped build resume, and keeps pan.fmr for later additions)
phg-ropewalk build -t 16 -bo pan.fmr B73_renamed.fa
for a in Oh43 Mo17; do phg-ropewalk build -t 16 -i pan.fmr -bo tmp.fmr ${a}_renamed.fa && mv tmp.fmr pan.fmr; done
phg-ropewalk build -i pan.fmr -do pan.fmd

# 3. names + lengths, in the same order as the build
cat B73_renamed.fa Oh43_renamed.fa Mo17_renamed.fa | seqtk comp | cut -f1,2 | gzip > pan.fmd.len.gz
#    (no seqtk: awk '/^>/{if(n!="")print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}END{print n"\t"l}')

# 4. position samples that turn a match into a position (a sampled suffix array; one per 2^8 = 256 bases)
phg-ropewalk ssa -t 16 -s 8 -o pan.fmd.ssa pan.fmd

# 5. lift (see lift.md) and, optionally, the position lookup for extract (see extract.md)
phg-ropewalk lift --ref-prefix=B73 -k 50 -s 200 -t 16 -o pan.k50_s200.lift pan.fmd B73_renamed.fa
phg-ropewalk build-extract-index pan.fmd
```

One `build` over all FASTAs and one-at-a-time additions give the same index (checked on test data by the
skill's scripts, which are byte-identical to these commands).

**Scripted, resumable version.** The Claude Code skill in this repository has scripts that do all of the above
with input checks and resume after a crash: `.claude/skills/phg-ropewalk/scripts/build_index.sh KEYFILE REF_NAME
OUT_PREFIX THREADS` (keyfile = one `fasta<TAB>name` line per assembly, reference first). They are plain bash
and can be run without Claude; see [the skill's building notes](../.claude/skills/phg-ropewalk/references/building.md).

## Adding assemblies to an existing index

```sh
phg-ropewalk build -t 16 -i pan.fmr -bo pan2.fmr New1_renamed.fa New2_renamed.fa   # or -i pan.fmd
phg-ropewalk build -i pan2.fmr -do pan2.fmd
( gzip -cd pan.fmd.len.gz; cat New1_renamed.fa New2_renamed.fa | seqtk comp | cut -f1,2 ) | gzip > pan2.fmd.len.gz
phg-ropewalk ssa -t 16 -s 8 -o pan2.fmd.ssa pan2.fmd
phg-ropewalk lift --ref-prefix=B73 -k 50 -s 200 -t 16 -o pan2.k50_s200.lift pan2.fmd B73_renamed.fa
```

New assemblies go after the existing ones. The suffix array and the lift must be rebuilt for the whole index,
so adding is not much faster than the last steps of a full build. Keep the old index until the new one checks
out. Anything tied to the set or order of assemblies (for example a GRITS model trained on a fixed founder
panel) will not work with the new index. Scripted: `.claude/skills/phg-ropewalk/scripts/add_assembly.sh`.

`phg-ropewalk merge` joins whole FMR files instead (`merge -t 8 -o out.fmr base.fmr other1.fmr ...`).

## Checking an index: `check_index.sh`

```sh
.claude/skills/phg-ropewalk/scripts/check_index.sh pan.fmd B73 pan.k50_s200.lift
```

It prints PASS / WARN / FAIL lines for: the files exist and the `.ssa`, `.len.gz` and lift are not older than
the `.fmd`; `phg-ropewalk stat` agrees with `.len.gz` (two sequences per contig, same total length); every contig is
`<Assembly>_<contig>`, names are unique, the reference is present and first, and no other assembly name starts
with it; a table of assemblies with contig counts and Mb. With a lift it also reads a 150 bp piece of the
reference and of the last assembly back out with `extract` and places them with `refmap`: the reference piece
must come back `EXACT` at its own position (`SMOKE=0` skips this; it loads the index).

> On develop the script can stop with exit status 141 on an index with a large `.len.gz` (a `head -1` under
> `set -o pipefail`; seen on a 112-assembly index whose files were fine). A fix is open in PR #14.

By hand: `phg-ropewalk stat -M pan.fmd` (sequences, symbols, base counts) and
`gzip -cd pan.fmd.len.gz | cut -f1 | sed 's/_.*//' | uniq -c` (contigs per assembly, in index order).

## Options

From `phg-ropewalk <command>` with no arguments.

### `build`

| Option | Meaning [default] |
|---|---|
| `-m NUM` | batch size [7G] |
| `-t INT` | total number of threads [4] |
| `-p INT` | threads for sais; runs sais and merging together (more RAM) [0] |
| `-l INT` | leaf block size in the B+-tree [512] |
| `-n INT` | maximum children per internal node [64] |
| `-2` | use the ropebwt2 algorithm (libsais by default) |
| `-s` | build the BWT in reverse lexicographical order (RLO; forces `-2`) |
| `-r` | build the BWT in RCLO (forces `-2`) |
| `-i FILE` | read an existing index from FILE and add to it |
| `-L` | one sequence per line in the input |
| `-F` | no forward strand |
| `-R` | no reverse strand |
| `-o FILE` | output file [stdout] |
| `-d` | write the FMD (fermi-delta) format |
| `-b` | write the FMR (ropebwt) format |
| `-e` | write the BRE format |
| `-T` | write the index in Newick format (debugging) |
| `-S FILE` | save the current index to FILE after each input file |

### `ssa`

| Option | Meaning [default] |
|---|---|
| `-t INT` | threads [4] |
| `-s INT` | keep one suffix-array value per 2^INT bases [8] |
| `-o FILE` | output [stdout] |

The `.ssa` is about 64·(*n*/2^*s* + *m*) bits, *n* = BWT length, *m* = number of sequences. A denser sample (`-s 6`)
makes `refmap` locate faster at the cost of memory; measurements in [refmap-speed.md](refmap-speed.md#memory).

### `merge`, `stat`, `get`, `plain2fmd`, `fa2line`

| Command | Usage and options |
|---|---|
| `merge` | `merge [-t INT threads, 1] [-o FILE output FMR] base.fmr other1.fmr ...` |
| `stat` | `stat [-M] idx.fmd`: basic statistics (`-M` memory-maps) |
| `get` | `get idx.fmd INT ...`: print the INT-th sequence of the BWT (contig *i* is 2*i*, see above) |
| `plain2fmd` | `plain2fmd [-o out.fmd] in.txt`: plain-text BWT to FMD (used with grlBWT, see the [README](../README.md#build)) |
| `fa2line` | `fa2line [-R no reverse strand] seq.fa ...`: FASTX to one sequence per line |

## Measured run times, memory and disk

All on one shared 64-core server (2 x 32-core AMD EPYC 9355), from the build logs. Other machines and genomes will
differ; time scales roughly with genome size.

| Index | Step | Threads | Wall time | Peak memory |
|---|---|---|---|---|
| maize, 88 assemblies (2.11-2.51 Gb each, 196.0 Gb in total) | add one assembly (`build -i ... -bo`), genomes 63-88 | 30 | 12-15 min each | 64.6 GB (peak of the whole adding run) |
| | `.fmr` to `.fmd` | 1 | ~1 min | |
| | `ssa -s 8` | 30 | 1 h 55 min | 23 GB |
| | `lift -k 50 -s 200` | 16 | 7 min 46 s | 31 GB |
| | `build-extract-index` | 1 | 18 s | |
| cassava, 112 assemblies (79.5 Gb in total) | add one assembly | 16 | 3 min 01 s mean (2:23-3:26), flat from the 2nd to the 112th | 17.3 GB (whole adding run) |
| | `.fmr` to `.fmd` | 1 | 14 s | 5.3 GB |
| | `ssa -s 8` | 32 | 44 min | 7.7 GB |
| | `lift -k 50 -s 200` | 32 | 1 min 23 s | 10.6 GB |
| | `build-extract-index` | 1 | 7 s | 0.45 GB |
| | whole build including checks | | 6 h 29 min | |
| maize, 6 NAM founders (13.25 GB FASTA), one `build -d -t20 -p20 -m60G` | `build` | 20 | 50 min 53 s | 42.5 GiB |
| | `ssa -s 8` | 20 | 14 min 43 s | 3.6 GiB |

Disk:

| Index | Bases (one strand) | `.fmd` | Fold | `.fmd.ssa` | `k50_s200.lift` | `.isa` | `.fmd.len.gz` | Support files | `.fmr` |
|---|---|---|---|---|---|---|---|---|---|
| maize, 88 assemblies | 195.97 Gb (2.23 Gb mean) | 10.62 GB | 18.5 | 12.25 GB | 4.30 GB | 0.58 GB | 0.5 MB | 17.13 GB | |
| cassava, 112 assemblies | 79.54 Gb (0.71 Gb mean) | 3.07 GB | 25.9 | 4.97 GB | 1.67 GB | 0.24 GB | 0.5 MB | 6.88 GB | 2.81 GB |
| maize, 6 NAM founders | | 2.63 GB | | 0.82 GB | | | | | |

GB = 10^9 bytes, Gb = 10^9 bases. Bases are the sum of the contig lengths in `.fmd.len.gz`; assemblies are
counted by name prefix. *Fold* = bases at 1 byte per base divided by the `.fmd` size. Every contig is stored on
both strands (`phg-ropewalk stat` reports twice the bases, plus one end marker per strand), so per stored base the
ratio is twice as high. *Support files* = `.ssa` + lift + `.isa` + `.len.gz`; the `.fmr` is needed only to add
assemblies later. The 88 maize FASTA files as downloaded (gzipped) total 57.3 GB, 5.4 times the `.fmd`; they
include 49.5 Mb of B73 unplaced scaffolds that are not in the index. Earlier versions of this page gave the maize
assemblies as "~2.1-2.4 Gb each"; the largest is 2.51 Gb.

Do not run several builds at the same time unless the machine has the memory for all of them.

## Building with grlBWT, and other build modes

The original ropebwt3 build modes (short reads with `-r`, concatenated small files, grlBWT for very large inputs)
are described in the original README text, reproduced in [the README](../README.md#build).
