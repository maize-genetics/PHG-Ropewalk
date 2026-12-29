# A tour: one index, then sequence, variant calls and read placements out of it

The idea of PHG-Ropewalk: build **one** index of all assemblies of a species, then answer questions from it instead of
keeping and re-aligning FASTA files. This page follows the toy pangenome in [`examples/`](examples/) through every
step, with the real-data command next to each. Everything below is what
[`examples/run.sh`](examples/run.sh) runs; its complete output is [`examples/run.out`](examples/run.out).

```sh
make
sh docs/examples/run.sh        # from the repository root
```

The toy: a 600 bp reference `B73_chr1` (flank A + flank B) and six assemblies (`Mo17`, `CML247`, `Ki3`, `Oh43`,
`Tx303`, `B97`) that carry a 500 bp insertion between A and B, at reference position 300. `Ki3` has a SNP inside the
insertion.

## 1. Build once

| Step | Toy (`run.sh`) | Real data |
|---|---|---|
| BWT | `build -d -o pangenome.fmd pangenome.fa` | `build -t 16 -do pan.fmd B73_renamed.fa Oh43_renamed.fa ...` (contigs named `<Assembly>_<contig>`, reference first) |
| position samples, to turn a match into a position (sampled suffix array) | `ssa -s8` | `ssa -t 16 -s 8` |
| names, lengths | `awk` (or `seqtk comp`) into `.len.gz` | the same, files in build order |
| lift | `lift --ref-prefix=B73 -k 31 -s 10` (tiny genome) | `lift --ref-prefix=B73 -k 50 -s 200 ... B73_renamed.fa` — **not the defaults** (`-k 100 -s 2000`) |
| position lookup for `extract` | `build-extract-index -b 6` | `build-extract-index` |

Details, run times and adding assemblies later: [build.md](build.md), [lift.md](lift.md).

## 2. Sequence out of the index

Any stretch of any assembly, by its own coordinates (0-based, half-open; `:-` for the reverse complement), or by
**reference** coordinates translated through the lift:

```
$ phg-ropewalk extract pangenome.fmd Oh43_chr1:290-320
>Oh43_chr1:290-320
TCTATTGACTTTCGTACCTTGGGGGTCGTT
$ phg-ropewalk extract --lift=pangenome.lift --lift-k=31 --ref-prefix=B73 --to=Oh43 --project-only pangenome.fmd B73_chr1:250-350
... B73_chr1  250  350  Oh43  Oh43_chr1  250  850  +  ok ...
```

B73's 100 bp around the insertion point are 600 bp in Oh43 (the insertion is inside); without `--project-only`
`extract` prints them. Real data: [extract.md](extract.md).

## 3. Variant calls straight from the index

`asmqc-idx` reads an assembly and the reference out of the index and calls SNPs and indels against the reference,
one gVCF per assembly (no FASTA and no whole-genome aligner):

```
$ mkdir -p gvcf
$ phg-ropewalk asmqc-idx --ref-prefix=B73 -k 31 -s 10 --min-span 100 --gvcf gvcf pangenome.fmd Oh43 Ki3 > qc.tsv
$ grep -v '^##' gvcf/Ki3.g.vcf        # (ALT shortened)
chr1  1    .  G  <NON_REF>                         ...  END=299
chr1  300  .  T  TTTCGTACCTTG...(501 bp),<NON_REF>  ...  ASM_Start=300;ASM_End=800
chr1  301  .  A  <NON_REF>                         ...  END=591
```

The insertion is one record at 300 (Ki3's SNP is part of the inserted allele); the reference blocks around it say
"same as the reference", and bases with no record are unknown. The toy needs small anchors and chains
(`-k 31 -s 10 --min-span 100`); on real data keep the defaults. How the calls compare with AnchorWave, and the
SNP-run screen for regions where forced alignments give false SNPs: [variant-calls.md](variant-calls.md).

## 4. Reads onto the reference, and the GRITS matrices

`refmap` finds each read in every assembly that carries it and reports a reference position, also for reads that
are absent from the reference (translated through the lift):

```
$ phg-ropewalk refmap --ref-prefix=B73 --max-occ=-1 --lift=pangenome.lift pangenome.fmd queries.fa
ins_query  150  PLACED  6  Mo17_chr1:+,CML247_chr1:+,...  B73_chr1  +  500  500  0    0
ref_query  150  EXACT   0  .                              B73_chr1  +  250  400  150  0
unrelated  120  UNPLACED 0 .                              .         .  .    .    .    .
```

`ins_query` is only in the six carriers (`PLACED`); `ref_query` is in the reference (`EXACT`). With `--ps4g`,
`--npy` and `--anchor-dist-npy` the same run writes the read-by-founder matrices GRITS reads: one row per
(reference bin, set of founders), here `0 chr1 0 1` for `ref_query` and `1,2,3,4,5,6 chr1 1 3` for the three
insertion reads. Every column is explained in [refmap.md](refmap.md).

**For GRITS, use the full option set and a `-k 50 -s 200` lift** ([refmap.md](refmap.md#grits)): refmap's
defaults leave every GRITS option off, and on simulated grape samples GRITS was right for 46.5% of haplotypes with
the defaults against 97.0% with the set. On the toy the GRITS projection options move the insertion reads from 500
to 278, next to the true insertion point 300 ([`examples/refmap.out`](examples/refmap.out)).

RNA-seq reads: `chain` instead of `refmap` ([chain.md](chain.md)); in `run.sh` it reports the insertion reads as
`pav:` (presence/absence) rows.

## 5. Haplotype diversity (original ropebwt3)

`hapdiv` counts, for each 101-mer of a query, the distinct alleles in the index and the haplotypes at each edit
distance ([original-commands.md](original-commands.md)). Run on B73's own sequence, the flanks are shared by all
seven genomes and the 101-mer across the insertion point by B73 alone.

## What is not there yet

Region-limited variant calls (`asmqc-idx` works on whole assemblies), multi-sample VCF or GWAS formats on standard
output, one `extract` call for all assemblies at once, and a direct "which assemblies share this allele" query.
