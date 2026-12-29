#!/bin/sh
# End to end on a tiny pangenome: build an index once, then get sequence, variant calls and read
# placements out of it. Run from the repository root after building the tool (`make`; `make omp=0`
# on macOS without OpenMP). The output of this script is in docs/examples/run.out
# (`sh docs/examples/run.sh > docs/examples/run.out` regenerates it; `make test` checks it).
#
# pangenome.fa: the reference B73_chr1 (600 bp = flank A + flank B) and six assemblies (Mo17, CML247,
# Ki3, Oh43, Tx303, B97), each = A + a 500 bp insertion + B; Ki3 has one SNP in the insertion.
# queries.fa: five reads (see docs/refmap.md#walk-through-a-toy-pangenome).
# Generated files go next to the inputs, in docs/examples/ (ignored by git).
set -e

RB=./phg-ropewalk
DIR=docs/examples
IDX=$DIR/pangenome.fmd

# ---- 1. build once --------------------------------------------------------------------------------
# BWT (FMD format), sampled suffix array, names + lengths. On real data: docs/build.md.
$RB build -d -o "$IDX" "$DIR/pangenome.fa" 2>/dev/null
$RB ssa -s8 -o "$IDX.ssa" "$IDX" 2>/dev/null
#    seqtk works too: `seqtk comp pangenome.fa | cut -f1,2 | gzip > pangenome.fmd.len.gz`
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}
     END{if(n)print n"\t"l}' "$DIR/pangenome.fa" | gzip > "$IDX.len.gz"
# The lift (every assembly -> reference). The toy needs a small k and stride; on real genomes use
# -k 50 -s 200 (NOT the defaults -k 100 -s 2000; docs/lift.md) and give the reference FASTA only.
$RB lift --ref-prefix=B73 -k 31 -s 10 -o "$DIR/pangenome.lift" "$IDX" "$DIR/pangenome.fa" 2>/dev/null
# The position lookup for extract (a sampled inverse suffix array, .isa; optional: without it extract and
# asmqc-idx rebuild it in memory at the start of every run).
$RB build-extract-index -b 6 -o "$IDX.isa" "$IDX" 2>/dev/null

# ---- 2. sequence out of the index (no FASTA needed) ------------------------------------------------
echo "# extract: Oh43_chr1 [290,320) in Oh43's own coordinates (0-based, half-open), and its reverse complement"
$RB extract "$IDX" Oh43_chr1:290-320 Oh43_chr1:290-320:- 2>/dev/null
echo "# extract --lift --project-only: where B73_chr1 [250,350) (across the insertion point 300) is in Oh43"
$RB extract --lift="$DIR/pangenome.lift" --lift-k=31 --ref-prefix=B73 --to=Oh43 --project-only "$IDX" B73_chr1:250-350 2>/dev/null
echo "# extract --lift: that sequence, from Oh43 (the 500 bp insertion included: 600 bp)"
$RB extract --lift="$DIR/pangenome.lift" --lift-k=31 --ref-prefix=B73 --to=Oh43 -w 100 "$IDX" B73_chr1:250-350 2>/dev/null

# ---- 3. variant calls straight from the index ------------------------------------------------------
# One gVCF per assembly into an existing directory. The toy's 600 bp reference needs small anchors and
# chains (-k 31 -s 10 --min-span 100); on real data keep the defaults (docs/variant-calls.md).
rm -rf "$DIR/gvcf"; mkdir -p "$DIR/gvcf"
echo "# asmqc-idx --gvcf: QC table, first 12 columns (all columns: docs/asmqc.md)"
$RB asmqc-idx --ref-prefix=B73 -k 31 -s 10 --min-span 100 -t 2 --gvcf "$DIR/gvcf" "$IDX" Oh43 Ki3 2>/dev/null | cut -f1-12
echo "# asmqc-idx --gvcf: Ki3.g.vcf without the ## header (ALT shortened here; Ki3's SNP is inside the inserted allele)"
grep -v '^##' "$DIR/gvcf/Ki3.g.vcf" | awk -F'\t' -v OFS='\t' '{ n = split($5, a, ","); if (length(a[1]) > 30) { a[1] = substr(a[1], 1, 12) "...(" length(a[1]) " bp)"; $5 = a[1]; for (i = 2; i <= n; ++i) $5 = $5 "," a[i] } print }'


# ---- 4. reads -> reference positions and the GRITS matrices -----------------------------------------
echo "# refmap --lift (columns: docs/refmap.md#the-per-read-table-standard-output)"
$RB refmap --ref-prefix=B73 --max-occ=-1 --lift="$DIR/pangenome.lift" "$IDX" "$DIR/queries.fa" 2>/dev/null
echo "# refmap --ps4g --npy --anchor-dist-npy: the PS4G file (without its #Command line)"
$RB refmap --ref-prefix=B73 --max-occ=-1 --lift="$DIR/pangenome.lift" --no-tsv \
	--ps4g="$DIR/queries.ps4g" --npy="$DIR/queries.npy" --anchor-dist-npy "$IDX" "$DIR/queries.fa" 2>/dev/null
grep -v '^#Command' "$DIR/queries.ps4g"
echo "# ... and the npy sidecars: rows (bins.tsv), columns (gametes.tsv), column blocks (layout.tsv)"
cat "$DIR/queries.npy.bins.tsv" "$DIR/queries.npy.gametes.tsv" "$DIR/queries.npy.layout.tsv"
echo "# npy: $(wc -c < "$DIR/queries.npy" | tr -d ' ') bytes; header: $(head -c 128 "$DIR/queries.npy" | tail -c 118 | tr -d '\n' | sed 's/ *$//')"

# ---- 5. RNA-seq style: chain a read's exact matches (here the same reads) ---------------------------
echo "# chain --lift"
$RB chain --ref-prefix=B73 --lift="$DIR/pangenome.lift" -l 31 "$IDX" "$DIR/queries.fa" 2>/dev/null

# ---- 6. haplotype diversity of the reference sequence (original ropebwt3 command) -------------------
echo "# hapdiv: per 101-mer of B73_chr1, every 50 bp (columns: docs/original-commands.md)"
awk 'NR<=11' "$DIR/pangenome.fa" > "$DIR/b73.fa"
$RB hapdiv "$IDX" "$DIR/b73.fa" 2>/dev/null

# ---- DEPRECATED, for comparison only: the old flank walk (brackets the breakpoint, no lift) --------
echo "# refmap --walk (DEPRECATED)"
$RB refmap --ref-prefix=B73 --walk "$IDX" "$DIR/queries.fa" 2>/dev/null
