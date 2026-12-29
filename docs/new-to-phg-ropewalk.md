# New to PHG-Ropewalk or ropebwt3?

This page explains the words used in the rest of the documentation. You need to know what a genome assembly, a SNP
and a FASTA file are. You do not need any computer science.

## The idea

Genomes of one species are mostly the same sequence, repeated with small differences. PHG-Ropewalk packs all of
them into one **index**. Shared sequence takes up almost no extra space, so 88 maize assemblies fit in a 10.6 GB
file, plus 17.1 GB of helper files. Once the index is built, you can put a question to all the genomes at once, without
opening their FASTA files. PHG-Ropewalk is built on ropebwt3, a program by Heng Li, and adds tools for plant pangenomes.

## The genomes

- **Assembly**: the genome sequence of one line or individual, for example Oh43. You give one FASTA file per
  assembly.
- **Pangenome**: all the assemblies you put in the index, taken together.
- **Reference**: the one assembly whose coordinates you use to report results, for example B73. You choose it.
- **Founder**: a parent line of a breeding population. In the pages about GRITS, a tool that works out which founder
  each piece of a sample's genome came from, "founder" usually means a non-reference assembly in the index.

## The index: BWT and FM-index (`pan.fmd`)

**BWT** (Burrows-Wheeler transform) is a way to reorder the letters of all the genomes. Each letter is filed by the
sequence that comes right after it. Genomes that share a sequence usually share the letter before it too, so equal
letters end up side by side. A long run of the same letter is cheap to store: "8C" instead of "CCCCCCCC".

The sequence can be rebuilt exactly, as A, C, G, T and N. Two things are not kept: lower-case (soft-masked) letters
come back as capitals, and ambiguity codes such as R or Y come back as N. Keep your original FASTA files if you need
those.

![Three nearly identical toy genomes and their BWT, which has long runs of equal letters](diagrams/bwt-toy-example.svg)

**FM-index** is the BWT plus small counting tables. The tables let the program find a piece of sequence in all the
genomes without unpacking them. When these pages say "the index" or `pan.fmd`, this is what they mean. (`pan` is just
an example name.)

*Why you care:* this is the main file, and every search uses it. It holds both strands of every sequence, so you
do not need to search for the reverse complement separately. The `build` command makes it.

## From a match to a position: the SSA (`pan.fmd.ssa`)

The index alone can tell you **that** a sequence occurs and **how many times**. It does not directly tell you
**where**: which assembly, which chromosome, which position.

A **suffix array** is the full list of those positions, one for every letter in the index. That list would be huge.
The **SSA** (sampled suffix array) keeps only some of them, by default about one in 256. It is like a long road with
a marker only every so often. To find out where you are, you walk back to the last marker and count your steps.
The program does the same.

*Why you care:* any command that reports where a read matches needs this file. More markers give faster answers
but a bigger file. For the 88 maize assemblies it is 12.2 GB, larger than the index itself. The `ssa` command makes it.

## From a position to sequence: the ISA (`pan.fmd.isa`)

The **ISA** (inverse suffix array) works in the opposite direction. You give a position in a genome, and it tells the
program where to start reading in the index. PHG-Ropewalk keeps a starting point about every 4,000 bases. These pages
also call this file the **extract index** or the **position lookup**.

*Why you care:* it lets `extract` quickly give you the sequence of any region of any assembly, with no FASTA file.
It is small (0.58 GB for the 88 maize assemblies) and optional. Without it, `extract` rebuilds it in memory on every
run, which takes about 21 seconds on that index. The `build-extract-index` command makes it. The command used to be
called `isa`.

![The SSA turns a match into a position; the ISA turns a position into sequence](diagrams/ssa-isa-lookup.svg)

## From any assembly to the reference: the lift (`pan.k50_s200.lift`)

The same gene sits at different positions in different assemblies. The **lift** is a table of **anchors**: short
sequences that occur exactly once in the reference and are also found in other assemblies. Each anchor
pairs a position in an assembly with the matching position in the reference. Between anchors, the program works out
the position from the anchors nearby.

*Why you care:* results from all assemblies can be reported in one set of coordinates. If a piece of sequence is
missing from the reference, its reference position is an estimate based on anchors around it. The `lift` command makes
the file (4.3 GB for the 88 maize assemblies). Always give it `-k 50 -s 200`, as explained in [lift.md](lift.md).
The file does not record the `-k` value, so you must then give `extract` the option `--lift-k=50` (see
[extract.md](extract.md#how-a-reference-interval-is-translated-into-a-founder---lift)).

## Names and lengths (`pan.fmd.len.gz`)

A small list of every sequence name and its length, in the order the genomes were added. It lets the program print
`Oh43_chr1` instead of a number. You make it with a one-line command, shown in
[build.md](build.md#step-by-step).

## Words about reads and results

- **k-mer**: a piece of sequence of a fixed length. A 50-mer is 50 bases long.
- **Exact match**: a stretch of a read that is identical to a stretch of some genome, with no mismatch or gap.
- **SMEM** (super-maximal exact match): an exact match that cannot be made longer at either end and is not part of a
  longer one. A read with a SNP or a sequencing error in the middle often has two, one on each side.
- **EXACT** and **PLACED**: two labels that `refmap` gives to reads. EXACT means the match was located in the
  reference. PLACED means no copy was located in the reference, so its reference position is worked out from the other
  assemblies through the lift. Usually this means the reference does not have that exact sequence, but not always.
  `refmap` looks up only a limited number of copies, so it can miss the reference copy of a very repetitive sequence.
  If the whole read matches nowhere, `refmap` uses its longest exact match instead. So an EXACT read can still contain
  a mismatch.
  The other labels are in [refmap.md](refmap.md#how-a-read-is-placed).
- **PS4G**: a text file that counts, for each stretch of the reference, how many reads support each set of assemblies.
  See [refmap.md](refmap.md#ps4g-and-npy-output).
- **npy matrix**: the same kind of counts as a table of numbers that GRITS can load. See
  [refmap.md](refmap.md#ps4g-and-npy-output).
- **gVCF**: a file of one assembly's SNPs and indels that also records where it is the same as the reference. See
  [variant-calls.md](variant-calls.md).

## Which file answers which question

![Five questions and the index file that answers each one](diagrams/which-file-answers-what.svg)

| Question | File | Built by | Used by |
|---|---|---|---|
| Does this sequence occur, and how many times? | `pan.fmd` | `build` | every search command, for example `mem` |
| Where exactly does it occur? | `pan.fmd.ssa` | `ssa` | `refmap`, `chain`, `sw`, `mem -p`, `lift`, `build-extract-index` |
| Where is that in the reference? | `pan.k50_s200.lift` | `lift` | `refmap`, `chain --lift`, `extract --lift`, `asmqc` |
| What is the sequence at this position? | `pan.fmd.isa` | `build-extract-index` | `extract`, `asmqc-idx` |
| What are the sequences called, and how long are they? | `pan.fmd.len.gz` | `seqtk` or `awk` | every command that uses sequence names or positions |

"How many times" is not the same as "in how many genomes": a repeat can occur many times in one genome. To see which
genomes carry a sequence, you also need the positions and the names.

Keep these files together, and never mix files from two different builds.

## Where to go next

- **Try it:** [tour.md](tour.md) builds a tiny pangenome and asks it questions, step by step.
- **See everything it can do:** the main [README](../README.md).
- **Build your own index:** [build.md](build.md).
- **Read the theory:** Li (2024) BWT construction and search at the terabase scale, *Bioinformatics*, 40:btae717,
  [doi:10.1093/bioinformatics/btae717](https://doi.org/10.1093/bioinformatics/btae717).
