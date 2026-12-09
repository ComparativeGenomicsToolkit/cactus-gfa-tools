# cactus-gfa-tools

Command-line utilitites required for the [Cactus Pangenome Pipeline](https://github.com/ComparativeGenomicsToolkit/cactus/blob/master/doc/pangenome.md).

## Build

```
git clone https://github.com/ComparativeGenomicsToolkit/cactus-gfa-tools.git
cd cactus-gfa-tools && make
```

### Run tests

Requires:
* [minigraph](https://github.com/lh3/minigraph)
* [gfatools](https://github.com/lh3/gfatools)
* [minimap2](https://github.com/lh3/minimap2)

```
export PATH=$(pwd):$PATH
make test
```

## Tools Included

* [gaf2paf](#gaf2paf)
* [gaf2unstable](#gaf2unstable)
* [gaffilter](#gaffilter)
* [paf-unalign](#paf-unalign)
* [paf2lastz](#paf2lastz)
* [mzgaf2paf](#mzgaf2paf)
* [rgfa-split](#rgfa-split)
* [rgfa-bin](#rgfa-bin)
* [rgfa2paf](#rgfa2paf)
* pafcoverage (for debugging only)
* [pafmask](#pafmask)

### gaf2paf

Converts [minigraph](https://github.com/lh3/minigraph) output from GAF to PAF. Requires `minigraph` be run with `-c` to produce cigars. The output PAF is in stable sequence space.

**Important** The lengths of the target sequences are required to produce a valid PAF. This information is not in the input GAF, therefore the `-l` option must be used to specifiy a table of sequence sizes.  This file can be produced by concatenating the results of `samtools faidx` for each fasta file. Example:

```
minigraph -cxggs 1.fa 2.fa 3.fa > graph.gfa
minigraph -cxasm graph.gfa 1.fa  > 1.gaf
for i in 1 2 3 ; do samtools faidx $i.fa; done
cat 1.fa.fai 2.fa.fai 3.fa.fai > lengths.tsv
gaf2paf 1.gaf -l lengths.tsv > 1.paf
```

### gaf2unstable

By default, [gaf2paf](#gaf2paf) writes the output PAF in stable coordinates (same as the GAF). This means the target sequences are contigs like `chr1` and not minigraph nodes (like `s1`). The Minigraph-Cactus pipeline requires paf in unstable coordinates for best performance (for the time being). `gaf2unstable` can be used to switch over to unstable coordinates as follows. Note that its `-o` option is used to make the lengths table, so using `samtools faidx` as above is no longer required. But instead of the lengths, it needs to read rGFA file from `minigraph`. Example:

```
minigraph -cxggs 1.fa 2.fa 3.fa > graph.gfa
minigraph -cxasm graph.gfa 1.fa  > 1.gaf
gaf2unstable 1.gaf -g graph.gfa -o node-lengths.tsv > 1u.gaf
gaf2paf 1u.gaf -l node-lengths.tsv > 1u.paf

```

### gaffilter

Filter a GAF so that there are no overlapping query intervals.  It uses simple heuristics.  For each record, keep it if
* it doesn't overlap anything, or
* it is primary and only overlaps secondaries, or
* its mapq is > N * the mapq of any overlap, or
* its block length is N * the block length of any overlap (and the first two conditions do not apply in reverse from the overlap)

`N` is 2 by default and can be set with `-r`.

This tool can also run on PAFs (expecting to use the original GAF block length stored in a "gl" tag) by adding the `-p` option. In practice, this will perform a more fine-grained filter and should remove fewer alignments. 

#### Exact mode (`-x`)

The action above deletes the whole record, which also throws away the part of it that nothing
overlapped.  On contiguous assemblies that is most of it.  `-x` (GAF input only) instead resolves
each query segment on its own:

* A record keeps every segment where it beats (the `-r` test, or `--exact-ratio`) every other
  compatible record claiming it.  Where no record beats the others, the segment is a hole, as the
  stock rule would leave it.
* A record the stock rule deletes (it loses an overlap covering `-m` of its block) is demoted: it only
  fills segments that no record the stock rule keeps claims, and only in pieces of at least 10 kb at
  95% identity (`--min-remainder`, `--min-remainder-ident`).
* Sequence the stock filter chain would not have anchored ("new" sequence) must be at least 98%
  identical over the reference-node columns it covers (`--id-floor`; a remainder in an excursion
  over its whole length too, and if one is not, the excursion's new sequence under the floor goes:
  remainders whole, other records only their new stretches), and must not place reference its
  haplotype already covers (the one-to-one test).
* Every excursion off the contig's backbone that the new sequence forms is tested.  An excursion that
  cannot be a real two-sided rearrangement keeps its sequence, but its junctions are broken by a
  query gap (`--gap`, 31 kb), so no later stage can rejoin them.  The side cut is the new one: the
  excursion's own piece if any of it is new, otherwise the backbone piece next to it if that piece is
  new at the end facing the junction.  A junction the stock chain itself makes is left alone.  A
  two-sided excursion with an unanchored query gap of at least `--gap` between its own pieces counts
  as one that cannot be real: the clip downstream removes the gap and leaves two halves, each joined
  on one side only.
* `-q`/`-b`/`-i` select the records that take part.  `-i` is read as the line filter downstream reads
  it: matches/block length, rounded to 3 places as in `gaf2paf`'s `gi:f:` tag.

The output keeps every record whole.  A record that is cut carries the query intervals it keeps in a
`kq:Z:` tag, which `gaf2paf` applies line by line, so every PAF line keeps its record's block length
(`gl:i:`) for the block-length filter downstream.  `--exact-nodes` is the node table written by
`gaf2unstable -n`.  `--exact-plan`, `--exact-log`, `--junctions` and `--exact-summary` write what was
kept, every drop and isolation, the junctions between pieces placed apart, and the summary.

Limits: the model of the stock chain that "new" is judged against leaves out cactus's
`filter-paf-deletions` stage and left-alignment.  The one-to-one test takes the haplotype from the
query name up to its first `|` (the event name), so a diploid sample given as one FASTA counts both
haplotypes as one.  That only costs recovered sequence, never sequence the stock filter keeps.

`-x` replaces the trim mode (`-t`, with `-e`, `-g`, `-l`, `-Q` and `-R`), which cut the whole contested
span, widened, out of every record that lost an overlap.  Those options are no longer accepted.

### paf-unalign

Cuts out of a PAF's lines, exactly, by CIGAR, the stretches that should not be aligned where they are, and keeps the
rest of each line.  It has two steps, and at least one must be asked for.  With both, `--one-to-one` runs first and
`--divergent` judges the lines as it leaves them, whatever order the options are given in.  (`--one-to-one` alone is
what `paf-one-to-one` was.)  A third step, `--rehome`, goes with `--divergent` and adds lines: the alignments that the
stretches it cut should have had.

**`--one-to-one`.**  [gaffilter](#gaffilter) resolves alignments that claim the same stretch of a *query*.  This step
does the same for the *target*, one haplotype at a time: a haplotype (a query name up to its first `|`, so the event
name of `id=EVENT|CONTIG`) should not be aligned to one stretch of a target twice, unless it really has two copies of
it.  Wherever two or more lines of one haplotype cover the same position of the same target:

* the lines whose local mismatch rate there (`X / (= + X)`) is less than `--margin` (0.005) above the best one's are
  kept, so two copies about as close to the target as each other both stay.  The best line is always kept, so
  `--margin 0` leaves exactly one line on each stretch;
* the stretch is cut out of the others.  The rest of each line is kept, with its coordinates and columns 10 and 11
  updated, and any indel left dangling at a cut stripped, as `gaf2paf` does.

The local mismatch rate of a line over a contested stretch is taken from the line's own CIGAR over the stretch and
`--pad` (25 kb) of target either side, in whole `--one-to-one-bin` (1 kb) columns.  Where that holds fewer than
`--min-aligned` (5 kb) aligned bases, it is that of the line's parent record (the lines with the same query, `gm:i:`
and `gl:i:`, as `gaf2paf` writes them) over the lines that start in the same `--window` (50 kb) of the query, or else
of the whole record.  `--one-to-one-log FILE` logs every stretch cut, with the line it was cut from, its rate, the
best rate and the line that had it.

**`--divergent`.**  An inversion flanked by inverted repeats is often placed with its breakpoints at the inner ends of
the repeats.  A contig that carries it then has its repeat arms aligned on the forward strand, each to the copy of
the repeat it does not come from, at the divergence between the two copies: a stretch of dense mismatches next to
the inverted alignment.  Those bases are not homologous to what they are aligned to, and a graph built from the PAF
turns them into false variation.  This step cuts them out.  It does not find where they do belong: `--rehome` does.

Everything is measured along the query, one contig (column 1) and one strand at a time:

* a `--divergent-bin` (500 bp) bin of the contig is flagged when the lines of that strand have at least `--bin-rate`
  (0.02) x its width in mismatched bases in it, and a mismatch rate of at least `--bin-rate`;
* a stretch is a run of flagged bins, with at most one unflagged bin between two of them, that has at least
  `--min-bins` (3) flagged bins and a mismatch rate of at least `--min-rate` (0.03) over them;
* the minority strand of a contig is the one with fewer matching bases (column 10) over all of its lines.  A stretch
  is cut when it is on the minority strand, or when a minority-strand line with at least `--min-strand-matches`
  (1000) matching bases lies within `--max-distance` (100 kb) of it on the contig.

A divergent stretch with no strand switch near it is left alone, since it is as likely to be real divergence (the HLA
genes, for one).  What is left of a cut line is written as in the other step, except that a piece with fewer than
`--min-piece` (50) aligned bases is dropped.  `--divergent-log FILE` logs every stretch found, cut or not, with its
counts and its distance to the minority strand.

**`--rehome`.**  The arm of an inverted repeat that `--divergent` cut belongs on the other copy of the repeat, on the
other strand: there it is the continuation, into the repeat, of the inverted alignment beside it.  This step, which
runs after `--divergent` in the same run, puts it there.  It needs the sequences: the graph (`--graph`, an rGFA,
gzipped or not), whose rank-0 segments (`SR:i:0`) spell the reference contigs (`SN:Z:`) at their offsets (`SO:i:`); the
queries (`--seqfile`, lines of an event and its FASTA file, gzipped or not, as in a cactus seqfile, for the queries
`EVENT|*` or `id=EVENT|*`); and `--minimap2`, the binary, which has no default.  The targets of the PAF are the graph's
segments, by their names less `--target-prefix`.  For each stretch that was cut:

1. its sequence is mapped to a reference contig with `minimap2 -c --eqx -x asm20 --secondary=yes -N 50 -p 0.3`.  It is
   mapped to every reference contig on which its contig has a line that a hit could continue (next), and to none if
   there is no such line, so a PAF and a graph of many reference contigs need nothing more than one of one;
2. a hit is a candidate if it is on the strand opposite to the stretch's and continues a line of its contig: one on a
   rank-0 segment of that reference contig, on the hit's strand, with at least `--rehome-min-matches` (that of
   `--min-strand-matches`, 1000) matching bases, within `--rehome-distance` (that of `--max-distance`, 100 kb) of the
   hit on the contig, and on the hit's diagonal to within `--rehome-tolerance` (1000) bases and
   `--rehome-gap-tolerance` (0.05) of the query bases between the two;
3. the hit is cut down to where it is clearly better than what was cut: its bins that `--divergent` would flag are
   dropped (`--rehome-bin`, `--rehome-bin-rate`: those of `--divergent`), and a run of the others is kept if it has at
   least `--rehome-min-keep` (500) aligned bases, at a mismatch rate of at most `--rehome-max-ratio` (0.5) of the
   stretch's and at least `--rehome-min-gain` (0.01) under it;
4. the lines that are there win: what the haplotype already covers of the reference contig is cut out of it, and then
   what the contig already has aligned of the query, so that the PAF stays as one-to-one as it was;
5. what is left, in pieces of at least `--rehome-min-piece` (that of `--min-piece`, 50) aligned bases, is written as
   lines on the rank-0 segments, one per segment, with the MAPQ and the tags of the line it continues, so that the
   line filter that follows treats them as lines of that line's record.

The stretches are taken largest first, so that of two that want the same target the larger has it.  A stretch with no
such hit stays un-aligned.  The new lines are written after all the others, in that order, and every one of them is
checked against the two sequences first.

What becomes of a stretch depends on the stretch, on the other lines of its haplotype and on the graph, and on nothing
else in the run: not on the other haplotypes, on the order of the lines of the PAF, the seqfile or the graph, or on
the threads.  minimap2 breaks its own ties by the name of the query (among them, which hits it keeps of more than
`-N 50`), so each stretch is given to it under a name of its own, `CONTIG:START-END:STRAND`.  Stretches with as many
aligned bases as each other are taken by contig name, strand (forward first) and position; the hits of a stretch that
are as good as each other (`=` less `X`) by the name of the reference contig, then their reference and query
positions and their CIGAR; and of the lines a hit could continue that are as near it as each other, the first by
query and reference position.  (The hits themselves are minimap2's, and can differ from one version of it to
another.)  `--rehome-log FILE` logs every stretch that was cut with what became of it:
the reference contigs it was mapped to, its hits on the other strand, and the aligned bases that continued a line,
were good enough, and were written.  Only the FASTA files of haplotypes with a stretch to map are read, and only the
stretches are kept of them; a FASTA record is named as its query, or as what follows the `|` of it.  The graph is read
twice, the second time for the sequences of the reference contigs that are mapped to.  `--threads` are minimap2's,
and the FASTA files'.

**All steps.**  The CIGARs must tell matches from mismatches (`=` and `X`, as `minigraph -c` writes them): `M`
counts as a match.  `-r NAME` leaves the lines of queries `NAME|*` and `id=NAME|*` alone (the reference).  `-t PREFIX`
limits the lines that take part to those on targets whose names start with it, and `-q`, `-b` and `-i` to those the
line filter that follows in cactus (`minMAPQ`, `minGAFBlockLength`, `minIdentity`) will keep; a line that does not
take part, or has no CIGAR, is written as it is: it neither cuts nor is cut, nor counts towards its contig's strands,
nor is it a line that `--rehome` continues, or leaves its target and its query to.

The input is read more than once, so it must be a file.  Lines come out in input order.  With both steps, the PAF
between them is written beside the input (`--tmp-dir` to put it elsewhere) and removed, as are the files that
`--rehome` gives minimap2: a reference contig at a time, and the stretches mapped to it.

```
paf-unalign graphmap.paf --one-to-one --divergent -r CHM13 -t 'id=_MINIGRAPH_|' > out.paf
paf-unalign graphmap.paf --one-to-one --divergent -r CHM13 -t 'id=_MINIGRAPH_|' \
    --rehome --graph minigraph.gfa.gz --seqfile seqfile.txt --minimap2 $(which minimap2) --threads 8 > out.paf
```

### paf2lastz

*(Cactus now works with PAF natively, so this tool is no longer needed)*

Convert PAF with cg cigars to LASTZ cigars

This is a re-implentation of the following [paftools](https://github.com/lh3/minimap2/blob/master/misc/paftools.js) command:
```
paftools view -f lastz-cigar
```
that
* is standalone (ie does not require Javascript)
* incorporates @Robin-Rounthwaite's [fix](https://github.com/Robin-Rounthwaite/reference-based-cactus-aligner/blob/master/src/paf_to_lastz.py#L49-L71)
* provides option (`-q`) to use the PAF MAPQ as the score

usage:
```
paf2lastz a.paf > a.cigar
```
where `a.paf` was created by, for example, `minimap2 -c`


### mzgaf2paf

*(Now that minigraph can produce cigars with `-c`, this tool is no longer needed. To convert GAF-with-cigar output, see [gaf2paf](#gaf2paf) and # [gaf2unstable](#gaf2unstable) above)*

Convert [minigraph](https://github.com/lh3/minigraph) output from GAF to PAF, where PAF records represent pairwise aligments between the query and nodes in the graph.  The output alignments have cigar strings, and are based on the minimizer offsets obtained when using `minigraph -S --write-mz`.

The use case is that a set of such alignments can be used as anchors by [Cactus](https://github.com/ComparativeGenomicsToolkit/cactus) to form its initial graph. 


#### Example

```
cd test
### Build a graph
minigraph -xggs -l10k hpp-20-2M/CHM13.fa.gz hpp-20-2M/HG003.fa.gz hpp-20-2M/HG004.fa.gz > hpp-20-2M.gfa
### Align a contig
minigraph -xasm -t $(nproc) -K4g --inv=no -S --write-mz hpp-20-2M.gfa hpp-20-2M/hg38.fa.gz > hg38.gaf
### Convert to PAF
mzgaf2paf hg38.gaf > hg38.paf
```

This GAF from the input
```
hg38.chr20  2833756  60006 2352627  +  <CHM13.CHM13_Super-Scaffold_117:2060700-2381813>HG003.HG003_h1tg000030l:316552-316571<CHM13.CHM13_Super-Scaffold_117:2060427-2060561<CHM13.CHM13_Super-Scaffold_117:2060086-2060231>HG003.HG003_h1tg000030l:316802-316827<CHM13.CHM13_Super-Scaffold_117:1930843-2059970>HG003.HG003_h1tg000030l:445928-445984<CHM13.CHM13_Super-Scaffold_117:1518313-1930656>HG004.HG004_h2tg000013l:858527-858576<CHM13.CHM13_Super-Scaffold_117:1517794-1517951>HG003.HG003_h1tg000030l:858750-858779<CHM13.CHM13_Super-Scaffold_117:1517556-1517656>HG003.HG003_h1tg000030l:858852-858997<CHM13.CHM13_Super-Scaffold_117:1385660-1516344>HG003.HG003_h1tg000030l:989703-989806<CHM13.CHM13_Super-Scaffold_117:1075838-1385660<CHM13.CHM13_Super-Scaffold_117:1031686-1075523<CHM13.CHM13_Super-Scaffold_117:588846-1030548<CHM13.CHM13_Super-Scaffold_117:488710-588690>HG004.HG004_h2tg000013l:1888505-1892245<CHM13.CHM13_Super-Scaffold_117:0-475698  2369008  100466   2368992  2228396  2303074  60 tp:A:P   cm:i:395124 s1:i:2187209   s2:i:1092   dv:f:0.0021
*  <s43  97 12 0  6  92 709771   709857   19 4,2,10,7,2,9,10,8,4,6,5 4,2,10,7,2,9,10,8,4,6,5                                                                                                                                
```
Will be converted to the following PAF
```
hg38.chr20  2833756  709771   709857   -  s43   97 5  91 86 86 255   cg:Z:86M                       
```

A variety of filters are available.  Use `mzgaf2paf -h` to list them.

### paf2stable

Converts a PAF where the targets are in node-space (ie the output of mzgaf2paf) into a stable PAF in sequence space (comparable to the output of gaf2paf)

### rgfa-split

Use [rGFA tags](https://github.com/lh3/gfatools/blob/master/doc/rGFA.md) to assign query contigs from a PAF to reference contigs from the rGFA.  It performs the following steps.

1. Using a BFS from the rank-0 nodes, assign each other node to the stable sequence (reference contig) of its nearest rank-0 node
2. Use the PAF to determine the alignment coverage for each query contig against each reference contig
3. Assign each query contig to the reference contig to which it most aligns

Filters are provided to only assign contigs if they pass specificity and uniqueness filters (and label as "ambiguous" if they don't).  See `rgfa-split -h` for a full list of options. 

### rgfa-bin

Assign query contigs to reference contigs by k-mers, without aligning them, so that only the contigs it cannot place need to be aligned and passed to `rgfa-split`.  The 31-mers of the reference are sampled by hash (1 in 16), and those found exactly once in the whole reference are kept.  Each query contig is then scored by how many of its sampled k-mers are on each reference contig.

A contig is assigned when the fraction of its sampled k-mers on the best reference contig passes the same coverage (`-n`/`-T`) and uniqueness (`-Q`) tests that `rgfa-split` applies to aligned bases, and at least 20 of them (`-m`) are on it.  The rest are left for alignment: their names are listed with `-u`, and `-U` writes them, with their sequences, to a fasta.  K-mers that are repeated in the reference, or shared by two reference contigs, are not counted, so repeat arrays and sequence homologous to several reference contigs (the acrocentric short arms, say) are left for alignment.  The assigned contigs are written as `rgfa-split` writes them, to `<PREFIX><contig>.fa_contigs` (`-b`), and each decision is logged (`-L`) in `rgfa-split`'s format.  The output does not depend on the number of threads (`-t`).  See `rgfa-bin -h` for a full list of options.

### rgfa2paf

Generate a PAF from the rank-0 [rGFA tags](https://github.com/lh3/gfatools/blob/master/doc/rGFA.md) in the given rGFA file. Each PAF line will represent an exact alignment between the contig range from the tags to the given node.  Note that the query lengths are inferred from the rGFA and will be wrong unless the file is complete.


### pafmask

Clip out query intervals supplied in a BED file from a given PAF file, updating cg cigars appropriately.  Intervals can by glommed together with `-p` and small fragments filtered out with `-m`.  This can be used, for example, to prevent homologies within centromeric regions from making it into the graph.  In some cases, this works better than masking out the centromeres before generating the paf with minigraph or minimap2: by aligning through the centromeres, the regions nearby end up with better alignments.   
