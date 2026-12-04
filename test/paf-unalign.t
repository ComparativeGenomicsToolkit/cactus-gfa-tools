#!/usr/bin/env bash

BASH_TAP_ROOT=./bash-tap
. ${BASH_TAP_ROOT}/bash-tap-bootstrap

PATH=../bin:$PATH

# the --rehome step runs minimap2 (MINIMAP2, else the one on PATH): without one, its tests that need it are left out
MM2=${MINIMAP2:-$(command -v minimap2)}
if [ -n "$MM2" ] && ! "$MM2" --version > /dev/null 2>&1; then
    MM2=
fi
if [ -n "$MM2" ]; then
    plan tests 82
else
    plan tests 51
    diag "no minimap2 (on PATH or in MINIMAP2): the tests of --rehome that map are left out"
fi

# one line per call: query q_start q_end strand t_start t_end mapq cigar [record-block-length]
# (query length 1000000, target T of length 1000, matches and block length counted from the cigar)
paf_line() {
    python3 -c '
import sys, re
q, qs, qe, strand, ts, te, mapq, cg = sys.argv[1:9]
gl = sys.argv[9] if len(sys.argv) > 9 else "500000"
ops = [(int(n), o) for n, o in re.findall(r"(\d+)([=XID])", cg)]
assert sum(n for n, o in ops if o != "I") == int(te) - int(ts), "target span"
assert sum(n for n, o in ops if o != "D") == int(qe) - int(qs), "query span"
print("\t".join([q, "1000000", qs, qe, strand, "T", "1000", ts, te, str(sum(n for n, o in ops if o == "=")),
                 str(sum(n for n, o in ops)), mapq, "tp:A:P", "gm:i:" + gl, "gl:i:" + gl, "gi:f:1", "cg:Z:" + cg]))' "$@"
}
# the one-to-one step

# every test counts mismatches base by base, over the contested stretch alone
O="--one-to-one -a 1 -p 0 --one-to-one-bin 1"

# a clean line and a second copy of the same haplotype, 10% off over the 50 bp they share
paf_line "id=S1|c1" 0 100 + 100 200 60 100= > o2o.paf
paf_line "id=S1|c2" 500 650 + 150 300 60 20=5X125= >> o2o.paf
paf-unalign o2o.paf $O --one-to-one-log o2o.log > o2o.out 2> o2o.err
is $? 0 "runs"
paf_line "id=S1|c1" 0 100 + 100 200 60 100= > o2o.expect
paf_line "id=S1|c2" 550 650 + 200 300 60 100= >> o2o.expect
diff o2o.out o2o.expect
is $? 0 "the worse copy loses the stretch the two share, and keeps the rest"
is "$(tail -n +2 o2o.log | cut -f 1-8,10)" "$(printf 'id=S1\tid=S1|c2\t500\t550\t+\tT\t150\t200\t1')" "the cut is logged with its query and target intervals"

# the same on the reverse strand: the cigar runs along the target, the query backwards
paf_line "id=S1|c1" 0 100 + 100 200 60 100= > o2o.paf
paf_line "id=S1|c2" 500 650 - 150 300 60 20=5X125= >> o2o.paf
paf-unalign o2o.paf $O > o2o.out 2> o2o.err
paf_line "id=S1|c1" 0 100 + 100 200 60 100= > o2o.expect
paf_line "id=S1|c2" 500 600 - 200 300 60 100= >> o2o.expect
diff o2o.out o2o.expect
is $? 0 "a reverse-strand line is cut at the right end of its query"

# a deletion and an insertion left dangling by the cut go, and the coordinates follow
paf_line "id=S1|c1" 0 100 + 100 200 60 100= > o2o.paf
paf_line "id=S1|c2" 500 640 + 150 300 60 20=5X25=10D90= >> o2o.paf
paf_line "id=S2|c1" 0 100 + 100 200 60 100= >> o2o.paf
paf_line "id=S2|c2" 500 657 + 150 300 60 20=5X25=7I100= >> o2o.paf
paf-unalign o2o.paf $O > o2o.out 2> o2o.err
paf_line "id=S1|c1" 0 100 + 100 200 60 100= > o2o.expect
paf_line "id=S1|c2" 550 640 + 210 300 60 90= >> o2o.expect
paf_line "id=S2|c1" 0 100 + 100 200 60 100= >> o2o.expect
paf_line "id=S2|c2" 557 657 + 200 300 60 100= >> o2o.expect
diff o2o.out o2o.expect
is $? 0 "indels dangling at a cut are stripped"

# a line cut in the middle comes out as two
paf_line "id=S1|c1" 0 50 + 200 250 60 50= > o2o.paf
paf_line "id=S1|c2" 500 700 + 100 300 60 100=10X90= >> o2o.paf
paf-unalign o2o.paf $O > o2o.out 2> o2o.err
paf_line "id=S1|c1" 0 50 + 200 250 60 50= > o2o.expect
paf_line "id=S1|c2" 500 600 + 100 200 60 100= >> o2o.expect
paf_line "id=S1|c2" 650 700 + 250 300 60 50= >> o2o.expect
diff o2o.out o2o.expect
is $? 0 "a line cut in its middle comes out as two"

# a real duplication: both copies about as close to the target as each other (0.25% apart; a line
# is cut when its rate is the margin or more above the best)
paf_line "id=S1|c1" 0 400 + 100 500 60 400= > o2o.paf
paf_line "id=S1|c2" 500 900 + 100 500 60 200=1X199= >> o2o.paf
paf-unalign o2o.paf $O > o2o.out 2> o2o.err
diff o2o.out o2o.paf
is $? 0 "two copies within the margin are both kept"
paf-unalign o2o.paf $O -g 0.0025 > o2o.out 2> o2o.err
is "$(cat o2o.out | wc -l)" 1 "and not when the margin is the difference between them"

# other haplotypes, and other targets, are none of a line's business
paf_line "id=S1|c1" 0 100 + 100 200 60 100= > o2o.paf
paf_line "id=S2|c1" 500 600 + 100 200 60 50=10X40= >> o2o.paf
paf_line "id=S1|c2" 500 600 + 100 200 60 50=10X40= | awk 'BEGIN{FS=OFS="\t"} {$6 = "U"; print}' >> o2o.paf
paf-unalign o2o.paf $O > o2o.out 2> o2o.err
diff o2o.out o2o.paf
is $? 0 "lines of different haplotypes or on different targets do not compete"

# the reference is never cut
paf_line "id=REF|c1" 0 100 + 100 200 60 100= > o2o.paf
paf_line "id=REF|c2" 500 600 + 100 200 60 50=10X40= >> o2o.paf
paf-unalign o2o.paf $O -r REF > o2o.out 2> o2o.err
diff o2o.out o2o.paf
is $? 0 "-r exempts a haplotype"

# a line the line filter is about to drop does not take part
paf_line "id=S1|c1" 0 100 + 100 200 3 100= > o2o.paf
paf_line "id=S1|c2" 500 600 + 100 200 60 50=10X40= >> o2o.paf
paf-unalign o2o.paf $O > o2o.out 2> o2o.err
is "$(cat o2o.out | wc -l)" 1 "a low-MAPQ line cuts another by default"
paf-unalign o2o.paf $O -q 5 > o2o.out 2> o2o.err
diff o2o.out o2o.paf
is $? 0 "but not with -q above its MAPQ"
paf_line "id=S1|c1" 0 100 + 100 200 60 100= 2000 > o2o.paf
paf_line "id=S1|c2" 500 600 + 100 200 60 50=10X40= >> o2o.paf
paf-unalign o2o.paf $O -b 250000 > o2o.out 2> o2o.err
diff o2o.out o2o.paf
is $? 0 "nor a line of a record shorter than -b"

# M says nothing about mismatches: said once, and not about a reference's lines
paf_line "id=S1|c1" 0 100 + 100 200 60 100= | sed 's/100=$/100M/' > o2o.paf
paf_line "id=S1|c2" 500 600 + 100 200 60 50=10X40= >> o2o.paf
paf-unalign o2o.paf $O > /dev/null 2> o2o.err
is "$(grep -c 'warning: 100 aligned columns' o2o.err)" 1 "M operations are warned about"
sed -i 's/id=S1/id=REF/' o2o.paf
paf-unalign o2o.paf $O -r REF > /dev/null 2> o2o.err
is "$(grep -c warning o2o.err)" 0 "but not on the reference's lines"

cat o2o.paf | paf-unalign - $O > /dev/null 2> o2o.err
is $? 1 "standard input is refused"

# a margin of 0: the best line keeps the stretch and every other loses it, and of two equally good lines the first stays
paf_line "id=S1|c1" 0 100 + 100 200 60 100= > o2o.paf
paf_line "id=S1|c2" 500 650 + 150 300 60 49=1X100= >> o2o.paf
paf_line "id=S2|c1" 0 100 + 100 200 60 100= >> o2o.paf
paf_line "id=S2|c2" 500 650 + 150 300 60 150= >> o2o.paf
paf-unalign o2o.paf $O -g 0 > o2o.out 2> o2o.err
is $? 0 "runs with a margin of 0"
paf_line "id=S1|c1" 0 100 + 100 200 60 100= > o2o.expect
paf_line "id=S1|c2" 550 650 + 200 300 60 100= >> o2o.expect
paf_line "id=S2|c1" 0 100 + 100 200 60 100= >> o2o.expect
paf_line "id=S2|c2" 550 650 + 200 300 60 100= >> o2o.expect
diff o2o.out o2o.expect
is $? 0 "with a margin of 0 exactly one line keeps each stretch"

# the divergent step

# one line per call: query q_start q_end strand target t_start t_end cigar
# (query length 1000, target length 1000, matches and block length counted from the cigar)
ud_line() {
    python3 -c '
import sys, re
q, qs, qe, strand, t, ts, te, cg = sys.argv[1:9]
ops = [(int(n), o) for n, o in re.findall(r"(\d+)([=XID])", cg)]
assert sum(n for n, o in ops if o != "I") == int(te) - int(ts), "target span"
assert sum(n for n, o in ops if o != "D") == int(qe) - int(qs), "query span"
print("\t".join([q, "1000", qs, qe, strand, t, "1000", ts, te, str(sum(n for n, o in ops if o == "=")),
                 str(sum(n for n, o in ops)), "60", "tp:A:P", "gl:i:500000", "cg:Z:" + cg]))' "$@"
}
# 10 bp bins, flagged at 2 mismatches; a stretch is 3 flagged bins at 25% or more; a line of the
# other strand counts from 20 matches, and within 200 bp; a piece needs 5 aligned bases
D="--divergent --divergent-bin 10 -x 0.2 -n 3 -m 0.25 -s 20 -d 200 -k 5"
# three bins of the query at 30% mismatch
X="3X7=3X7=3X7="

# a forward contig with 30 divergent bases at 100-130, and a reverse-strand line 170 bp further on
ud_line "id=S1|c1" 0 200 + A 0 200 100=${X}70= > ud.paf
ud_line "id=S1|c1" 300 400 - B 0 100 100= >> ud.paf
paf-unalign ud.paf $D --divergent-log ud.log > ud.out 2> ud.err
is $? 0 "runs"
ud_line "id=S1|c1" 0 100 + A 0 100 100= > ud.expect
ud_line "id=S1|c1" 130 200 + A 130 200 70= >> ud.expect
ud_line "id=S1|c1" 300 400 - B 0 100 100= >> ud.expect
diff ud.out ud.expect
is $? 0 "a divergent stretch beside a strand switch is cut out, and the rest of its line kept"
is "$(tail -n +2 ud.log)" "$(printf 'id=S1|c1\t+\t100\t130\t3\t30\t9\t0.3000\t0\t170\t1')" "the stretch is logged"

# the same stretch with no line on the other strand, or none near enough, is left alone
head -1 ud.paf > ud1.paf
paf-unalign ud1.paf $D --divergent-log ud.log > ud.out 2> ud.err
diff ud.out ud1.paf
is $? 0 "a divergent stretch on a contig with one strand is left alone"
is "$(tail -n +2 ud.log | cut -f 9-11)" "$(printf '0\t-1\t0')" "and logged as not cut"
paf-unalign ud.paf $D -d 169 > ud.out 2> ud.err
diff ud.out ud.paf
is $? 0 "as is one further than --max-distance from the strand switch"

# a minority-strand line needs --min-strand-matches to count
paf-unalign ud.paf $D -s 101 > ud.out 2> ud.err
diff ud.out ud.paf
is $? 0 "a minority-strand line with too few matches is no strand switch"

# a stretch on the minority strand itself goes, however far from anything
ud_line "id=S1|c1" 0 300 + A 0 300 300= > ud.paf
ud_line "id=S1|c1" 400 500 - B 0 100 30=${X}40= >> ud.paf
paf-unalign ud.paf $D -d 0 > ud.out 2> ud.err
ud_line "id=S1|c1" 0 300 + A 0 300 300= > ud.expect
ud_line "id=S1|c1" 470 500 - B 0 30 30= >> ud.expect
ud_line "id=S1|c1" 400 440 - B 60 100 40= >> ud.expect
diff ud.out ud.expect
is $? 0 "a divergent stretch on the minority strand is cut, at the right end of a reverse-strand query"

# a contig that is mostly reverse: the forward line is the strand switch
ud_line "id=S1|c1" 0 200 - A 0 200 70=${X}100= > ud.paf
ud_line "id=S1|c1" 300 400 + B 0 100 100= >> ud.paf
paf-unalign ud.paf $D > ud.out 2> ud.err
ud_line "id=S1|c1" 130 200 - A 0 70 70= > ud.expect
ud_line "id=S1|c1" 0 100 - A 100 200 100= >> ud.expect
ud_line "id=S1|c1" 300 400 + B 0 100 100= >> ud.expect
diff ud.out ud.expect
is $? 0 "the majority strand can be the reverse one"

# indels left dangling by a cut go, and a piece with too few aligned bases is dropped
ud_line "id=S1|c1" 0 200 + A 0 197 96=4I${X}5D4I66= > ud.paf
ud_line "id=S1|c1" 300 400 - B 0 100 100= >> ud.paf
ud_line "id=S2|c1" 0 134 + A 0 134 100=${X}4= >> ud.paf
ud_line "id=S2|c1" 300 400 - B 0 100 100= >> ud.paf
paf-unalign ud.paf $D > ud.out 2> ud.err
ud_line "id=S1|c1" 0 96 + A 0 96 96= > ud.expect
ud_line "id=S1|c1" 134 200 + A 131 197 66= >> ud.expect
ud_line "id=S1|c1" 300 400 - B 0 100 100= >> ud.expect
ud_line "id=S2|c1" 0 100 + A 0 100 100= >> ud.expect
ud_line "id=S2|c1" 300 400 - B 0 100 100= >> ud.expect
diff ud.out ud.expect
is $? 0 "indels dangling at a cut are stripped"
is "$(grep -c '1 pieces with fewer than 5 aligned bases dropped' ud.err)" 1 "and a piece under --min-piece is dropped"

# one clean bin between flagged ones is part of the stretch; two end it
ud_line "id=S1|c1" 0 200 + A 0 200 100=3X7=10=3X7=3X7=60= > ud.paf
ud_line "id=S1|c1" 300 400 - B 0 100 100= >> ud.paf
paf-unalign ud.paf $D > ud.out 2> ud.err
ud_line "id=S1|c1" 0 100 + A 0 100 100= > ud.expect
ud_line "id=S1|c1" 140 200 + A 140 200 60= >> ud.expect
ud_line "id=S1|c1" 300 400 - B 0 100 100= >> ud.expect
diff ud.out ud.expect
is $? 0 "one unflagged bin does not end a stretch"
ud_line "id=S1|c1" 0 200 + A 0 200 100=3X7=20=3X7=3X7=50= > ud.paf
ud_line "id=S1|c1" 300 400 - B 0 100 100= >> ud.paf
paf-unalign ud.paf $D > ud.out 2> ud.err
diff ud.out ud.paf
is $? 0 "two do, and what is left is under --min-bins"

# the stretch needs --min-rate over its flagged bins
ud_line "id=S1|c1" 0 200 + A 0 200 100=2X8=2X8=2X8=70= > ud.paf
ud_line "id=S1|c1" 300 400 - B 0 100 100= >> ud.paf
paf-unalign ud.paf $D > ud.out 2> ud.err
diff ud.out ud.paf
is $? 0 "a stretch under --min-rate is left alone"
paf-unalign ud.paf $D -m 0.2 > ud.out 2> ud.err
is "$(cut -f 3,4 ud.out | tr '\t\n' '-,')" "0-100,130-200,300-400," "and cut once --min-rate is low enough"

# bins are of the contig, so a stretch can run over two lines, and each loses its part
ud_line "id=S1|c1" 0 115 + A 0 115 100=3X7=2X3= > ud.paf
ud_line "id=S1|c1" 115 250 + C 0 135 1X4=3X7=120= >> ud.paf
ud_line "id=S1|c1" 300 400 - B 0 100 100= >> ud.paf
paf-unalign ud.paf $D > ud.out 2> ud.err
ud_line "id=S1|c1" 0 100 + A 0 100 100= > ud.expect
ud_line "id=S1|c1" 130 250 + C 15 135 120= >> ud.expect
ud_line "id=S1|c1" 300 400 - B 0 100 100= >> ud.expect
diff ud.out ud.expect
is $? 0 "a stretch that runs over two lines is cut out of both"

# contigs are judged one at a time: another contig's strand switch does not count
ud_line "id=S1|c1" 0 200 + A 0 200 100=${X}70= > ud.paf
ud_line "id=S1|c2" 300 400 - B 0 100 100= >> ud.paf
paf-unalign ud.paf $D > ud.out 2> ud.err
diff ud.out ud.paf
is $? 0 "a strand switch on another contig does not count"

# the reference is never cut
ud_line "id=REF|c1" 0 200 + A 0 200 100=${X}70= > ud.paf
ud_line "id=REF|c1" 300 400 - B 0 100 100= >> ud.paf
paf-unalign ud.paf $D -r REF > ud.out 2> ud.err
diff ud.out ud.paf
is $? 0 "-r exempts a haplotype"

# M says nothing about mismatches, and a line with no cigar is written as it is
ud_line "id=S1|c1" 0 200 + A 0 200 100=${X}70= > ud.paf
ud_line "id=S1|c1" 300 400 - B 0 100 100= | sed 's/100=$/100M/' >> ud.paf
ud_line "id=S1|c1" 500 600 + C 0 100 100= | cut -f 1-14 >> ud.paf
paf-unalign ud.paf $D > ud.out 2> ud.err
is "$(grep -c 'warning: 100 aligned columns' ud.err)" 1 "M operations are warned about"
is "$(tail -1 ud.out)" "$(tail -1 ud.paf)" "a line with no cigar is written as it is"

# both steps

# S1: c2 holds B better than c1's reverse-strand line, so the one-to-one step removes that line, and with it the
# strand switch that would have had c1's divergent stretch cut.  S2: nothing for the one-to-one step, and a
# divergent stretch beside a strand switch
ud_line "id=S1|c1" 0 200 + A 0 200 100=${X}70= > ud.paf
ud_line "id=S1|c1" 300 400 - B 0 100 45=10X45= >> ud.paf
ud_line "id=S1|c2" 0 100 + B 0 100 100= >> ud.paf
ud_line "id=S2|c1" 0 200 + A 0 200 100=${X}70= >> ud.paf
ud_line "id=S2|c1" 300 400 - C 0 100 100= >> ud.paf
paf-unalign ud.paf $O $D --one-to-one-log both.o2o.log --divergent-log both.div.log > ud.out 2> ud.err
is $? 0 "both steps run"
ud_line "id=S1|c1" 0 200 + A 0 200 100=${X}70= > ud.expect
ud_line "id=S1|c2" 0 100 + B 0 100 100= >> ud.expect
ud_line "id=S2|c1" 0 100 + A 0 100 100= >> ud.expect
ud_line "id=S2|c1" 130 200 + A 130 200 70= >> ud.expect
ud_line "id=S2|c1" 300 400 - C 0 100 100= >> ud.expect
diff ud.out ud.expect
is $? 0 "the divergent step judges the lines as the one-to-one step leaves them"
paf-unalign ud.paf $D 2> /dev/null | grep -c "id=S1|c1.*	130	200	" > ud.count
is "$(cat ud.count)" 1 "which is not what it does on its own"
paf-unalign ud.paf $O --one-to-one-log step.o2o.log > ud.mid 2> /dev/null
paf-unalign ud.mid $D --divergent-log step.div.log > ud.two 2> /dev/null
cmp ud.out ud.two && cmp both.o2o.log step.o2o.log && cmp both.div.log step.div.log
is $? 0 "both steps in one run are the two steps run one after the other, logs included"
is "$(grep -c 'one-to-one\]: 5 lines in' ud.err),$(grep -c 'divergent\]: 4 lines in' ud.err)" "1,1" "each step says what it read"
is "$(ls paf-unalign.?????? 2> /dev/null | wc -l)" 0 "and the PAF between them is removed"

# a step has to be asked for, and an option needs its step
paf-unalign ud.paf > /dev/null 2> ud.err
is "$?,$(grep -c 'ask for a step' ud.err)" "1,1" "no step is an error"
paf-unalign ud.paf --one-to-one --min-rate 0.05 > /dev/null 2> ud.err
is "$?,$(grep -c 'min-rate is an option of --divergent' ud.err)" "1,1" "as is an option of a step that was not asked for"
paf-unalign ud.paf --one-to-one --bin 10 > /dev/null 2> ud.err
is "$?,$(grep -c 'each step has its own bin' ud.err)" "1,1" "and --bin, which each step has its own of"

# the re-homing step

# A reference contig chrA = A R1 M R2 B, where R2 is the reverse complement of R1 at 5% divergence: rank-0 segments s1 (A),
# s2 (R1), s3 (M), s4 and s5 (R2, cut 1200 bp in) and s6 (B).  chrC is another like it, of segments t1 to t6.  s7 and s8 (a
# copy of chrA's M) are not of rank 0, and s9 is a third reference contig.  The contig c1 of every haplotype carries the
# inversion of R1 M R2, of chrA or for S6 of chrC, and is aligned as minigraph does it: M on the reverse strand, and each
# arm forward on the copy it does not come from, at 5% (S5: one of them at 6.7%, and 1.7% from its own copy).  The arms
# belong on the reverse strand, where c1 position p is at reference position 24000 - 1 - p.  S7's c1 also has a
# reverse-strand line on chrC, which nothing of it belongs beside.  S8 has the contig twice, c1 and c2, which want the
# same targets.
# chrT = A F M X X B (segments w1 to w6) has the repeat X twice, one copy after the other, and F is its reverse complement
# at 5%.  The contig c1 of T1 to T6 is A rc(X) rc(M) B, its rc(X) forward on F: it belongs on either X as well as on the
# other, and the second is 1500 bp off the diagonal of M's line.
# Writes rh.gfa, rh.paf, a FASTA file per haplotype with rh.seqfile, the same gzipped with their records named c1 and
# rh.gz.seqfile, and the lines that should be added, rh.expect
python3 - <<'EOF'
import random, gzip, os, re
random.seed(7)
comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
def rc(s): return "".join(comp[c] for c in reversed(s))
def rnd(n): return "".join(random.choice("ACGT") for _ in range(n))
def mutate(s, every, at):
    s = list(s)
    for i in range(at, len(s), every): s[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[i]]
    return "".join(s)
seq_of = {}
gfa = open("rh.gfa", "w")
gfa.write("H\tVN:Z:1.0\n")
# a reference contig, as its parts and its segments (name, offset, length)
def reference(contig, s):
    A, R1, M, B = rnd(6000), rnd(3000), rnd(6000), rnd(6000)
    R2 = mutate(rc(R1), 20, 10)
    ref = A + R1 + M + R2 + B
    tiles = [(s + "1", 0, 6000), (s + "2", 6000, 3000), (s + "3", 9000, 6000), (s + "4", 15000, 1200), (s + "5", 16200, 1800), (s + "6", 18000, 6000)]
    for name, so, n in tiles:
        seq_of[name] = ref[so:so + n]
        gfa.write("S\t%s\t%s\tLN:i:%d\tSN:Z:id=REF|%s\tSO:i:%d\tSR:i:0\n" % (name, seq_of[name], n, contig, so))
    return (A, R1, M, R2, B), tiles
chrA, chrC = reference("chrA", "s"), reference("chrC", "t")
seq_of.update(s7=rnd(400), s8=chrA[0][2], s9=rnd(2000))
tA, tM, tX, tB = rnd(4000), rnd(4000), rnd(1500), rnd(4000)
for name, so, seq in (("w1", 0, tA), ("w2", 4000, mutate(rc(tX), 20, 10)), ("w3", 5500, tM), ("w4", 9500, tX), ("w5", 11000, tX), ("w6", 12500, tB)):
    seq_of[name] = seq
    gfa.write("S\t%s\t%s\tLN:i:%d\tSN:Z:id=REF|chrT\tSO:i:%d\tSR:i:0\n" % (name, seq, len(seq), so))
gfa.write("S\ts7\t%s\tLN:i:400\tSN:Z:id=S3|c1\tSO:i:0\tSR:i:1\n" % seq_of["s7"])
gfa.write("S\ts8\t%s\tLN:i:6000\tSN:Z:id=S4|c1\tSO:i:0\tSR:i:1\n" % seq_of["s8"])
gfa.write("S\ts9\t%s\tLN:i:2000\tSN:Z:id=REF|chrB\tSO:i:0\tSR:i:0\n" % seq_of["s9"])
gfa.write("L\ts1\t+\ts2\t+\t0M\tSR:i:0\n")
gfa.close()
# a line of q on segment t, its cigar read off the two sequences unless it is given
def line(q, qseq, qs, qe, strand, t, ts, te, cigar=None):
    if cigar is None:
        ops = []
        for x, y in zip(qseq[qs:qe] if strand == "+" else rc(qseq[qs:qe]), seq_of[t][ts:te]):
            o = "=" if x == y else "X"
            if ops and ops[-1][1] == o: ops[-1][0] += 1
            else: ops.append([1, o])
        cigar = "".join("%d%s" % (n, o) for n, o in ops)
    matches = sum(int(n) for n, o in re.findall(r"(\d+)([=X])", cigar) if o == "=")
    return "\t".join(map(str, [q, len(qseq), qs, qe, strand, "g|" + t, len(seq_of[t]), ts, te, matches, te - ts, 60, "tp:A:P", "gl:i:500000",
                                "cg:Z:" + cigar]))
paf = ["\t".join(map(str, ["id=REF|chrA", 24000, so, so + n, "+", "g|" + name, n, 0, n, n, n, 60, "cg:Z:%dM" % n])) for name, so, n in chrA[1]]
expect = []
fasta = {}
for hap, contig in [(hap, "c1") for hap in ("S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8")] + [("S8", "c2")]:
    (A, R1, M, R2, B), tiles = chrC if hap == "S6" else chrA
    s = tiles[0][0][0]
    c1 = A + (rc(R2) if hap != "S5" else mutate(rc(R2), 60, 30)) + rc(M) + rc(R1) + B
    q = "id=%s|%s" % (hap, contig)
    fasta.setdefault(hap, [("id=%s|c0" % hap, rnd(700))]).append((q, c1))
    paf.append(line(q, c1, 0, 6000, "+", s + "1", 0, 6000))
    paf.append(line(q, c1, 6000, 9000, "+", s + "2", 0, 3000))
    paf.append(line(q, c1, 9000, 15000, "-", "s8" if hap == "S4" else s + "3", 0, 6000))
    paf.append(line(q, c1, 15000, 16200, "+", s + "4", 0, 1200))
    paf.append(line(q, c1, 16200, 18000, "+", s + "5", 0, 1800))
    paf.append(line(q, c1, 18000, 24000, "+", s + "6", 0, 6000))
    if hap == "S2": paf.append(line("id=S2|c2", "N" * 5000, 100, 600, "+", "s4", 500, 1000, "500="))
    if hap == "S3": paf.append(line(q, c1, 7000, 7300, "-", "s7", 0, 300, "300="))
    if hap == "S7": paf.append(line(q, c1, 20000, 22000, "-", "t3", 0, 2000, "2000="))
    # c1 [qs, qe) where it belongs, a line per segment
    def home(qs, qe):
        for name, so, n in tiles:
            a, b = max(24000 - qe, so), min(24000 - qs, so + n)
            if a < b: expect.append(line(q, c1, 24000 - b, 24000 - a, "-", name, a - so, b - so))
    if contig == "c2": continue                             # S8: c1 and c2 are as large as each other, and c1 is the first by name
    if hap in ("S1", "S5", "S6", "S7", "S8"): home(6000, 9000)
    if hap == "S2": home(8500, 9000); home(6000, 8000)      # c2 has chrA 15500-16000
    if hap == "S3": home(6000, 7000); home(7300, 9000)      # c1 7000-7300 is aligned already
    if hap != "S4": home(15000, 18000)                      # S4: its reverse-strand line is not on the reference
for hap in ("T1", "T2", "T3", "T4", "T5", "T6"):
    c1 = tA + rc(tX) + rc(tM) + tB
    q = "id=%s|c1" % hap
    fasta[hap] = [(q, c1)]
    paf.append(line(q, c1, 0, 4000, "+", "w1", 0, 4000))
    paf.append(line(q, c1, 4000, 5500, "+", "w2", 0, 1500))
    paf.append(line(q, c1, 5500, 9500, "-", "w3", 0, 4000))
    paf.append(line(q, c1, 9500, 13500, "+", "w6", 0, 4000))
    expect.append(line(q, c1, 4000, 5500, "-", "w4", 0, 1500))
open("rh.paf", "w").write("\n".join(paf) + "\n")
open("rh.expect", "w").write("\n".join(expect) + "\n")
with open("rh.seqfile", "w") as seqfile, open("rh.gz.seqfile", "w") as gz_seqfile:
    seqfile.write("((S1,S2),S3,S4,S5,S6,S7,S8,T1,T2,T3,T4,T5,T6);\n")
    for hap, records in fasta.items():
        seqfile.write("%s\trh.%s.fa\n" % (hap, hap))
        gz_seqfile.write("%s file://%s/rh.%s.fa.gz\n" % (hap, os.getcwd(), hap))
        with open("rh.%s.fa" % hap, "w") as fa:
            for name, s in records: fa.write(">%s and a description\n" % name + "".join(s[i:i + 70] + "\n" for i in range(0, len(s), 70)))
        with gzip.open("rh.%s.fa.gz" % hap, "wt") as fa:
            for name, s in records: fa.write(">%s\n%s\n" % (name.split("|")[1], s))
EOF
gzip -c rh.gfa > rh.gfa.gz
R="--divergent --rehome -r REF -t g|"

paf-unalign rh.paf --rehome -G rh.gfa -S rh.seqfile -M minimap2 > /dev/null 2> rh.err
is "$?,$(grep -c 'needs it' rh.err)" "1,1" "--rehome needs --divergent"
paf-unalign rh.paf --divergent --graph rh.gfa > /dev/null 2> rh.err
is "$?,$(grep -c 'graph is an option of --rehome' rh.err)" "1,1" "and its options need it"
paf-unalign rh.paf $R -S rh.seqfile -M minimap2 > /dev/null 2> rh.err
is "$?,$(grep -c 'needs --graph, --seqfile and --minimap2' rh.err)" "1,1" "the graph, the sequences and minimap2 have to be given"
paf-unalign rh.paf $R -G rh.gfa -S rh.seqfile -M ./no-such-minimap2 > rh.out 2> rh.err
is "$?,$(grep -c 'cannot run ./no-such-minimap2' rh.err),$(cat rh.out | wc -l),$(ls -d paf-unalign.?????? 2> /dev/null | wc -l)" "1,1,0,0" "a minimap2 that does not run is an error, before anything is written"

if [ -n "$MM2" ]; then
    paf-unalign rh.paf --divergent -r REF -t 'g|' > rh.div 2> /dev/null
    N=$(cat rh.div | wc -l)
    paf-unalign rh.paf $R -G rh.gfa -S rh.seqfile -M "$MM2" --rehome-log rh.log > rh.out 2> rh.err
    is $? 0 "runs"
    head -n $N rh.out | cmp - rh.div
    is $? 0 "the lines of the divergent step come first, as it writes them"
    tail -n +$((N + 1)) rh.out > rh.new
    diff <(grep 'id=S1|' rh.new) <(grep 'id=S1|' rh.expect)
    is $? 0 "a stretch is re-homed on the other strand, as the continuation of the line beside it: a line per rank-0 segment"
    diff <(grep 'id=S2|' rh.new) <(grep 'id=S2|' rh.expect)
    is $? 0 "what the haplotype already covers of the target is left to the line that has it"
    diff <(grep 'id=S3|' rh.new) <(grep 'id=S3|' rh.expect)
    is $? 0 "and what the contig already has aligned of the query is left out"
    is "$(grep -c 'id=S4|' rh.new)" 0 "a stretch with no line of the other strand on the reference stays un-aligned"
    diff <(grep 'id=S5|' rh.new) <(grep 'id=S5|' rh.expect)
    is $? 0 "the mismatches of a new line are in its cigar"
    diff <(grep 'id=S6|' rh.new) <(grep 'id=S6|' rh.expect)
    is "$?,$(grep -c 'g|t[245]' rh.new)" "0,3" "a stretch is mapped to the reference contig that its contig's lines are on"
    diff <(grep 'id=S7|' rh.new) <(grep 'id=S7|' rh.expect)
    is "$?,$(grep -P '^id=S7\|c1\t\+\t6000\t' rh.log | cut -f 9,10,17)" "$(printf '0,id=REF|chrA,id=REF|chrC\t1\t2')" "and to each of them when they are on two, for the one it has a home on"
    diff <(grep 'id=S8|' rh.new) <(grep 'id=S8|' rh.expect)
    is "$?,$(grep -c 'id=S8|c2' rh.new)" "0,0" "of two stretches as large as each other that want one target, the first by contig name has it"
    diff rh.new rh.expect
    is $? 0 "the new lines come in the order of their stretches"
    is "$(grep -P '^id=S2\|c1\t\+\t6000\t' rh.log)" "$(printf 'id=S2|c1\t+\t6000\t9000\t0\t0\t3000\t0.0500\tid=REF|chrA\t1\t0\t3000\t3000\t0.0000\t2500\t0.0000\t3')" "a stretch is logged with what became of it"
    is "$(grep -P '^id=S4\|c1\t\+\t6000\t' rh.log | cut -f 9-)" "$(printf '*\t0\t-1\t0\t0\t0.0000\t0\t0.0000\t0')" "and one that was not mapped"
    is "$(grep -c '22 stretches with such a line of the other strand within 100000 bp mapped to 3 reference contigs' rh.err),$(grep -c 're-homed 50200 aligned bp .* of 20 stretches as 29 lines' rh.err)" "1,1" "the step says what it did"
    # 63000 - 50200 is 12800, but 300 bp of the query was aligned already: what stays un-aligned is counted in the query
    is "$(grep -c "12500 of the stretches' 63000 query bp stay un-aligned" rh.err)" 1 "and what of the stretches no line covers"
    is "$(ls -d paf-unalign.?????? 2> /dev/null | wc -l)" 0 "and removes the files it gave minimap2"

    # gzipped inputs, FASTA records named without their haplotype, a seqfile of file:// paths, and more threads
    paf-unalign rh.paf $R -G rh.gfa.gz -S rh.gz.seqfile -M "$MM2" -j 3 2> /dev/null | cmp - rh.out
    is $? 0 "the graph and the FASTA files can be gzipped, and a record named as its contig without the haplotype"

    # the thresholds
    paf-unalign rh.paf $R -G rh.gfa -S rh.seqfile -M "$MM2" --rehome-max-ratio 0.2 2> /dev/null | tail -n +$((N + 1)) > rh.new
    is "$(grep -c 'id=S5|' rh.new),$(cat rh.new | wc -l)" "1,27" "a hit at more than --rehome-max-ratio of the stretch's mismatch rate is not good enough"
    paf-unalign rh.paf $R -G rh.gfa -S rh.seqfile -M "$MM2" --rehome-min-gain 0.04 2> /dev/null | tail -n +$((N + 1)) > rh.new
    is "$(grep -c 'id=S5|' rh.new),$(cat rh.new | wc -l)" "3,29" "nor one less than --rehome-min-gain under it"
    paf-unalign rh.paf $R -G rh.gfa -S rh.seqfile -M "$MM2" --rehome-min-matches 6001 2> /dev/null | cmp - rh.div
    is $? 0 "a line of the other strand needs --rehome-min-matches to be continued"
    paf-unalign rh.paf $R -G rh.gfa -S rh.seqfile -M "$MM2" --rehome-min-piece 501 2> /dev/null | tail -n +$((N + 1)) > rh.new
    is "$(grep -c 'id=S2|' rh.new),$(cat rh.new | wc -l)" "3,28" "a piece under --rehome-min-piece is not written"

    # what becomes of a stretch is its own business.  With --rehome-tolerance 1500 the stretch of each of T1 to T6 has two
    # hits that are as good as each other, and minimap2 writes them in an order that goes by the name it is given for the
    # query; S8's two contigs want the same targets
    Y="--rehome-tolerance 1500"
    grep -P '^id=(REF|T\d)\|' rh.paf > rh.t.paf
    grep '^T' rh.seqfile > rh.t.seqfile
    paf-unalign rh.t.paf $R $Y -G rh.gfa -S rh.t.seqfile -M "$MM2" 2> /dev/null | grep -P '\t-\tg\|w[45]\t' > rh.t.new
    is "$(cat rh.t.new | wc -l),$(grep -c 'g|w4' rh.t.new)" "6,6" "of two hits as good as each other the first by reference position is taken"
    paf-unalign rh.paf $R $Y -G rh.gfa -S rh.seqfile -M "$MM2" -j 1 > rh.all 2> /dev/null
    tail -n +$((N + 1)) rh.all | grep 'id=T' | cmp - rh.t.new
    is $? 0 "a stretch is re-homed alone as it is with other haplotypes before it in the PAF and in the seqfile"
    tac rh.paf > rh.rev.paf
    tac rh.seqfile > rh.rev.seqfile
    grep -vP '^S\ts\d' rh.gfa > rh.rev.gfa
    grep -P '^S\ts\d' rh.gfa | tac >> rh.rev.gfa
    paf-unalign rh.rev.paf $R $Y -G rh.rev.gfa -S rh.rev.seqfile -M "$MM2" 2> /dev/null | tail -n +$((N + 1)) | cmp - <(tail -n +$((N + 1)) rh.all)
    is $? 0 "the new lines, and their order, do not go by the order of the lines of the PAF, the seqfile or the graph"
    paf-unalign rh.paf $R $Y -G rh.gfa -S rh.seqfile -M "$MM2" -j 4 2> /dev/null | cmp - rh.all
    is $? 0 "nor by the threads"

    # all three steps: S2's c2 has part of R2 at no mismatch, so the one-to-one step cuts it out of c1's arm first
    paf-unalign rh.paf --one-to-one $R -G rh.gfa -S rh.seqfile -M "$MM2" --rehome-log rh.three.log > rh.three 2> rh.err
    is $? 0 "the three steps run"
    paf-unalign rh.paf --one-to-one -r REF -t 'g|' > rh.mid 2> /dev/null
    paf-unalign rh.mid $R -G rh.gfa -S rh.seqfile -M "$MM2" --rehome-log rh.two.log 2> /dev/null | cmp - rh.three && cmp rh.two.log rh.three.log
    is $? 0 "and are the one-to-one step and then the other two"

    # sequences that are not the PAF's
    grep -v S3 rh.seqfile > rh.short.seqfile
    paf-unalign rh.paf $R -G rh.gfa -S rh.short.seqfile -M "$MM2" > rh.new 2> rh.err
    is "$?,$(grep -c 'has no FASTA file for id=S3' rh.err),$(ls -d paf-unalign.?????? 2> /dev/null | wc -l)" "1,1,0" "a haplotype with no FASTA file is an error"
    sed 's/rh.S3.fa/rh.S1.fa/' rh.seqfile > rh.short.seqfile
    paf-unalign rh.paf $R -G rh.gfa -S rh.short.seqfile -M "$MM2" > rh.new 2> rh.err
    is "$?,$(grep -c 'no sequence for id=S3|c1' rh.err)" "1,1" "as is a FASTA file without the contig"
    # a graph with no segment over the first 6 kb of chrA: the reference contig is N there, and the rest is where it was
    grep -vP '^S\ts1\t' rh.gfa > rh.other.gfa
    paf-unalign rh.paf $R -G rh.other.gfa -S rh.seqfile -M "$MM2" 2> rh.err | cmp - rh.out
    is "$?,$(grep -c '6000 bp of them under no segment' rh.err)" "0,1" "a reference contig can have stretches that no segment covers"
    awk 'BEGIN{FS=OFS="\t"} $2 == "s4" {$3 = substr($3, 1, 1100)} {print}' rh.gfa > rh.other.gfa
    paf-unalign rh.paf $R -G rh.other.gfa -S rh.seqfile -M "$MM2" > rh.new 2> rh.err
    is "$?,$(grep -c 'segment s4 is 1100 bases in --graph' rh.err)" "1,1" "and a graph whose segments are not the targets"
fi

rm -f o2o.paf o2o.out o2o.err o2o.log o2o.expect
rm -f ud.paf ud1.paf ud.out ud.err ud.log ud.expect ud.mid ud.two ud.count both.o2o.log both.div.log step.o2o.log step.div.log
rm -f rh.gfa rh.gfa.gz rh.other.gfa rh.paf rh.expect rh.seqfile rh.gz.seqfile rh.short.seqfile rh.[ST]?.fa rh.[ST]?.fa.gz
rm -f rh.out rh.err rh.div rh.new rh.log rh.mid rh.three rh.three.log rh.two.log
rm -f rh.t.paf rh.t.seqfile rh.t.new rh.all rh.rev.paf rh.rev.seqfile rh.rev.gfa
