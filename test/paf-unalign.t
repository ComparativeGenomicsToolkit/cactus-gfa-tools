#!/usr/bin/env bash

BASH_TAP_ROOT=./bash-tap
. ${BASH_TAP_ROOT}/bash-tap-bootstrap

PATH=../bin:$PATH

plan tests 47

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

rm -f o2o.paf o2o.out o2o.err o2o.log o2o.expect
rm -f ud.paf ud1.paf ud.out ud.err ud.log ud.expect ud.mid ud.two ud.count both.o2o.log both.div.log step.o2o.log step.div.log
