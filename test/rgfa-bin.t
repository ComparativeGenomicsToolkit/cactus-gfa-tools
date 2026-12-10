#!/usr/bin/env bash

BASH_TAP_ROOT=./bash-tap
. ${BASH_TAP_ROOT}/bash-tap-bootstrap

PATH=../bin:..:$PATH

plan tests 36

# synthetic data, from a fixed seed.  The reference has three 20 kb contigs, named the way cactus
# names them (id=REF|chrA).  A 3 kb segment is copied into both chrA and chrB, so its k-mers are on
# two contigs, and chrC ends in a tandem repeat, so its k-mers occur many times on one contig.
python3 - <<'EOF'
import random
random.seed(17)
def rand(n):
    return ''.join(random.choice('ACGT') for _ in range(n))
def rc(s):
    return s[::-1].translate(str.maketrans('ACGTacgtN', 'TGCAtgcaN'))
def fa(path, recs):
    with open(path, 'w') as f:
        for name, seq in recs:
            f.write('>%s some description\n' % name)
            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + '\n')
shared = rand(3000)
chrA = rand(8000) + shared + rand(9000)
chrB = rand(12000) + shared + rand(5000)
chrC = rand(14000) + rand(50) * 120
fa('rb.ref.fa', [('id=REF|chrA', chrA), ('id=REF|chrB', chrB), ('id=REF|chrC', chrC)])
masked = chrA[0:4000] + 'N' * 500 + chrA[4500:8000].lower()
fa('rb.q1.fa', [
    ('id=S1|a', chrA[1000:7000]),                          # chrA
    ('id=S1|b_rc', rc(chrB[1000:11000])),                  # chrB, reverse strand
    ('id=S1|novel', rand(10000)),                          # nothing in the reference
    ('id=S1|chimera', chrA[0:6000] + chrB[0:6000]),        # half and half: not unique
    ('id=S1|mostly_a', chrA[0:7500] + chrB[0:500]),        # 15:1 for chrA
    ('id=S1|short', chrA[100:120]),                        # shorter than a k-mer
    ('id=S1|masked', masked),                              # chrA with an N run and soft-masking
    ('id=S1|shared', shared),                              # only k-mers on two contigs
    ('id=S1|half_a', chrA[11000:16000] + rand(5000)),      # half chrA, half novel
    ('id=S1|repeat', chrC[14000:]),                        # only k-mers repeated on chrC
    ('id=S1|empty', ''),                                   # a header and no sequence
])
fa('rb.q2.fa', [
    ('id=REF|chrB', chrB),                                 # a reference contig itself
    ('id=REF|chrZ', chrC[0:8000]),                         # a reference contig with no bin of its name
    ('id=S2|c', chrC[2000:12000]),
])
EOF
gzip -c rb.q2.fa > rb.q2.fa.gz

assigned() {
    # the bin a contig went to in an rgfa-bin log, or "-" when it was left for alignment
    # (names are compared as strings: they have a | in them)
    awk -v name="$2" '/^(Assigned (ref-)?contig to |Left for alignment: )/ {
        i = index($0, ": "); split(substr($0, i + 2), w, " ")
        if (w[1] != name) next
        if ($0 ~ /^Left/) print "-"
        else { b = substr($0, 1, i - 1); sub(/^Assigned (ref-)?contig to /, "", b); print b }
    }' "$1"
}

rm -f rb_*.fa_contigs
rgfa-bin -f rb.ref.fa -n 0.25 -Q 2 -m 20 -b rb_ -u rb.unassigned -L rb.log -o rb.stats rb.q1.fa > rb.out 2> rb.err
is $? 0 "runs"
is "$(assigned rb.log 'id=S1|a')" "chrA" "a piece of a reference contig goes to it, named without the id= prefix"
is "$(assigned rb.log 'id=S1|b_rc')" "chrB" "so does one on the reverse strand"
is "$(assigned rb.log 'id=S1|masked')" "chrA" "N runs and soft-masking don't get in the way"
is "$(assigned rb.log 'id=S1|novel')" "-" "sequence that isn't in the reference is left for alignment"
is "$(assigned rb.log 'id=S1|chimera')" "-" "half one contig and half another fails the uniqueness test"
is "$(assigned rb.log 'id=S1|mostly_a')" "chrA" "15:1 passes uniqueness 2"
is "$(assigned rb.log 'id=S1|short')" "-" "a contig shorter than a k-mer is left for alignment"
is "$(assigned rb.log 'id=S1|empty')" "-" "so is one with no sequence"
is "$(assigned rb.log 'id=S1|shared')" "-" "k-mers on two reference contigs count for neither"
is "$(assigned rb.log 'id=S1|repeat')" "-" "nor do k-mers repeated on one reference contig"
is "$(assigned rb.log 'id=S1|half_a')" "chrA" "half on chrA passes coverage 0.25"
is "$(cat rb_chrA.fa_contigs | tr '\n' ' ')" "id=S1|a id=S1|mostly_a id=S1|masked id=S1|half_a " "chrA.fa_contigs lists its contigs in input order"
is "$(cat rb_chrB.fa_contigs)" "id=S1|b_rc" "chrB.fa_contigs too"
is "$(ls rb_*.fa_contigs | tr '\n' ' ')" "rb_chrA.fa_contigs rb_chrB.fa_contigs " "a bin nothing went to gets no file"
is "$(cat rb.unassigned | tr '\n' ' ')" "id=S1|novel id=S1|chimera id=S1|short id=S1|shared id=S1|repeat id=S1|empty " "the contigs left for alignment are listed, in input order"
is "$(grep -c '^Assigned contig to chrA: id=S1|a  len=6000 cov=' rb.log)" "1" "the log line has rgfa-split's form"
is "$(grep -A3 '^Left for alignment: id=S1|chimera ' rb.log | grep -c '^  chr[AB]: ')" "2" "an ambiguous contig's log lists its bins' k-mers"
is "$(awk -F'\t' '$1 == "id=S1|shared" { print ($5 > 0 && $8 == 0) }' rb.stats)" "1" "the stats count the shared k-mers apart"
is "$(awk -F'\t' '$1 == "id=S1|repeat" { print ($6 > 0 && $8 == 0) }' rb.stats)" "1" "and the repeated ones"

# -U: the contigs left for alignment, with their sequences exactly as they came in, in input order
# across several files read on several threads
rgfa-bin -f rb.ref.fa -n 0.25 -Q 2 -t 2 -u rb.unassigned2 -U rb.left.fa rb.q1.fa rb.q2.fa.gz rb.q1.fa 2> rb.err
cat rb.q1.fa rb.q2.fa > rb.qall.fa
python3 - rb.qall.fa rb.left.fa rb.unassigned2 > rb.check <<'PYEOF'
import sys
def read(path):
    recs, name = {}, None
    order = []
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('>'):
            name = line[1:].split()[0]; recs[name] = []; order.append(name)
        else:
            recs[name].append(line)
    return order, {n: ''.join(v) for n, v in recs.items()}
q_order, q = read(sys.argv[1])
l_order, l = read(sys.argv[2])
want = [x.strip() for x in open(sys.argv[3])]
print('names', l_order == want)
print('seqs', all(l[n] == q[n] for n in l_order))
PYEOF
is "$(grep -c True rb.check)" "2" "-U writes the contigs left for alignment, in order"
is "$(grep -A1 '^>id=S1|chimera' rb.left.fa | head -2 | tail -1 | wc -c)" "81" "with their sequence wrapped at 80"
is "$(ls rb.left.fa.part* 2> /dev/null | wc -l)" "0" "and the parts it was put together from are gone"

# rgfa-split's coverage thresholds by contig length: under 100 kb (all of these) needs 0.75 here
rgfa-bin -f rb.ref.fa -n 0.75 -n 0.25 -T 100000 -Q 2 -L rb.log2 rb.q1.fa 2> rb.err
is "$(assigned rb.log2 'id=S1|half_a')" "-" "a small contig needs the coverage of its size class"
is "$(assigned rb.log2 'id=S1|a')" "chrA" "a clean one still passes it"
grep -q '^Left for alignment: id=S1|half_a  len=10000 cov=0\.[0-9]* (vs 0.75)' rb.log2
is $? 0 "the log gives the threshold the contig needed"

rgfa-bin -f rb.ref.fa -n 0.25 -Q 20 -L rb.log3 rb.q1.fa 2> rb.err
is "$(assigned rb.log3 'id=S1|mostly_a')" "-" "15:1 fails uniqueness 20"

rgfa-bin -f rb.ref.fa -n 0.25 -Q 2 -m 100000 -L rb.log4 rb.q1.fa 2> rb.err
is "$(assigned rb.log4 'id=S1|a')" "-" "too few hits (-m) leaves a contig for alignment"

# reference contigs (-r) go to the bin of their own name, as rgfa-split places them; gzipped input
rgfa-bin -f rb.ref.fa -n 0.25 -Q 2 -r 'id=REF|' -L rb.log5 rb.q2.fa.gz 2> rb.err
is $? 0 "reads a gzipped fasta"
is "$(grep -c '^Assigned ref-contig to chrB: id=REF|chrB ' rb.log5)" "1" "a reference contig goes to its own bin"
is "$(assigned rb.log5 'id=REF|chrZ')" "chrC" "one with no bin of its name goes to its best bin"
is "$(assigned rb.log5 'id=S2|c')" "chrC" "everything else is tested as usual"

# several query files on several threads: the same output as on one
rgfa-bin -f rb.ref.fa -n 0.25 -Q 2 -t 1 -b rb_t1_ -L rb_t1.log -o rb_t1.stats rb.q1.fa rb.q2.fa.gz rb.q1.fa 2> rb.err
rgfa-bin -f rb.ref.fa -n 0.25 -Q 2 -t 3 -b rb_t3_ -L rb_t3.log -o rb_t3.stats rb.q1.fa rb.q2.fa.gz rb.q1.fa 2> rb.err
diff rb_t1.log rb_t3.log > /dev/null && diff rb_t1.stats rb_t3.stats > /dev/null && diff rb_t1_chrA.fa_contigs rb_t3_chrA.fa_contigs > /dev/null
is $? 0 "the output doesn't depend on the number of threads"

# errors
rgfa-bin -f rb.ref.fa rb.missing.fa > /dev/null 2> rb.err
isnt $? 0 "a missing query is an error"
head -c 300 rb.q2.fa.gz > rb.trunc.fa.gz
rgfa-bin -f rb.ref.fa rb.trunc.fa.gz > /dev/null 2> rb.err
isnt $? 0 "a truncated gzip is an error"
rgfa-bin -f rb.ref.fa -n 0.75 -n 0.25 rb.q1.fa > /dev/null 2> rb.err
isnt $? 0 "-n without its -T is an error"

rm -f rb.left.fa rb.qall.fa rb.unassigned2 rb.check rb.ref.fa rb.q1.fa rb.q2.fa rb.q2.fa.gz rb.trunc.fa.gz rb.out rb.err rb.unassigned rb.log* rb.stats rb_*.fa_contigs rb_t1.* rb_t3.* rb_t1_* rb_t3_*
