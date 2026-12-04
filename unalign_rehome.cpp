/*
 * unalign_rehome.cpp: paf-unalign's --rehome step.
 *
 * The --divergent step cuts the stretches of a contig that are aligned, at the divergence between two
 * copies of an inverted repeat, to the copy they do not come from.  This step gives them back the
 * alignment they should have had: on the other strand, as the continuation of the contig's
 * neighbouring alignment of that strand into the repeat.  It needs the sequences, and minimap2.
 *
 * For each stretch that was cut (a contig, a strand S, [a, b) of the contig):
 *   1. its sequence is mapped to a reference contig with minimap2 -c --eqx -x asm20 --secondary=yes
 *      -N 50 -p 0.3.  A reference contig is an SN:Z: of the graph's rank-0 segments (SR:i:0), which
 *      spell it at their offsets (SO:i:).  The stretch is mapped to every reference contig on which
 *      its contig has a neighbour line (see 2) of the other strand within --rehome-distance of it;
 *   2. a hit is a candidate if it is on the strand opposite to S and continues a neighbour: a line of
 *      the contig, as the divergent step wrote it, on a rank-0 segment of that reference contig, on
 *      the hit's strand, with at least --rehome-min-matches matching bases, within --rehome-distance
 *      of the hit along the query, whose diagonal (query - reference forward, query + reference
 *      reverse, at the two ends that face each other) is within --rehome-tolerance, and
 *      --rehome-gap-tolerance x the query bases between the two, of the hit's.  The candidates are
 *      taken best first (= less X), each for the query that the ones before it left;
 *   3. the hit is cut down to where it is clearly good: its bins that the divergent step would flag
 *      are dropped, and a run of the others is kept if it has at least --rehome-min-keep aligned
 *      bases, at a mismatch rate of at most --rehome-max-ratio x the stretch's and at least
 *      --rehome-min-gain under it;
 *   4. one-to-one, and the lines that are there win: what the haplotype already covers of the
 *      reference contig is cut out, and then what the contig already has aligned of the query;
 *   5. what is left, in pieces of at least --rehome-min-piece aligned bases, is written as lines on
 *      the rank-0 segments, one per segment, with the neighbour's MAPQ and the tags before its
 *      cg:Z:, so that the line filter that follows treats them as lines of the neighbour's record.
 * The stretches are taken largest first (by the aligned bases the divergent step counted), so that
 * of two that want the same target the larger has it.  A stretch with no such hit stays un-aligned.
 *
 * What becomes of a stretch depends on the stretch, on the lines of its haplotype and on the graph,
 * and on nothing else: not on the other haplotypes of the PAF, on the order of its lines or of the
 * graph's, or on the threads.  Every order is a full one:
 *   - a query is named for minimap2 by what it is, <contig>:<start>-<end>:<strand>.  minimap2 breaks
 *     its own ties by a hash of the name, among them which secondary hits it keeps of more than -N,
 *     so a name that was the stretch's number in the run made its hits depend on the run;
 *   - the stretches are taken by their aligned bases, most first, and then by contig name, strand
 *     (forward first), start and end;
 *   - the candidates of a stretch by their = less X, most first, and then by the name of the
 *     reference contig, the hit's reference start and end, its query start and end, and its cigar;
 *   - of the neighbours that are as near a hit as each other, the first by query start, query end,
 *     reference start, reference end, and MAPQ and tags.
 * The new lines come in that order of stretches and candidates, and those of one candidate along its
 * query, then its reference.
 *
 * This is rehome.py, the prototype it was written from, but for those orders: the prototype numbered
 * its queries, and left ties to the order of the input and of minimap2's output.  Three things are
 * the prototype's and are kept as they are: the stretch's mismatch rate in 3 is the one the divergent
 * step logs, rounded to four places; the neighbour of a hit is looked for among the lines from the
 * last one that ends before the hit's reach back, so a line that starts earlier still and reaches the
 * hit is not seen (neighbour()); and a column where both sequences have an ambiguous base is '=',
 * as minimap2 --eqx writes it.
 *
 * Every line written is checked against the two sequences first, column by column.
 */

#include "unalign_rehome.hpp"
#include "zip_common.hpp"

#include <fstream>
#include <iostream>
#include <map>
#include <streambuf>
#include <unordered_map>

using namespace std;

namespace {

typedef pair<int64_t, int64_t> Interval;

[[noreturn]] void fail(const string& msg) {
    throw runtime_error(msg);
}

struct Op {
    int64_t n;
    char op;
};

/* an alignment: r is the reference position of its first column and q the query position at it (the
   first base forward; one past the highest base reverse, where the query runs down).  The operations
   are in reference order */
struct Aln {
    bool reverse = false;
    int64_t r = 0, q = 0;
    vector<Op> ops;
};

struct Counts {
    int64_t eq = 0, x = 0, ins = 0, del = 0;
    int64_t aligned() const { return eq + x; }
};

Counts count(const Aln& al) {
    Counts c;
    for (const Op& op : al.ops) {
        switch (op.op) {
        case '=': c.eq += op.n; break;
        case 'X': c.x += op.n; break;
        case 'I': c.ins += op.n; break;
        default: c.del += op.n;
        }
    }
    return c;
}

struct Span {
    int64_t rs, re, qs, qe;
};

Span span(const Aln& al) {
    Counts c = count(al);
    int64_t rl = c.eq + c.x + c.del, ql = c.eq + c.x + c.ins;
    Span s;
    s.rs = al.r;
    s.re = al.r + rl;
    s.qs = al.reverse ? al.q - ql : al.q;
    s.qe = al.reverse ? al.q : al.q + ql;
    return s;
}

/* the part of al whose reference (by_ref) or query positions are in [lo, hi), into out; false if no
   aligned base is left.  An indel is the part's if it lies strictly inside [lo, hi), and those left
   at either end go */
bool restrict(const Aln& al, int64_t lo, int64_t hi, bool by_ref, Aln& out) {
    out.reverse = al.reverse;
    out.ops.clear();
    int64_t r = al.r, q = al.q;
    bool started = false;
    for (const Op& op : al.ops) {
        bool on_ref = op.op != 'I', on_query = op.op != 'D';
        int64_t a = 0, b = 0, n = op.n;
        if (by_ref) {
            if (r >= hi) {
                break;
            }
            if (on_ref) {
                a = max((int64_t)0, lo - r);
                b = min(n, hi - r);
            } else if (lo < r) {
                b = n;
            }
        } else {
            if (al.reverse ? q <= lo : q >= hi) {
                break;
            }
            if (on_query) {
                a = max((int64_t)0, al.reverse ? q - hi : lo - q);
                b = min(n, al.reverse ? q - lo : hi - q);
            } else if (lo < q && q < hi) {
                b = n;
            }
        }
        if (b > a) {
            if (!started) {
                out.r = r + (on_ref ? a : 0);
                out.q = q + (on_query ? (al.reverse ? -a : a) : 0);
                started = true;
            }
            if (!out.ops.empty() && out.ops.back().op == op.op) {
                out.ops.back().n += b - a;
            } else {
                out.ops.push_back({b - a, op.op});
            }
        }
        if (on_ref) {
            r += n;
        }
        if (on_query) {
            q += al.reverse ? -n : n;
        }
    }
    size_t head = 0;
    while (head < out.ops.size() && (out.ops[head].op == 'I' || out.ops[head].op == 'D')) {
        if (out.ops[head].op == 'D') {
            out.r += out.ops[head].n;
        } else {
            out.q += al.reverse ? -out.ops[head].n : out.ops[head].n;
        }
        ++head;
    }
    out.ops.erase(out.ops.begin(), out.ops.begin() + head);
    while (!out.ops.empty() && (out.ops.back().op == 'I' || out.ops.back().op == 'D')) {
        out.ops.pop_back();
    }
    return !out.ops.empty();
}

// sorted, with those that overlap or touch made one
void merge(vector<Interval>& v) {
    sort(v.begin(), v.end());
    size_t n = 0;
    for (const Interval& iv : v) {
        if (n > 0 && iv.first <= v[n - 1].second) {
            v[n - 1].second = max(v[n - 1].second, iv.second);
        } else {
            v[n++] = iv;
        }
    }
    v.resize(n);
}

// [lo, hi) less the merged intervals: what is free of them
void subtract(int64_t lo, int64_t hi, const vector<Interval>& merged, vector<Interval>& out) {
    out.clear();
    int64_t p = lo;
    // from the last that starts at or before lo
    size_t i = upper_bound(merged.begin(), merged.end(), lo,
                           [](int64_t v, const Interval& iv) { return v < iv.first; }) - merged.begin();
    i = i > 0 ? i - 1 : 0;
    for (; i < merged.size() && merged[i].first < hi; ++i) {
        if (merged[i].second > p) {
            if (merged[i].first > p) {
                out.push_back(make_pair(p, min(merged[i].first, hi)));
            }
            p = max(p, merged[i].second);
        }
    }
    if (p < hi) {
        out.push_back(make_pair(p, hi));
    }
}

// [a, b) into the merged intervals
void add_interval(vector<Interval>& merged, int64_t a, int64_t b) {
    size_t i = lower_bound(merged.begin(), merged.end(), make_pair(a, a)) - merged.begin();
    if (i > 0 && merged[i - 1].second >= a) {
        --i;
    }
    size_t j = i;
    for (; j < merged.size() && merged[j].first <= b; ++j) {
        a = min(a, merged[j].first);
        b = max(b, merged[j].second);
    }
    merged.erase(merged.begin() + i, merged.begin() + j);
    merged.insert(merged.begin() + i, make_pair(a, b));
}

// minimap2's codes: A, C, G and T or U, in either case, and one for everything else
inline int base_code(char c) {
    switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': case 'U': case 'u': return 3;
    default: return 4;
    }
}

int64_t parse_number(const string& s, size_t start, size_t length, const string& what) {
    if (length == 0) {
        fail("empty " + what);
    }
    int64_t v = 0;
    size_t i = start, end = start + length;
    bool neg = s[i] == '-';
    for (i += neg ? 1 : 0; i < end; ++i) {
        if (s[i] < '0' || s[i] > '9') {
            fail(what + " is not a number: " + s.substr(start, length));
        }
        v = v * 10 + (s[i] - '0');
    }
    return neg ? -v : v;
}

// the cigar in [start, start + length) of s: =, X, I and D, in reference order
void parse_ops(const string& s, size_t start, size_t length, vector<Op>& ops, const string& what) {
    ops.clear();
    int64_t n = 0;
    bool digits = false;
    for (size_t i = start; i < start + length; ++i) {
        char c = s[i];
        if (c >= '0' && c <= '9') {
            n = n * 10 + (c - '0');
            digits = true;
        } else {
            if (!digits || (c != '=' && c != 'X' && c != 'I' && c != 'D')) {
                fail("cannot read the cigar of " + what + " at \"" + s.substr(i, 10) + "\" (expected =, X, I and D operations)");
            }
            if (n > 0) {
                ops.push_back({n, c});
            }
            n = 0;
            digits = false;
        }
    }
    if (digits) {
        fail("the cigar of " + what + " ends in a number");
    }
}

string fixed4(double v) {
    char buffer[64];
    snprintf(buffer, sizeof(buffer), "%.4f", v);
    return buffer;
}

// a rank-0 segment
struct Tile {
    int64_t so, length;
    string name;
};

// a reference contig: an SN of the rank-0 segments, which lie on it at their SO
struct RefContig {
    string name;
    vector<Tile> tiles;     // in SO order
    int64_t length = 0;     // the end of the last
    string seq;             // once a stretch is mapped to it; N where no segment lies
};

struct SegmentRef {
    uint32_t ref, tile;
};

// a line that a hit can continue.  They are kept in the order of all five: the tags are numbered in their own order
struct NbrRow {
    int64_t qs, qe, rs, re;
    uint32_t tags;
    bool operator<(const NbrRow& o) const {
        if (qs != o.qs) return qs < o.qs;
        if (qe != o.qe) return qe < o.qe;
        if (rs != o.rs) return rs < o.rs;
        if (re != o.re) return re < o.re;
        return tags < o.tags;
    }
};

// a contig with a stretch
struct Contig {
    string name;
    uint32_t hap;
    int64_t length;
    vector<Interval> covered;                               // of the query, by its lines
    map<pair<int, uint32_t>, vector<NbrRow>> neighbours;    // by strand and reference contig
};

// a haplotype with a stretch
struct Hap {
    string name;
    map<uint32_t, vector<Interval>> covered;                // of each reference contig, by its lines
};

struct Stretch {
    uint32_t contig;
    int strand;
    int64_t a, b;
    int64_t aligned, mismatches;
    double rate;            // as the divergent step logs it
    bool on_minority;
    int64_t distance;
    vector<uint32_t> refs;  // the reference contigs it is mapped to
    // what became of it
    int64_t hits_other = 0, gap = -1, contiguous = 0, good = 0, good_x = 0, target_kept = 0, out = 0, out_x = 0, rows = 0;
};

struct Hit {
    uint32_t ref;
    bool reverse;
    int64_t qs, qe, rs, re;
    string cigar;
};

// writes to a stream, and keeps what was written when it is asked to
class Tee : public streambuf {
public:
    Tee(ostream& down, string& seen, const bool& keep) : down_(down), seen_(seen), keep_(keep) {}

protected:
    int_type overflow(int_type c) override {
        if (!traits_type::eq_int_type(c, traits_type::eof())) {
            char ch = traits_type::to_char_type(c);
            xsputn(&ch, 1);
        }
        return traits_type::not_eof(c);
    }
    streamsize xsputn(const char* s, streamsize n) override {
        down_.write(s, n);
        if (keep_) {
            seen_.append(s, n);
        }
        return n;
    }
    int sync() override {
        down_.flush();
        return 0;
    }

private:
    ostream& down_;
    string& seen_;
    const bool& keep_;
};

// the sequences of one haplotype's stretches, out of its FASTA file
struct FastaJob {
    string hap;
    string path;
    vector<uint32_t> contigs;                       // those with a stretch that is mapped
    unordered_map<string, size_t> by_name;          // into contigs
    vector<vector<uint32_t>> stretches;             // of each
};

}   // namespace

struct Rehome::Impl {
    RehomeParams P;
    string minimap2_version;
    vector<string> minimap2_extra;
    unordered_map<string, string> fasta_of;         // event -> path
    vector<RefContig> refs;                         // in the graph's order
    unordered_map<string, SegmentRef> segments;     // the rank-0 segments

    vector<Stretch> stretches;                      // in the divergent step's order
    vector<Contig> contigs;
    unordered_map<string, uint32_t> contig_ids;
    vector<Hap> haps;
    unordered_map<string, uint32_t> hap_ids;
    vector<string> tags;                            // MAPQ and the tags before cg:Z:, of the neighbour lines
    unordered_map<string, uint32_t> tag_ids;

    // the lines of the divergent step, as they are written
    string seen;
    bool keep = false;
    unique_ptr<Tee> tee;
    unique_ptr<ostream> tee_stream;
    string key;
    int64_t lines_rank0 = 0, neighbour_rows = 0;

    vector<string> seqs;                            // of the stretches
    vector<string> query_names;                     // and what minimap2 is told they are called
    unordered_map<string, uint32_t> query_ids;
    vector<vector<Hit>> hits;
    double minimap2_seconds = 0, minimap2_gb = 0;   // by its own account: all its runs, and the largest

    void read_seqfile();
    void read_graph();
    void load_refs(const vector<bool>& wanted);
    void take_lines();
    void take_line(const char* s, size_t n);
    void read_fasta(const FastaJob& job);
    void map_to(uint32_t ref, const vector<uint32_t>& ks, int64_t& n_hits);
    const NbrRow* neighbour(const Contig& contig, bool reverse, uint32_t ref, int64_t a, int64_t b, int64_t rs, int64_t re, int64_t& gap) const;
    void check(const Aln& al, const Stretch& st, uint32_t k, uint32_t ref, int64_t& eq_wrong, int64_t& x_wrong) const;
    void rehome(ostream& out);
};

// lines of an event and its FASTA file, as in a cactus seqfile: any other line (the tree) is passed over
void Rehome::Impl::read_seqfile() {
    zip::LineReader in(P.seqfile_path);
    string line;
    while (in.next(line)) {
        vector<string> words;
        size_t i = 0;
        while (i < line.size()) {
            while (i < line.size() && isspace((unsigned char)line[i])) {
                ++i;
            }
            size_t start = i;
            while (i < line.size() && !isspace((unsigned char)line[i])) {
                ++i;
            }
            if (i > start) {
                words.push_back(line.substr(start, i - start));
            }
        }
        if (words.size() != 2 || words[0][0] == '#' || words[0][0] == '(') {
            continue;
        }
        string path = words[1].compare(0, 7, "file://") == 0 ? words[1].substr(7) : words[1];
        if (!fasta_of.insert(make_pair(words[0], path)).second) {
            fail("--seqfile " + P.seqfile_path + " names " + words[0] + " twice");
        }
    }
    in.close();
    if (fasta_of.empty()) {
        fail("--seqfile " + P.seqfile_path + " has no line of an event and its FASTA file");
    }
}

/* an S line: its name, where its sequence is, and its SN, SO and SR tags (rank -1 if it has no SR).
   False for any other line */
static bool parse_segment(const string& line, const zip::LineReader& in, string& name, size_t& seq_start, size_t& seq_length,
                          string& sn, int64_t& so, int64_t& rank) {
    if (line.size() < 2 || line[0] != 'S' || line[1] != '\t') {
        return false;
    }
    size_t name_end = line.find('\t', 2);
    if (name_end == string::npos) {
        fail("line " + to_string(in.line_number()) + " of " + in.path() + ": an S line with no sequence");
    }
    name.assign(line, 2, name_end - 2);
    seq_start = name_end + 1;
    size_t seq_end = line.find('\t', seq_start);
    seq_length = (seq_end == string::npos ? line.size() : seq_end) - seq_start;
    sn.clear();
    so = rank = -1;
    for (size_t at = seq_end; at != string::npos;) {
        size_t start = at + 1;
        at = line.find('\t', start);
        size_t length = (at == string::npos ? line.size() : at) - start;
        if (length < 5) {
            continue;
        }
        if (line.compare(start, 5, "SN:Z:") == 0) {
            sn.assign(line, start + 5, length - 5);
        } else if (line.compare(start, 5, "SO:i:") == 0 || line.compare(start, 5, "SR:i:") == 0) {
            int64_t v = parse_number(line, start + 5, length - 5,
                                     "line " + to_string(in.line_number()) + " of " + in.path() + ": " + line.substr(start, 5));
            (line[start + 1] == 'O' ? so : rank) = v;
        }
    }
    return true;
}

// the rank-0 segments: where each lies, and on what
void Rehome::Impl::read_graph() {
    zip::LineReader in(P.graph_path);
    unordered_map<string, uint32_t> ref_ids;
    string line, name, sn;
    size_t seq_start, seq_length;
    int64_t so, rank, n_segments = 0, n_rank0 = 0;
    while (in.next(line)) {
        if (!parse_segment(line, in, name, seq_start, seq_length, sn, so, rank)) {
            continue;
        }
        ++n_segments;
        if (rank < 0) {
            fail("segment " + name + " of " + P.graph_path + " has no SR:i: tag: --graph must be an rGFA, as minigraph writes it");
        }
        if (rank != 0) {
            continue;
        }
        if (sn.empty() || so < 0) {
            fail("rank-0 segment " + name + " of " + P.graph_path + " has no SN:Z: or SO:i: tag");
        }
        if (seq_length == 0 || (seq_length == 1 && line[seq_start] == '*')) {
            fail("rank-0 segment " + name + " of " + P.graph_path + " has no sequence");
        }
        auto it = ref_ids.find(sn);
        if (it == ref_ids.end()) {
            it = ref_ids.insert(make_pair(sn, (uint32_t)refs.size())).first;
            refs.emplace_back();
            refs.back().name = sn;
        }
        refs[it->second].tiles.push_back({so, (int64_t)seq_length, name});
        ++n_rank0;
    }
    in.close();
    if (n_rank0 == 0) {
        fail("--graph " + P.graph_path + " has no rank-0 segment (SR:i:0)");
    }
    int64_t gaps = 0;
    for (size_t r = 0; r < refs.size(); ++r) {
        RefContig& ref = refs[r];
        sort(ref.tiles.begin(), ref.tiles.end(), [](const Tile& a, const Tile& b) { return a.so < b.so; });
        for (size_t t = 0; t < ref.tiles.size(); ++t) {
            const Tile& tile = ref.tiles[t];
            if (tile.so < ref.length) {
                fail("rank-0 segments " + ref.tiles[t - 1].name + " and " + tile.name + " of " + P.graph_path + " overlap on " + ref.name);
            }
            gaps += tile.so - ref.length;
            ref.length = tile.so + tile.length;
            if (!segments.insert(make_pair(tile.name, SegmentRef{(uint32_t)r, (uint32_t)t})).second) {
                fail("--graph " + P.graph_path + " has two segments " + tile.name);
            }
        }
    }
    cerr << "[paf-unalign rehome]: " << n_segments << " segments in the graph, " << n_rank0 << " of rank 0 on " << refs.size()
         << " reference contigs";
    if (gaps > 0) {
        cerr << " (" << gaps << " bp of them under no segment: N)";
    }
    cerr << "; minimap2 " << minimap2_version << endl;
}

// the sequences of the wanted reference contigs, out of the graph again
void Rehome::Impl::load_refs(const vector<bool>& wanted) {
    for (size_t r = 0; r < refs.size(); ++r) {
        if (wanted[r]) {
            refs[r].seq.assign(refs[r].length, 'N');
        }
    }
    zip::LineReader in(P.graph_path);
    string line, name, sn;
    size_t seq_start, seq_length;
    int64_t so, rank, found = 0, expected = 0;
    while (in.next(line)) {
        if (!parse_segment(line, in, name, seq_start, seq_length, sn, so, rank) || rank != 0) {
            continue;
        }
        auto it = segments.find(name);
        if (it == segments.end() || refs[it->second.ref].name != sn || refs[it->second.ref].tiles[it->second.tile].so != so ||
            refs[it->second.ref].tiles[it->second.tile].length != (int64_t)seq_length) {
            fail(P.graph_path + " changed while it was being read");
        }
        if (wanted[it->second.ref]) {
            refs[it->second.ref].seq.replace(so, seq_length, line, seq_start, seq_length);
            ++found;
        }
    }
    in.close();
    for (size_t r = 0; r < refs.size(); ++r) {
        expected += wanted[r] ? refs[r].tiles.size() : 0;
    }
    if (found != expected) {
        fail(P.graph_path + " changed while it was being read");
    }
}

Rehome::Rehome(const RehomeParams& params) : impl_(new Impl()) {
    Impl& I = *impl_;
    I.P = params;
    try {
        // minimap2 --version: that it runs at all is worth knowing before anything else is done
        zip::ProcResult r = zip::run_process({I.P.minimap2, "--version"});
        if (!r.ok()) {
            fail("cannot run " + I.P.minimap2 + " --version: " + r.describe() + " " + r.err_tail);
        }
        I.minimap2_version = r.out;
        while (!I.minimap2_version.empty() && isspace((unsigned char)I.minimap2_version.back())) {
            I.minimap2_version.pop_back();
        }
        for (size_t i = 0; i < I.P.minimap2_args.size();) {
            while (i < I.P.minimap2_args.size() && isspace((unsigned char)I.P.minimap2_args[i])) {
                ++i;
            }
            size_t start = i;
            while (i < I.P.minimap2_args.size() && !isspace((unsigned char)I.P.minimap2_args[i])) {
                ++i;
            }
            if (i > start) {
                I.minimap2_extra.push_back(I.P.minimap2_args.substr(start, i - start));
            }
        }
        I.read_seqfile();
        I.read_graph();
    } catch (const zip::Aborted&) {
        fail("stopped");
    }
}

Rehome::~Rehome() {}

void Rehome::stretch(const string& contig, int64_t contig_length, int strand, int64_t a, int64_t b,
                     int64_t aligned, int64_t mismatches, bool on_minority, int64_t distance) {
    Impl& I = *impl_;
    auto it = I.contig_ids.find(contig);
    if (it == I.contig_ids.end()) {
        it = I.contig_ids.insert(make_pair(contig, (uint32_t)I.contigs.size())).first;
        // the haplotype: the name up to its first '|'
        size_t bar = contig.find('|');
        string hap = bar == string::npos ? contig : contig.substr(0, bar);
        auto hap_it = I.hap_ids.find(hap);
        if (hap_it == I.hap_ids.end()) {
            hap_it = I.hap_ids.insert(make_pair(hap, (uint32_t)I.haps.size())).first;
            I.haps.emplace_back();
            I.haps.back().name = hap;
        }
        I.contigs.emplace_back();
        I.contigs.back().name = contig;
        I.contigs.back().hap = hap_it->second;
        I.contigs.back().length = contig_length;
    }
    Stretch st;
    st.contig = it->second;
    st.strand = strand;
    st.a = a;
    st.b = b;
    st.aligned = aligned;
    st.mismatches = mismatches;
    // the rate that the divergent step logs, to the four places it logs it to: rehome.py read it there
    st.rate = strtod(fixed4((double)mismatches / (double)aligned).c_str(), nullptr);
    st.on_minority = on_minority;
    st.distance = distance;
    I.stretches.push_back(st);
}

// what a line that takes part says: what it covers of its contig and of a reference contig, and whether a hit can continue it
void Rehome::Impl::take_line(const char* s, size_t n) {
    // the first twelve columns
    size_t starts[13];
    int found = 1;
    starts[0] = 0;
    for (size_t i = 0; found < 13;) {
        const char* tab = (const char*)memchr(s + i, '\t', n - i);
        if (tab == nullptr) {
            break;
        }
        i = tab - s + 1;
        starts[found++] = i;
    }
    if (found < 12) {
        return;
    }
    auto column = [&](int f) { return make_pair(starts[f], (f + 1 < found ? starts[f + 1] - 1 : n) - starts[f]); };
    // a number of the line, which the divergent step has read already
    auto number = [&](int f) {
        pair<size_t, size_t> c = column(f);
        int64_t v = 0;
        for (size_t i = c.first; i < c.first + c.second; ++i) {
            if (s[i] < '0' || s[i] > '9') {
                fail("cannot read column " + to_string(f + 1) + " of a line of " + string(s, column(0).second) + ": " +
                     string(s + c.first, c.second));
            }
            v = v * 10 + (s[i] - '0');
        }
        return v;
    };
    // a haplotype with a stretch
    size_t name_length = column(0).second;
    const char* bar = (const char*)memchr(s, '|', name_length);
    key.assign(s, bar == nullptr ? name_length : bar - s);
    auto hap_it = hap_ids.find(key);
    if (hap_it == hap_ids.end()) {
        return;
    }
    key.assign(s, name_length);
    auto contig_it = contig_ids.find(key);
    Contig* contig = contig_it == contig_ids.end() ? nullptr : &contigs[contig_it->second];
    int64_t qs = number(2), qe = number(3);
    if (contig != nullptr) {
        contig->covered.push_back(make_pair(qs, qe));
    }
    // on a rank-0 segment
    pair<size_t, size_t> target = column(5);
    if (target.second < P.target_prefix.size()) {
        return;
    }
    key.assign(s + target.first + P.target_prefix.size(), target.second - P.target_prefix.size());
    auto seg_it = segments.find(key);
    if (seg_it == segments.end()) {
        return;
    }
    const Tile& tile = refs[seg_it->second.ref].tiles[seg_it->second.tile];
    int64_t ts = number(7), te = number(8);
    if (number(6) != tile.length || te > tile.length) {
        fail("segment " + tile.name + " is " + to_string(tile.length) + " bases in --graph, which is not what a line on it says: "
             "is it the graph that the PAF was made on?");
    }
    ++lines_rank0;
    haps[hap_it->second].covered[seg_it->second.ref].push_back(make_pair(tile.so + ts, tile.so + te));
    if (contig == nullptr || found < 13 || number(9) < P.min_matches) {
        return;
    }
    // a neighbour: its MAPQ, and its tags up to the cigar, are those of the lines that continue it
    size_t at = starts[12], cg = string::npos;
    while (true) {
        if (n - at >= 5 && memcmp(s + at, "cg:Z:", 5) == 0) {
            cg = at;
            break;
        }
        const char* tab = (const char*)memchr(s + at, '\t', n - at);
        if (tab == nullptr) {
            break;
        }
        at = tab - s + 1;
    }
    if (cg == string::npos) {
        return;
    }
    key.assign(s + starts[11], cg - starts[11]);
    auto tag_it = tag_ids.find(key);
    if (tag_it == tag_ids.end()) {
        tag_it = tag_ids.insert(make_pair(key, (uint32_t)tags.size())).first;
        tags.push_back(key);
    }
    char strand = s[column(4).first];
    contig->neighbours[make_pair(strand == '-' ? 1 : 0, seg_it->second.ref)].push_back(
        {qs, qe, tile.so + ts, tile.so + te, tag_it->second});
    ++neighbour_rows;
}

// the lines written since the last call
void Rehome::Impl::take_lines() {
    size_t at = 0;
    while (at < seen.size()) {
        const char* end = (const char*)memchr(seen.data() + at, '\n', seen.size() - at);
        size_t length = end == nullptr ? seen.size() - at : end - (seen.data() + at);
        if (length > 0 && seen[at] != '#') {
            take_line(seen.data() + at, length);
        }
        at += length + 1;
    }
    seen.clear();
}

void Rehome::next_line(bool takes_part) {
    impl_->take_lines();
    impl_->keep = takes_part;
}

ostream& Rehome::through(ostream& out) {
    Impl& I = *impl_;
    I.tee.reset(new Tee(out, I.seen, I.keep));
    I.tee_stream.reset(new ostream(I.tee.get()));
    return *I.tee_stream;
}

/* the sequences of a haplotype's stretches.  A record is a contig's if it has its name, or its name
   after the haplotype and '|'.  The file is read no further than the last of them */
void Rehome::Impl::read_fasta(const FastaJob& job) {
    zip::LineReader in(job.path);
    vector<bool> found(job.contigs.size(), false);
    size_t left = job.contigs.size();
    string line, name;
    size_t current = string::npos;
    int64_t pos = 0;
    bool to_the_end = true;
    auto end_record = [&]() {
        if (current != string::npos) {
            const Contig& contig = contigs[job.contigs[current]];
            if (pos != contig.length) {
                fail(contig.name + " is " + to_string(pos) + " bases in " + job.path + " and " + to_string(contig.length) + " in the PAF");
            }
            --left;
            current = string::npos;
        }
    };
    while (in.next(line)) {
        if (!line.empty() && line[0] == '>') {
            end_record();
            if (left == 0) {
                to_the_end = false;
                break;
            }
            size_t end = 1;
            while (end < line.size() && !isspace((unsigned char)line[end])) {
                ++end;
            }
            name.assign(line, 1, end - 1);
            auto it = job.by_name.find(name);
            if (it == job.by_name.end()) {
                it = job.by_name.find(job.hap + "|" + name);
            }
            if (it != job.by_name.end()) {
                if (found[it->second]) {
                    fail(job.path + " has two records for " + contigs[job.contigs[it->second]].name);
                }
                found[it->second] = true;
                current = it->second;
                pos = 0;
            }
            continue;
        }
        if (current == string::npos) {
            continue;
        }
        while (!line.empty() && isspace((unsigned char)line.back())) {
            line.pop_back();
        }
        int64_t n = line.size();
        for (uint32_t k : job.stretches[current]) {
            int64_t lo = max(stretches[k].a, pos), hi = min(stretches[k].b, pos + n);
            if (lo < hi) {
                seqs[k].append(line, lo - pos, hi - lo);
            }
        }
        pos += n;
    }
    if (to_the_end) {
        end_record();
        in.close();
    }
    for (size_t c = 0; c < job.contigs.size(); ++c) {
        if (!found[c]) {
            fail("no sequence for " + contigs[job.contigs[c]].name + " in " + job.path);
        }
    }
}

// map the stretches ks to a reference contig, and keep the hits
void Rehome::Impl::map_to(uint32_t ref, const vector<uint32_t>& ks, int64_t& n_hits) {
    string ref_path = P.tmp_dir + "/" + REHOME_TMP_FILES[0], query_path = P.tmp_dir + "/" + REHOME_TMP_FILES[1],
           hits_path = P.tmp_dir + "/" + REHOME_TMP_FILES[2];
    {
        ofstream fa(ref_path);
        fa << ">" << refs[ref].name << "\n" << refs[ref].seq << "\n";
        fa.close();
        if (fa.fail()) {
            fail("failed to write " + ref_path + " (see --tmp-dir)");
        }
    }
    {
        ofstream fa(query_path);
        for (uint32_t k : ks) {
            fa << ">" << query_names[k] << "\n" << seqs[k] << "\n";
        }
        fa.close();
        if (fa.fail()) {
            fail("failed to write " + query_path + " (see --tmp-dir)");
        }
    }
    vector<string> argv = {P.minimap2, "-t", to_string(P.threads), "-c", "--eqx", "-x", P.preset, "--secondary=yes", "-N", "50", "-p", "0.3"};
    argv.insert(argv.end(), minimap2_extra.begin(), minimap2_extra.end());
    argv.push_back(ref_path);
    argv.push_back(query_path);
    zip::ProcResult result = zip::run_process(argv, hits_path);
    if (!result.ok()) {
        fail("minimap2 on " + refs[ref].name + ": " + result.describe() + ": " + result.err_tail);
    }
    {
        // its last line: [M::main] Real time: 11.906 sec; CPU: 60.209 sec; Peak RSS: 2.931 GB
        size_t real = result.err_tail.rfind("Real time: "), rss = result.err_tail.rfind("Peak RSS: ");
        if (real != string::npos && rss != string::npos) {
            minimap2_seconds += atof(result.err_tail.c_str() + real + 11);
            minimap2_gb = max(minimap2_gb, atof(result.err_tail.c_str() + rss + 10));
        }
    }
    {
        zip::LineReader in(hits_path);
        string line;
        vector<string> t;
        while (in.next(line)) {
            zip::split_tabs(line, t);
            string what = "a minimap2 hit";
            auto query = t.size() < 12 ? query_ids.end() : query_ids.find(t[0]);
            if (query == query_ids.end()) {
                fail("cannot read minimap2's output: " + line.substr(0, 200));
            }
            uint32_t k = query->second;
            Hit hit;
            hit.ref = ref;
            hit.reverse = t[4] == "-";
            hit.qs = parse_number(t[2], 0, t[2].size(), what);
            hit.qe = parse_number(t[3], 0, t[3].size(), what);
            hit.rs = parse_number(t[7], 0, t[7].size(), what);
            hit.re = parse_number(t[8], 0, t[8].size(), what);
            for (size_t f = 12; f < t.size(); ++f) {
                if (t[f].compare(0, 5, "cg:Z:") == 0) {
                    hit.cigar = t[f].substr(5);
                }
            }
            if (hit.cigar.empty()) {
                fail("a minimap2 hit has no cigar: " + line.substr(0, 200));
            }
            hits[k].push_back(move(hit));
            ++n_hits;
        }
        in.close();
    }
    for (const char* name : REHOME_TMP_FILES) {
        unlink((P.tmp_dir + "/" + name).c_str());
    }
}

/* the nearest line of the contig, on a strand and a reference contig, that a hit over query [a, b) and
   reference [rs, re) continues; gap is the query bases between the two.  As rehome.py looks for it:
   the lines are in query order, and it starts from the last that ends before the hit's reach back,
   so a line before that one that reaches the hit all the same is not seen */
const NbrRow* Rehome::Impl::neighbour(const Contig& contig, bool reverse, uint32_t ref, int64_t a, int64_t b, int64_t rs, int64_t re,
                                      int64_t& gap) const {
    auto it = contig.neighbours.find(make_pair(reverse ? 1 : 0, ref));
    if (it == contig.neighbours.end()) {
        return nullptr;
    }
    const vector<NbrRow>& rows = it->second;
    size_t lo = lower_bound(rows.begin(), rows.end(), a - P.max_distance - 1,
                            [](const NbrRow& row, int64_t v) { return row.qs < v; }) - rows.begin();
    lo = lo > 0 ? lo - 1 : 0;
    while (lo > 0 && rows[lo - 1].qe >= a - P.max_distance) {
        --lo;
    }
    const NbrRow* best = nullptr;
    for (size_t j = lo; j < rows.size(); ++j) {
        const NbrRow& row = rows[j];
        if (row.qs > b + P.max_distance) {
            break;
        }
        if (row.qe < a - P.max_distance) {
            continue;
        }
        // which side of the hit the line is on, along the query
        int64_t g;
        bool before;
        if (row.qs >= b) {
            g = row.qs - b;
            before = false;
        } else if (row.qe <= a) {
            g = a - row.qe;
            before = true;
        } else {
            g = 0;
            before = !(row.qs + row.qe > a + b);
        }
        // the diagonals at the ends that face each other: reverse, the hit's low query end is at its reference end
        int64_t hit_diagonal, row_diagonal;
        if (!reverse) {
            hit_diagonal = before ? rs - a : re - b;
            row_diagonal = before ? row.re - row.qe : row.rs - row.qs;
        } else {
            hit_diagonal = before ? a + re : b + rs;
            row_diagonal = before ? row.qe + row.rs : row.qs + row.re;
        }
        int64_t off = hit_diagonal > row_diagonal ? hit_diagonal - row_diagonal : row_diagonal - hit_diagonal;
        if ((double)off <= (double)P.tolerance + P.gap_tolerance * (double)g && (best == nullptr || g < gap)) {
            best = &row;
            gap = g;
        }
    }
    return best;
}

// the columns of al against the two sequences: the = that differ and the X that do not, as minimap2 tells bases apart
void Rehome::Impl::check(const Aln& al, const Stretch& st, uint32_t k, uint32_t ref, int64_t& eq_wrong, int64_t& x_wrong) const {
    const string& target = refs[ref].seq;
    const string& query = seqs[k];
    int64_t r = al.r, q = al.q;
    for (const Op& op : al.ops) {
        if (op.op == 'D') {
            r += op.n;
            continue;
        }
        if (op.op == 'I') {
            q += al.reverse ? -op.n : op.n;
            continue;
        }
        for (int64_t i = 0; i < op.n; ++i) {
            int64_t qi = (al.reverse ? q - 1 - i : q + i) - st.a;
            if (r + i < 0 || r + i >= (int64_t)target.size() || qi < 0 || qi >= (int64_t)query.size()) {
                ++(op.op == '=' ? eq_wrong : x_wrong);
                continue;
            }
            int t = base_code(target[r + i]);
            int b = base_code(query[qi]);
            b = al.reverse && b < 4 ? 3 - b : b;
            if (op.op == '=' && t != b) {
                ++eq_wrong;
            } else if (op.op == 'X' && t == b) {
                ++x_wrong;
            }
        }
        r += op.n;
        q += al.reverse ? -op.n : op.n;
    }
}

void Rehome::Impl::rehome(ostream& out) {
    take_lines();
    keep = false;
    {
        // the tags were numbered as they came: number them in their own order, which is then that of the lines that
        // differ in nothing else
        vector<uint32_t> by_text(tags.size()), rank(tags.size());
        for (size_t i = 0; i < tags.size(); ++i) {
            by_text[i] = i;
        }
        sort(by_text.begin(), by_text.end(), [&](uint32_t a, uint32_t b) { return tags[a] < tags[b]; });
        vector<string> sorted_tags(tags.size());
        for (size_t i = 0; i < tags.size(); ++i) {
            rank[by_text[i]] = i;
            sorted_tags[i] = tags[by_text[i]];
        }
        tags.swap(sorted_tags);
        tag_ids.clear();
        for (Contig& contig : contigs) {
            for (auto& rows : contig.neighbours) {
                for (NbrRow& row : rows.second) {
                    row.tags = rank[row.tags];
                }
            }
        }
    }
    for (Contig& contig : contigs) {
        merge(contig.covered);
        for (auto& rows : contig.neighbours) {
            sort(rows.second.begin(), rows.second.end());
        }
    }
    for (Hap& hap : haps) {
        for (auto& covered : hap.covered) {
            merge(covered.second);
        }
    }
    if (!stretches.empty() && lines_rank0 == 0) {
        cerr << "[paf-unalign] warning: no line of a haplotype with a stretch is on a rank-0 segment of --graph, so nothing can be "
             << "re-homed: is it the graph that the PAF was made on, and are its segments the targets less --target-prefix?" << endl;
    }

    // ---- the reference contigs of each stretch: those with a line of the other strand that a hit in it could continue ----
    vector<vector<uint32_t>> ref_stretches(refs.size());
    vector<bool> ref_wanted(refs.size(), false);
    int64_t mapped = 0, aligned_in = 0;
    for (size_t k = 0; k < stretches.size(); ++k) {
        Stretch& st = stretches[k];
        aligned_in += st.aligned;
        for (const auto& rows : contigs[st.contig].neighbours) {
            if (rows.first.first == st.strand) {
                continue;
            }
            for (const NbrRow& row : rows.second) {
                if (row.qs > st.b + P.max_distance) {
                    break;
                }
                if (row.qe >= st.a - P.max_distance) {
                    st.refs.push_back(rows.first.second);
                    ref_stretches[rows.first.second].push_back(k);
                    ref_wanted[rows.first.second] = true;
                    break;
                }
            }
        }
        // by name: the graph's order is no order of theirs
        sort(st.refs.begin(), st.refs.end(), [&](uint32_t a, uint32_t b) { return refs[a].name < refs[b].name; });
        mapped += !st.refs.empty();
    }
    /* a query is named by what it is, whatever else is in the run: minimap2 breaks its ties by a hash of the name, and
       which hits it keeps of more than -N is one of them */
    query_names.resize(stretches.size());
    for (size_t k = 0; k < stretches.size(); ++k) {
        const Stretch& st = stretches[k];
        query_names[k] = contigs[st.contig].name + ":" + to_string(st.a) + "-" + to_string(st.b) + ":" + (st.strand ? '-' : '+');
        if (query_names[k].find_first_of(" \t") != string::npos) {
            fail("the query name " + contigs[st.contig].name + " has a space in it, which minimap2 would end it at");
        }
        query_ids[query_names[k]] = k;
    }

    // ---- the sequences ----
    vector<FastaJob> jobs;
    {
        unordered_map<uint32_t, size_t> job_of;     // by haplotype
        for (size_t k = 0; k < stretches.size(); ++k) {
            const Stretch& st = stretches[k];
            if (st.refs.empty()) {
                continue;
            }
            const Contig& contig = contigs[st.contig];
            auto it = job_of.find(contig.hap);
            if (it == job_of.end()) {
                // the event of a haplotype: its name, with or without id= before it
                const string& hap = haps[contig.hap].name;
                auto fa = fasta_of.find(hap);
                if (fa == fasta_of.end() && hap.compare(0, 3, "id=") == 0) {
                    fa = fasta_of.find(hap.substr(3));
                }
                if (fa == fasta_of.end()) {
                    fail("--seqfile " + P.seqfile_path + " has no FASTA file for " + hap + ", the haplotype of " + contig.name);
                }
                it = job_of.insert(make_pair(contig.hap, jobs.size())).first;
                jobs.emplace_back();
                jobs.back().hap = hap;
                jobs.back().path = fa->second;
            }
            FastaJob& job = jobs[it->second];
            auto at = job.by_name.find(contig.name);
            if (at == job.by_name.end()) {
                at = job.by_name.insert(make_pair(contig.name, job.contigs.size())).first;
                job.contigs.push_back(st.contig);
                job.stretches.emplace_back();
            }
            job.stretches[at->second].push_back(k);
        }
    }
    seqs.assign(stretches.size(), string());
    zip::parallel_for(jobs.size(), (int)P.threads, [&](size_t j, int) { read_fasta(jobs[j]); });
    if (mapped > 0) {
        load_refs(ref_wanted);
    }

    // ---- map ----
    hits.assign(stretches.size(), vector<Hit>());
    int64_t n_hits = 0, refs_mapped = 0, with_hits = 0;
    for (size_t r = 0; r < refs.size(); ++r) {
        if (!ref_stretches[r].empty()) {
            map_to(r, ref_stretches[r], n_hits);
            ++refs_mapped;
        }
    }
    for (const vector<Hit>& h : hits) {
        with_hits += !h.empty();
    }

    // ---- re-home, the largest stretch first: a full order, so that no two stretches are left to that of the input ----
    vector<uint32_t> order(stretches.size());
    for (size_t k = 0; k < order.size(); ++k) {
        order[k] = k;
    }
    sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        const Stretch& sa = stretches[a];
        const Stretch& sb = stretches[b];
        if (sa.aligned != sb.aligned) return sa.aligned > sb.aligned;
        if (sa.contig != sb.contig) return contigs[sa.contig].name < contigs[sb.contig].name;
        if (sa.strand != sb.strand) return sa.strand < sb.strand;
        if (sa.a != sb.a) return sa.a < sb.a;
        return sa.b < sb.b;
    });
    struct Candidate {
        int64_t score;
        Aln al;
        const Hit* hit;
        int64_t gap;
        const NbrRow* row;
    };
    const double EPS = 1e-9;
    vector<string> new_lines;
    vector<Candidate> candidates;
    vector<Interval> taken, taken_merged, free_query, runs, free_target, free_contig;
    Aln al1, al2, al3, al4, al5;
    map<int64_t, pair<int64_t, int64_t>> bins;
    int64_t eq_columns = 0, x_columns = 0, eq_wrong = 0, x_wrong = 0;
    string line;
    for (uint32_t k : order) {
        Stretch& st = stretches[k];
        Contig& contig = contigs[st.contig];
        Hap& hap = haps[contig.hap];
        bool other = st.strand == 0;    // the strand a hit must be on: is it the reverse one
        candidates.clear();
        for (const Hit& hit : hits[k]) {
            if (hit.reverse != other) {
                continue;
            }
            ++st.hits_other;
            int64_t gap = 0;
            const NbrRow* row = neighbour(contig, hit.reverse, hit.ref, st.a + hit.qs, st.a + hit.qe, hit.rs, hit.re, gap);
            if (row == nullptr) {
                continue;
            }
            candidates.emplace_back();
            Candidate& candidate = candidates.back();
            candidate.al.reverse = hit.reverse;
            candidate.al.r = hit.rs;
            candidate.al.q = hit.reverse ? st.a + hit.qe : st.a + hit.qs;
            parse_ops(hit.cigar, 0, hit.cigar.size(), candidate.al.ops, "a minimap2 hit");
            Counts c = count(candidate.al);
            Span s = span(candidate.al);
            if (s.re != hit.re || s.qe - s.qs != hit.qe - hit.qs) {
                fail("the cigar of a minimap2 hit does not span its query and target intervals");
            }
            candidate.score = c.eq - c.x;
            candidate.hit = &hit;
            candidate.gap = gap;
            candidate.row = row;
        }
        // the best first, and a full order of those that are as good as each other: not the one minimap2 wrote them in
        sort(candidates.begin(), candidates.end(), [&](const Candidate& a, const Candidate& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.hit->ref != b.hit->ref) return refs[a.hit->ref].name < refs[b.hit->ref].name;
            if (a.hit->rs != b.hit->rs) return a.hit->rs < b.hit->rs;
            if (a.hit->re != b.hit->re) return a.hit->re < b.hit->re;
            if (a.hit->qs != b.hit->qs) return a.hit->qs < b.hit->qs;
            if (a.hit->qe != b.hit->qe) return a.hit->qe < b.hit->qe;
            return a.hit->cigar < b.hit->cigar;
        });
        taken.clear();      // the query of this stretch that is re-homed already
        for (const Candidate& candidate : candidates) {
            const RefContig& ref = refs[candidate.hit->ref];
            vector<Interval>& hap_covered = hap.covered[candidate.hit->ref];
            Span whole = span(candidate.al);
            taken_merged = taken;
            merge(taken_merged);
            subtract(whole.qs, whole.qe, taken_merged, free_query);
            for (const Interval& free : free_query) {
                if (!restrict(candidate.al, free.first, free.second, false, al1)) {
                    continue;
                }
                st.contiguous += count(al1).aligned();
                if (st.gap < 0 || candidate.gap < st.gap) {
                    st.gap = candidate.gap;
                }
                // 3. the runs of bins of the query that the divergent step would not flag
                bins.clear();
                {
                    int64_t q = al1.q;
                    for (const Op& op : al1.ops) {
                        if (op.op == 'D') {
                            continue;
                        }
                        if (op.op == 'I') {
                            q += al1.reverse ? -op.n : op.n;
                            continue;
                        }
                        int64_t lo = al1.reverse ? q - op.n : q, hi = al1.reverse ? q : q + op.n;
                        for (int64_t p = lo; p < hi;) {
                            int64_t b = p - p % P.bin;
                            int64_t e = min(hi, b + P.bin);
                            pair<int64_t, int64_t>& bin = bins[b];
                            bin.first += e - p;
                            bin.second += op.op == 'X' ? e - p : 0;
                            p = e;
                        }
                        q = al1.reverse ? lo : hi;
                    }
                }
                runs.clear();
                bool open = false;
                for (const auto& bin : bins) {
                    double x = bin.second.second, al = bin.second.first;
                    if (x > 0 && x + EPS >= P.bin_rate * (double)P.bin && x + EPS >= P.bin_rate * al) {
                        open = false;
                        continue;
                    }
                    if (open && bin.first == runs.back().second) {
                        runs.back().second = bin.first + P.bin;
                    } else {
                        runs.push_back(make_pair(bin.first, bin.first + P.bin));
                        open = true;
                    }
                }
                for (const Interval& run : runs) {
                    if (!restrict(al1, run.first, run.second, false, al2)) {
                        continue;
                    }
                    Counts c2 = count(al2);
                    double rate = (double)c2.x / (double)max((int64_t)1, c2.aligned());
                    if (c2.aligned() < P.min_keep || rate > P.max_ratio * st.rate || rate > st.rate - P.min_gain) {
                        continue;
                    }
                    st.good += c2.aligned();
                    st.good_x += c2.x;
                    // 4. one-to-one in the target, then in the query: the lines that are there win
                    Span s2 = span(al2);
                    subtract(s2.rs, s2.re, hap_covered, free_target);
                    for (const Interval& ft : free_target) {
                        if (!restrict(al2, ft.first, ft.second, true, al3)) {
                            continue;
                        }
                        Span s3 = span(al3);
                        st.target_kept += count(al3).aligned();
                        subtract(s3.qs, s3.qe, contig.covered, free_contig);
                        for (const Interval& fq : free_contig) {
                            if (!restrict(al3, fq.first, fq.second, false, al4)) {
                                continue;
                            }
                            Counts c4 = count(al4);
                            if (c4.aligned() < P.min_piece) {
                                continue;
                            }
                            Span s4 = span(al4);
                            add_interval(hap_covered, s4.rs, s4.re);
                            add_interval(contig.covered, s4.qs, s4.qe);
                            taken.push_back(make_pair(s4.qs, s4.qe));
                            st.out += c4.aligned();
                            st.out_x += c4.x;
                            eq_columns += c4.eq;
                            x_columns += c4.x;
                            check(al4, st, k, candidate.hit->ref, eq_wrong, x_wrong);
                            // 5. a line for each rank-0 segment
                            size_t t = upper_bound(ref.tiles.begin(), ref.tiles.end(), s4.rs,
                                                   [](int64_t v, const Tile& tile) { return v < tile.so; }) - ref.tiles.begin();
                            t = t > 0 ? t - 1 : 0;
                            for (; t < ref.tiles.size() && ref.tiles[t].so < s4.re; ++t) {
                                const Tile& tile = ref.tiles[t];
                                if (!restrict(al4, tile.so, tile.so + tile.length, true, al5)) {
                                    continue;
                                }
                                Counts c5 = count(al5);
                                if (c5.aligned() < 1) {
                                    continue;
                                }
                                Span s5 = span(al5);
                                line = contig.name;
                                line += '\t';
                                line += to_string(contig.length);
                                line += '\t';
                                line += to_string(s5.qs);
                                line += '\t';
                                line += to_string(s5.qe);
                                line += '\t';
                                line += al5.reverse ? '-' : '+';
                                line += '\t';
                                line += P.target_prefix;
                                line += tile.name;
                                line += '\t';
                                line += to_string(tile.length);
                                line += '\t';
                                line += to_string(s5.rs - tile.so);
                                line += '\t';
                                line += to_string(s5.re - tile.so);
                                line += '\t';
                                line += to_string(c5.eq);
                                line += '\t';
                                line += to_string(c5.eq + c5.x + c5.ins + c5.del);
                                line += '\t';
                                line += tags[candidate.row->tags];
                                line += "cg:Z:";
                                for (const Op& op : al5.ops) {
                                    line += to_string(op.n);
                                    line += op.op;
                                }
                                new_lines.push_back(line);
                                ++st.rows;
                            }
                        }
                    }
                }
            }
        }
    }
    if (eq_wrong > 0 || x_wrong > 0) {
        fail("the new lines do not agree with the sequences: " + to_string(eq_wrong) + " of " + to_string(eq_columns) + " = columns differ and " +
             to_string(x_wrong) + " of " + to_string(x_columns) + " X columns do not.  Nothing was written of them");
    }
    for (const string& new_line : new_lines) {
        out << new_line << "\n";
    }

    // ---- the log, and what was done ----
    int64_t contiguous = 0, good = 0, good_x = 0, target_kept = 0, rehomed = 0, rehomed_x = 0, rehomed_stretches = 0;
    for (const Stretch& st : stretches) {
        contiguous += st.contiguous;
        good += st.good;
        good_x += st.good_x;
        target_kept += st.target_kept;
        rehomed += st.out;
        rehomed_x += st.out_x;
        rehomed_stretches += st.out > 0;
    }
    /* the query bp of the stretches, and what of it no line covers now.  Counted in the query, as a new line's aligned bp
       are not the cut line's: it can align what the cut one had as insertions.  Stretches of a contig can overlap */
    int64_t stretch_bp = 0, left_bp = 0;
    {
        vector<vector<Interval>> spans(contigs.size());
        for (const Stretch& st : stretches) {
            spans[st.contig].push_back(make_pair(st.a, st.b));
        }
        vector<Interval> left;
        for (size_t c = 0; c < contigs.size(); ++c) {
            merge(spans[c]);
            for (const Interval& span : spans[c]) {
                stretch_bp += span.second - span.first;
                subtract(span.first, span.second, contigs[c].covered, left);
                for (const Interval& piece : left) {
                    left_bp += piece.second - piece.first;
                }
            }
        }
    }
    if (!P.log_path.empty()) {
        ofstream log(P.log_path);
        if (!log) {
            fail("unable to open log: " + P.log_path);
        }
        log << "query\tstrand\tq_start\tq_end\tminority_strand\tdistance\told_aligned\told_rate\tref_contigs\thits_other_strand\tnbr_gap\t"
            << "contiguous_bp\tgood_bp\tgood_rate\trehomed_bp\trehomed_rate\tlines\n";
        for (const Stretch& st : stretches) {
            string names;
            for (uint32_t r : st.refs) {
                names += (names.empty() ? "" : ",") + refs[r].name;
            }
            log << contigs[st.contig].name << "\t" << (st.strand ? '-' : '+') << "\t" << st.a << "\t" << st.b << "\t" << (st.on_minority ? 1 : 0)
                << "\t" << st.distance << "\t" << st.aligned << "\t" << fixed4(st.rate) << "\t" << (names.empty() ? "*" : names) << "\t"
                << st.hits_other << "\t" << st.gap << "\t" << st.contiguous << "\t" << st.good << "\t"
                << fixed4((double)st.good_x / (double)max((int64_t)1, st.good)) << "\t" << st.out << "\t"
                << fixed4((double)st.out_x / (double)max((int64_t)1, st.out)) << "\t" << st.rows << "\n";
        }
        log.close();
        if (log.fail()) {
            fail("failed to write log: " + P.log_path);
        }
    }
    cerr << "[paf-unalign rehome]: " << stretches.size() << " stretches cut on " << contigs.size() << " contigs (" << aligned_in
         << " aligned bp); " << neighbour_rows << " lines of those contigs on rank-0 segments with at least " << P.min_matches
         << " matching bases" << endl
         << "[paf-unalign rehome]: " << mapped << " stretches with such a line of the other strand within " << P.max_distance
         << " bp mapped to " << refs_mapped << " reference contigs: " << n_hits << " hits for " << with_hits << " stretches (minimap2: "
         << (int64_t)(minimap2_seconds + 0.5) << " s, peak RSS " << minimap2_gb << " GB, by its own account)" << endl
         << "[paf-unalign rehome]: " << contiguous << " aligned bp of hits on the other strand continue such a line, " << good
         << " bp of it good (mismatch rate " << fixed4((double)good_x / (double)max((int64_t)1, good)) << "); the haplotype already covers the target of "
         << good - target_kept << " bp of that, and " << target_kept - rehomed << " bp is query already aligned, or in pieces of fewer than "
         << P.min_piece << " aligned bases" << endl
         << "[paf-unalign rehome]: re-homed " << rehomed << " aligned bp (mismatch rate "
         << fixed4((double)rehomed_x / (double)max((int64_t)1, rehomed)) << ") of " << rehomed_stretches << " stretches as " << new_lines.size()
         << " lines, each checked against the sequences; " << left_bp << " of the stretches' " << stretch_bp << " query bp stay un-aligned" << endl;
}

void Rehome::finish(ostream& out) {
    try {
        impl_->rehome(out);
    } catch (const zip::Aborted&) {
        fail("stopped");
    }
}
