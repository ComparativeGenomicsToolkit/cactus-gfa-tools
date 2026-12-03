/*
 * paf-unalign: cut out of a PAF's lines, by CIGAR, the stretches that should not be aligned where they
 * are, and keep the rest of each line.  There are two steps, and either or both can be asked for; with
 * both, --one-to-one runs first and --divergent judges the lines as it leaves them.  A third step,
 * --rehome, goes with --divergent and adds lines: the alignments that the stretches it cut should have
 * had (unalign_rehome.cpp).
 *
 * --one-to-one: make a PAF one-to-one in target space, haplotype by haplotype.
 *
 * gaffilter resolves two alignments that claim the same stretch of a *query*.  This is the other
 * direction: two stretches of one haplotype that are aligned to the same stretch of a *target*.
 * In a graph built from such a PAF the haplotype visits that target twice, which is right for a
 * real duplication, where the two copies are about as similar to the target as each other, and
 * wrong for a paralog that has been placed on the wrong copy, which stands out by its mismatches.
 *
 * The haplotype of a line is its query name up to the first '|'.  Wherever two or more lines of one
 * haplotype cover the same position of the same target, the lines whose local mismatch rate there
 * is within --margin of the best one are kept, and the stretch is cut out of the others, exactly,
 * by CIGAR.  The rest of every line is kept.
 *
 * Local mismatch rate of a line over a contested stretch [p, q) = X / (= + X), taken from
 *   1. the line's own CIGAR over target [p - pad, q + pad) (in whole --one-to-one-bin columns), if
 *      that holds at least --min-aligned aligned bases; otherwise
 *   2. the lines of its parent record (same query, gm:i: and gl:i:, as gaf2paf writes them) that
 *      start in the same --window of the query, if they do; otherwise
 *   3. the whole parent record.
 *
 * --divergent: un-align the divergent stretches of a contig that lie beside a strand switch.
 *
 * An inversion flanked by inverted repeats is often placed with its breakpoints at the inner ends
 * of the repeats.  A contig that carries the inversion then has its repeat arms aligned on the
 * forward strand, each to the copy it does not come from, at the divergence between the two copies:
 * a stretch of dense mismatches next to the inverted alignment.  Those bases are not homologous to
 * what they are aligned to, and in a graph built from the PAF they come out as false variation.
 *
 * Everything is measured along the query, a contig (column 1) and a strand at a time:
 *   bin      --divergent-bin bases of the contig.  It is flagged when the lines of that strand have
 *            at least --bin-rate x its width in mismatched bases in it, and at least --bin-rate of
 *            what they align
 *   stretch  a run of flagged bins, with at most one unflagged bin between two of them, of at
 *            least --min-bins flagged bins whose mismatch rate, together, is at least --min-rate
 * The minority strand of a contig is the one with fewer matching bases (column 10) in all.  A
 * stretch is cut when it is on the minority strand, or within --max-distance of a line of the
 * minority strand that has at least --min-strand-matches matching bases.  A divergent stretch with
 * no strand switch nearby is left alone: it is as likely to be real divergence.
 *
 * The input is read more than once and so must be a file.  Lines come out in input order.
 */

#include <unistd.h>
#include <signal.h>
#include <getopt.h>
#include <fcntl.h>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <cassert>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <stdexcept>

#include "pafcoverage.hpp"
#include "unalign_rehome.hpp"

using namespace std;

static const char* PROG = "paf-unalign";
// said after an error of the second step when it reads what the first step wrote
static const char* DIE_NOTE = "";

struct Params {
    double margin = 0.005;
    int64_t pad = 25000;
    int64_t min_aligned = 5000;
    int64_t window = 50000;
    int64_t o2o_bin = 1000;
    int64_t min_mapq = 0;
    int64_t min_block = 0;
    double min_ident = 0;
    vector<string> refs;
    string target_prefix;
    string o2o_log_path;
};

// one PAF line, as much of it as the one-to-one decision needs
struct Row {
    int64_t offset;     // of the line in the file
    int64_t ts, te;     // target interval
    int64_t qs;         // query start
    uint32_t length;    // of the line, without its newline
    uint32_t hap;
    uint32_t target;
    uint32_t rec;       // parent record
    bool takes_part;
};

typedef pair<char, int64_t> Op;

static inline int64_t floor_div(int64_t a, int64_t b) {
    int64_t d = a / b;
    return (a % b != 0 && ((a < 0) != (b < 0))) ? d - 1 : d;
}

[[noreturn]] static void die(const string& msg) {
    cerr << "[" << PROG << "] error: " << msg << DIE_NOTE << endl;
    exit(1);
}

// the tab-separated fields of a line, as (start, length) into it
static void split_fields(const string& line, vector<pair<size_t, size_t>>& fields) {
    fields.clear();
    size_t start = 0;
    while (true) {
        size_t tab = line.find('\t', start);
        if (tab == string::npos) {
            fields.push_back(make_pair(start, line.length() - start));
            break;
        }
        fields.push_back(make_pair(start, tab - start));
        start = tab + 1;
    }
}

static int64_t parse_int(const string& line, const pair<size_t, size_t>& f, int64_t line_no, const char* what) {
    if (f.second == 0) {
        die("line " + to_string(line_no) + ": empty " + what);
    }
    int64_t v = 0;
    size_t i = f.first, end = f.first + f.second;
    bool neg = false;
    if (line[i] == '-') {
        neg = true;
        ++i;
    }
    for (; i < end; ++i) {
        if (line[i] < '0' || line[i] > '9') {
            die("line " + to_string(line_no) + ": " + what + " is not a number: " + line.substr(f.first, f.second));
        }
        v = v * 10 + (line[i] - '0');
    }
    return neg ? -v : v;
}

// the field holding the given tag (e.g. "cg:Z:"), or -1
static int find_tag(const string& line, const vector<pair<size_t, size_t>>& fields, const char* tag) {
    size_t n = strlen(tag);
    for (size_t i = 12; i < fields.size(); ++i) {
        if (fields[i].second >= n && line.compare(fields[i].first, n, tag) == 0) {
            return (int)i;
        }
    }
    return -1;
}

/* does a line take part (-t, -q, -b, -i; a line with no cigar, or an empty target interval, does not).
   -q, -b and -i are those of the line filter cactus applies afterwards (cactus_graphmap.filter_paf) */
static bool takes_part(const Params& P, const string& line, const vector<pair<size_t, size_t>>& fields, int64_t line_no) {
    if (find_tag(line, fields, "cg:Z:") < 0 ||
        parse_int(line, fields[8], line_no, "target end") <= parse_int(line, fields[7], line_no, "target start")) {
        return false;
    }
    if (!P.target_prefix.empty() &&
        line.compare(fields[5].first, min(fields[5].second, P.target_prefix.length()), P.target_prefix) != 0) {
        return false;
    }
    int64_t query_len = parse_int(line, fields[1], line_no, "query length");
    int64_t matches = parse_int(line, fields[9], line_no, "matches");
    int64_t block = parse_int(line, fields[10], line_no, "block length");
    int64_t mapq = parse_int(line, fields[11], line_no, "MAPQ");
    int gl = find_tag(line, fields, "gl:i:");
    int gi = find_tag(line, fields, "gi:f:");
    double ident = (double)matches / ((double)block + 0.00000001);
    if (gi >= 0) {
        ident = min(ident, atof(line.c_str() + fields[gi].first + 5));
    }
    int64_t record_block = gl >= 0 ? parse_int(line, make_pair(fields[gl].first + 5, fields[gl].second - 5), line_no, "gl:i:") : -1;
    return mapq >= P.min_mapq && ident >= P.min_ident &&
        (record_block < 0 || query_len <= P.min_block || record_block >= P.min_block);
}

// is a haplotype (a query name up to its first '|') one of the references, whose lines are never cut
static bool is_ref_haplotype(const Params& P, const string& hap) {
    for (const string& ref : P.refs) {
        if (hap == ref || hap == "id=" + ref) {
            return true;
        }
    }
    return false;
}

// the cigar in [start, start + length) of line, in target order
static void parse_cigar(const string& line, size_t start, size_t length, vector<Op>& ops, int64_t line_no) {
    ops.clear();
    int64_t n = 0;
    bool digits = false;
    for (size_t i = start; i < start + length; ++i) {
        char c = line[i];
        if (c >= '0' && c <= '9') {
            n = n * 10 + (c - '0');
            digits = true;
        } else {
            if (!digits || (c != '=' && c != 'X' && c != 'M' && c != 'I' && c != 'D')) {
                die("line " + to_string(line_no) + ": cannot read the cigar at \"" + line.substr(i, 10) +
                    "\" (expected =, X, M, I and D operations)");
            }
            if (n > 0) {
                ops.push_back(make_pair(c, n));
            }
            n = 0;
            digits = false;
        }
    }
    if (digits) {
        die("line " + to_string(line_no) + ": the cigar ends in a number");
    }
}

static inline bool on_target(char c) { return c != 'I'; }
static inline bool on_query(char c) { return c != 'D'; }
static inline bool is_match(char c) { return c == '=' || c == 'X' || c == 'M'; }

// a line's mismatches and aligned bases in --bin columns of its target, as prefix sums
struct Prefix {
    int64_t b0;
    vector<int64_t> cx, ca;
};

// the part of a line's alignment over target [a, b)
struct Piece {
    vector<Op> ops;
    int64_t a = 0, b = 0;   // target interval, after any stripping
    int64_t q0 = 0;         // query offset of its start, in the cigar's direction
    bool any = false;
};

/* the sub-alignment of a line (target [ts, te), cigar ops) over target [a, b).  An insertion is the
   piece's if it lies strictly inside [a, b).  With strip, the indels left dangling at either end go,
   as they do when gaf2paf cuts a line, and a and b move in over any deletion that went */
static Piece cut_piece(const vector<Op>& ops, int64_t ts, int64_t a, int64_t b, bool strip) {
    Piece piece;
    piece.a = a;
    piece.b = b;
    int64_t tpos = ts, qoff = 0;
    bool have_q0 = false;
    for (const Op& op : ops) {
        if (op.first == 'I') {
            if (a < tpos && tpos < b) {
                if (!have_q0) {
                    piece.q0 = qoff;
                    have_q0 = true;
                }
                piece.ops.push_back(op);
            }
            qoff += op.second;
            continue;
        }
        int64_t s = tpos, e = tpos + op.second;
        int64_t lo = max(s, a), hi = min(e, b);
        if (lo < hi) {
            if (!have_q0) {
                piece.q0 = qoff + (op.first != 'D' ? lo - s : 0);
                have_q0 = true;
            }
            piece.ops.push_back(make_pair(op.first, hi - lo));
        }
        if (op.first != 'D') {
            qoff += op.second;
        }
        tpos = e;
        if (tpos >= b) {
            break;
        }
    }
    if (strip) {
        size_t first = 0;
        while (first < piece.ops.size() && !is_match(piece.ops[first].first)) {
            if (piece.ops[first].first == 'I') {
                piece.q0 += piece.ops[first].second;
            } else {
                piece.a += piece.ops[first].second;
            }
            ++first;
        }
        size_t last = piece.ops.size();
        while (last > first && !is_match(piece.ops[last - 1].first)) {
            if (piece.ops[last - 1].first == 'D') {
                piece.b -= piece.ops[last - 1].second;
            }
            --last;
        }
        piece.ops = vector<Op>(piece.ops.begin() + first, piece.ops.begin() + last);
    }
    // merge runs of one operation
    vector<Op> merged;
    for (const Op& op : piece.ops) {
        if (!merged.empty() && merged.back().first == op.first) {
            merged.back().second += op.second;
        } else {
            merged.push_back(op);
        }
    }
    piece.ops.swap(merged);
    for (const Op& op : piece.ops) {
        piece.any = piece.any || is_match(op.first);
    }
    return piece;
}

static int64_t query_length(const vector<Op>& ops) {
    int64_t n = 0;
    for (const Op& op : ops) {
        if (on_query(op.first)) {
            n += op.second;
        }
    }
    return n;
}

struct Trim {
    uint32_t row;       // the line cut
    uint32_t keeper;    // the best line there
    int64_t p, q;       // target interval
    double mm, best;
    int src;            // which of the three rates mm is
};

/* the one-to-one step: paf_path to out.  Returns the M columns of the lines it judged */
static int64_t one_to_one(const Params& P, const string& paf_path, ostream& out) {
    // ---- pass 1: every line's coordinates, and each record's mismatch counts ----
    ifstream paf(paf_path);
    if (!paf) {
        die("unable to open paf: " + paf_path);
    }
    vector<Row> rows;
    unordered_map<string, uint32_t> hap_ids, target_ids, rec_ids;
    vector<string> hap_names;
    vector<int64_t> rec_x, rec_al;
    unordered_map<uint64_t, pair<int64_t, int64_t>> win_sums;   // (record, query window) -> X, aligned
    string line, key;
    vector<pair<size_t, size_t>> fields;
    int64_t offset = 0, line_no = 0, lines_out_of_scope = 0;
    vector<int64_t> hap_m_columns;   // M columns of each haplotype's lines that take part
    while (getline(paf, line)) {
        ++line_no;
        int64_t line_offset = offset;
        offset += line.length() + 1;
        Row row;
        row.offset = line_offset;
        row.length = line.length();
        row.takes_part = false;
        row.hap = row.target = row.rec = 0;
        row.ts = row.te = row.qs = 0;
        if (line.empty() || line[0] == '#') {
            rows.push_back(row);
            continue;
        }
        split_fields(line, fields);
        if (fields.size() < 12) {
            die("line " + to_string(line_no) + " has " + to_string(fields.size()) + " columns, and a PAF line has at least 12");
        }
        if (line.length() > 0xFFFFFFFFull) {
            die("line " + to_string(line_no) + " is longer than 4 GiB");
        }
        row.qs = parse_int(line, fields[2], line_no, "query start");
        row.ts = parse_int(line, fields[7], line_no, "target start");
        row.te = parse_int(line, fields[8], line_no, "target end");
        int cg = find_tag(line, fields, "cg:Z:");
        int gm = find_tag(line, fields, "gm:i:");
        int gl = find_tag(line, fields, "gl:i:");

        // the haplotype: the query name up to its first '|'
        size_t bar = line.find('|', fields[0].first);
        size_t hap_len = (bar == string::npos || bar >= fields[0].first + fields[0].second) ? fields[0].second : bar - fields[0].first;
        key.assign(line, fields[0].first, hap_len);
        auto hap_it = hap_ids.find(key);
        if (hap_it == hap_ids.end()) {
            hap_it = hap_ids.insert(make_pair(key, (uint32_t)hap_names.size())).first;
            hap_names.push_back(key);
            hap_m_columns.push_back(0);
        }
        row.hap = hap_it->second;
        key.assign(line, fields[5].first, fields[5].second);
        row.target = target_ids.insert(make_pair(key, (uint32_t)target_ids.size())).first->second;

        // the parent record: gaf2paf gives every line of a GAF record that record's matches and
        // block length, and nothing else names it
        key.assign(line, fields[0].first, fields[0].second);
        key += '\t';
        if (gm >= 0) {
            key.append(line, fields[gm].first + 5, fields[gm].second - 5);
        }
        key += '\t';
        if (gl >= 0) {
            key.append(line, fields[gl].first + 5, fields[gl].second - 5);
        }
        auto rec_it = rec_ids.find(key);
        if (rec_it == rec_ids.end()) {
            rec_it = rec_ids.insert(make_pair(key, (uint32_t)rec_x.size())).first;
            rec_x.push_back(0);
            rec_al.push_back(0);
        }
        row.rec = rec_it->second;

        bool in_scope = takes_part(P, line, fields, line_no);
        row.takes_part = in_scope;
        if (!in_scope) {
            ++lines_out_of_scope;
        }

        // the record's counts are of all of its lines, whether or not they take part
        if (cg >= 0) {
            int64_t x = 0, al = 0, n = 0;
            for (size_t i = fields[cg].first + 5; i < fields[cg].first + fields[cg].second; ++i) {
                char ch = line[i];
                if (ch >= '0' && ch <= '9') {
                    n = n * 10 + (ch - '0');
                } else {
                    if (ch == '=' || ch == 'X' || ch == 'M') {
                        al += n;
                        if (ch == 'X') {
                            x += n;
                        } else if (ch == 'M' && in_scope) {
                            hap_m_columns[row.hap] += n;
                        }
                    }
                    n = 0;
                }
            }
            rec_x[row.rec] += x;
            rec_al[row.rec] += al;
            auto& win = win_sums[((uint64_t)row.rec << 32) | (uint64_t)(row.qs / P.window)];
            win.first += x;
            win.second += al;
        }
        if (rows.size() >= 0xFFFFFFFFull) {
            die("more than 4 billion lines");
        }
        rows.push_back(row);
    }
    paf.close();

    vector<bool> hap_is_ref(hap_names.size(), false);
    // M columns that could have been judged: not those of a reference, whose lines are never cut
    // (rgfa2paf writes the reference's own as one M each)
    int64_t m_columns = 0;
    for (size_t h = 0; h < hap_names.size(); ++h) {
        hap_is_ref[h] = is_ref_haplotype(P, hap_names[h]);
        if (!hap_is_ref[h]) {
            m_columns += hap_m_columns[h];
        }
    }

    // ---- the contested stretches ----
    int fd = open(paf_path.c_str(), O_RDONLY);
    if (fd < 0) {
        die("unable to open paf: " + paf_path);
    }
    auto read_line = [&](uint32_t i, string& out) {
        out.resize(rows[i].length);
        size_t done = 0;
        while (done < out.size()) {
            ssize_t got = pread(fd, &out[done], out.size() - done, rows[i].offset + done);
            if (got <= 0) {
                die("unable to read " + paf_path + " again: it must be a file that does not change");
            }
            done += got;
        }
    };
    auto load_ops = [&](uint32_t i, string& buffer, vector<pair<size_t, size_t>>& flds, vector<Op>& ops) {
        read_line(i, buffer);
        split_fields(buffer, flds);
        int cg = find_tag(buffer, flds, "cg:Z:");
        assert(cg >= 0);
        parse_cigar(buffer, flds[cg].first + 5, flds[cg].second - 5, ops, (int64_t)i + 1);
    };

    unordered_map<uint32_t, Prefix> prefixes;
    string buffer;
    vector<Op> ops;
    auto prefix_of = [&](uint32_t i) -> const Prefix& {
        auto it = prefixes.find(i);
        if (it != prefixes.end()) {
            return it->second;
        }
        load_ops(i, buffer, fields, ops);
        const Row& row = rows[i];
        Prefix& prefix = prefixes[i];
        prefix.b0 = row.ts / P.o2o_bin;
        size_t n_bins = (row.te - 1) / P.o2o_bin - prefix.b0 + 1;
        vector<int64_t> x(n_bins, 0), al(n_bins, 0);
        int64_t tpos = row.ts;
        for (const Op& op : ops) {
            if (op.first == 'I') {
                continue;
            }
            if (op.first == 'D') {
                tpos += op.second;
                continue;
            }
            int64_t e = tpos + op.second;
            if (e > row.te) {
                die("line " + to_string((int64_t)i + 1) + ": the cigar runs past the target end");
            }
            while (tpos < e) {
                int64_t k = tpos / P.o2o_bin;
                int64_t s = min(e, (k + 1) * P.o2o_bin);
                al[k - prefix.b0] += s - tpos;
                if (op.first == 'X') {
                    x[k - prefix.b0] += s - tpos;
                }
                tpos = s;
            }
        }
        prefix.cx.assign(n_bins + 1, 0);
        prefix.ca.assign(n_bins + 1, 0);
        for (size_t k = 0; k < n_bins; ++k) {
            prefix.cx[k + 1] = prefix.cx[k] + x[k];
            prefix.ca[k + 1] = prefix.ca[k] + al[k];
        }
        return prefix;
    };
    // the local mismatch rate of line i over target [p, q), and which of the three it is
    auto local_rate = [&](uint32_t i, int64_t p, int64_t q) -> pair<double, int> {
        const Prefix& prefix = prefix_of(i);
        int64_t n = (int64_t)prefix.ca.size() - 1;
        int64_t lo = max((int64_t)0, floor_div(p - P.pad, P.o2o_bin) - prefix.b0);
        int64_t hi = min(n, floor_div(q + P.pad - 1, P.o2o_bin) - prefix.b0 + 1);
        if (hi > lo && prefix.ca[hi] - prefix.ca[lo] >= P.min_aligned) {
            return make_pair((double)(prefix.cx[hi] - prefix.cx[lo]) / (double)(prefix.ca[hi] - prefix.ca[lo]), 1);
        }
        const Row& row = rows[i];
        auto win = win_sums.find(((uint64_t)row.rec << 32) | (uint64_t)(row.qs / P.window));
        if (win != win_sums.end() && win->second.second >= P.min_aligned) {
            return make_pair((double)win->second.first / (double)win->second.second, 2);
        }
        return make_pair(rec_al[row.rec] ? (double)rec_x[row.rec] / (double)rec_al[row.rec] : 0.0, 3);
    };

    // the lines that take part, grouped by haplotype and target
    vector<uint32_t> order;
    for (size_t i = 0; i < rows.size(); ++i) {
        if (rows[i].takes_part && !hap_is_ref[rows[i].hap]) {
            order.push_back(i);
        }
    }
    sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        const Row& ra = rows[a];
        const Row& rb = rows[b];
        if (ra.hap != rb.hap) return ra.hap < rb.hap;
        if (ra.target != rb.target) return ra.target < rb.target;
        return a < b;
    });

    vector<Trim> trims;
    int64_t contested_bp = 0, contested_bp_all_kept = 0, groups = 0;
    int64_t src_bp[4] = {0, 0, 0, 0};
    struct Event {
        int64_t pos;
        int start;      // ends sort before starts at one position
        uint32_t row;
    };
    vector<Event> events;
    vector<uint32_t> active;
    vector<pair<double, int>> rates;
    for (size_t g0 = 0; g0 < order.size();) {
        size_t g1 = g0 + 1;
        while (g1 < order.size() && rows[order[g1]].hap == rows[order[g0]].hap && rows[order[g1]].target == rows[order[g0]].target) {
            ++g1;
        }
        if (g1 - g0 >= 2) {
            ++groups;
            events.clear();
            for (size_t k = g0; k < g1; ++k) {
                events.push_back({rows[order[k]].ts, 1, order[k]});
                events.push_back({rows[order[k]].te, 0, order[k]});
            }
            sort(events.begin(), events.end(), [](const Event& a, const Event& b) {
                if (a.pos != b.pos) return a.pos < b.pos;
                if (a.start != b.start) return a.start < b.start;
                return a.row < b.row;
            });
            active.clear();
            int64_t prev = 0;
            for (const Event& ev : events) {
                if (active.size() >= 2 && ev.pos > prev) {
                    int64_t p = prev, q = ev.pos;
                    rates.clear();
                    double best = 0;
                    uint32_t keeper = 0;
                    for (size_t k = 0; k < active.size(); ++k) {
                        rates.push_back(local_rate(active[k], p, q));
                        if (k == 0 || rates[k].first < best || (rates[k].first == best && active[k] < keeper)) {
                            best = rates[k].first;
                            keeper = active[k];
                        }
                    }
                    contested_bp += q - p;
                    bool all_kept = true;
                    for (size_t k = 0; k < active.size(); ++k) {
                        // the best line always keeps the stretch, so a margin of 0 leaves exactly one line there
                        if (active[k] != keeper && !(rates[k].first < best + P.margin)) {
                            all_kept = false;
                            trims.push_back({active[k], keeper, p, q, rates[k].first, best, rates[k].second});
                            src_bp[rates[k].second] += q - p;
                        }
                    }
                    if (all_kept) {
                        contested_bp_all_kept += q - p;
                    }
                }
                if (ev.start) {
                    active.push_back(ev.row);
                } else {
                    active.erase(find(active.begin(), active.end(), ev.row));
                }
                prev = ev.pos;
            }
            // a line is in one group only, so its columns are not needed again
            prefixes.clear();
        }
        g0 = g1;
    }

    // each cut line's stretches, in target order (a line's stretches never overlap: the sweep
    // visits every position of a target once)
    sort(trims.begin(), trims.end(), [](const Trim& a, const Trim& b) {
        if (a.row != b.row) return a.row < b.row;
        return a.p < b.p;
    });

    // ---- pass 2: write the lines, cutting the ones that lost a stretch ----
    ofstream log;
    if (!P.o2o_log_path.empty()) {
        log.open(P.o2o_log_path);
        if (!log) {
            die("unable to open log: " + P.o2o_log_path);
        }
        log << "haplotype\tquery\tq_start\tq_end\tstrand\ttarget\tt_start\tt_end\tmismatch_rate\trate_source\tbest_rate\tkeeper_query\tkeeper_q_start\n";
    }
    paf.open(paf_path);
    if (!paf) {
        die("unable to open paf: " + paf_path);
    }
    int64_t rows_cut = 0, rows_removed = 0, pieces_out = 0, pieces_dropped = 0, bp_cut = 0, lines_out = 0;
    vector<int64_t> hap_bp(hap_names.size(), 0);
    size_t t0 = 0;
    string keeper_line, out_line;
    vector<pair<size_t, size_t>> keeper_fields;
    vector<pair<int64_t, int64_t>> cut, keep;
    for (size_t i = 0; i < rows.size(); ++i) {
        if (!getline(paf, line) || line.length() != rows[i].length) {
            die(paf_path + " changed while it was being read");
        }
        size_t t1 = t0;
        while (t1 < trims.size() && trims[t1].row == i) {
            ++t1;
        }
        if (t1 == t0) {
            out << line << "\n";
            ++lines_out;
            continue;
        }
        const Row& row = rows[i];
        split_fields(line, fields);
        int cg = find_tag(line, fields, "cg:Z:");
        parse_cigar(line, fields[cg].first + 5, fields[cg].second - 5, ops, (int64_t)i + 1);
        int64_t qs = row.qs, qe = parse_int(line, fields[3], (int64_t)i + 1, "query end");
        bool reverse = line[fields[4].first] == '-';
        {
            int64_t tlen = 0;
            for (const Op& op : ops) {
                tlen += on_target(op.first) ? op.second : 0;
            }
            if (tlen != row.te - row.ts || query_length(ops) != qe - qs) {
                die("line " + to_string((int64_t)i + 1) + ": the cigar does not span the line's query and target intervals");
            }
        }
        ++rows_cut;
        // merge the stretches, and log them
        cut.clear();
        for (size_t t = t0; t < t1; ++t) {
            const Trim& trim = trims[t];
            if (!cut.empty() && trim.p <= cut.back().second) {
                cut.back().second = max(cut.back().second, trim.q);
            } else {
                cut.push_back(make_pair(trim.p, trim.q));
            }
            if (log.is_open()) {
                Piece piece = cut_piece(ops, row.ts, trim.p, trim.q, false);
                int64_t ql = query_length(piece.ops);
                int64_t qa = reverse ? qe - piece.q0 - ql : qs + piece.q0;
                read_line(trim.keeper, keeper_line);
                split_fields(keeper_line, keeper_fields);
                char mm[32], best[32];
                snprintf(mm, sizeof(mm), "%.4f", trim.mm);
                snprintf(best, sizeof(best), "%.4f", trim.best);
                log << hap_names[row.hap] << "\t" << line.substr(fields[0].first, fields[0].second) << "\t" << qa << "\t" << qa + ql << "\t"
                    << (reverse ? '-' : '+') << "\t" << line.substr(fields[5].first, fields[5].second) << "\t" << trim.p << "\t" << trim.q << "\t"
                    << mm << "\t" << trim.src << "\t" << best << "\t"
                    << keeper_line.substr(keeper_fields[0].first, keeper_fields[0].second) << "\t"
                    << keeper_line.substr(keeper_fields[2].first, keeper_fields[2].second) << "\n";
            }
        }
        for (const auto& iv : cut) {
            bp_cut += iv.second - iv.first;
            hap_bp[row.hap] += iv.second - iv.first;
        }
        // what is left
        keep.clear();
        int64_t last = row.ts;
        for (const auto& iv : cut) {
            if (iv.first > last) {
                keep.push_back(make_pair(last, iv.first));
            }
            last = iv.second;
        }
        if (row.te > last) {
            keep.push_back(make_pair(last, row.te));
        }
        int64_t written = 0;
        for (const auto& iv : keep) {
            Piece piece = cut_piece(ops, row.ts, iv.first, iv.second, true);
            if (!piece.any) {
                ++pieces_dropped;
                continue;
            }
            int64_t ql = query_length(piece.ops), tl = 0, matches = 0, block = 0;
            for (const Op& op : piece.ops) {
                tl += on_target(op.first) ? op.second : 0;
                matches += (op.first == '=' || op.first == 'M') ? op.second : 0;
                block += op.second;
            }
            assert(tl == piece.b - piece.a);
            int64_t qa = reverse ? qe - piece.q0 - ql : qs + piece.q0;
            out_line.clear();
            for (size_t f = 0; f < fields.size(); ++f) {
                if (f > 0) {
                    out_line += '\t';
                }
                switch (f) {
                case 2: out_line += to_string(qa); break;
                case 3: out_line += to_string(qa + ql); break;
                case 7: out_line += to_string(piece.a); break;
                case 8: out_line += to_string(piece.b); break;
                case 9: out_line += to_string(matches); break;
                case 10: out_line += to_string(block); break;
                default:
                    if ((int)f == cg) {
                        out_line += "cg:Z:";
                        for (const Op& op : piece.ops) {
                            out_line += to_string(op.second);
                            out_line += op.first;
                        }
                    } else {
                        out_line.append(line, fields[f].first, fields[f].second);
                    }
                }
            }
            out << out_line << "\n";
            ++lines_out;
            ++pieces_out;
            ++written;
        }
        if (written == 0) {
            ++rows_removed;
        }
        t0 = t1;
    }
    close(fd);
    if (log.is_open()) {
        log.close();
        if (log.fail()) {
            die("failed to write log: " + P.o2o_log_path);
        }
    }

    int64_t haps_cut = 0;
    for (int64_t bp : hap_bp) {
        haps_cut += bp > 0;
    }
    cerr << "[" << PROG << " one-to-one]: " << rows.size() << " lines in (" << lines_out_of_scope << " not taking part), " << lines_out << " out; "
         << groups << " haplotype x target groups of two or more lines" << endl
         << "[" << PROG << " one-to-one]: " << contested_bp << " bp covered more than once by a haplotype, " << contested_bp_all_kept
         << " bp of it kept whole (every line within " << P.margin << " of the best)" << endl
         << "[" << PROG << " one-to-one]: cut " << bp_cut << " bp out of " << rows_cut << " lines of " << haps_cut << " haplotypes ("
         << rows_removed << " lines removed entirely, " << pieces_out << " pieces written, " << pieces_dropped
         << " pieces with no aligned base left dropped)" << endl
         << "[" << PROG << " one-to-one]: cut stretches by rate source: line's own " << src_bp[1] << " bp, record window " << src_bp[2]
         << " bp, whole record " << src_bp[3] << " bp" << endl;
    return m_columns;
}

struct DivParams {
    double min_rate = 0.03;
    int64_t max_distance = 100000;
    int64_t bin = 500;
    double bin_rate = 0.02;
    int64_t min_bins = 3;
    int64_t min_strand_matches = 1000;
    int64_t min_piece = 50;
    string log_path;
};

static const uint32_t NO_CONTIG = 0xFFFFFFFFu;

// where a line is, and whose it is
struct DivRow {
    int64_t offset;     // of the line in the file
    uint32_t length;    // of the line, without its newline
    uint32_t contig;    // NO_CONTIG for a line that is written as it is
};

typedef pair<int64_t, int64_t> Interval;

// the columns of a line that the decision and the cut need
struct DivLine {
    vector<pair<size_t, size_t>> fields;
    int64_t qlen, qs, qe, ts, te, matches;
    int strand;     // 0 forward, 1 reverse
    int cg;         // field of the cigar, or -1
};

static void parse_div_line(const string& line, int64_t line_no, DivLine& p) {
    split_fields(line, p.fields);
    if (p.fields.size() < 12) {
        die("line " + to_string(line_no) + " has " + to_string(p.fields.size()) + " columns, and a PAF line has at least 12");
    }
    p.qlen = parse_int(line, p.fields[1], line_no, "query length");
    p.qs = parse_int(line, p.fields[2], line_no, "query start");
    p.qe = parse_int(line, p.fields[3], line_no, "query end");
    p.ts = parse_int(line, p.fields[7], line_no, "target start");
    p.te = parse_int(line, p.fields[8], line_no, "target end");
    p.matches = parse_int(line, p.fields[9], line_no, "matches");
    char strand = p.fields[4].second == 1 ? line[p.fields[4].first] : '?';
    if (strand != '+' && strand != '-') {
        die("line " + to_string(line_no) + ": the strand is neither + nor -");
    }
    p.strand = strand == '-';
    if (p.qs > p.qe || p.qe > p.qlen) {
        die("line " + to_string(line_no) + ": the query interval is not inside the query");
    }
    p.cg = find_tag(line, p.fields, "cg:Z:");
}

/* the distance from [a, b) to the nearest of the intervals, 0 if one overlaps it and -1 if there
   are none.  The intervals are sorted by start, and max_end[i] is the largest end of the first i */
static int64_t distance_to(const vector<Interval>& intervals, const vector<int64_t>& max_end, int64_t a, int64_t b) {
    if (intervals.empty()) {
        return -1;
    }
    int64_t best = -1;
    // the first that starts at or after b, and whichever of those starting before b reaches furthest
    size_t i = lower_bound(intervals.begin(), intervals.end(), make_pair(b, (int64_t)0)) - intervals.begin();
    if (i < intervals.size()) {
        best = intervals[i].first - b;
    }
    if (i > 0) {
        int64_t d = max_end[i] > a ? 0 : a - max_end[i];
        if (best < 0 || d < best) {
            best = d;
        }
    }
    return best;
}

struct Stretch {
    int64_t a, b;       // query interval, in whole bins
};

/* the divergent-stretch step: paf_path to out.  Returns the M columns of the lines it judged.  The
   re-homing step, if there is one, is told the stretches that are cut and which lines take part */
static int64_t unalign_divergent(const DivParams& D, const Params& P, const string& paf_path, ostream& out, Rehome* rehome) {
    // ---- pass 1: where every line is, and which contig it belongs to ----
    ifstream paf(paf_path);
    if (!paf) {
        die("unable to open paf: " + paf_path);
    }
    vector<DivRow> rows;
    unordered_map<string, uint32_t> contig_ids;
    vector<string> contig_names;
    vector<uint32_t> contig_rows;       // lines of each contig
    string line, key;
    vector<pair<size_t, size_t>> fields;
    int64_t offset = 0, line_no = 0, ref_lines = 0, lines_out_of_scope = 0;
    while (getline(paf, line)) {
        ++line_no;
        DivRow row;
        row.offset = offset;
        offset += line.length() + 1;
        if (line.length() > 0xFFFFFFFFull) {
            die("line " + to_string(line_no) + " is longer than 4 GiB");
        }
        row.length = line.length();
        row.contig = NO_CONTIG;
        if (rows.size() >= 0xFFFFFFFEull) {
            die("more than 4 billion lines");
        }
        if (!line.empty() && line[0] != '#') {
            split_fields(line, fields);
            if (fields.size() < 12) {
                die("line " + to_string(line_no) + " has " + to_string(fields.size()) + " columns, and a PAF line has at least 12");
            }
            // the reference's own lines: the query name up to its first '|'
            size_t bar = line.find('|');
            key.assign(line, 0, (bar == string::npos || bar >= fields[0].second) ? fields[0].second : bar);
            if (is_ref_haplotype(P, key)) {
                ++ref_lines;
            } else if (!takes_part(P, line, fields, line_no)) {
                ++lines_out_of_scope;
            } else {
                key.assign(line, 0, fields[0].second);
                auto it = contig_ids.find(key);
                if (it == contig_ids.end()) {
                    it = contig_ids.insert(make_pair(key, (uint32_t)contig_names.size())).first;
                    contig_names.push_back(key);
                    contig_rows.push_back(0);
                }
                row.contig = it->second;
                ++contig_rows[row.contig];
            }
        }
        rows.push_back(row);
    }
    paf.close();

    // the lines of each contig, in input order
    vector<size_t> contig_start(contig_names.size() + 1, 0);
    for (size_t k = 0; k < contig_names.size(); ++k) {
        contig_start[k + 1] = contig_start[k] + contig_rows[k];
    }
    vector<uint32_t> order(contig_start.back());
    {
        vector<size_t> next(contig_start.begin(), contig_start.end() - 1);
        for (size_t i = 0; i < rows.size(); ++i) {
            if (rows[i].contig != NO_CONTIG) {
                order[next[rows[i].contig]++] = i;
            }
        }
    }

    // ---- the stretches of each contig ----
    int fd = open(paf_path.c_str(), O_RDONLY);
    if (fd < 0) {
        die("unable to open paf: " + paf_path);
    }
    auto read_line = [&](uint32_t i, string& out) {
        out.resize(rows[i].length);
        size_t done = 0;
        while (done < out.size()) {
            ssize_t got = pread(fd, &out[done], out.size() - done, rows[i].offset + done);
            if (got <= 0) {
                die("unable to read " + paf_path + " again: it must be a file that does not change");
            }
            done += got;
        }
    };
    ofstream log;
    if (!D.log_path.empty()) {
        log.open(D.log_path);
        if (!log) {
            die("unable to open log: " + D.log_path);
        }
        log << "query\tstrand\tq_start\tq_end\tflagged_bins\taligned\tmismatches\tmismatch_rate\tminority_strand\tdistance\tcut\n";
    }

    // the stretches to cut, by contig and strand, each list in query order
    unordered_map<uint64_t, vector<Stretch>> cuts;
    const double EPS = 1e-9;
    int64_t stretches = 0, stretches_minority = 0, stretches_beside = 0, stretches_left = 0;
    int64_t aligned_cut = 0, aligned_left = 0, contigs_cut = 0, m_columns = 0;
    DivLine parsed;
    string buffer;
    vector<uint32_t> bin_aligned[2], bin_x[2];
    vector<Interval> strand_rows[2];
    vector<int64_t> max_end;
    for (size_t k = 0; k < contig_names.size(); ++k) {
        int64_t strand_matches[2] = {0, 0};
        int64_t contig_len = -1;
        bool any_x = false;
        strand_rows[0].clear();
        strand_rows[1].clear();
        for (size_t o = contig_start[k]; o < contig_start[k + 1]; ++o) {
            uint32_t i = order[o];
            read_line(i, buffer);
            parse_div_line(buffer, (int64_t)i + 1, parsed);
            if (contig_len < 0) {
                contig_len = parsed.qlen;
                size_t n_bins = (contig_len + D.bin - 1) / D.bin;
                for (int s = 0; s < 2; ++s) {
                    bin_aligned[s].assign(n_bins, 0);
                    bin_x[s].assign(n_bins, 0);
                }
            } else if (parsed.qlen != contig_len) {
                die("line " + to_string((int64_t)i + 1) + ": the query length is not the one given earlier for " + contig_names[k]);
            }
            int s = parsed.strand;
            strand_matches[s] += parsed.matches;
            if (parsed.matches >= D.min_strand_matches) {
                strand_rows[s].push_back(make_pair(parsed.qs, parsed.qe));
            }
            assert(parsed.cg >= 0);
            // the line's aligned and mismatched bases, in bins of the contig.  The cigar runs along the
            // target, so backwards along the query of a reverse-strand line
            int64_t qoff = 0, n = 0, qspan = parsed.qe - parsed.qs;
            size_t cg_end = parsed.fields[parsed.cg].first + parsed.fields[parsed.cg].second;
            for (size_t j = parsed.fields[parsed.cg].first + 5; j < cg_end; ++j) {
                char ch = buffer[j];
                if (ch >= '0' && ch <= '9') {
                    n = n * 10 + (ch - '0');
                    continue;
                }
                if (ch == 'I') {
                    qoff += n;
                } else if (ch == '=' || ch == 'X' || ch == 'M') {
                    if (qoff + n > qspan) {
                        die("line " + to_string((int64_t)i + 1) + ": the cigar runs past the query end");
                    }
                    int64_t lo = s ? parsed.qe - qoff - n : parsed.qs + qoff;
                    int64_t hi = lo + n;
                    for (int64_t p = lo; p < hi;) {
                        int64_t b = p / D.bin;
                        int64_t e = min(hi, (b + 1) * D.bin);
                        bin_aligned[s][b] += e - p;
                        if (ch == 'X') {
                            bin_x[s][b] += e - p;
                        }
                        p = e;
                    }
                    any_x = any_x || ch == 'X';
                    if (ch == 'M') {
                        m_columns += n;
                    }
                    qoff += n;
                } else if (ch != 'D') {
                    die("line " + to_string((int64_t)i + 1) + ": cannot read the cigar at \"" + buffer.substr(j, 10) +
                        "\" (expected =, X, M, I and D operations)");
                }
                n = 0;
            }
            if (qoff != qspan) {
                die("line " + to_string((int64_t)i + 1) + ": the cigar does not span the line's query interval");
            }
        }
        if (!any_x) {
            continue;
        }
        // the minority strand, and its lines
        int major = strand_matches[0] >= strand_matches[1] ? 0 : 1;
        vector<Interval>& minority = strand_rows[1 - major];
        sort(minority.begin(), minority.end());
        max_end.assign(minority.size() + 1, 0);
        for (size_t j = 0; j < minority.size(); ++j) {
            max_end[j + 1] = max(max_end[j], minority[j].second);
        }
        bool contig_cut = false;
        for (int s = 0; s < 2; ++s) {
            int64_t n_bins = bin_aligned[s].size();
            // a run of flagged bins: [first, last] bins, how many are flagged, and their counts
            int64_t first = -1, last = -1, flagged = 0, run_aligned = 0, run_x = 0;
            auto flush = [&]() {
                if (first < 0) {
                    return;
                }
                if (flagged >= D.min_bins && (double)run_x + EPS >= D.min_rate * (double)run_aligned) {
                    int64_t a = first * D.bin, b = min(contig_len, (last + 1) * D.bin);
                    bool on_minority = s != major;
                    int64_t dist = on_minority ? 0 : distance_to(minority, max_end, a, b);
                    bool cut = on_minority || (dist >= 0 && dist <= D.max_distance);
                    ++stretches;
                    if (cut) {
                        cuts[((uint64_t)k << 1) | (uint64_t)s].push_back({a, b});
                        contig_cut = true;
                        if (rehome != nullptr) {
                            rehome->stretch(contig_names[k], contig_len, s, a, b, run_aligned, run_x, on_minority, dist);
                        }
                        aligned_cut += run_aligned;
                        ++(on_minority ? stretches_minority : stretches_beside);
                    } else {
                        aligned_left += run_aligned;
                        ++stretches_left;
                    }
                    if (log.is_open()) {
                        char rate[32];
                        snprintf(rate, sizeof(rate), "%.4f", (double)run_x / (double)run_aligned);
                        log << contig_names[k] << "\t" << (s ? '-' : '+') << "\t" << a << "\t" << b << "\t" << flagged << "\t"
                            << run_aligned << "\t" << run_x << "\t" << rate << "\t" << (on_minority ? 1 : 0) << "\t" << dist << "\t"
                            << (cut ? 1 : 0) << "\n";
                    }
                }
                first = -1;
            };
            for (int64_t b = 0; b < n_bins; ++b) {
                double x = bin_x[s][b], al = bin_aligned[s][b];
                if (x <= 0 || x + EPS < D.bin_rate * (double)D.bin || x + EPS < D.bin_rate * al) {
                    continue;
                }
                if (first >= 0 && b > last + 2) {
                    flush();
                }
                if (first < 0) {
                    first = b;
                    flagged = run_aligned = run_x = 0;
                }
                last = b;
                ++flagged;
                run_aligned += bin_aligned[s][b];
                run_x += bin_x[s][b];
            }
            flush();
        }
        contigs_cut += contig_cut;
    }
    close(fd);
    if (log.is_open()) {
        log.close();
        if (log.fail()) {
            die("failed to write log: " + D.log_path);
        }
    }

    // ---- pass 2: write the lines, cutting the stretches out of those that cross one ----
    paf.open(paf_path);
    if (!paf) {
        die("unable to open paf: " + paf_path);
    }
    int64_t rows_cut = 0, rows_removed = 0, pieces_out = 0, pieces_dropped = 0, lines_out = 0, bp_cut = 0;
    vector<Op> ops, piece;
    vector<Interval> gone, keep;
    string out_line;
    for (size_t i = 0; i < rows.size(); ++i) {
        if (!getline(paf, line) || line.length() != rows[i].length) {
            die(paf_path + " changed while it was being read");
        }
        if (rehome != nullptr) {
            rehome->next_line(rows[i].contig != NO_CONTIG);
        }
        const vector<Stretch>* stretch_list = nullptr;
        if (rows[i].contig != NO_CONTIG && !cuts.empty()) {
            // the strand is column 5: find it without splitting every line
            size_t pos = 0;
            for (int f = 0; f < 4 && pos != string::npos; ++f) {
                pos = line.find('\t', pos);
                pos = pos == string::npos ? pos : pos + 1;
            }
            if (pos != string::npos && pos < line.length()) {
                auto it = cuts.find(((uint64_t)rows[i].contig << 1) | (uint64_t)(line[pos] == '-'));
                if (it != cuts.end()) {
                    stretch_list = &it->second;
                }
            }
        }
        if (stretch_list != nullptr) {
            parse_div_line(line, (int64_t)i + 1, parsed);
            // the stretches that this line crosses, as offsets into its query in the cigar's direction
            gone.clear();
            auto it = lower_bound(stretch_list->begin(), stretch_list->end(), parsed.qs,
                                  [](const Stretch& st, int64_t q) { return st.b <= q; });
            for (; it != stretch_list->end() && it->a < parsed.qe; ++it) {
                int64_t a = max(it->a, parsed.qs), b = min(it->b, parsed.qe);
                gone.push_back(parsed.strand ? make_pair(parsed.qe - b, parsed.qe - a) : make_pair(a - parsed.qs, b - parsed.qs));
            }
            if (gone.empty()) {
                stretch_list = nullptr;
            }
        }
        if (stretch_list == nullptr) {
            out << line << "\n";
            ++lines_out;
            continue;
        }
        sort(gone.begin(), gone.end());
        parse_cigar(line, parsed.fields[parsed.cg].first + 5, parsed.fields[parsed.cg].second - 5, ops, (int64_t)i + 1);
        int64_t qspan = parsed.qe - parsed.qs;
        {
            int64_t tlen = 0, qlen = 0;
            for (const Op& op : ops) {
                tlen += op.first != 'I' ? op.second : 0;
                qlen += op.first != 'D' ? op.second : 0;
            }
            if (tlen != parsed.te - parsed.ts || qlen != qspan) {
                die("line " + to_string((int64_t)i + 1) + ": the cigar does not span the line's query and target intervals");
            }
        }
        ++rows_cut;
        keep.clear();
        int64_t at = 0;
        for (const Interval& iv : gone) {
            if (iv.first > at) {
                keep.push_back(make_pair(at, iv.first));
            }
            at = iv.second;
            bp_cut += iv.second - iv.first;
        }
        if (qspan > at) {
            keep.push_back(make_pair(at, qspan));
        }
        // each kept interval [u, v) of the query, as its own line.  The cigar is walked once: an
        // operation that runs past v is left for the next interval
        size_t idx = 0;
        int64_t tpos = parsed.ts, qoff = 0, written = 0;
        for (const Interval& iv : keep) {
            int64_t u = iv.first, v = iv.second;
            piece.clear();
            int64_t t0 = 0, q0 = 0;
            while (idx < ops.size() && qoff < v) {
                const Op& op = ops[idx];
                if (op.first == 'D') {
                    // a deletion belongs to the piece that has query bases on both sides of it
                    if (u < qoff) {
                        if (piece.empty()) {
                            t0 = tpos;
                            q0 = qoff;
                        }
                        piece.push_back(op);
                    }
                    tpos += op.second;
                    ++idx;
                    continue;
                }
                int64_t lo = max(qoff, u), hi = min(qoff + op.second, v);
                if (lo < hi) {
                    if (piece.empty()) {
                        t0 = tpos + (op.first != 'I' ? lo - qoff : 0);
                        q0 = lo;
                    }
                    piece.push_back(make_pair(op.first, hi - lo));
                }
                if (qoff + op.second > v) {
                    break;
                }
                if (op.first != 'I') {
                    tpos += op.second;
                }
                qoff += op.second;
                ++idx;
            }
            // strip the indels left dangling at either end, as gaf2paf does
            size_t head = 0;
            while (head < piece.size() && !is_match(piece[head].first)) {
                if (piece[head].first == 'I') {
                    q0 += piece[head].second;
                } else {
                    t0 += piece[head].second;
                }
                ++head;
            }
            size_t tail = piece.size();
            while (tail > head && !is_match(piece[tail - 1].first)) {
                --tail;
            }
            int64_t ql = 0, tl = 0, matches = 0, block = 0, aligned = 0;
            out_line.clear();
            for (size_t j = head; j < tail;) {
                int64_t n = 0;
                char ch = piece[j].first;
                for (; j < tail && piece[j].first == ch; ++j) {
                    n += piece[j].second;
                }
                ql += ch != 'D' ? n : 0;
                tl += ch != 'I' ? n : 0;
                matches += (ch == '=' || ch == 'M') ? n : 0;
                aligned += is_match(ch) ? n : 0;
                block += n;
                out_line += to_string(n);
                out_line += ch;
            }
            if (aligned < D.min_piece) {
                ++pieces_dropped;
                continue;
            }
            int64_t qa = parsed.strand ? parsed.qe - q0 - ql : parsed.qs + q0;
            for (size_t f = 0; f < parsed.fields.size(); ++f) {
                if (f > 0) {
                    out << '\t';
                }
                switch (f) {
                case 2: out << qa; break;
                case 3: out << qa + ql; break;
                case 7: out << t0; break;
                case 8: out << t0 + tl; break;
                case 9: out << matches; break;
                case 10: out << block; break;
                default:
                    if ((int)f == parsed.cg) {
                        out << "cg:Z:" << out_line;
                    } else {
                        out.write(line.data() + parsed.fields[f].first, parsed.fields[f].second);
                    }
                }
            }
            out << "\n";
            ++lines_out;
            ++pieces_out;
            ++written;
        }
        if (written == 0) {
            ++rows_removed;
        }
    }

    cerr << "[" << PROG << " divergent]: " << rows.size() << " lines in (" << ref_lines << " of a reference, " << lines_out_of_scope
         << " not taking part), " << lines_out << " out; " << contig_names.size() << " contigs" << endl
         << "[" << PROG << " divergent]: " << stretches << " divergent stretches: " << stretches_minority << " on a minority strand and "
         << stretches_beside << " within " << D.max_distance << " bp of one cut (" << aligned_cut << " aligned bp, "
         << contigs_cut << " contigs), " << stretches_left << " left alone (" << aligned_left << " aligned bp)" << endl
         << "[" << PROG << " divergent]: cut " << bp_cut << " query bp out of " << rows_cut << " lines (" << rows_removed
         << " lines removed entirely, " << pieces_out << " pieces written, " << pieces_dropped << " pieces with fewer than "
         << D.min_piece << " aligned bases dropped)" << endl;
    return m_columns;
}

// the PAF between the two steps, and the directory of the re-homing step with what it may hold, removed
// however the run ends
static char tmp_path[4096] = "";
static char rehome_dir[4096] = "";
static char rehome_files[REHOME_TMP_FILE_COUNT][4096 + 16];

static void remove_rehome_dir() {
    if (rehome_dir[0]) {
        for (int f = 0; f < REHOME_TMP_FILE_COUNT; ++f) {
            unlink(rehome_files[f]);
        }
        rmdir(rehome_dir);
    }
}

static void remove_tmp() {
    if (tmp_path[0]) {
        unlink(tmp_path);
        tmp_path[0] = '\0';
    }
    remove_rehome_dir();
    rehome_dir[0] = '\0';
}

static void on_signal(int sig) {
    if (tmp_path[0]) {
        unlink(tmp_path);
    }
    remove_rehome_dir();
    _exit(128 + sig);
}

static void help(char** argv) {
    cerr << "usage: " << argv[0] << " [options] <paf> > output.paf" << endl
         << "Cut out of a PAF's lines, by CIGAR, the stretches that should not be aligned where they are, and keep the rest" << endl
         << "of each line.  There are two steps, and at least one must be asked for.  With both, --one-to-one runs first and" << endl
         << "--divergent judges the lines as it leaves them, whatever order the options are given in.  A third step, --rehome," << endl
         << "goes with --divergent, and adds lines." << endl
         << endl
         << "steps:" << endl
         << "    -1, --one-to-one             Make each haplotype one-to-one in target space.  A haplotype is a query name up" << endl
         << "                                 to its first '|'.  Wherever two or more of its lines cover the same position of" << endl
         << "                                 the same target, the lines whose local mismatch rate (X / (= + X)) there is less" << endl
         << "                                 than --margin above the best are kept, and the stretch is cut out of the others" << endl
         << "    -2, --divergent              Cut the divergent stretches of each contig (column 1) that lie beside a strand" << endl
         << "                                 switch, as where an inversion's breakpoints were placed inside its flanking" << endl
         << "                                 inverted repeats.  A stretch is a run of bins of the contig, on one strand, each" << endl
         << "                                 at a mismatch rate of at least --bin-rate, and --min-rate together.  It is cut" << endl
         << "                                 when it is on the contig's minority strand (the one with fewer matching bases," << endl
         << "                                 column 10), or within --max-distance of a line on it" << endl
         << "    -3, --rehome                 With --divergent: give the stretches it cut the alignment they should have had." << endl
         << "                                 Each is mapped with minimap2 to the reference contig that the graph's rank-0" << endl
         << "                                 segments spell, and a hit on the other strand that continues a neighbouring" << endl
         << "                                 line of that strand, where it is clearly better than what was cut and neither" << endl
         << "                                 its target nor its query is aligned already, is written as new lines on the" << endl
         << "                                 rank-0 segments, after all the others.  Needs --graph, --seqfile and --minimap2" << endl
         << endl
         << "lines that take part, in both steps:" << endl
         << "    -r, --ref NAME               Never cut the lines of queries NAME|* or id=NAME|* (may be repeated)" << endl
         << "    -t, --target-prefix PREFIX   Only lines whose target name starts with PREFIX take part" << endl
         << "    -q, --min-mapq N             Only lines with MAPQ >= N take part [0]" << endl
         << "    -b, --min-block-length N     Only lines whose record's block length (gl:i:) is >= N take part," << endl
         << "                                 or whose query is no longer than N [0]" << endl
         << "    -i, --min-identity F         Only lines with identity >= F take part (the lower of the line's" << endl
         << "                                 and its record's, gi:f:) [0]" << endl
         << endl
         << "--one-to-one options:" << endl
         << "    -g, --margin F               Keep every line whose mismatch rate is less than this above the best [0.005]" << endl
         << "                                 (the best line is always kept, so 0 keeps exactly one line per stretch)" << endl
         << "    -p, --pad N                  Target bases either side of a stretch that its rate is taken over [25000]" << endl
         << "    -a, --min-aligned N          Fewest aligned bases a line's own rate is taken from; under it, the rate is" << endl
         << "                                 that of its parent record (same query, gm:i: and gl:i:) [5000]" << endl
         << "    -w, --window N               Query window of the record-level rate (else the whole record) [50000]" << endl
         << "        --one-to-one-bin N       Target bin the line's own rate is counted in [1000]" << endl
         << "        --one-to-one-log FILE    Write one line per stretch cut to FILE" << endl
         << endl
         << "--divergent options:" << endl
         << "    -m, --min-rate F             Mismatch rate a stretch needs, over its flagged bins [0.03]" << endl
         << "    -d, --max-distance N         Cut a stretch on the majority strand only if a line of the minority strand" << endl
         << "                                 is within this many query bases of it [100000]" << endl
         << "    -x, --bin-rate F             A bin is flagged at this mismatch rate, and at least F x its width in" << endl
         << "                                 mismatches [0.02]" << endl
         << "    -n, --min-bins N             Fewest flagged bins in a stretch (one unflagged bin may lie between two) [3]" << endl
         << "    -s, --min-strand-matches N   Fewest matching bases (column 10) of a minority-strand line that a stretch" << endl
         << "                                 can be beside [1000]" << endl
         << "    -k, --min-piece N            Drop what is left of a line between or beside this step's cuts when it has" << endl
         << "                                 fewer aligned bases than this [50]" << endl
         << "        --divergent-bin N        Query bin the mismatches are counted in [500]" << endl
         << "        --divergent-log FILE     Write one line per stretch found to FILE, cut or not" << endl
         << endl
         << "--rehome options:" << endl
         << "    -G, --graph FILE             The rGFA that the targets are segments of, by their names less --target-prefix" << endl
         << "                                 (may be gzipped).  Its segments of rank 0 (SR:i:0), each at its offset (SO:i:)," << endl
         << "                                 spell the reference contigs (SN:Z:), and a stretch is mapped to every one of" << endl
         << "                                 them that has a line its hits could continue" << endl
         << "    -S, --seqfile FILE           The queries' sequences: lines of EVENT and a FASTA file (may be gzipped), as in" << endl
         << "                                 a cactus seqfile, for the queries EVENT|* and id=EVENT|*.  A record is named as" << endl
         << "                                 its query, or as what follows the '|'.  Only the files of events with a stretch" << endl
         << "                                 to map are read, and of those only the stretches are kept" << endl
         << "    -M, --minimap2 PATH          The minimap2 binary; there is no PATH default" << endl
         << "    -j, --threads N              Threads for minimap2, and for reading the FASTA files [1]" << endl
         << "        --rehome-distance N      A hit continues a line of its strand that is within this many query bases" << endl
         << "                                 of it [--max-distance]," << endl
         << "        --rehome-min-matches N   has at least this many matching bases (column 10) [--min-strand-matches]," << endl
         << "        --rehome-tolerance N     and whose diagonal is within this many bases of the hit's [1000]," << endl
         << "        --rehome-gap-tolerance F and this many more for each query base between the two [0.05]" << endl
         << "        --rehome-bin N           Query bin of the hit that is dropped when --divergent would flag it" << endl
         << "                                 [--divergent-bin]," << endl
         << "        --rehome-bin-rate F      at this mismatch rate [--bin-rate]" << endl
         << "        --rehome-min-keep N      Fewest aligned bases of a run of bins that were not dropped [500]," << endl
         << "        --rehome-max-ratio F     whose mismatch rate may be at most this fraction of the stretch's [0.5]," << endl
         << "        --rehome-min-gain F      and at least this much under it [0.01]" << endl
         << "        --rehome-min-piece N     Fewest aligned bases of what is written, once what the haplotype has aligned" << endl
         << "                                 already, in the target or in the query, is cut out of it [--min-piece]" << endl
         << "        --rehome-preset STR      minimap2 preset [asm20]" << endl
         << "        --rehome-minimap2-args STR" << endl
         << "                                 More minimap2 arguments, after -c --eqx --secondary=yes -N 50 -p 0.3 [none]" << endl
         << "        --rehome-log FILE        Write one line per stretch that was cut to FILE, with what became of it" << endl
         << endl
         << "general options:" << endl
         << "    -T, --tmp-dir DIR            Where the PAF between --one-to-one and --divergent, and the files that --rehome" << endl
         << "                                 gives minimap2, are written, and removed [the directory of <paf>]" << endl
         << "    -h, --help                   Print this" << endl
         << endl
         << "A line that does not take part (-t, -q, -b, -i, or no cg:Z: tag) is written as it is: it neither cuts other" << endl
         << "lines, nor is cut, nor counts towards its contig's strands, nor is a line that --rehome continues or leaves" << endl
         << "its target and its query to.  -q, -b and -i are those of the line filter that follows in cactus, so that a line" << endl
         << "it is about to drop does not cost another line its alignment.  The CIGARs must tell matches from mismatches" << endl
         << "(= and X): M counts as a match.  An option of a step that was not asked for is an error.  The input is read" << endl
         << "more than once, so it must be a file.  Lines come out in input order, and the lines that --rehome adds after" << endl
         << "them: the largest stretch's first." << endl;
}

// an option of the re-homing step that, left out, is the divergent step's: -1 until it is given
template <typename T>
static T not_negative(T value) {
    if (value < 0) {
        throw invalid_argument("negative");
    }
    return value;
}

int main(int argc, char** argv) {
    check_stdout_at_exit();

    Params P;
    DivParams D;
    RehomeParams R;
    // those of the re-homing step that are the divergent step's unless they are given
    R.max_distance = R.min_matches = R.bin = R.min_piece = -1;
    R.bin_rate = -1;
    bool do_one_to_one = false, do_divergent = false, do_rehome = false;
    // the first option given of each step, to say so when the step was not asked for
    string one_to_one_opt, divergent_opt, rehome_opt;
    string tmp_dir;
    enum { ONE_TO_ONE_BIN = 1000, ONE_TO_ONE_LOG, DIVERGENT_BIN, DIVERGENT_LOG, OLD_BIN, OLD_LOG,
           REHOME_DISTANCE, REHOME_MIN_MATCHES, REHOME_TOLERANCE, REHOME_GAP_TOLERANCE, REHOME_BIN, REHOME_BIN_RATE, REHOME_MIN_KEEP,
           REHOME_MAX_RATIO, REHOME_MIN_GAIN, REHOME_MIN_PIECE, REHOME_PRESET, REHOME_MINIMAP2_ARGS, REHOME_LOG };
    int c;
    optind = 1;
    while (true) {
        static const struct option long_options[] = {
            {"help", no_argument, 0, 'h'},
            {"one-to-one", no_argument, 0, '1'},
            {"divergent", no_argument, 0, '2'},
            {"ref", required_argument, 0, 'r'},
            {"target-prefix", required_argument, 0, 't'},
            {"min-mapq", required_argument, 0, 'q'},
            {"min-block-length", required_argument, 0, 'b'},
            {"min-identity", required_argument, 0, 'i'},
            {"margin", required_argument, 0, 'g'},
            {"pad", required_argument, 0, 'p'},
            {"min-aligned", required_argument, 0, 'a'},
            {"window", required_argument, 0, 'w'},
            {"one-to-one-bin", required_argument, 0, ONE_TO_ONE_BIN},
            {"one-to-one-log", required_argument, 0, ONE_TO_ONE_LOG},
            {"min-rate", required_argument, 0, 'm'},
            {"max-distance", required_argument, 0, 'd'},
            {"bin-rate", required_argument, 0, 'x'},
            {"min-bins", required_argument, 0, 'n'},
            {"min-strand-matches", required_argument, 0, 's'},
            {"min-piece", required_argument, 0, 'k'},
            {"divergent-bin", required_argument, 0, DIVERGENT_BIN},
            {"divergent-log", required_argument, 0, DIVERGENT_LOG},
            {"rehome", no_argument, 0, '3'},
            {"graph", required_argument, 0, 'G'},
            {"seqfile", required_argument, 0, 'S'},
            {"minimap2", required_argument, 0, 'M'},
            {"threads", required_argument, 0, 'j'},
            {"rehome-distance", required_argument, 0, REHOME_DISTANCE},
            {"rehome-min-matches", required_argument, 0, REHOME_MIN_MATCHES},
            {"rehome-tolerance", required_argument, 0, REHOME_TOLERANCE},
            {"rehome-gap-tolerance", required_argument, 0, REHOME_GAP_TOLERANCE},
            {"rehome-bin", required_argument, 0, REHOME_BIN},
            {"rehome-bin-rate", required_argument, 0, REHOME_BIN_RATE},
            {"rehome-min-keep", required_argument, 0, REHOME_MIN_KEEP},
            {"rehome-max-ratio", required_argument, 0, REHOME_MAX_RATIO},
            {"rehome-min-gain", required_argument, 0, REHOME_MIN_GAIN},
            {"rehome-min-piece", required_argument, 0, REHOME_MIN_PIECE},
            {"rehome-preset", required_argument, 0, REHOME_PRESET},
            {"rehome-minimap2-args", required_argument, 0, REHOME_MINIMAP2_ARGS},
            {"rehome-log", required_argument, 0, REHOME_LOG},
            {"tmp-dir", required_argument, 0, 'T'},
            // paf-one-to-one's, which getopt would otherwise read as short for --bin-rate and --one-to-one-log
            {"bin", required_argument, 0, OLD_BIN},
            {"log", required_argument, 0, OLD_LOG},
            {0, 0, 0, 0}
        };
        int option_index = -1;
        c = getopt_long(argc, argv, "h123r:t:q:b:i:g:p:a:w:m:d:x:n:s:k:G:S:M:j:T:", long_options, &option_index);
        if (c == -1) {
            break;
        }
        string name = option_index >= 0 ? string("--") + long_options[option_index].name : string("-") + (char)c;
        if (strchr("gpaw", c) != nullptr || c == ONE_TO_ONE_BIN || c == ONE_TO_ONE_LOG) {
            one_to_one_opt = one_to_one_opt.empty() ? name : one_to_one_opt;
        } else if (strchr("mdxnsk", c) != nullptr || c == DIVERGENT_BIN || c == DIVERGENT_LOG) {
            divergent_opt = divergent_opt.empty() ? name : divergent_opt;
        } else if (strchr("GSMj", c) != nullptr || (c >= REHOME_DISTANCE && c <= REHOME_LOG)) {
            rehome_opt = rehome_opt.empty() ? name : rehome_opt;
        }
        try {
            switch (c) {
            case '1': do_one_to_one = true; break;
            case '2': do_divergent = true; break;
            case 'r': P.refs.push_back(optarg); break;
            case 't': P.target_prefix = optarg; break;
            case 'q': P.min_mapq = stol(optarg); break;
            case 'b': P.min_block = stol(optarg); break;
            case 'i': P.min_ident = stod(optarg); break;
            case 'g': P.margin = stod(optarg); break;
            case 'p': P.pad = stol(optarg); break;
            case 'a': P.min_aligned = stol(optarg); break;
            case 'w': P.window = stol(optarg); break;
            case ONE_TO_ONE_BIN: P.o2o_bin = stol(optarg); break;
            case ONE_TO_ONE_LOG: P.o2o_log_path = optarg; break;
            case 'm': D.min_rate = stod(optarg); break;
            case 'd': D.max_distance = stol(optarg); break;
            case 'x': D.bin_rate = stod(optarg); break;
            case 'n': D.min_bins = stol(optarg); break;
            case 's': D.min_strand_matches = stol(optarg); break;
            case 'k': D.min_piece = stol(optarg); break;
            case DIVERGENT_BIN: D.bin = stol(optarg); break;
            case DIVERGENT_LOG: D.log_path = optarg; break;
            case '3': do_rehome = true; break;
            case 'G': R.graph_path = optarg; break;
            case 'S': R.seqfile_path = optarg; break;
            case 'M': R.minimap2 = optarg; break;
            case 'j': R.threads = stol(optarg); break;
            case REHOME_DISTANCE: R.max_distance = not_negative(stol(optarg)); break;
            case REHOME_MIN_MATCHES: R.min_matches = not_negative(stol(optarg)); break;
            case REHOME_TOLERANCE: R.tolerance = stol(optarg); break;
            case REHOME_GAP_TOLERANCE: R.gap_tolerance = stod(optarg); break;
            case REHOME_BIN: R.bin = not_negative(stol(optarg)); break;
            case REHOME_BIN_RATE: R.bin_rate = not_negative(stod(optarg)); break;
            case REHOME_MIN_KEEP: R.min_keep = stol(optarg); break;
            case REHOME_MAX_RATIO: R.max_ratio = stod(optarg); break;
            case REHOME_MIN_GAIN: R.min_gain = stod(optarg); break;
            case REHOME_MIN_PIECE: R.min_piece = not_negative(stol(optarg)); break;
            case REHOME_PRESET: R.preset = optarg; break;
            case REHOME_MINIMAP2_ARGS: R.minimap2_args = optarg; break;
            case REHOME_LOG: R.log_path = optarg; break;
            case 'T': tmp_dir = optarg; break;
            case OLD_BIN: die("each step has its own bin: --one-to-one-bin or --divergent-bin");
            case OLD_LOG: die("each step has its own log: --one-to-one-log or --divergent-log");
            case 'h':
            case '?':
                help(argv);
                exit(1);
            default:
                abort();
            }
        } catch (const exception&) {
            die("cannot read the value of " + name + ": " + optarg);
        }
    }
    if (optind != argc - 1) {
        help(argv);
        return 1;
    }
    if (!do_one_to_one && !do_divergent && !do_rehome) {
        die("ask for a step: --one-to-one, --divergent or both");
    }
    if (!do_one_to_one && !one_to_one_opt.empty()) {
        die(one_to_one_opt + " is an option of --one-to-one, which was not asked for");
    }
    if (!do_divergent && !divergent_opt.empty()) {
        die(divergent_opt + " is an option of --divergent, which was not asked for");
    }
    if (!do_rehome && !rehome_opt.empty()) {
        die(rehome_opt + " is an option of --rehome, which was not asked for");
    }
    if (do_rehome && !do_divergent) {
        die("--rehome gives the stretches that --divergent cuts their alignments back, and needs it");
    }
    if (P.margin < 0 || P.pad < 0 || P.min_aligned < 1 || P.window < 1 || P.o2o_bin < 1) {
        die("--margin and --pad cannot be negative, and --min-aligned, --window and --one-to-one-bin must be at least 1");
    }
    if (D.min_rate < 0 || D.bin_rate < 0 || D.max_distance < 0 || D.bin < 1 || D.min_bins < 1 || D.min_piece < 1) {
        die("--min-rate, --bin-rate and --max-distance cannot be negative, and --divergent-bin, --min-bins and --min-piece "
            "must be at least 1");
    }
    if (do_rehome) {
        if (R.graph_path.empty() || R.seqfile_path.empty() || R.minimap2.empty()) {
            die("--rehome needs --graph, --seqfile and --minimap2 (there is no PATH default)");
        }
        R.max_distance = R.max_distance < 0 ? D.max_distance : R.max_distance;
        R.min_matches = R.min_matches < 0 ? D.min_strand_matches : R.min_matches;
        R.bin = R.bin < 0 ? D.bin : R.bin;
        R.bin_rate = R.bin_rate < 0 ? D.bin_rate : R.bin_rate;
        R.min_piece = R.min_piece < 0 ? D.min_piece : R.min_piece;
        if (R.tolerance < 0 || R.gap_tolerance < 0 || R.min_keep < 0 || R.max_ratio < 0 || R.min_gain < 0) {
            die("--rehome-tolerance, --rehome-gap-tolerance, --rehome-min-keep, --rehome-max-ratio and --rehome-min-gain cannot be negative");
        }
        if (R.threads < 1 || R.bin < 1 || R.min_piece < 1) {
            die("--threads, --rehome-bin and --rehome-min-piece must be at least 1");
        }
        R.target_prefix = P.target_prefix;
    }
    string paf_path = argv[optind];
    if (paf_path == "-") {
        die("the input is read more than once and so cannot be standard input");
    }
    if (tmp_dir.empty()) {
        size_t slash = paf_path.rfind('/');
        tmp_dir = slash == string::npos ? "." : (slash == 0 ? "/" : paf_path.substr(0, slash));
    }
    bool watching = false;
    auto watch_tmp = [&]() {
        if (!watching) {
            atexit(remove_tmp);
            signal(SIGINT, on_signal);
            signal(SIGTERM, on_signal);
            watching = true;
        }
    };

    // the re-homing step reads its graph and tries its minimap2 before anything is written
    unique_ptr<Rehome> rehome;
    if (do_rehome) {
        string dir_template = tmp_dir + "/paf-unalign.XXXXXX";
        if (dir_template.length() >= sizeof(rehome_dir)) {
            die("the path of --tmp-dir is too long");
        }
        strcpy(rehome_dir, dir_template.c_str());
        if (mkdtemp(rehome_dir) == nullptr) {
            rehome_dir[0] = '\0';
            die("unable to create a directory in " + tmp_dir + " for the files that --rehome gives minimap2 (see --tmp-dir)");
        }
        for (int f = 0; f < REHOME_TMP_FILE_COUNT; ++f) {
            snprintf(rehome_files[f], sizeof(rehome_files[f]), "%s/%s", rehome_dir, REHOME_TMP_FILES[f]);
        }
        watch_tmp();
        R.tmp_dir = rehome_dir;
        try {
            rehome.reset(new Rehome(R));
        } catch (const exception& e) {
            die(e.what());
        }
    }
    // --divergent, and --rehome after it: the lines go through the re-homing step on their way out
    auto divergent = [&](const string& path) {
        if (rehome == nullptr) {
            return unalign_divergent(D, P, path, cout, nullptr);
        }
        int64_t m = 0;
        try {
            m = unalign_divergent(D, P, path, rehome->through(cout), rehome.get());
            DIE_NOTE = "";
            rehome->finish(cout);
        } catch (const exception& e) {
            die(e.what());
        }
        return m;
    };

    int64_t m_columns = 0;
    if (do_one_to_one && do_divergent) {
        // --one-to-one into a file beside the input, and --divergent on that
        string tmp_template = tmp_dir + "/paf-unalign.XXXXXX";
        if (tmp_template.length() >= sizeof(tmp_path)) {
            die("the path of --tmp-dir is too long");
        }
        strcpy(tmp_path, tmp_template.c_str());
        int tmp_fd = mkstemp(tmp_path);
        if (tmp_fd < 0) {
            tmp_path[0] = '\0';
            die("unable to create a file in " + tmp_dir + " for the PAF between the two steps (see --tmp-dir)");
        }
        close(tmp_fd);
        watch_tmp();
        {
            ofstream between(tmp_path);
            if (!between) {
                die(string("unable to write ") + tmp_path);
            }
            m_columns = one_to_one(P, paf_path, between);
            between.close();
            if (between.fail()) {
                die(string("failed to write ") + tmp_path + ", the PAF between the two steps (see --tmp-dir)");
            }
        }
        DIE_NOTE = " (of the PAF as --one-to-one left it)";
        divergent(tmp_path);
        DIE_NOTE = "";
        remove_tmp();
    } else if (do_one_to_one) {
        m_columns = one_to_one(P, paf_path, cout);
    } else {
        m_columns = divergent(paf_path);
    }
    if (m_columns > 0) {
        cerr << "[" << PROG << "] warning: " << m_columns << " aligned columns of the lines taking part are M operations, which do not "
             << "say whether they match: they count as matches, so lines without =/X operations cannot be judged" << endl;
    }
    return 0;
}
