#include "rgfa-bin.hpp"

#include <omp.h>
#include <algorithm>
// libstdc++'s parallel mode, for the sort of every k-mer.  Other standard libraries (libc++ on
// Mac) have none, and sort serially
#ifdef __GLIBCXX__
#include <parallel/algorithm>
#endif
#include <cerrno>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <iostream>
#include <limits>
#include <mutex>
#include <spawn.h>
#include <stdexcept>
#include <sys/wait.h>
#include <unistd.h>

extern char** environ;

using namespace std;

namespace rgfa_bin {

string strip_prefix(const string& name) {
    if (name.compare(0, 3, "id=") == 0) {
        size_t p = name.find('|', 3);
        if (p != string::npos) {
            return name.substr(p + 1);
        }
    }
    return name;
}

// 2-bit codes, 4 for anything that isn't ACGT (either case)
static const uint8_t* code_table() {
    static uint8_t table[256];
    static bool init = false;
    if (!init) {
        memset(table, 4, 256);
        table[(uint8_t)'A'] = table[(uint8_t)'a'] = 0;
        table[(uint8_t)'C'] = table[(uint8_t)'c'] = 1;
        table[(uint8_t)'G'] = table[(uint8_t)'g'] = 2;
        table[(uint8_t)'T'] = table[(uint8_t)'t'] = 3;
        init = true;
    }
    return table;
}

static inline uint64_t mix64(uint64_t x) {
    // splitmix64's finalizer: a bijection, so distinct k-mers never share a hash
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

// rolling canonical k-mer over a stream of bases; a non-ACGT base restarts it
class Scanner {
public:
    Scanner(int k, uint64_t sample) : _k(k), _shift(2 * (k - 1)),
                                      _mask(k == 32 ? ~0ULL : ((1ULL << (2 * k)) - 1)),
                                      _threshold(sample <= 1 ? ~0ULL : ~0ULL / sample),
                                      _all(sample <= 1), _code(code_table()) {}
    void reset() { _fw = _rc = 0; _valid = 0; }
    // run over a span of bases, calling f(hash) for each sampled k-mer
    template<typename F>
    void scan(const char* s, size_t n, F&& f) {
        for (size_t i = 0; i < n; ++i) {
            uint8_t c = _code[(uint8_t)s[i]];
            if (c > 3) {
                reset();
                continue;
            }
            _fw = ((_fw << 2) | c) & _mask;
            _rc = (_rc >> 2) | ((uint64_t)(3 - c) << _shift);
            if (++_valid >= _k) {
                uint64_t h = mix64(_fw < _rc ? _fw : _rc);
                if (_all || h < _threshold) {
                    f(h);
                }
            }
        }
    }
private:
    int _k;
    int _shift;
    uint64_t _mask;
    uint64_t _threshold;
    bool _all;
    const uint8_t* _code;
    uint64_t _fw = 0;
    uint64_t _rc = 0;
    int _valid = 0;
};

// a file's bytes, through a `gzip -dc` child when it is gzipped (as rgfa-zip reads gzip: no zlib
// dependency).  The child is spawned without a shell, and every pipe end is close-on-exec so a
// reader on another thread can't inherit this one's pipe and hold it open.
class InputBytes {
public:
    explicit InputBytes(const string& path) : _path(path) {
        if (path == "-") {
            _fd = 0;
            return;
        }
        int fd = open(path.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd < 0) {
            throw runtime_error("unable to open " + path + ": " + strerror(errno));
        }
        unsigned char magic[2] = {0, 0};
        if (pread(fd, magic, 2, 0) == 2 && magic[0] == 0x1f && magic[1] == 0x8b) {
            close(fd);
            int p[2];
#ifdef __linux__
            if (pipe2(p, O_CLOEXEC) != 0) {
                throw runtime_error(string("pipe: ") + strerror(errno));
            }
#else
            // without pipe2() (Mac) the ends can only be marked close-on-exec once the pipe exists.
            // The pipe and the spawn below are made under one lock, so no other reader's spawn
            // can come between and inherit the ends unmarked
            static mutex spawn_mutex;
            lock_guard<mutex> spawn_lock(spawn_mutex);
            if (pipe(p) != 0) {
                throw runtime_error(string("pipe: ") + strerror(errno));
            }
            if (fcntl(p[0], F_SETFD, FD_CLOEXEC) != 0 || fcntl(p[1], F_SETFD, FD_CLOEXEC) != 0) {
                int err = errno;
                close(p[0]);
                close(p[1]);
                throw runtime_error(string("pipe: ") + strerror(err));
            }
#endif
            posix_spawn_file_actions_t actions;
            posix_spawn_file_actions_init(&actions);
            posix_spawn_file_actions_addopen(&actions, 0, "/dev/null", O_RDONLY, 0);
            posix_spawn_file_actions_adddup2(&actions, p[1], 1);
            const char* args[] = {"gzip", "-dc", "--", path.c_str(), nullptr};
            int rc = posix_spawnp(&_pid, "gzip", &actions, nullptr, const_cast<char* const*>(args), environ);
            posix_spawn_file_actions_destroy(&actions);
            close(p[1]);
            if (rc != 0) {
                close(p[0]);
                _pid = -1;
                throw runtime_error("unable to run gzip to read " + path + ": " + strerror(rc));
            }
            _fd = p[0];
        } else {
            _fd = fd;
        }
    }
    ~InputBytes() {
        if (_fd > 0) {
            close(_fd);
        }
        if (_pid > 0) {
            kill(_pid, SIGTERM);
            int status;
            while (waitpid(_pid, &status, 0) < 0 && errno == EINTR) {}
        }
    }
    InputBytes(const InputBytes&) = delete;
    InputBytes& operator=(const InputBytes&) = delete;

    // up to n bytes, 0 at the end of the input
    size_t read_some(char* buf, size_t n) {
        while (true) {
            ssize_t r = ::read(_fd, buf, n);
            if (r >= 0) {
                return (size_t)r;
            }
            if (errno != EINTR) {
                throw runtime_error("error reading " + _path + ": " + strerror(errno));
            }
        }
    }
    // after the end of the input: a gzip that failed (a corrupt or truncated file) is an error
    void finish() {
        if (_fd > 0) {
            close(_fd);
        }
        _fd = -1;
        if (_pid > 0) {
            int status;
            while (waitpid(_pid, &status, 0) < 0) {
                if (errno != EINTR) {
                    _pid = -1;
                    throw runtime_error(string("waitpid: ") + strerror(errno));
                }
            }
            _pid = -1;
            if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
                throw runtime_error("gzip failed to decompress " + _path);
            }
        }
    }
private:
    string _path;
    int _fd = -1;
    pid_t _pid = -1;
};

void read_fasta(const string& path,
                const function<void(const string&)>& on_header,
                const function<void(const char*, size_t)>& on_sequence,
                const function<void()>& on_end) {
    InputBytes in(path);
    const size_t buffer_size = 1 << 22;
    vector<char> buffer(buffer_size);
    bool in_header = false;
    bool at_line_start = true;
    bool in_record = false;
    string header;
    auto header_done = [&]() {
        size_t ws = header.find_first_of(" \t\r");
        if (ws != string::npos) {
            header.resize(ws);
        }
        on_header(header);
        in_record = true;
    };
    size_t n;
    while ((n = in.read_some(buffer.data(), buffer_size)) > 0) {
        const char* b = buffer.data();
        size_t i = 0;
        while (i < n) {
            if (in_header) {
                const char* nl = (const char*)memchr(b + i, '\n', n - i);
                size_t end = nl ? (size_t)(nl - b) : n;
                header.append(b + i, end - i);
                i = end;
                if (nl) {
                    ++i;
                    in_header = false;
                    at_line_start = true;
                    header_done();
                }
                continue;
            }
            char c = b[i];
            if (c == '\n' || c == '\r') {
                at_line_start = true;
                ++i;
                continue;
            }
            if (at_line_start && c == '>') {
                if (in_record) {
                    on_end();
                    in_record = false;
                }
                in_header = true;
                header.clear();
                ++i;
                continue;
            }
            // a run of sequence up to the end of the line (or of the buffer)
            size_t j = i;
            while (j < n && b[j] != '\n' && b[j] != '\r') {
                ++j;
            }
            if (!in_record) {
                throw runtime_error("sequence before the first header in " + path);
            }
            on_sequence(b + i, j - i);
            at_line_start = false;
            i = j;
        }
    }
    in.finish();
    if (in_header) {
        // a last header with no newline after it: still a record, with no sequence
        header_done();
    }
    if (in_record) {
        on_end();
    }
}

// (C++14 needs these out of the class: the constants are bound by reference)
const int32_t KmerIndex::MISSING;
const int32_t KmerIndex::SHARED;
const int32_t KmerIndex::REPEAT;
const int KmerIndex::BUCKET_BITS;

KmerIndex::KmerIndex(const string& fasta_path, int k, uint64_t sample, int threads) : _k(k), _sample(sample) {
    if (k < 1 || k > 32) {
        throw runtime_error("k must be between 1 and 32");
    }
    // load the reference (one genome) and then hash its contigs in parallel
    vector<string> seqs;
    read_fasta(fasta_path,
               [&](const string& name) { _bins.push_back(strip_prefix(name)); seqs.emplace_back(); },
               [&](const char* s, size_t n) { seqs.back().append(s, n); },
               [&]() {});
    if (_bins.empty()) {
        throw runtime_error("no sequences in reference fasta " + fasta_path);
    }
    if (_bins.size() > (size_t)numeric_limits<int32_t>::max()) {
        throw runtime_error("too many reference contigs");
    }
    vector<vector<pair<uint64_t, int32_t>>> per_contig(seqs.size());
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (size_t i = 0; i < seqs.size(); ++i) {
        Scanner scanner(k, sample);
        int32_t bin = (int32_t)i;
        auto& out = per_contig[i];
        scanner.scan(seqs[i].data(), seqs[i].size(), [&](uint64_t h) { out.emplace_back(h, bin); });
        string().swap(seqs[i]);
    }
    size_t total = 0;
    for (auto& v : per_contig) {
        total += v.size();
    }
    vector<pair<uint64_t, int32_t>> all;
    all.reserve(total);
    for (auto& v : per_contig) {
        all.insert(all.end(), v.begin(), v.end());
        vector<pair<uint64_t, int32_t>>().swap(v);
    }
    // the parallel sort gives the same order as std::sort: the pairs are totally ordered
#ifdef __GLIBCXX__
    __gnu_parallel::sort(all.begin(), all.end());
#else
    std::sort(all.begin(), all.end());
#endif
    for (size_t i = 0; i < all.size();) {
        size_t j = i + 1;
        bool shared = false;
        while (j < all.size() && all[j].first == all[i].first) {
            shared = shared || all[j].second != all[i].second;
            ++j;
        }
        _keys.push_back(all[i].first);
        _values.push_back(shared ? SHARED : (j - i > 1 ? REPEAT : all[i].second));
        i = j;
    }
    _bucket.assign(((size_t)1 << BUCKET_BITS) + 1, 0);
    size_t j = 0;
    for (size_t b = 0; b < _bucket.size(); ++b) {
        while (j < _keys.size() && (_keys[j] >> (64 - BUCKET_BITS)) < b) {
            ++j;
        }
        _bucket[b] = j;
    }
}

int32_t KmerIndex::lookup(uint64_t hash) const {
    size_t b = hash >> (64 - BUCKET_BITS);
    auto lo = _keys.begin() + _bucket[b];
    auto hi = _keys.begin() + _bucket[b + 1];
    auto it = lower_bound(lo, hi, hash);
    return (it != hi && *it == hash) ? _values[it - _keys.begin()] : MISSING;
}

void scan_query(const KmerIndex& index, const string& fasta_path, const function<void(ContigHits&)>& visit,
                bool keep_sequence) {
    ContigHits hits;
    Scanner scanner(index.k(), index.sample());
    auto count = [&](uint64_t h) {
        ++hits.sampled;
        int32_t v = index.lookup(h);
        if (v >= 0) {
            ++hits.single[v];
        } else if (v == KmerIndex::MISSING) {
            ++hits.missing;
        } else if (v == KmerIndex::SHARED) {
            ++hits.shared;
        } else {
            ++hits.repeat;
        }
    };
    read_fasta(fasta_path,
               [&](const string& name) {
                   hits.name = name;
                   hits.length = hits.sampled = hits.missing = hits.shared = hits.repeat = 0;
                   hits.single.assign(index.bins().size(), 0);
                   hits.sequence.clear();
                   scanner.reset();
               },
               [&](const char* s, size_t n) {
                   hits.length += n;
                   scanner.scan(s, n, count);
                   if (keep_sequence) {
                       hits.sequence.append(s, n);
                   }
               },
               [&]() { visit(hits); });
}

Decision decide(const ContigHits& hits, const KmerIndex& index, const map<int64_t, double>& coverage_thresholds,
                double min_uniqueness, int64_t min_hits, const string& reference_prefix) {
    Decision d;
    // top two bins by single-copy hits, ties to the lower bin so the outcome doesn't depend on order
    for (size_t i = 0; i < hits.single.size(); ++i) {
        if (hits.single[i] == 0) {
            continue;
        }
        if (d.best < 0 || hits.single[i] > hits.single[d.best]) {
            d.second = d.best;
            d.best = i;
        } else if (d.second < 0 || hits.single[i] > hits.single[d.second]) {
            d.second = i;
        }
    }
    auto it = coverage_thresholds.upper_bound(hits.length);
    d.min_coverage = it != coverage_thresholds.end() ? it->second : 0;
    int64_t best_hits = d.best >= 0 ? hits.single[d.best] : 0;
    int64_t second_hits = d.second >= 0 ? hits.single[d.second] : 0;
    d.coverage = hits.sampled > 0 ? (double)best_hits / hits.sampled : 0;
    d.uniqueness = second_hits > 0 ? (double)best_hits / second_hits : 0;

    // a reference contig goes to the bin of its own name if there is one, and otherwise to its best
    // bin without the ambiguity filters, as rgfa-split places one
    if (!reference_prefix.empty() && hits.name.compare(0, reference_prefix.length(), reference_prefix) == 0) {
        const vector<string>& bins = index.bins();
        string own = strip_prefix(hits.name);
        auto b = find(bins.begin(), bins.end(), own);
        if (b != bins.end()) {
            d.bin = b - bins.begin();
            d.own_name = true;
        } else {
            d.bin = d.best;
        }
        return d;
    }
    if (best_hits > 0 && best_hits >= min_hits && d.coverage >= d.min_coverage &&
        !(second_hits > 0 && best_hits < (double)second_hits * min_uniqueness)) {
        d.bin = d.best;
    }
    return d;
}

}
