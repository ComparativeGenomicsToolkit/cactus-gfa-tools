#pragma once
/**
 * rgfa-bin: assign query contigs to reference contigs by the reference's single-copy k-mers, without
 * aligning them.  It makes the same decision rgfa-split makes from a PAF (enough of the contig on one
 * reference contig, and that many times more than on the next one), with the fraction of the contig's
 * k-mers standing in for the fraction of it aligned.  Contigs it can't place that way are left for
 * alignment.
 *
 * k-mers are canonical and sampled by hash (FracMinHash: a k-mer is kept when its hash is below
 * 2^64 / sample), so the same k-mers are kept in the reference and in every query.  A sampled k-mer
 * counts for a reference contig when it occurs exactly once in the whole reference, on that contig.
 */

#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <vector>

namespace rgfa_bin {

// the name rgfa-split gives a reference contig: without any id=EVENT| prefix
std::string strip_prefix(const std::string& name);

// stream a (gzipped or plain) fasta: on_header(name) at each record (name is the header up to the
// first whitespace), on_sequence(bytes, n) for each run of sequence bytes (never a newline),
// on_end() after each record
void read_fasta(const std::string& path,
                const std::function<void(const std::string&)>& on_header,
                const std::function<void(const char*, size_t)>& on_sequence,
                const std::function<void()>& on_end);

class KmerIndex {
public:
    // build from a reference fasta: each sequence is a bin, named by strip_prefix
    KmerIndex(const std::string& fasta_path, int k, uint64_t sample, int threads);

    int k() const { return _k; }
    uint64_t sample() const { return _sample; }
    const std::vector<std::string>& bins() const { return _bins; }
    size_t size() const { return _keys.size(); }

    // what a sampled hash is in the reference
    static const int32_t MISSING = -1;  // not in the reference
    static const int32_t SHARED = -2;   // on more than one reference contig
    static const int32_t REPEAT = -3;   // more than once, all on one reference contig
    // otherwise: the bin of its one occurrence
    int32_t lookup(uint64_t hash) const;

private:
    int _k;
    uint64_t _sample;
    std::vector<std::string> _bins;
    std::vector<uint64_t> _keys;   // sorted distinct sampled hashes
    std::vector<int32_t> _values;  // lookup() value of each
    static const int BUCKET_BITS = 24;
    std::vector<uint64_t> _bucket; // first key index for each value of the top BUCKET_BITS bits
};

// sampled k-mer counts of one query contig
struct ContigHits {
    std::string name;
    int64_t length = 0;
    int64_t sampled = 0;
    int64_t missing = 0;
    int64_t shared = 0;
    int64_t repeat = 0;
    std::vector<int64_t> single; // per bin
    std::string sequence;        // the contig's sequence, if scan_query was asked to keep it
};

// count the sampled k-mers of every contig of a query fasta, calling visit on each in file order.
// keep_sequence fills in ContigHits::sequence (visit may move it out)
void scan_query(const KmerIndex& index, const std::string& fasta_path,
                const std::function<void(ContigHits&)>& visit, bool keep_sequence = false);

// the decision, with rgfa-split's meaning for its options.  coverage_thresholds is rgfa-split's
// map: a contig of length L needs the coverage of the first key > L
struct Decision {
    int64_t bin = -1;            // the assigned bin, or -1 to leave the contig for alignment
    int64_t best = -1;           // the bin with the most single-copy hits (-1 if none)
    int64_t second = -1;         // the runner-up (-1 if none)
    double coverage = 0;         // best's hits / sampled
    double min_coverage = 0;     // what the contig's length needed
    double uniqueness = 0;       // best's hits / second's hits (0 if no second)
    bool own_name = false;       // a reference contig placed by its name (-r)
};
Decision decide(const ContigHits& hits, const KmerIndex& index,
                const std::map<int64_t, double>& coverage_thresholds, double min_uniqueness,
                int64_t min_hits, const std::string& reference_prefix);

}
