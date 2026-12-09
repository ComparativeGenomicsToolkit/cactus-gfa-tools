#include <getopt.h>
#include <omp.h>
#include <algorithm>
#include <map>
#include <memory>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include "rgfa-bin.hpp"

using namespace std;
using namespace rgfa_bin;

static void help(char** argv) {
    cerr << "usage: " << argv[0] << " [options] -f REF.fa QUERY.fa [QUERY.fa ...]" << endl
         << "Assign query contigs to reference contigs by the reference's single-copy k-mers, without aligning them." << endl
         << "A contig is assigned when the fraction of its sampled k-mers that occur once in the reference, on" << endl
         << "one contig, passes the coverage (-n/-T) and uniqueness (-Q) tests rgfa-split applies to aligned" << endl
         << "bases.  The rest are listed (-u) to be aligned and split with rgfa-split.  Fastas may be gzipped." << endl
         << "input options:" << endl
         << "    -f, --ref-fasta FILE                    Reference contigs: each sequence is a bin, named without any id=EVENT| prefix" << endl
         << "output options:" << endl
         << "    -b, --output-prefix PREFIX              Write the names of the contigs assigned to each bin to <PREFIX><bin>.fa_contigs" << endl
         << "    -u, --unassigned FILE                   Write the names of the contigs left for alignment to FILE" << endl
         << "    -U, --unassigned-fasta FILE             Write the contigs left for alignment, with their sequences, to FILE" << endl
         << "    -L, --log FILE                          Log each decision to FILE, in rgfa-split's format" << endl
         << "    -o, --stats FILE                        Write each contig's k-mer counts to FILE (tsv)" << endl
         << "assignment options (as rgfa-split's):" << endl
         << "    -n, --min-query-coverage FLOAT          At least this fraction of a contig's sampled k-mers must be single-copy k-mers of the bin (can repeat)" << endl
         << "    -T, --small-coverage-threshold N        Used to toggle between the coverage thresholds (-n). Should have one-fewer value than -n" << endl
         << "    -Q, --min-query-uniqueness FLOAT        The bin must have this many times more single-copy k-mers of the contig than the next best" << endl
         << "    -r, --reference-prefix PREFIX           Assign query contigs with this prefix to the bin of their own name (without its" << endl
         << "                                            id=EVENT| prefix) if there is one, else to their best bin, with no tests" << endl
         << "    -m, --min-hits N                        Leave a contig with fewer than N single-copy k-mers on its best bin for alignment [20]" << endl
         << "k-mer options:" << endl
         << "    -k, --kmer N                            k-mer size, at most 32 [31]" << endl
         << "    -s, --sample N                          Keep 1 in N k-mers, chosen by hash [16]" << endl
         << "    -t, --threads N                         Threads: query fastas are read in parallel, one per thread [1]" << endl;
}

struct Record {
    string name;
    int64_t length;
    int64_t sampled;
    int64_t missing;
    int64_t shared;
    int64_t repeat;
    Decision d;
    vector<pair<int64_t, int64_t>> top; // (hits, bin) for the log, best first
};

static void write_fasta(ostream& out, const string& name, const string& sequence) {
    out << ">" << name << "\n";
    for (size_t p = 0; p < sequence.size(); p += 80) {
        out.write(sequence.data() + p, min((size_t)80, sequence.size() - p));
        out << "\n";
    }
}

// the files of -U's parts, removed however the program ends
struct PartFiles {
    vector<string> paths;
    ~PartFiles() {
        for (const string& path : paths) {
            if (!path.empty()) {
                remove(path.c_str());
            }
        }
    }
};

int main(int argc, char** argv) {
    string ref_path;
    string output_prefix;
    string unassigned_path;
    string unassigned_fasta_path;
    string log_path;
    string stats_path;
    vector<double> min_query_coverages;
    vector<int64_t> small_coverage_thresholds;
    double min_query_uniqueness = 0;
    string reference_prefix;
    int64_t min_hits = 20;
    int k = 31;
    int64_t sample = 16;
    int threads = 1;

    static struct option long_options[] = {
        {"ref-fasta", required_argument, 0, 'f'},
        {"output-prefix", required_argument, 0, 'b'},
        {"unassigned", required_argument, 0, 'u'},
        {"unassigned-fasta", required_argument, 0, 'U'},
        {"log", required_argument, 0, 'L'},
        {"stats", required_argument, 0, 'o'},
        {"min-query-coverage", required_argument, 0, 'n'},
        {"small-coverage-threshold", required_argument, 0, 'T'},
        {"min-query-uniqueness", required_argument, 0, 'Q'},
        {"reference-prefix", required_argument, 0, 'r'},
        {"min-hits", required_argument, 0, 'm'},
        {"kmer", required_argument, 0, 'k'},
        {"sample", required_argument, 0, 's'},
        {"threads", required_argument, 0, 't'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };
    int c;
    try {
        while ((c = getopt_long(argc, argv, "f:b:u:U:L:o:n:T:Q:r:m:k:s:t:h", long_options, nullptr)) != -1) {
            switch (c) {
            case 'f': ref_path = optarg; break;
            case 'b': output_prefix = optarg; break;
            case 'u': unassigned_path = optarg; break;
            case 'U': unassigned_fasta_path = optarg; break;
            case 'L': log_path = optarg; break;
            case 'o': stats_path = optarg; break;
            case 'n': min_query_coverages.push_back(stod(optarg)); break;
            case 'T': small_coverage_thresholds.push_back(stol(optarg)); break;
            case 'Q': min_query_uniqueness = stod(optarg); break;
            case 'r': reference_prefix = optarg; break;
            case 'm': min_hits = stol(optarg); break;
            case 'k': k = stoi(optarg); break;
            case 's': sample = stol(optarg); break;
            case 't': threads = stoi(optarg); break;
            case 'h':
            case '?':
            default:
                help(argv);
                return 1;
            }
        }
    } catch (const exception& e) {
        cerr << "[rgfa-bin] error: bad option value: " << e.what() << endl;
        return 1;
    }
    vector<string> query_paths(argv + optind, argv + argc);
    if (ref_path.empty() || query_paths.empty()) {
        help(argv);
        return 1;
    }
    if (k < 1 || k > 32) {
        cerr << "[rgfa-bin] error: -k must be between 1 and 32" << endl;
        return 1;
    }
    if (sample < 1 || threads < 1 || min_hits < 0) {
        cerr << "[rgfa-bin] error: -s and -t must be positive and -m not negative" << endl;
        return 1;
    }
    if (!min_query_coverages.empty() && small_coverage_thresholds.size() != min_query_coverages.size() - 1) {
        cerr << "[rgfa-bin] error: If there are K min coverages specified with -n, there must be K-1 thresholds"
             << " specified with -T" << endl;
        return 1;
    }
    if (min_query_coverages.empty() && !small_coverage_thresholds.empty()) {
        cerr << "[rgfa-bin] error: -T needs -n" << endl;
        return 1;
    }
    for (size_t i = 1; i < small_coverage_thresholds.size(); ++i) {
        if (small_coverage_thresholds[i] <= small_coverage_thresholds[i-1]) {
            cerr << "[rgfa-bin] error: Thresholds given with -T must be strictly increasing" << endl;
            return 1;
        }
    }
    // the same map rgfa-split makes: a contig of length L needs the coverage of the first key > L
    map<int64_t, double> coverage_thresholds;
    if (min_query_coverages.empty()) {
        coverage_thresholds[numeric_limits<int64_t>::max()] = 0.;
    } else {
        for (size_t i = 0; i < min_query_coverages.size() - 1; ++i) {
            coverage_thresholds[small_coverage_thresholds[i]] = min_query_coverages[i];
        }
        coverage_thresholds[numeric_limits<int64_t>::max()] = min_query_coverages.back();
    }

    double start = omp_get_wtime();
    unique_ptr<KmerIndex> index;
    try {
        index.reset(new KmerIndex(ref_path, k, sample, threads));
    } catch (const exception& e) {
        cerr << "[rgfa-bin] error: " << e.what() << endl;
        return 1;
    }
    const vector<string>& bins = index->bins();
    cerr << "[rgfa-bin] indexed " << bins.size() << " reference contigs (" << index->size() << " sampled k-mers) in "
         << (omp_get_wtime() - start) << " s" << endl;

    // read the queries in parallel, one file per thread; everything is written afterwards, in
    // input order, so the output doesn't depend on the threads
    vector<vector<Record>> records(query_paths.size());
    vector<string> errors(query_paths.size());
    // -U: each file's contigs left for alignment are written to a part of their own as they are
    // read, so that none has to be held (they can be most of the input, if the reference is a poor
    // match), and the parts are put together in input order at the end
    PartFiles left_parts;
    if (!unassigned_fasta_path.empty()) {
        for (size_t i = 0; i < query_paths.size(); ++i) {
            left_parts.paths.push_back(unassigned_fasta_path + ".part" + to_string(i));
        }
    }
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (size_t i = 0; i < query_paths.size(); ++i) {
        try {
            ofstream left_stream;
            if (!left_parts.paths.empty()) {
                left_stream.open(left_parts.paths[i], ios::binary);
                if (!left_stream) {
                    throw runtime_error("unable to open " + left_parts.paths[i] + " for writing");
                }
            }
            scan_query(*index, query_paths[i], [&](ContigHits& hits) {
                    Record r;
                    r.name = hits.name;
                    r.length = hits.length;
                    r.sampled = hits.sampled;
                    r.missing = hits.missing;
                    r.shared = hits.shared;
                    r.repeat = hits.repeat;
                    r.d = decide(hits, *index, coverage_thresholds, min_query_uniqueness, min_hits, reference_prefix);
                    for (size_t b = 0; b < hits.single.size(); ++b) {
                        if (hits.single[b] > 0) {
                            r.top.emplace_back(hits.single[b], b);
                        }
                    }
                    sort(r.top.begin(), r.top.end(), [](const pair<int64_t, int64_t>& a, const pair<int64_t, int64_t>& b) {
                            return a.first != b.first ? a.first > b.first : a.second < b.second;
                        });
                    if (r.top.size() > 5) {
                        r.top.resize(5);
                    }
                    if (r.d.bin < 0 && left_stream.is_open()) {
                        write_fasta(left_stream, hits.name, hits.sequence);
                    }
                    records[i].push_back(std::move(r));
                }, left_stream.is_open());
            if (left_stream.is_open()) {
                left_stream.close();
                if (!left_stream) {
                    throw runtime_error("failed to write " + left_parts.paths[i]);
                }
            }
        } catch (const exception& e) {
            errors[i] = e.what();
        }
    }
    for (const string& e : errors) {
        if (!e.empty()) {
            cerr << "[rgfa-bin] error: " << e << endl;
            return 1;
        }
    }

    ofstream log_stream, stats_stream, unassigned_stream, unassigned_fasta_stream;
    auto open_out = [](ofstream& s, const string& path) {
        if (!path.empty()) {
            s.open(path);
            if (!s) {
                throw runtime_error("unable to open " + path + " for writing");
            }
        }
    };
    try {
        open_out(log_stream, log_path);
        open_out(stats_stream, stats_path);
        open_out(unassigned_stream, unassigned_path);
        open_out(unassigned_fasta_stream, unassigned_fasta_path);
    } catch (const exception& e) {
        cerr << "[rgfa-bin] error: " << e.what() << endl;
        return 1;
    }
    if (stats_stream.is_open()) {
        stats_stream << "#query\tlength\tsampled\tmissing\tshared\trepeat\tbest\tbest_hits\tsecond\tsecond_hits\tbin\n";
    }
    vector<vector<string>> bin_contigs(bins.size());
    int64_t n_assigned = 0, n_left = 0, bp_assigned = 0, bp_left = 0;
    for (const vector<Record>& file_records : records) {
        for (const Record& r : file_records) {
            const Decision& d = r.d;
            int64_t best_hits = d.best >= 0 ? r.top[0].first : 0;
            int64_t second_hits = d.second >= 0 ? r.top[1].first : 0;
            if (d.bin >= 0) {
                bin_contigs[d.bin].push_back(r.name);
                ++n_assigned;
                bp_assigned += r.length;
            } else {
                if (unassigned_stream.is_open()) {
                    unassigned_stream << r.name << "\n";
                }
                ++n_left;
                bp_left += r.length;
            }
            if (log_stream.is_open()) {
                if (d.bin >= 0) {
                    log_stream << "Assigned " << (d.own_name ? "ref-" : "") << "contig to " << bins[d.bin] << ": ";
                } else {
                    log_stream << "Left for alignment: ";
                }
                log_stream << r.name << "  len=" << r.length << " cov=" << d.coverage << " (vs " << d.min_coverage << ") ";
                if (second_hits > 0) {
                    log_stream << "uf=" << d.uniqueness;
                } else {
                    log_stream << "uf= infinity";
                }
                log_stream << " (vs " << min_query_uniqueness << ") by k-mers: " << best_hits << " of "
                           << r.sampled << " sampled\n";
                if (second_hits > 0) {
                    log_stream << " Reference contig k-mers:\n";
                    for (const auto& t : r.top) {
                        log_stream << "  " << bins[t.second] << ": " << t.first << "\n";
                    }
                }
            }
            if (stats_stream.is_open()) {
                stats_stream << r.name << "\t" << r.length << "\t" << r.sampled << "\t" << r.missing << "\t"
                             << r.shared << "\t" << r.repeat << "\t"
                             << (d.best >= 0 ? bins[d.best] : string(".")) << "\t" << best_hits << "\t"
                             << (d.second >= 0 ? bins[d.second] : string(".")) << "\t" << second_hits << "\t"
                             << (d.bin >= 0 ? bins[d.bin] : string("*")) << "\n";
            }
        }
    }
    if (!output_prefix.empty()) {
        for (size_t b = 0; b < bins.size(); ++b) {
            if (bin_contigs[b].empty()) {
                continue;
            }
            string path = output_prefix + bins[b] + ".fa_contigs";
            ofstream out(path);
            if (!out) {
                cerr << "[rgfa-bin] error: unable to open output contigs path: " << path << endl;
                return 1;
            }
            for (const string& name : bin_contigs[b]) {
                out << name << "\n";
            }
            if (!out) {
                cerr << "[rgfa-bin] error: failed to write " << path << endl;
                return 1;
            }
        }
    }
    if (unassigned_fasta_stream.is_open()) {
        // not out << in.rdbuf(): that fails the output stream when a part is empty
        vector<char> buffer(1 << 20);
        for (const string& part : left_parts.paths) {
            ifstream in(part, ios::binary);
            if (!in) {
                cerr << "[rgfa-bin] error: unable to open " << part << endl;
                return 1;
            }
            while (in.read(buffer.data(), buffer.size()) || in.gcount() > 0) {
                unassigned_fasta_stream.write(buffer.data(), in.gcount());
            }
            if (in.bad()) {
                cerr << "[rgfa-bin] error: failed to read " << part << endl;
                return 1;
            }
        }
    }
    for (ofstream* s : {&log_stream, &stats_stream, &unassigned_stream, &unassigned_fasta_stream}) {
        if (s->is_open()) {
            s->close();
            if (!*s) {
                cerr << "[rgfa-bin] error: failed to write an output file" << endl;
                return 1;
            }
        }
    }
    cerr << "[rgfa-bin] assigned " << n_assigned << " contigs (" << bp_assigned << " bp), left " << n_left
         << " (" << bp_left << " bp) for alignment, in " << (omp_get_wtime() - start) << " s" << endl;
    return 0;
}
