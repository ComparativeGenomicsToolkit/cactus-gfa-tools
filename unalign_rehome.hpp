/*
 * unalign_rehome.hpp: paf-unalign's --rehome step, which gives the stretches that the --divergent step
 * cut the alignment they should have had (see unalign_rehome.cpp).
 *
 * The divergent step tells it each stretch it cuts (stretch) and, as it writes, whether the lines that
 * follow come of an input line that takes part (next_line); what it writes goes through through(), so
 * that the lines are seen as they are written and need no file of their own.  finish() maps the
 * stretches and writes the new lines.  Every error is a std::runtime_error.
 */

#pragma once

#include <cstdint>
#include <memory>
#include <ostream>
#include <string>

// the files the step leaves in its directory (RehomeParams::tmp_dir) while minimap2 runs
static const char* const REHOME_TMP_FILES[] = {"ref.fa", "query.fa", "hits.paf"};
static const int REHOME_TMP_FILE_COUNT = 3;

struct RehomeParams {
    std::string graph_path;
    std::string seqfile_path;
    std::string minimap2;
    std::string preset = "asm20";
    std::string minimap2_args;
    std::string log_path;
    std::string tmp_dir;            // an empty directory of the step's own
    std::string target_prefix;      // a target is this and then a segment of the graph
    int64_t threads = 1;
    int64_t max_distance = 100000;  // of a hit from the line it continues, along the query
    int64_t min_matches = 1000;     // of that line
    int64_t tolerance = 1000;       // between the two diagonals,
    double gap_tolerance = 0.05;    // and more per query base between the hit and the line
    int64_t bin = 500;              // the divergent step's bin test, on the hit
    double bin_rate = 0.02;
    int64_t min_keep = 500;         // aligned bases of a run of unflagged bins
    double max_ratio = 0.5;         // its mismatch rate, as a fraction of the stretch's
    double min_gain = 0.01;         // and below the stretch's
    int64_t min_piece = 50;         // aligned bases of what is written
};

class Rehome {
public:
    // reads the graph's rank-0 segments and the seqfile, and checks that minimap2 runs
    explicit Rehome(const RehomeParams& params);
    ~Rehome();
    Rehome(const Rehome&) = delete;
    Rehome& operator=(const Rehome&) = delete;

    // a stretch the divergent step cuts: [a, b) of a strand (0 forward, 1 reverse) of a contig, the
    // aligned and mismatched bases of its flagged bins, and what the step logs of it.  All the
    // stretches are told before the first line is written
    void stretch(const std::string& contig, int64_t contig_length, int strand, int64_t a, int64_t b,
                 int64_t aligned, int64_t mismatches, bool on_minority, int64_t distance);
    // what is written from here on comes of an input line that takes part, or does not
    void next_line(bool takes_part);
    // a stream that writes to out, and shows the step what is written
    std::ostream& through(std::ostream& out);
    // map the stretches, and write the new lines to out
    void finish(std::ostream& out);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
