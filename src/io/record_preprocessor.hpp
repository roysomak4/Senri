#pragma once

// Counts totalReads and duplicateReads.

#include <compare>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <expected>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "cli/config.hpp"
#include "io/bam.hpp"
#include "region/region.hpp"

namespace senri::io {

// Opens each BAM once and hands out the open file (one reader per file per
// thread in SamView.threadLocalSAMReaders).
class BamCache {
public:
    [[nodiscard]] std::expected<const BamFile*, BamError> get(const std::string& path);

private:
    std::map<std::string, std::unique_ptr<BamFile>> files_;
};

// What identifies a sequenced fragment for -t: the position and strand of its two ends, in an order that is the same
// for both mates. Reads without a mapped mate have one end and are compared only with each other.
struct FragmentKey {
    struct End {
        int contig = -1;
        int position = 0;
        bool reverse = false;
        auto operator<=>(const End&) const = default;
    };
    enum class Source : std::uint8_t {
        kOneEnd,
        kBothEnds,         // 5' ends including clipped bases; the mate's from tag MC
        kAlignmentStarts,  // no MC tag: alignment starts and the insert size
    };
    End first;
    End second;
    int insert_size = 0;
    Source source = Source::kOneEnd;
    bool supplementary = false;  // split alignments are compared only with each other
    bool operator==(const FragmentKey&) const = default;
};

struct FragmentKeyHash {
    std::size_t operator()(const FragmentKey& k) const;
};

// `record` must be mapped.
[[nodiscard]] FragmentKey fragment_key(const BamRecord& record);

class RecordPreprocessor {
public:
    // `bams`: one sample's BAM paths (Configuration.BamNames bam1 or bam2 split on ':').
    [[nodiscard]] static std::expected<RecordPreprocessor, BamError> create(const std::vector<std::string>& bams,
                                                                            const Region& region, const Config& config,
                                                                            BamCache& cache);

    // RecordPreprocessor.nextRecord: the next record that passes the filters; false at the end.
    // The file of the returned record is available from current_file().
    [[nodiscard]] std::expected<bool, BamError> next_record(BamRecord& out);

    [[nodiscard]] const BamFile& current_file() const { return *current_file_; }

    int total_reads = 0;
    int duplicate_reads = 0;

private:
    RecordPreprocessor(const Region& region, const Config& config, BamCache& cache)
        : region_(region), config_(&config), cache_(&cache) {}

    std::expected<void, BamError> next_reader();
    std::expected<bool, BamError> next_on_current_reader(BamRecord& out);
    bool preprocess_record(const BamRecord& record);

    Region region_;
    const Config* config_;
    BamCache* cache_;
    std::deque<std::string> bams_;
    const BamFile* current_file_ = nullptr;
    std::optional<SamView> current_reader_;
    // -t: the read name of the fragment that is kept for each key, so that both of its mates are kept.
    std::unordered_map<FragmentKey, std::string, FragmentKeyHash> kept_fragments_;
};

}  // namespace senri::io
