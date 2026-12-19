#include "io/record_preprocessor.hpp"

#include <cstdlib>
#include <functional>
#include <string_view>
#include <utility>

namespace senri::io {

namespace {

// A number in [0, 1) that depends only on the read name and the seed (FNV-1a, then the splitmix64 finalizer).
// So both mates of a pair, and a read seen again in another region or thread, get the same decision.
double downsample_draw(std::string_view read_name, std::uint64_t seed) {
    std::uint64_t h = 0xcbf29ce484222325U;
    for (const char c : read_name) {
        h = (h ^ static_cast<unsigned char>(c)) * 0x100000001b3U;
    }
    h += (seed + 1) * 0x9e3779b97f4a7c15U;
    h = (h ^ (h >> 30U)) * 0xbf58476d1ce4e5b9U;
    h = (h ^ (h >> 27U)) * 0x94d049bb133111ebU;
    h ^= h >> 31U;
    return static_cast<double>(h >> 11U) * 0x1.0p-53;
}

// How far an alignment reaches: clipped bases (S and H) before it, reference bases, clipped bases after it.
struct CigarSpan {
    int clip_before = 0;
    int reference = 0;
    int clip_after = 0;

    void add(char op, int length) {
        if (op == 'S' || op == 'H') {
            (reference == 0 ? clip_before : clip_after) += length;
        } else if (op == 'M' || op == 'D' || op == 'N' || op == '=' || op == 'X') {
            reference += length;
        }
    }

    // Reference position of the first sequenced base if the clipped bases were aligned too. Unlike the alignment
    // start it does not depend on clipping, so it stays apart for different fragments clipped at one breakpoint.
    [[nodiscard]] int five_prime(int start, bool reverse) const {
        return reverse ? start + reference - 1 + clip_after : start - clip_before;
    }
};

CigarSpan span_of(const BamRecord& record) {
    CigarSpan span;
    const bam1_t* b = record.raw();
    const std::uint32_t* cigar = bam_get_cigar(b);
    for (std::uint32_t i = 0; i < b->core.n_cigar; ++i) {
        span.add(bam_cigar_opchr(cigar[i]), static_cast<int>(bam_cigar_oplen(cigar[i])));
    }
    return span;
}

// The same from CIGAR text (tag MC); nullopt if it is not a CIGAR that aligns at least one base.
std::optional<CigarSpan> span_of(std::string_view cigar) {
    CigarSpan span;
    int length = 0;
    bool digits = false;
    for (const char c : cigar) {
        if (c >= '0' && c <= '9') {
            length = length * 10 + (c - '0');
            digits = true;
            if (length >= (1 << 28)) {  // BAM's limit for one operation
                return std::nullopt;
            }
            continue;
        }
        if (!digits || !std::string_view("MIDNSHP=X").contains(c)) {
            return std::nullopt;
        }
        span.add(c, length);
        length = 0;
        digits = false;
    }
    if (digits || span.reference == 0) {
        return std::nullopt;
    }
    return span;
}

}  // namespace

std::size_t FragmentKeyHash::operator()(const FragmentKey& k) const {
    std::size_t h = 0;
    for (const int v : {k.first.contig, k.first.position, static_cast<int>(k.first.reverse), k.second.contig,
                        k.second.position, static_cast<int>(k.second.reverse), k.insert_size,
                        static_cast<int>(k.source), static_cast<int>(k.supplementary)}) {
        h = (h ^ std::hash<int>{}(v)) * 0x9e3779b97f4a7c15U;
        h ^= h >> 32U;
    }
    return h;
}

FragmentKey fragment_key(const BamRecord& record) {
    const bool reverse = record.read_negative_strand();
    const int contig = record.reference_index();
    FragmentKey key;
    key.supplementary = record.supplementary();
    key.first = {contig, span_of(record).five_prime(record.alignment_start(), reverse), reverse};
    if (!record.read_paired() || record.mate_unmapped()) {
        return key;
    }
    const bool mate_reverse = (record.flags() & BAM_FMREVERSE) != 0;
    key.second = {record.mate_reference_index(), record.mate_alignment_start(), mate_reverse};
    const auto mate_cigar = record.string_attribute("MC");
    if (const auto mate = mate_cigar ? span_of(*mate_cigar) : std::nullopt) {
        key.source = FragmentKey::Source::kBothEnds;
        key.second.position = mate->five_prime(record.mate_alignment_start(), mate_reverse);
    } else {
        // The mate's clipping is unknown: use what both mates record alike.
        key.source = FragmentKey::Source::kAlignmentStarts;
        key.first.position = record.alignment_start();
        key.insert_size = std::abs(record.inferred_insert_size());
    }
    if (key.second < key.first) {
        std::swap(key.first, key.second);
    }
    return key;
}

std::expected<const BamFile*, BamError> BamCache::get(const std::string& path) {
    auto it = files_.find(path);
    if (it == files_.end()) {
        auto f = BamFile::open(path);
        if (!f) {
            return std::unexpected(f.error());
        }
        it = files_.emplace(path, std::make_unique<BamFile>(std::move(*f))).first;
    }
    return it->second.get();
}

std::expected<RecordPreprocessor, BamError> RecordPreprocessor::create(const std::vector<std::string>& bams,
                                                                       const Region& region, const Config& config,
                                                                       BamCache& cache) {
    RecordPreprocessor p(region, config, cache);
    // ArrayDeque.push (addFirst) of each BAM, then pollLast: BAMs are read in the given order.
    for (const auto& b : bams) {
        p.bams_.push_front(b);
    }
    if (auto r = p.next_reader(); !r) {
        return std::unexpected(r.error());
    }
    return p;
}

std::expected<bool, BamError> RecordPreprocessor::next_record(BamRecord& out) {
    while (true) {
        auto r = next_on_current_reader(out);
        if (!r || *r || bams_.empty()) {
            return r;
        }
        // This BAM is finished. Keep going until one has a record: any of them may have no reads in the region.
        if (auto n = next_reader(); !n) {
            return std::unexpected(n.error());
        }
    }
}

std::expected<void, BamError> RecordPreprocessor::next_reader() {
    if (bams_.empty()) {
        return {};
    }
    const std::string path = bams_.back();
    bams_.pop_back();
    auto file = cache_->get(path);
    if (!file) {
        return std::unexpected(file.error());
    }
    auto view = SamView::query(**file, config_->samfilter, region_);
    if (!view) {
        return std::unexpected(view.error());
    }
    current_file_ = *file;
    current_reader_.emplace(std::move(*view));
    kept_fragments_.clear();
    return {};
}

std::expected<bool, BamError> RecordPreprocessor::next_on_current_reader(BamRecord& out) {
    do {
        if (!current_reader_->read(out)) {
            if (const auto& e = current_reader_->error()) {
                return std::unexpected(BamError{*e + " in " + current_file_->path()});
            }
            return false;
        }
    } while (!preprocess_record(out));
    return true;
}

bool RecordPreprocessor::preprocess_record(const BamRecord& record) {
    const Config& conf = *config_;
    if (conf.is_downsampling() && downsample_draw(record.read_name(), conf.seed) < *conf.downsampling) {
        return false;
    }
    // Ignore low mapping quality reads
    if (conf.has_mapping_quality() && record.mapping_quality() < *conf.mapping_quality) {
        return false;
    }
    // Skip not primary alignment reads
    if (record.secondary() && conf.samfilter != "0") {
        return false;
    }
    // Skip reads where sequence is not stored in read ("*")
    if (record.read_length() == 0) {
        return false;
    }
    ++total_reads;

    // Keep the first fragment with these ends. An unmapped read has no ends of its own.
    if (conf.remove_duplicated_reads && !record.read_unmapped()) {
        const auto [kept, is_new] = kept_fragments_.try_emplace(fragment_key(record), record.read_name());
        if (!is_new && kept->second != record.read_name()) {
            ++duplicate_reads;
            return false;
        }
    }
    return true;
}

}  // namespace senri::io
