// Reading records: several BAMs per sample, unreadable BAMs, and CIGARs that end in an indel.

#include <htslib/sam.h>

#include <doctest.h>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <string>
#include <unistd.h>
#include <unordered_set>
#include <vector>

#include "cli/config.hpp"
#include "core/cigar_parser.hpp"
#include "core/realigner.hpp"
#include "core/scope.hpp"
#include "io/record_preprocessor.hpp"
#include "io/reference.hpp"

namespace {

using namespace senri;
namespace fs = std::filesystem;

// Indexed BAM files in a directory that is removed at the end.
class BamDir {
public:
    BamDir() : dir_(fs::temp_directory_path() / std::format("senri-unit-{}", ::getpid())) {
        fs::create_directories(dir_);
    }
    ~BamDir() {
        std::error_code ignored;
        fs::remove_all(dir_, ignored);
    }
    BamDir(const BamDir&) = delete;
    BamDir& operator=(const BamDir&) = delete;

    // `records`: SAM lines sorted by position.
    [[nodiscard]] std::string write(const std::string& name, const std::vector<std::string>& records) const {
        const std::string path = (dir_ / name).string();
        const std::string text = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:10000\n@SQ\tSN:chr2\tLN:10000\n";
        sam_hdr_t* header = sam_hdr_parse(text.size(), text.c_str());
        REQUIRE(header != nullptr);
        samFile* out = sam_open(path.c_str(), "wb");
        REQUIRE(out != nullptr);
        REQUIRE(sam_hdr_write(out, header) == 0);
        bam1_t* b = bam_init1();
        for (const std::string& r : records) {
            kstring_t line = KS_INITIALIZE;
            kputs(r.c_str(), &line);
            REQUIRE(sam_parse1(&line, header, b) >= 0);
            REQUIRE(sam_write1(out, header, b) >= 0);
            ks_free(&line);
        }
        bam_destroy1(b);
        REQUIRE(sam_close(out) == 0);
        sam_hdr_destroy(header);
        REQUIRE(sam_index_build(path.c_str(), 0) == 0);
        return path;
    }

private:
    fs::path dir_;
};

std::string sam_line(const std::string& name, int position, const std::string& cigar, int length) {
    const auto n = static_cast<std::size_t>(length);
    return std::format("{}\t0\tchr1\t{}\t60\t{}\t*\t0\t0\t{}\t{}\tNM:i:0", name, position, cigar, std::string(n, 'A'),
                       std::string(n, 'I'));
}

std::vector<std::string> names(const std::vector<std::string>& bams, const Region& region, const Config& conf = {}) {
    io::BamCache cache;
    auto records = io::RecordPreprocessor::create(bams, region, conf, cache);
    REQUIRE(records.has_value());
    std::vector<std::string> out;
    io::BamRecord r;
    while (records->next_record(r).value()) {
        out.emplace_back(r.read_name());
    }
    CHECK_FALSE(records->next_record(r).value());  // still at the end
    return out;
}

}  // namespace

TEST_CASE("RecordPreprocessor reads every BAM, also after one without reads in the region") {
    const BamDir dir;
    const Region region{"chr1", 100, 200, ""};
    const auto a = dir.write("a.bam", {sam_line("a1", 100, "50M", 50), sam_line("a2", 110, "50M", 50)});
    const auto empty1 = dir.write("empty1.bam", {});
    const auto elsewhere = dir.write("elsewhere.bam", {sam_line("x", 5000, "50M", 50)});
    const auto c = dir.write("c.bam", {sam_line("c1", 120, "50M", 50)});

    using V = std::vector<std::string>;
    CHECK(names({a, c}, region) == V{"a1", "a2", "c1"});
    CHECK(names({a, empty1, c}, region) == V{"a1", "a2", "c1"});
    CHECK(names({empty1, elsewhere, c}, region) == V{"c1"});
    CHECK(names({a, empty1, elsewhere}, region) == V{"a1", "a2"});
    CHECK(names({empty1}, region).empty());
}

TEST_CASE("CigarParser keeps reads whose CIGAR ends in a second, close indel") {
    const BamDir dir;
    const Region region{"chr1", 1, 1000, ""};
    const Config conf;
    const core::RunContext run;
    io::Reference ref;
    for (int i = 1; i <= 1000; ++i) {
        ref.reference_sequences[i] = 'A';
    }
    for (const auto& [cigar, length] : {std::pair{"10M4I40M3I2M4D5H", 59}, {"30M3I1M7D5H", 34}, {"30M3D1M7D5H", 31}}) {
        CAPTURE(cigar);
        io::BamCache cache;
        const auto bam = dir.write("r.bam", {sam_line("r", 100, cigar, length)});
        auto records = io::RecordPreprocessor::create({bam}, region, conf, cache);
        REQUIRE(records.has_value());
        std::unordered_set<std::string> splice;
        core::ExceptionCounter exceptions;
        const core::RegionScope scope{conf, run, region, ref, splice, exceptions, nullptr, nullptr, ""};
        core::CigarParser parser(scope, 150);
        const auto result = parser.process(*records);
        CHECK(exceptions.count == 0);
        CHECK(result.data.ref_coverage.contains(100));
    }
}

TEST_CASE("partial_pipeline stops on an unreadable BAM and skips an empty range") {
    const Config conf;
    const core::RunContext run;
    io::Reference ref;
    std::unordered_set<std::string> splice;
    core::ExceptionCounter exceptions;
    io::BamCache cache;
    core::RegionScope scope{conf,    run,    {"chr1", 1, 1000, ""},   ref, splice, exceptions,
                            nullptr, &cache, "/nonexistent/senri.bam"};
    core::VariationData data;
    CHECK_THROWS_AS(core::partial_pipeline(data, scope, {"chr1", 100, 200, ""}, 150), core::FatalError);
    CHECK_NOTHROW(core::partial_pipeline(data, scope, {"chr1", 200, 100, ""}, 150));
}

TEST_CASE("-Z drops the same read pairs in every run and region") {
    const BamDir dir;
    std::vector<std::string> sam;
    for (int mate = 0; mate < 2; ++mate) {
        for (int i = 0; i < 1000; ++i) {
            sam.push_back(sam_line(std::format("r{}", i), 100 + mate * 1000 + i / 2, "50M", 50));
        }
    }
    const auto bam = dir.write("z.bam", sam);
    const auto kept = [&](double fraction, std::uint64_t seed, int start, int end) {
        Config conf;
        conf.downsampling = fraction;
        conf.seed = seed;
        return names({bam}, {"chr1", start, end, ""}, conf);
    };
    const auto first_mates = kept(0.7, 0, 1, 700);
    CHECK(first_mates.size() > 240);  // 300 expected, standard deviation 14.5
    CHECK(first_mates.size() < 360);
    CHECK(kept(0.7, 0, 1, 700) == first_mates);
    CHECK(kept(0.7, 0, 1000, 2000) == first_mates);  // the second mates
    CHECK(kept(0.7, 1, 1, 700) != first_mates);
    CHECK(kept(0, 0, 1, 700).size() == 1000);
    CHECK(kept(1, 0, 1, 700).empty());
}

TEST_CASE("-t keeps one read pair for each pair of fragment ends") {
    const BamDir dir;
    // A mapped read of 50 bases; `mate` is RNEXT, PNEXT and TLEN, `tag` is an optional tag.
    const auto line = [](const std::string& name, int flag, int position, const std::string& cigar,
                         const std::string& mate, const std::string& tag) {
        return std::format("{}\t{}\tchr1\t{}\t60\t{}\t{}\t{}\t{}\tNM:i:0{}", name, flag, position, cigar, mate,
                           std::string(50, 'A'), std::string(50, 'I'), tag.empty() ? "" : "\t" + tag);
    };
    Config conf;
    conf.remove_duplicated_reads = true;
    const Region region{"chr1", 1, 2000, ""};
    using V = std::vector<std::string>;
    const auto kept = [&](const V& records) { return names({dir.write("t.bam", records)}, region, conf); };

    SUBCASE("same ends: the same pair is kept on both sides") {
        // c is the same fragment read from the other strand; the mates of a, b and c come in another order.
        CHECK(kept({line("a", 99, 100, "50M", "=\t300\t250", "MC:Z:50M"),
                    line("b", 99, 100, "50M", "=\t300\t250", "MC:Z:50M"),
                    line("c", 163, 100, "50M", "=\t300\t250", "MC:Z:50M"),
                    line("c", 83, 300, "50M", "=\t100\t-250", "MC:Z:50M"),
                    line("b", 147, 300, "50M", "=\t100\t-250", "MC:Z:50M"),
                    line("a", 147, 300, "50M", "=\t100\t-250", "MC:Z:50M")}) == V{"a", "a"});
    }
    SUBCASE("another mate position, strand or contig is another fragment") {
        CHECK(kept({line("a", 99, 100, "50M", "=\t300\t250", "MC:Z:50M"),
                    line("b", 99, 100, "50M", "=\t301\t251", "MC:Z:50M"),
                    line("c", 65, 100, "50M", "=\t300\t250", "MC:Z:50M"),
                    line("d", 99, 100, "50M", "chr2\t300\t0", "MC:Z:50M")}) == V{"a", "b", "c", "d"});
    }
    SUBCASE("clipping does not change the ends of a fragment") {
        // b: 5 bases clipped at both 5' ends. c: starts where a starts, but 5 clipped bases come before it.
        CHECK(kept({line("a", 99, 100, "50M", "=\t300\t250", "MC:Z:50M"),
                    line("c", 99, 100, "5S45M", "=\t300\t250", "MC:Z:50M"),
                    line("b", 99, 105, "5S45M", "=\t300\t240", "MC:Z:45M5S"),
                    line("a", 147, 300, "50M", "=\t100\t-250", "MC:Z:50M"),
                    line("b", 147, 300, "45M5S", "=\t105\t-240", "MC:Z:5S45M"),
                    line("c", 147, 300, "50M", "=\t100\t-250", "MC:Z:5S45M")}) == V{"a", "c", "a", "c"});
    }
    SUBCASE("without a usable MC tag: alignment starts and insert size") {
        for (const std::string tag : {"", "MC:Z:*", "MC:Z:50", "MC:Z:M50", "MC:Z:99999999999M"}) {
            CAPTURE(tag);
            CHECK(kept({line("a", 99, 100, "50M", "=\t300\t250", tag), line("b", 99, 100, "50M", "=\t300\t250", tag),
                        line("c", 99, 100, "50M", "=\t300\t245", tag), line("b", 147, 300, "50M", "=\t100\t-250", tag),
                        line("a", 147, 300, "50M", "=\t100\t-250", tag),
                        line("c", 147, 300, "45M5S", "=\t100\t-245", tag)}) == V{"a", "c", "a", "c"});
        }
    }
    SUBCASE("reads without a mapped mate, and split alignments") {
        CHECK(kept({line("pair", 99, 100, "50M", "=\t300\t250", "MC:Z:50M"), line("a", 73, 100, "50M", "=\t100\t0", ""),
                    line("b", 73, 100, "50M", "=\t100\t0", ""), line("reverse", 89, 100, "50M", "=\t100\t0", ""),
                    line("pair", 2147, 100, "50M", "=\t300\t250", "MC:Z:50M")}) == V{"pair", "a", "reverse", "pair"});
    }
}

TEST_CASE("DUPRATE is the fraction of reads that -t removes") {
    const BamDir dir;
    const auto bam = dir.write("d.bam", {sam_line("a", 100, "50M", 50), sam_line("b", 100, "50M", 50),
                                         sam_line("c", 110, "50M", 50), sam_line("d", 120, "50M", 50)});
    const Region region{"chr1", 1, 1000, ""};
    const core::RunContext run;
    io::Reference ref;
    for (int i = 1; i <= 1000; ++i) {
        ref.reference_sequences[i] = 'A';
    }
    for (const bool remove : {false, true}) {
        Config conf;
        conf.remove_duplicated_reads = remove;
        io::BamCache cache;
        auto records = io::RecordPreprocessor::create({bam}, region, conf, cache);
        REQUIRE(records.has_value());
        std::unordered_set<std::string> splice;
        core::ExceptionCounter exceptions;
        const core::RegionScope scope{conf, run, region, ref, splice, exceptions, nullptr, nullptr, ""};
        core::CigarParser parser(scope, 50);
        CHECK(parser.process(*records).data.duprate == (remove ? 0.25 : 0.0));
    }
}

TEST_CASE("get_reference does not read a range that is already loaded") {
    struct CountingProvider : io::ReferenceProvider {
        mutable int calls = 0;
        std::expected<std::string, io::ReferenceError> sub_seq(std::string_view, int start, int end) const override {
            ++calls;
            return std::string(static_cast<std::size_t>(end - start + 1), 'a');
        }
    };
    const CountingProvider provider;
    const Config conf;
    const ChrLengths lengths = {{"chr1", 10000}};
    io::Reference ref;
    REQUIRE(io::get_reference(provider, {"chr1", 1000, 2000, ""}, 100, ref, conf, lengths));
    CHECK(provider.calls == 1);
    REQUIRE(io::get_reference(provider, {"chr1", 1200, 1500, ""}, 100, ref, conf, lengths));
    CHECK(provider.calls == 1);
    CHECK(ref.loaded_regions.size() == 1);
    REQUIRE(io::get_reference(provider, {"chr1", 1200, 2500, ""}, 100, ref, conf, lengths));
    CHECK(provider.calls == 2);
    CHECK(ref.reference_sequences.at(2400) == 'A');
}

TEST_CASE("chr_lengths: a contig longer than an int") {
    const fs::path path = fs::temp_directory_path() / std::format("senri-long-contig-{}.sam", ::getpid());
    std::ofstream(path) << "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:huge\tLN:5000000000\n";
    const auto file = io::BamFile::open(path.string());
    fs::remove(path);
    REQUIRE(file.has_value());
    const ChrLengths lengths = file->chr_lengths();
    CHECK(lengths.at("chr1") == 1000);
    CHECK(lengths.at("huge") == std::numeric_limits<int>::max());  // was 705032704
}
