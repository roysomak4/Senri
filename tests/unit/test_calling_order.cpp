// Calling stages on hand-made VariationData: results must not depend on hash-map order.

#include <doctest.h>
#include <random>
#include <string>
#include <unordered_set>
#include <utility>

#include "cli/config.hpp"
#include "core/realigner.hpp"
#include "core/scope.hpp"
#include "core/vars_builder.hpp"

namespace {

using namespace senri;

constexpr int kContigLength = 2000;

// A region of a random reference (the same sequence on every run).
struct Fixture {
    Config conf;
    core::RunContext run;
    io::Reference ref;
    std::unordered_set<std::string> splice;
    core::ExceptionCounter exceptions;
    core::VariationData data;
    core::RegionScope scope{conf, run, {"chr1", 1, kContigLength, ""}, ref, splice, exceptions, nullptr, nullptr, ""};

    Fixture() {
        std::mt19937 rng(1);
        for (int i = 1; i <= kContigLength; ++i) {
            ref.reference_sequences[i] = "ACGT"[rng() % 4];
        }
        run.chr_lengths["chr1"] = kContigLength;
        ref.loaded_regions.push_back({"chr1", 1, kContigLength});
        data.max_read_length = 100;
    }
    void index_seeds() {
        for (const int length : {Config::kSeed1, Config::kSeed2}) {
            for (int i = 1; i + length <= kContigLength; ++i) {
                ref.seed[bases(i, length)].push_back(i);
            }
        }
    }
    [[nodiscard]] char base(int position) const { return ref.reference_sequences.at(position); }
    [[nodiscard]] std::string bases(int position, int length) const {
        std::string s;
        for (int i = 0; i < length; ++i) {
            s += base(position + i);
        }
        return s;
    }
};

char other_base(char c) { return c == 'A' ? 'C' : 'A'; }

// `count` reads of good quality, `forward` of them on the forward strand.
void fill(core::Variation& v, int count, int forward, double position_in_read = 30) {
    v.vars_count = count;
    v.vars_count_on_forward = forward;
    v.vars_count_on_reverse = count - forward;
    v.high_quality_reads_count = count;
    v.mean_position = position_in_read * count;
    v.mean_quality = 35.0 * count;
    v.mean_mapping_quality = 60.0 * count;
    v.pstd = true;
    v.qstd = true;
}

}  // namespace

TEST_CASE("build_vars: an insertion corrects the next position's reference counts wherever it is") {
    // Over 16 consecutive positions the hash order puts position + 1 before position at least once.
    for (int p = 100; p < 132; ++p) {
        CAPTURE(p);
        Fixture f;
        const std::string ref_base(1, f.base(p + 1));
        const std::string alt(1, other_base(f.base(p + 1)));
        fill(core::get_variation(f.data.non_insertion_variants, p, std::string(1, f.base(p))), 2, 1);
        fill(core::get_variation(f.data.insertion_variants, p, "+TTT"), 5, 3);
        fill(core::get_variation(f.data.non_insertion_variants, p + 1, ref_base), 20, 10);
        fill(core::get_variation(f.data.non_insertion_variants, p + 1, alt), 10, 5);
        f.data.ref_coverage.put(p, 2);
        f.data.ref_coverage.put(p + 1, 30);

        core::AlignedVars vars = core::build_vars(f.data, f.scope);
        const core::Vars* next = vars.get(p + 1);
        REQUIRE(next != nullptr);
        REQUIRE(next->variants.size() == 1);
        CHECK(next->variants[0]->ref_forward_coverage == 10 - 3);
        CHECK(next->variants[0]->ref_reverse_coverage == 10 - 2);
    }
}

TEST_CASE("sv_process: the best supported soft clip gives a deletion's breakpoint") {
    struct Clip {
        int position;
        int reads;
        int target;  // where the clipped bases align
    };
    const auto deletions = [](const Clip& first, const Clip& second) {
        Fixture f;
        f.index_seeds();
        core::Sclip cluster;
        fill(cluster, 10, 5);
        cluster.start = 310;
        cluster.end = 400;
        cluster.mstart = 700;
        cluster.mend = 790;
        f.data.sv_structures.svfdel.push_back(cluster);
        for (const Clip& c : {first, second}) {
            core::Sclip sc;
            fill(sc, c.reads, c.reads / 2);
            sc.sequence = f.bases(c.target, 40);
            f.data.soft_clips_3end.put(c.position, sc);
        }
        for (int p = 300; p < 800; ++p) {
            f.data.ref_coverage.put(p, 100);
        }
        core::sv_process(f.data, f.scope);
        CHECK(f.exceptions.count == 0);
        const auto found = [&](const Clip& c) {
            const core::VariationMap* at = f.data.non_insertion_variants.get(c.position);
            return at != nullptr && at->get("-" + std::to_string(c.target - c.position)) != nullptr;
        };
        return std::pair{found(first), found(second)};
    };
    // 401 comes before 410, and 416 before 401, in hash order.
    CHECK(deletions({401, 2, 690}, {410, 8, 695}) == std::pair{false, true});  // more reads
    CHECK(deletions({416, 4, 690}, {401, 4, 695}) == std::pair{false, true});  // then closer to the cluster
}

TEST_CASE("realign_indels: bases past the end of the loaded reference are not mismatches") {
    Fixture f;
    for (int i = 1991; i <= kContigLength; ++i) {
        f.ref.reference_sequences[i] = 'A';
    }
    f.ref.reference_sequences[1990] = 'C';
    // Three more A: compared with the reference, the reads run past its end.
    fill(core::get_variation(f.data.insertion_variants, 1990, "+AAA"), 10, 5);
    fill(core::get_variation(f.data.non_insertion_variants, kContigLength + 1, "A"), 4, 2, 3);
    f.data.position_to_insertion_count.get_or_create(1990).put("+AAA", 10);
    core::realign_indels(f.data, f.scope);
    const core::VariationMap* past_end = f.data.non_insertion_variants.get(kContigLength + 1);
    REQUIRE(past_end != nullptr);
    CHECK(past_end->get("A") != nullptr);
    CHECK(f.data.insertion_variants.get(1990)->get("+AAA")->vars_count == 10);
}

TEST_CASE("filter_all_sv_structures: the mean mate distance of mates far away") {
    Fixture f;
    core::Sclip cluster;
    for (int i = 0; i < 12; ++i) {  // the sum, 2.4e9, does not fit in an int
        core::Mate m;
        m.mate_start_ms = 1000 + i;
        m.mate_end_me = 1100 + i;
        m.mate_length_mlen = i < 8 ? 200000000 : 199999999;
        m.start_s = 100 + i;
        m.end_e = 200 + i;
        cluster.mates.push_back(m);
    }
    f.data.sv_structures.svfdel.push_back(cluster);
    core::filter_all_sv_structures(f.data, f.scope);
    CHECK(f.exceptions.count == 0);
    CHECK(f.data.sv_structures.svfdel[0].vars_count == 12);
    CHECK(f.data.sv_structures.svfdel[0].mlen == 200000000);  // 199999999.67, rounded
}
