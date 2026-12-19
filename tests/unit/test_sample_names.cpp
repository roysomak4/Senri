// Sample names from -N, -n and the BAM file names.

#include <doctest.h>
#include <optional>
#include <string>
#include <utility>

#include "app/launcher.hpp"
#include "cli/config.hpp"

namespace {

using namespace senri;
using Names = std::pair<std::string, std::string>;
using Option = std::optional<std::string>;

// With -R and with a BED file: the names must be the same.
Names names(const std::string& bams, const Option& name = {}, const Option& regexp = {}) {
    Config conf;
    conf.bam = BamNames::from(bams);
    conf.sample_name = name;
    conf.sample_name_regexp = regexp;
    conf.bed = "targets.bed";
    const auto with_bed = app::sample_names(conf);
    conf.region_of_interest = "chr1:1-100";
    const auto with_region = app::sample_names(conf);
    REQUIRE(with_bed.has_value());
    REQUIRE(with_region.has_value());
    CHECK(*with_bed == *with_region);
    return *with_bed;
}

}  // namespace

TEST_CASE("sample_names: -N") {
    CHECK(names("a.bam", "S1") == Names{"S1", ""});
    CHECK(names("t.bam|n.bam", "T|N") == Names{"T", "N"});
    CHECK(names("t.bam|n.bam", "T|N|x") == Names{"T", "N"});
    CHECK(names("t.bam|n.bam", "T") == Names{"T", ""});  // the VCF names the second column T-match
    CHECK(names("a.bam", "S1", "(b)") == Names{"S1", ""});
    CHECK(names("t.bam|n.bam", "T|N", "(.)") == Names{"T", "N"});  // -N overrides -n
}

TEST_CASE("sample_names: -n") {
    CHECK(names("/d/t_1.bam|/d/n_1.bam", {}, "([^/_]+)_1") == Names{"t", "n"});
    CHECK(names("/d/t_1.bam:/d/u_1.bam|/d/n_1.bam:/d/m_1.bam", {}, "([^/_]+)_1") == Names{"t", "n"});
    CHECK(names("/d/tumor.bam|/d/normal.bam", {}, "(zzz)") == Names{"tumor", "normal"});  // no match
    CHECK(names("/d/tumor.bam|/d/normal.bam", {}, "tum") == Names{"tumor", "normal"});    // no group
    CHECK(names("/d/tumor.bam", {}, "") == Names{"tumor", ""});                           // empty: not given
}

TEST_CASE("sample_names: from the BAM file name") {
    CHECK(names("/d/S1.bam") == Names{"S1", ""});
    CHECK(names("/d/S1.sorted.bam") == Names{"S1", ""});
    CHECK(names("/d/S1_L001.bam") == Names{"S1_L001", ""});
    CHECK(names("S1.cram") == Names{"S1", ""});  // was "null"
    CHECK(names("/d.x/S1.cram") == Names{"S1", ""});
    CHECK(names("/d/reads") == Names{"reads", ""});
    CHECK(names("t.bam|n.bam") == Names{"t", ""});  // was "t.bam|n"
    CHECK(names("a.bam:b.bam") == Names{"a", ""});
    CHECK(names("a.bam", "") == Names{"a", ""});
}

TEST_CASE("sample_names: a bad -n is an error, unless -N is given") {
    Config conf;
    conf.bam = BamNames::from("a.bam");
    conf.sample_name_regexp = "([";
    CHECK_FALSE(app::sample_names(conf).has_value());
    conf.sample_name = "S1";
    CHECK(app::sample_names(conf).has_value());
}
