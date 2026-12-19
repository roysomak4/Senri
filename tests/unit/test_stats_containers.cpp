#include <cmath>
#include <doctest.h>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#include "stats/fisher.hpp"
#include "util/num_format.hpp"
#include "util/number_parse.hpp"
#include "util/ordered_maps.hpp"

using namespace senri;

namespace {
std::vector<std::string> fields(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::size_t start = 0;
    while (true) {
        auto p = s.find(sep, start);
        out.push_back(s.substr(start, p - start));
        if (p == std::string::npos) {
            break;
        }
        start = p + 1;
    }
    return out;
}
}  // namespace

TEST_CASE("FisherExact agrees with the JVM's results (tests/unit/data/fisher_vectors.tsv)") {
    // Another implementation, which rounds the log-densities to 7 places: equal but for the last digits.
    std::ifstream in(SENRI_SOURCE_DIR "/tests/unit/data/fisher_vectors.tsv");
    REQUIRE(in);
    const auto close = [](double got, double want) {
        return got == want || std::abs(got - want) <= 1.01e-5 + 1e-6 * std::abs(want);
    };
    std::string line;
    int rows = 0;
    while (std::getline(in, line)) {
        CAPTURE(line);
        const auto f = fields(line, '\t');
        REQUIRE(f.size() == 8);
        const stats::FisherExact fe(util::parse_int(f[0]).value(), util::parse_int(f[1]).value(),
                                    util::parse_int(f[2]).value(), util::parse_int(f[3]).value());
        CHECK(close(fe.p_value(), util::parse_double(f[4]).value()));
        if (f[5] == "Inf") {
            CHECK(fe.odd_ratio() == "Inf");
        } else {
            // The odds ratio is a root found to a tolerance of 1.2e-4.
            CHECK(fe.odds_ratio() == doctest::Approx(util::parse_double(f[5]).value()).epsilon(1.2e-4));
        }
        CHECK(close(fe.p_value_less(), util::parse_double(f[6]).value()));
        CHECK(close(fe.p_value_greater(), util::parse_double(f[7]).value()));
        ++rows;
    }
    CHECK(rows > 4000);
}

TEST_CASE("FisherExact matches R fisher.test (tests/unit/data/fisher_r_vectors.tsv)") {
    std::ifstream in(SENRI_SOURCE_DIR "/tests/unit/data/fisher_r_vectors.tsv");
    REQUIRE(in);
    // R prints 15 significant digits, which identifies a value rounded to 5 dp exactly.
    const auto num = [](const std::string& s) {
        return s == "Inf" ? std::numeric_limits<double>::infinity() : util::parse_double(s).value();
    };
    std::string line;
    int rows = 0;
    int failures = 0;
    while (std::getline(in, line)) {
        auto f = fields(line, '\t');
        REQUIRE(f.size() == 10);
        const int a = util::parse_int(f[0]).value();
        const int b = util::parse_int(f[1]).value();
        const int c = util::parse_int(f[2]).value();
        const int d = util::parse_int(f[3]).value();
        stats::FisherExact fe(a, b, c, d);
        const double got[] = {fe.p_value(), fe.odds_ratio(), fe.p_value_greater(), fe.p_value_less()};
        const double want[] = {num(f[4]), num(f[5]), num(f[6]), num(f[8])};
        const bool estimates_agree = num(f[5]) == num(f[7]) && num(f[5]) == num(f[9]);
        if (got[0] != want[0] || got[1] != want[1] || got[2] != want[2] || got[3] != want[3] || !estimates_agree) {
            ++failures;
            if (failures <= 20) {
                FAIL_CHECK(a << " " << b << " " << c << " " << d << ": got " << got[0] << " " << got[1] << " " << got[2]
                             << " " << got[3] << " want " << line);
            }
        }
        ++rows;
    }
    CHECK(rows > 4000);
    CHECK(failures == 0);
}

TEST_CASE("HashOrderMap iterates like the JDK HashMap (tests/unit/data/hashmap_order_vectors.txt)") {
    std::ifstream in(SENRI_SOURCE_DIR "/tests/unit/data/hashmap_order_vectors.txt");
    REQUIRE(in);
    std::string line;
    int checked = 0;
    while (std::getline(in, line)) {
        auto f = fields(line, '\t');
        auto keys = fields(f[1], ',');
        std::vector<std::string> want;
        for (const auto& i : fields(f[2], ',')) {
            want.push_back(keys[static_cast<std::size_t>(util::parse_int(i).value())]);
        }
        std::vector<std::string> got;
        bool tree = false;
        if (f[0] == "S") {
            util::HashOrderMap<std::string, int> m;
            for (std::size_t i = 0; i < keys.size(); ++i) {
                m.put(keys[i], static_cast<int>(i));
            }
            tree = m.tree_bins();
            m.for_each([&](const std::string& k, int) { got.push_back(k); });
        } else {
            util::HashOrderMap<int, int> m;
            for (std::size_t i = 0; i < keys.size(); ++i) {
                m.put(util::parse_int(keys[i]).value(), static_cast<int>(i));
            }
            tree = m.tree_bins();
            m.for_each([&](const int& k, int) { got.push_back(std::to_string(k)); });
        }
        if (tree) {
            continue;  // tree bins are not modelled (reported by tree_bins())
        }
        CHECK(got == want);
        ++checked;
    }
    CHECK(checked > 300);
}

TEST_CASE("HashOrderMap: put keeps position, erase unlinks, values are stable") {
    util::HashOrderMap<int, std::string> m;
    for (int i = 0; i < 40; ++i) {
        m.put(i * 16, "v" + std::to_string(i));  // same low bits: long chains, forces resizes
    }
    std::string* p = m.get(16);
    REQUIRE(p != nullptr);
    for (int i = 40; i < 200; ++i) {
        m.put(i, "w");
    }
    CHECK(*p == "v1");  // address stable across resizes
    auto before = m.keys();
    m.put(16, "x");
    CHECK(m.keys() == before);
    CHECK(m.erase(16));
    CHECK_FALSE(m.contains(16));
    CHECK(m.size() == before.size() - 1);
    m.put(16, "y");  // re-inserted at the end of its bucket chain
    CHECK(m.contains(16));
}

TEST_CASE("LinkedMap keeps insertion order; removed keys re-insert at the end") {
    util::LinkedMap<std::string, int> m;
    m.put("b", 1);
    m.put("a", 2);
    m.put("c", 3);
    m.put("a", 4);
    CHECK(m.keys() == std::vector<std::string>{"b", "a", "c"});
    m.erase("b");
    m.put("b", 5);
    CHECK(m.keys() == std::vector<std::string>{"a", "c", "b"});
    CHECK(*m.get("a") == 4);
}
