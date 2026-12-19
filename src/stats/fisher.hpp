#pragma once

// R's fisher.test for 2x2 tables: p-values and the conditional-MLE odds ratio, as R 4.3 computes them
// (dhyper and phyper with R's numerical choices, long-double sums; see fisher.cpp). Used by the `--fisher`
// TSV columns and the VCF annotation. Equal to R on every table in tests/unit/data/fisher_r_vectors.tsv.
// The deviance part and the Stirling-error table are from commons-math3 SaddlePointExpansion (Apache License 2.0).

#include <string>
#include <vector>

namespace senri::stats {

class FisherExact {
public:
    FisherExact(int ref_fwd, int ref_rev, int alt_fwd, int alt_rev);

    [[nodiscard]] double p_value() const;          // getPValue: two-sided, rounded like R (5 dp)
    [[nodiscard]] std::string odd_ratio() const;   // getOddRatio: "Inf", integer, or Double.toString
    [[nodiscard]] double odds_ratio() const;       // conditional MLE rounded to 5 dp (+Inf allowed)
    [[nodiscard]] double p_value_less() const;     // getPValueLess
    [[nodiscard]] double p_value_greater() const;  // getPValueGreater

private:
    [[nodiscard]] double mle(double x) const;
    [[nodiscard]] double mnhyper(double ncp) const;
    [[nodiscard]] std::vector<double> dnhyper(double ncp) const;
    [[nodiscard]] double pnhyper(int q, bool upper_tail) const;

    [[nodiscard]] static double sum(const std::vector<double>& values);

    int m_;
    int n_;
    int k_;
    int x_;
    int lo_;
    int hi_;
    std::vector<int> support_;
    std::vector<double> logdc_;
    double p_less_ = 0;
    double p_greater_ = 0;
    double p_two_sided_ = 0;
};

}  // namespace senri::stats
