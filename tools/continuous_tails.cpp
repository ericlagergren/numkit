// Binary64 Boost.Math checks of the representable tails in continuous_tails.txt.
#include <boost/math/distributions/beta.hpp>
#include <boost/math/distributions/fisher_f.hpp>
#include <boost/math/distributions/students_t.hpp>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

namespace math = boost::math;

bool close(double actual, double expected) {
    return std::abs(actual - expected) <= 1e-11 * std::abs(expected);
}

template<class Law>
bool compare(const Law& law, double x, double p, double q, double density, int& checks) {
    // Inverting probabilities near one amplifies binary64 input rounding.
    constexpr double limit = 0.999999;
    checks += 3 + (p <= limit) + (q <= limit);
    return close(math::pdf(law, x), density)
        && close(math::cdf(law, x), p)
        && close(math::cdf(math::complement(law, x)), q)
        && (p > limit || close(math::quantile(law, p), x))
        && (q > limit || close(math::quantile(math::complement(law, q)), x));
}

int main() {
    std::string law, lower, upper, pdf;
    int a, b, rows = 0, checks = 0;
    double x;
    while (std::cin >> law >> a >> b >> x >> lower >> upper >> pdf) {
        ++rows;
        const double p = std::strtod(lower.c_str(), nullptr);
        const double q = std::strtod(upper.c_str(), nullptr);
        // Match the SciPy subset. Some smaller probabilities
        // underflow in double before a distribution sees them.
        if (p == 0 || q == 0)
            continue;
        const double density = std::stod(pdf);
        const bool ok =
            law == "beta" ? compare(math::beta_distribution<double>(a, b), x, p, q, density, checks) :
            law == "f" ? compare(math::fisher_f_distribution<double>(a, b), x, p, q, density, checks) :
            law == "t" && compare(math::students_t_distribution<double>(a), x, p, q, density, checks);
        if (!ok) {
            std::cerr << "Mismatch on row " << rows << '\n';
            return 1;
        }
    }
    if (!std::cin.eof() || rows != 45 || checks != 178)
        return 1;
    std::cout << checks << " Boost.Math binary64 comparisons passed\n";
}
