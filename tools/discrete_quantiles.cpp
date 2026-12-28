// Optional Boost.Math cross-check of the binary64 probes in discrete_quantiles.txt.
#include <boost/math/distributions/binomial.hpp>
#include <boost/math/distributions/poisson.hpp>
#include <cstdlib>
#include <iostream>
#include <string>

namespace math = boost::math;
namespace policies = math::policies;
using Policy = policies::policy<
    policies::discrete_quantile<policies::integer_round_up>>;

template<class Law>
bool check(const Law& law, bool upper, double q, int k) {
    auto tail = [&](int i) {
        if (i < 0)
            return upper ? 1.0 : 0.0;
        return upper ? math::cdf(math::complement(law, i)) : math::cdf(law, i);
    };
    const double before = tail(k - 1), at = tail(k);
    if (upper)
        return at <= q && q < before && math::quantile(math::complement(law, q)) == k;
    return before < q && q <= at && math::quantile(law, q) == k;
}

int main() {
    std::string name, parameter, tail, probability;
    int n, k, checked = 0;
    while (std::cin >> name >> n >> parameter >> tail >> probability >> k) {
        const double q = std::strtod(probability.c_str(), nullptr);
        if (q == 0) // The six rare-tail probes underflow in binary64.
            continue;
        const double p = std::stod(parameter);
        const bool ok = name == "binomial"
            ? check(math::binomial_distribution<double, Policy>(n, p), tail == "sf", q, k)
            : check(math::poisson_distribution<double, Policy>(p), tail == "sf", q, k);
        if (!ok) {
            std::cerr << "Mismatch on row " << checked + 1 << '\n';
            return 1;
        }
        ++checked;
    }
    return std::cin.eof() && checked == 48 ? 0 : 1;
}
