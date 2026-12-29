// Independently check every open interval from algebraic_cuts.py in CGAL/CORE.
#include <CGAL/CORE_Expr.h>

#include <iostream>
#include <stdexcept>
#include <string>

using CORE::BigInt;
using CORE::Expr;

static Expr root(int a, int d) {
    CORE::Polynomial<BigInt> p(d);
    p.setCoeff(0, -a);
    p.setCoeff(d, 1);
    return CORE::rootOf(p, 0, a + 1);
}

static Expr value(const std::string& op, int d, int e) {
    if (op == "surd") return (Expr(20) - 21 * root(8, 2)) / 28;
    if (op == "biquadratic") return root(2, 2) + root(3, 2);
    const Expr x = root(2, d);
    if (op == "root") return x;
    if (op == "power") return e > 0 ? CORE::power(x, e) : 1 / CORE::power(x, -e);
    if (op == "image") return x * (x + 1) - 1;
    const Expr y = root(3, e);
    if (op == "add") return x + y;
    if (op == "sub") return x - y;
    if (op == "mul") return x * y;
    if (op == "div") return x / y;
    if (op == "mul_re") return 2 * x + 3 * y;
    if (op == "mul_im") return 2 * y - 3 * x;
    if (op == "div_re") return (2 * x - 3 * y) / 13;
    if (op == "div_im") return (3 * x + 2 * y) / 13;
    throw std::invalid_argument(op);
}

int main() {
    std::string op;
    int count = 0;
    while (std::cin >> op) {
        int d, e, places;
        BigInt lo;
        if (!(std::cin >> d >> e >> places >> lo)) return 1;
        const Expr scaled = value(op, d, e) * CORE::power(Expr(10), places);
        if (!(Expr(lo) < scaled && scaled < Expr(lo + 1))) {
            std::cerr << "Failed " << op << ' ' << d << ' ' << e << '\n';
            return 1;
        }
        ++count;
    }
    std::cout << count << " strict intervals checked\n";
    return count == 66 ? 0 : 1;
}
