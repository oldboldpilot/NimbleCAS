// Fuzz tests for nimblecas.painleve_rational (Code Policy Rule 76).
// The laws are the two differential equations, exactly, and the symmetries of the polynomials; the module uses the
// recurrences of the polynomials only.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.painleve_rational;
import nimblecas.fuzz;

using namespace nimblecas;
using Poly = BigRationalPoly;

namespace {

auto verdict(bool holds, std::string_view what) -> fuzz::Verdict { return holds ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto number(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto product(std::initializer_list<Poly> f) -> Poly {
    return std::ranges::fold_left(f, Poly::constant(number(1)), [](const Poly& a, const Poly& b) { return a.multiply(b); });
}
// w = N / D: w' = A / D^2 and w'' = B / D^3.
struct Jet {
    Poly n;
    Poly d;
    Poly a;
    Poly b;
};
auto jet_of(const RationalPainleveSolution& s) -> Jet {
    const Poly& n = s.numerator;
    const Poly& d = s.denominator;
    const Poly a = n.derivative().multiply(d).subtract(n.multiply(d.derivative()));
    return {n, d, a, a.derivative().multiply(d).subtract(a.multiply(d.derivative()).scale(number(2)))};
}
auto lowest_terms(const RationalPainleveSolution& s) -> bool {
    return s.numerator.gcd(s.denominator).transform([](const Poly& g) { return g.degree() == 0; }).value_or(false) || s.numerator.is_zero();
}
const Poly kZ = Poly::monomial(BigRational::from_int(1), 1);

auto second(std::int64_t n) -> fuzz::Verdict {
    return zip_results(painleve2_rational(n), painleve2_rational(-n)).transform([&](const auto& v) {
        const auto& [s, mirror] = v;
        const Jet w = jet_of(s);
        const Poly right = product({w.n, w.n, w.n}).scale(number(2)).add(product({kZ, w.n, w.d, w.d})).add(product({w.d, w.d, w.d}).scale(s.alpha));
        return !w.b.is_equal(right) || s.alpha != number(n) ? fuzz::Verdict{"w'' = 2 w^3 + z w + alpha"}
               : !lowest_terms(s)                            ? fuzz::Verdict{"lowest terms"}
                                                             : verdict(mirror.numerator.is_equal(s.numerator.negate()) && mirror.denominator.is_equal(s.denominator), "-w for -alpha");
    }).value_or(fuzz::Verdict{"no value"});
}
// 2 w w'' = w'^2 + 3 w^4 + 8 z w^3 + 4 (z^2 - alpha) w^2 + 2 beta, times D^4.
auto fourth(std::int64_t family, std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    const auto which = static_cast<PainleveFourFamily>(family);
    const bool empty = (which == PainleveFourFamily::hermite_first && n == 0) || (which == PainleveFourFamily::hermite_second && m == 0);
    return painleve4_rational(which, m, n).transform([&](const RationalPainleveSolution& s) {
        const Jet w = jet_of(s);
        const Poly square = w.n.multiply(w.n);
        const Poly below = w.d.multiply(w.d);
        const Poly potential = kZ.multiply(kZ).subtract(Poly::constant(s.alpha)).scale(number(4));
        const Poly right = w.a.multiply(w.a)
                               .add(square.multiply(square).scale(number(3)))
                               .add(product({kZ, square, w.n, w.d}).scale(number(8)))
                               .add(product({potential, square, below}))
                               .add(below.multiply(below).scale(s.beta.multiply(number(2))));
        const Poly left = w.n.multiply(w.b).scale(number(2));
        return !left.is_equal(right) ? fuzz::Verdict{"the fourth equation"} : verdict(lowest_terms(s), "lowest terms");
    }).value_or(verdict(empty, "no value"));
}
// The degrees, H_(n,m)(z) = i^(mn) H_(m,n)(-iz), and the same for the monic polynomials of Okamoto.
auto exchanged(std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    // The coefficient of z^(degree - 2k) changes by the factor (-1)^k.
    const auto turned = [](const Poly& p) {
        std::vector<BigRational> c{p.coefficients().begin(), p.coefficients().end()};
        for (auto&& [k, v] : c | std::views::reverse | std::views::enumerate) {
            v = k % 4 == 2 ? v.negate() : v;
        }
        return Poly::from_coeffs(std::move(c));
    };
    const auto holds = [&](const auto& f, std::int64_t degree) {
        return zip_results(f(m, n), f(n, m)).transform([&](const auto& v) { return std::get<0>(v).degree() == degree && turned(std::get<0>(v)).is_equal(std::get<1>(v)); }).value_or(false);
    };
    return !holds(generalized_hermite_polynomial, m * n) ? fuzz::Verdict{"H_(n,m)"} : verdict(holds(generalized_okamoto_polynomial, m * m + n * n + m * n - m - n), "Q_(n,m) of Okamoto");
}
// The degree, the whole coefficients, and the powers of z, which differ by 3.
auto yablonskii(std::int64_t n) -> fuzz::Verdict {
    return yablonskii_vorobev_polynomial(n).transform([&](const Poly& q) {
        const std::int64_t degree = n * (n + 1) / 2;
        const bool shape = std::ranges::all_of(q.coefficients() | std::views::enumerate, [&](const auto& v) {
            const auto& [k, c] = v;
            return c.is_zero() || ((degree - k) % 3 == 0 && c.denominator().to_string() == "1");
        });
        return verdict(shape && q.degree() == degree && q.leading_coefficient() == number(1), "the form of Q_n");
    }).value_or(fuzz::Verdict{"no value"});
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(0, 5);
    const auto wild = fuzz::mixed(fuzz::integers(-2, 6), fuzz::Arbitrary<std::int64_t>::make(), 0.3);
    return fuzz::Suite("fuzz: nimblecas.painleve_rational", 30)
        .function("painleve2_rational", second, fuzz::integers(-9, 9))
        .function("painleve4_rational", fourth, fuzz::integers(0, 5), small, small)
        .function("generalized_hermite_polynomial", exchanged, small, small)
        .function("generalized_okamoto_polynomial", exchanged, small, small)
        .function("yablonskii_vorobev_polynomial", yablonskii, fuzz::integers(0, 14))
        .function("yablonskii_vorobev_polynomial", yablonskii_vorobev_polynomial, wild)
        .function("generalized_hermite_polynomial", generalized_hermite_polynomial, wild, wild)
        .function("generalized_okamoto_polynomial", generalized_okamoto_polynomial, wild, wild)
        .function("painleve2_rational", painleve2_rational, wild)
        .function("painleve4_rational", [](std::int64_t family, std::int64_t m, std::int64_t n) { return painleve4_rational(static_cast<PainleveFourFamily>(family), m, n); }, fuzz::integers(-1, 7), wild, wild)
        .run();
}
