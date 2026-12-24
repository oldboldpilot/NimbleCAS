// Fuzz tests for nimblecas.angular_momentum (Code Policy Rule 76).
// The laws define the coefficients, and none uses the formula of the implementation: the recursion
// by ladder operators, the coupling of three momenta, and the composition of rotations.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.bigrational;
import nimblecas.angular_momentum;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.rational;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto h(std::int64_t twice) -> Rational { return Rational::make(twice, 2).value_or(Rational::from_int(-987654321)); }
auto value(const Result<SignedRoot>& r) -> double { return r ? r->to_double() : std::nan(""); }
auto close(double a, double b, double tolerance = 1e-11) -> bool { return std::abs(a - b) <= tolerance; }

// Doubled momenta below 2 * 5, and a projection of each.
struct Drawn {
    fuzz::Source source;
    explicit Drawn(std::uint64_t seed) : source(seed) {}
    auto j(std::int64_t most = 9) -> std::int64_t { return fuzz::integers(0, most).draw(source); }
    auto m(std::int64_t twice_j) -> std::int64_t { return twice_j - 2 * fuzz::integers(0, twice_j).draw(source); }
    // A momentum to which a and b couple.
    auto from(std::int64_t a, std::int64_t b) -> std::int64_t {
        return std::abs(a - b) + 2 * fuzz::integers(0, std::min(a, b)).draw(source);
    }
    auto coin() -> bool { return source.chance(0.5); }
};
auto cg(std::int64_t a, std::int64_t x, std::int64_t b, std::int64_t y, std::int64_t c, std::int64_t z) -> double {
    // Projections that do not exist are left out of the sums.
    return std::abs(x) > a || std::abs(y) > b || std::abs(z) > c ? 0.0 : value(clebsch_gordan(h(a), h(x), h(b), h(y), h(c), h(z)));
}
auto up(std::int64_t j, std::int64_t m, bool raise) -> double {
    return std::abs(m) > j ? 0.0 : value(ladder_coefficient(h(j), h(m), raise));
}

// |j m> is an eigenvector: J+ (or J-) of both sides, norm 1, and the phase of Condon and Shortley.
auto clebsch(std::uint64_t seed) -> fuzz::Verdict {
    Drawn d(seed);
    const auto a = d.j();
    const auto b = d.j();
    const auto c = d.from(a, b);
    const auto x = d.m(a);
    const auto y = d.m(b);
    const bool raise = d.coin();
    const auto step = raise ? 2 : -2;
    // The part of |x y> in J+- |c, x + y -+ 1>.
    const auto z = x + y - step;
    if (!close(up(c, z, raise) * cg(a, x, b, y, c, x + y),
               up(a, x - step, raise) * cg(a, x - step, b, y, c, z) + up(b, y - step, raise) * cg(a, x, b, y - step, c, z))) {
        return "the ladder operator";
    }
    double norm = 0.0;
    const auto m = d.m(c);
    for (auto k = -a; k <= a; k += 2) {
        norm += std::pow(cg(a, k, b, m - k, c, m), 2);
    }
    return holds(close(norm, 1.0) && cg(a, a, b, c - a, c, c) > 0, "the norm or the phase");
}
// The symmetries of the 3j symbol, exactly, and its relation to the coefficient.
auto three_j(std::uint64_t seed) -> fuzz::Verdict {
    Drawn d(seed);
    const auto a = d.j(40);
    const auto b = d.j(40);
    const auto c = d.from(a, b);
    const auto x = d.m(a);
    const auto y = d.m(b);
    const auto z = -x - y;
    if (std::abs(z) > c) {
        return holds(!wigner_3j(h(a), h(b), h(c), h(x), h(y), h(z)), "a projection that is too large");
    }
    const auto s = wigner_3j(h(a), h(b), h(c), h(x), h(y), h(z));
    const auto cycled = wigner_3j(h(b), h(c), h(a), h(y), h(z), h(x));
    const auto swapped = wigner_3j(h(b), h(a), h(c), h(y), h(x), h(z));
    const auto turned = wigner_3j(h(a), h(b), h(c), h(-x), h(-y), h(-z));
    const int odd = (a + b + c) / 2 % 2 == 0 ? 1 : -1;
    if (!s || !cycled || !swapped || !turned || *s != *cycled || *swapped != *turned || swapped->square() != s->square() ||
        swapped->sign() != odd * s->sign()) {
        return "the symmetries";
    }
    const int phase = (a - b - z) / 2 % 2 == 0 ? 1 : -1;
    return holds(close(phase * std::sqrt(static_cast<double>(c + 1)) * s->to_double(), cg(a, x, b, y, c, -z)),
                 "the relation to the Clebsch-Gordan coefficient");
}
// <(ab)e, d; c | a, (bd)f; c> as a sum over projections.
auto six_j(std::uint64_t seed) -> fuzz::Verdict {
    Drawn d(seed);
    const auto a = d.j(6);
    const auto b = d.j(6);
    const auto e = d.from(a, b);
    const auto g = d.j(6);
    const auto c = d.from(e, g);
    const auto f = d.from(b, g);
    const auto m = d.m(c);
    double sum = 0.0;
    for (auto x = -a; x <= a; x += 2) {
        for (auto y = -b; y <= b; y += 2) {
            sum += cg(a, x, b, y, e, x + y) * cg(e, x + y, g, m - x - y, c, m) * cg(b, y, g, m - x - y, f, m - x) *
                   cg(a, x, f, m - x, c, m);
        }
    }
    const auto w = racah_w(h(a), h(b), h(c), h(g), h(e), h(f));
    if (!w || !close(sum, std::sqrt(static_cast<double>((e + 1) * (f + 1))) * w->to_double())) {
        return "the recoupling of three momenta";
    }
    const auto s = wigner_6j(h(a), h(b), h(e), h(g), h(c), h(f));
    return holds(s && s == wigner_6j(h(b), h(a), h(e), h(c), h(g), h(f)) && s == wigner_6j(h(g), h(c), h(e), h(a), h(b), h(f)),
                 "the symmetries of the 6j symbol");
}
// <(ab)c (de)f; i | (ad)g (be)h; i> as a sum over projections; transposition.
auto nine_j(std::uint64_t seed) -> fuzz::Verdict {
    Drawn q(seed);
    const auto a = q.j(3);
    const auto b = q.j(3);
    const auto d = q.j(3);
    const auto e = q.j(3);
    const auto c = q.from(a, b);
    const auto f = q.from(d, e);
    const auto g = q.from(a, d);
    const auto k = q.from(b, e);
    const auto i = q.from(c, f);
    double sum = 0.0;
    for (auto x = -a; x <= a; x += 2) {
        for (auto y = -b; y <= b; y += 2) {
            for (auto z = -d; z <= d; z += 2) {
                const auto w = i - x - y - z;
                sum += cg(a, x, b, y, c, x + y) * cg(d, z, e, w, f, z + w) * cg(c, x + y, f, z + w, i, i) *
                       cg(a, x, d, z, g, x + z) * cg(b, y, e, w, k, y + w) * cg(g, x + z, k, y + w, i, i);
            }
        }
    }
    const auto s = wigner_9j({h(a), h(b), h(c), h(d), h(e), h(f), h(g), h(k), h(i)});
    const auto weight = std::sqrt(static_cast<double>((c + 1) * (f + 1) * (g + 1) * (k + 1)));
    return holds(s && close(sum, weight * s->to_double()) &&
                     s == wigner_9j({h(a), h(d), h(g), h(b), h(e), h(k), h(c), h(f), h(i)}),
                 "the recoupling of four momenta");
}
// D(R2 R1) = D(R2) D(R1) about one axis, rows of norm 1, and D of a product state.
auto rotation(std::uint64_t seed) -> fuzz::Verdict {
    Drawn d(seed);
    const auto j = d.j(d.coin() ? 9 : 80);
    const auto p = d.m(j);
    const auto m = d.m(j);
    const double u = fuzz::reals(-7, 7).draw(d.source);
    const double v = fuzz::reals(-7, 7).draw(d.source);
    double composed = 0.0;
    double norm = 0.0;
    for (auto k = -j; k <= j; k += 2) {
        const double left = wigner_small_d(h(j), h(p), h(k), u).value_or(std::nan(""));
        composed += left * wigner_small_d(h(j), h(k), h(m), v).value_or(std::nan(""));
        norm += left * left;
    }
    if (!close(composed, wigner_small_d(h(j), h(p), h(m), u + v).value_or(std::nan(""))) || !close(norm, 1.0)) {
        return "the composition of rotations";
    }
    // The coefficients of Clebsch and Gordan intertwine the rotations.
    const auto a = d.j(4);
    const auto b = d.j(4);
    const auto c = d.from(a, b);
    const auto x = d.m(a);
    const auto y = d.m(b);
    const auto z = d.m(c);
    std::complex<double> left;
    std::complex<double> right;
    const auto turn = [&](std::int64_t n, std::int64_t r, std::int64_t s) {
        return std::abs(r) > n || std::abs(s) > n ? std::complex<double>{}
                                                  : wigner_big_d(h(n), h(r), h(s), v, u, 0.3).value_or(std::nan(""));
    };
    for (auto k = -a; k <= a; k += 2) {
        left += turn(a, x, k) * turn(b, y, z - k) * cg(a, k, b, z - k, c, z);
    }
    right = cg(a, x, b, y, c, x + y) * turn(c, x + y, z);
    return holds(std::abs(left - right) < 1e-11, "the intertwining of rotations");
}
// Any arguments: an answer, or the stated errors.
auto anything(const Rational& a, const Rational& b, const Rational& c, const Rational& x, const Rational& y,
              const Rational& z) -> fuzz::Verdict {
    const auto allowed = [](const auto& r) {
        return r.has_value() || r == std::unexpected(MathError::domain_error) || r == std::unexpected(MathError::overflow);
    };
    return holds(allowed(wigner_3j(a, b, c, x, y, z)) && allowed(clebsch_gordan(a, x, b, y, c, z)) &&
                     allowed(wigner_6j(a, b, c, x, y, z)) && allowed(racah_w(a, b, c, x, y, z)) &&
                     allowed(wigner_9j({a, b, c, x, y, z, a, b, c})) && allowed(gaunt(a, b, c, x, y, z)) &&
                     allowed(ladder_coefficient(a, x, true)) && allowed(coupled_momenta(a, b)) &&
                     allowed(wigner_small_d(a, x, y, 1.0)) && allowed(lande_factor(a, b, c, x, y)),
                 "another error");
}
auto any_seed(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto wild = fuzz::Arbitrary<Rational>::make();
    const auto q = [&] { return source.chance(0.1) ? wild.draw(source) : h(fuzz::integers(-2, 12).draw(source)); };
    return anything(q(), q(), q(), q(), q(), q());
}
// The integral of three harmonics: Y_l3 summed over l3 gives the product Y_l1 Y_l2 at the pole.
auto integral(std::int64_t l1, std::int64_t l2) -> fuzz::Verdict {
    const Rational o;
    double sum = 0.0;
    const auto pole = [](std::int64_t l) { return std::sqrt((2.0 * static_cast<double>(l) + 1) / (4 * std::numbers::pi)); };
    for (auto l = std::abs(l1 - l2); l <= l1 + l2; ++l) {
        sum += gaunt(h(2 * l1), h(2 * l2), h(2 * l), o, o, o).value_or(std::nan("")) * pole(l);
    }
    return holds(close(sum, pole(l1) * pole(l2)), "the product of two harmonics");
}
auto momenta(std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    const auto all = coupled_momenta(h(a), h(b));
    if (!all) {
        return "refused";
    }
    std::int64_t states = 0;
    for (const auto& j : *all) {
        states += j.numerator() * 2 / j.denominator() + 1;
    }
    return holds(states == (a + 1) * (b + 1), "the number of states");
}
// g_l = g_s = g gives g; the sum over j of (2j + 1) (g_j - g_l) j (j + 1) vanishes for g_l = 0, g_s = 1.
auto lande(std::int64_t l, std::int64_t s, const Rational& g) -> fuzz::Verdict {
    Rational sum;
    const auto coupled_momenta_result = coupled_momenta(h(l), h(s));
    if (!coupled_momenta_result) { return "coupled_momenta gives an error"; }
    for (const auto& j : *coupled_momenta_result) {
        if (j.is_zero()) {
            continue;
        }
        const auto same = lande_factor(h(l), h(s), j, g, g);
        const auto spin = lande_factor(h(l), h(s), j, Rational{}, h(2));
        if (!same || *same != g || !spin) {
            return "one factor for both";
        }
        const auto two_j = j.numerator() * 2 / j.denominator();
        const auto sum_result = sum + spin->multiply(ratio((two_j + 1) * two_j * (two_j + 2), 4));
        if (!sum_result) { return "the sum gives an error"; }
        sum = *sum_result;
    }
    // The trace of S . J over all states is that of S^2.
    return holds(sum == Rational::make((l + 1) * (s + 1) * s * (s + 2), 4), "the trace of S . J");
}
auto roots(const BigRational& c, const BigRational& r, const BigRational& q) -> fuzz::Verdict {
    const auto a = SignedRoot::make(c, r);
    const auto b = SignedRoot::make(q, BigRational::from_int(1));
    if (a.has_value() != (r.sign() >= 0)) {
        return "the radicand";
    }
    if (!a) {
        return fuzz::pass();
    }
    const auto product = a->multiply(*b);
    return holds(product == SignedRoot::make(c.multiply(q), r) && a->sign() == (r.is_zero() ? 0 : c.sign()) &&
                     a->square() == c.multiply(c).multiply(r) &&
                     close(a->to_double(), c.to_double() * std::sqrt(r.to_double()), 1e-12 * (1 + std::abs(a->to_double()))) &&
                     a->to_string().starts_with('-') == (a->sign() < 0),
                 "the product");
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    const auto seeds = Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.angular_momentum", 200)
        .function("clebsch_gordan", clebsch, seeds)
        .function("wigner_3j", three_j, seeds)
        .function("wigner_6j", six_j, seeds)
        .function("racah_w", six_j, seeds)
        .function("wigner_9j", nine_j, seeds)
        .function("wigner_small_d", rotation, seeds)
        .function("wigner_big_d", rotation, seeds)
        .function("gaunt", integral, fuzz::integers(0, 30), fuzz::integers(0, 30))
        .function("coupled_momenta", momenta, fuzz::integers(0, 60), fuzz::integers(0, 60))
        .function("lande_factor", lande, fuzz::integers(0, 9), fuzz::integers(0, 9), fuzz::small_rationals())
        .function("ladder_coefficient", clebsch, seeds)
        .law("SignedRoot: make, multiply, sign, square, to_double, to_string", roots, Arbitrary<BigRational>::make(),
             Arbitrary<BigRational>::make(), Arbitrary<BigRational>::make())
        .law("any arguments", any_seed, seeds)
        .run();
}
