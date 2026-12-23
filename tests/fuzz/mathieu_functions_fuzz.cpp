// Fuzz tests for nimblecas.mathieu_functions (Code Policy Rule 76).
// The laws are the symmetries, the pseudoperiod and the secular terms of DLMF 28, and the continuation of
// the radial functions by pi i.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.special;
import nimblecas.mathieu_functions;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

[[maybe_unused]] constexpr Complex kI{0.0, 1.0};
[[maybe_unused]] constexpr double kPi = std::numbers::pi;
auto value(const Result<Complex>& v) -> Complex { return v.value_or(Complex{std::nan("")}); }
// The terms add up to 0, relative to the largest; without a value of one of them there is nothing to compare.
auto cancels(std::initializer_list<Complex> terms, double tolerance, std::string_view what) -> fuzz::Verdict {
    const Complex sum = std::ranges::fold_left(terms, Complex{}, std::plus{});
    const double scale = std::ranges::fold_left(terms, 0.0, [](double m, Complex v) { return std::max(m, std::abs(v)); });
    if (!std::isfinite(std::abs(sum)) || scale > 1e290 || scale < 1e-280) {
        return fuzz::skip();
    }
    return std::abs(sum) <= tolerance * scale ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} for terms of {}", what, std::abs(sum), scale)};
}
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
[[maybe_unused]] auto reciprocal_gamma(Complex z) -> Complex { return value(ball_reciprocal_gamma(WideComplex{z}).rounded()); }
// z^a with the values from above on the cut.
[[maybe_unused]] auto power(Complex z, Complex a) -> Complex { return value(ball_pow(WideComplex{z}, WideComplex{a}).rounded()); }

auto turn(double nu) -> Complex {
    // exp(i pi nu), with the reduction before the product with pi.
    const double rest = std::remainder(nu, 2.0);
    return std::polar(1.0, kPi * rest);
}
// 28.12.2 and 28.12.3, and the characteristic values of nimblecas.special at integers.
auto eigenvalue(double nu, double q) -> fuzz::Verdict {
    const double v = mathieu_lambda(nu, q).value_or(std::nan(""));
    if (std::isnan(v)) {
        return fuzz::skip();
    }
    if (nu != std::round(nu)) {
        return mathieu_lambda(-nu, q) == v && mathieu_lambda(nu, -q) == v ? fuzz::pass() : fuzz::Verdict{"the symmetries"};
    }
    const int n = static_cast<int>(std::abs(nu));
    const auto other = nu < 0.0 ? mathieu_b(n, q) : mathieu_a(n, q);
    return !other || std::abs(*other - v) < 1e-9 * (1.0 + std::abs(v) + std::abs(q)) ? fuzz::pass() : fuzz::Verdict{"the characteristic value"};
}
// 28.12.6, 28.12.8, 28.12.9, 28.12.12 and 28.12.13 for real z.
auto floquet(double nu, double q, double x) -> fuzz::Verdict {
    if (nu == std::round(nu)) {
        nu += 0.5;
    }
    const auto me = [&](double order, double y) { return value(mathieu_me(order, q, y)); };
    const double loss = 1e-14 * (1.0 + std::abs(nu) + std::sqrt(std::abs(q)));
    // Also at x - pi / 2, where me can be much larger than at x.
    const double size = std::abs(me(nu, x)) + std::abs(me(nu, -x)) + std::abs(me(nu, x - 0.5 * kPi));
    const auto near = [&](Complex a, Complex b, std::string_view what) { return std::isnan(std::abs(a - b)) ? fuzz::skip() : std::abs(a - b) <= loss * size ? fuzz::pass() : fuzz::Verdict{std::string{what}}; };
    const auto shift = near(me(nu, x + kPi), turn(nu) * me(nu, x), "the pseudoperiod");
    const auto mirror = near(me(-nu, x), me(nu, -x), "-nu");
    const auto quarter = near(value(mathieu_me(nu, -q, x)), turn(0.5 * nu) * me(nu, x - 0.5 * kPi), "-q");
    const auto sum = near(value(mathieu_ce_of_order(nu, q, x)) + kI * value(mathieu_se_of_order(nu, q, x)), me(nu, x), "ce + i se");
    return both(both(shift, mirror), both(quarter, sum));
}
// f(z + pi) - (-1)^n f(z) = (-1)^n pi C w(z) for the secular solution f of the periodic solution w, with one C.
template <class F, class W>
auto secular(F f, W w, std::int64_t order, double q, double x, double y) -> fuzz::Verdict {
    const int n = static_cast<int>(order);
    const double sign = n % 2 == 0 ? 1.0 : -1.0;
    const auto change = [&](double z) { return value(f(n, q, z + kPi)) - sign * value(f(n, q, z)); };
    const auto at = [&](double z) { return value(w(static_cast<double>(n), q, z)); };
    return cancels({change(x) * at(y), -change(y) * at(x), 1e-3 * value(f(n, q, x)) * at(y)}, 1.0, "") == fuzz::skip()
               ? fuzz::skip()
               : std::abs(change(x) * at(y) - change(y) * at(x)) <= 1e-12 * (1.0 + std::abs(q)) * (1.0 + std::abs(value(f(n, q, x))) + std::abs(value(f(n, q, y))) + std::abs(change(x)) + std::abs(change(y))) * (1.0 + std::abs(at(x)) + std::abs(at(y)))
                   ? fuzz::pass()
                   : fuzz::Verdict{"the secular term"};
}
// 28.20.3 to 28.20.7.
template <class F, class G>
auto rotated(F modified, G plain, double nu, double q, Complex z, Complex factor, Complex turned) -> fuzz::Verdict {
    const auto a = modified(nu, q, z);
    const auto b = plain(nu, q, turned);
    if (!a || !b) {
        return fuzz::skip();
    }
    return std::abs(*a - factor * *b) <= 1e-15 * std::abs(*a) ? fuzz::pass() : fuzz::Verdict{"the rotation"};
}
// Continuation of the functions of 2 h cosh z by z -> z + pi i, as for J, Y, H^(1) and H^(2): 10.11.
auto continued(double nu, double h, Complex z) -> fuzz::Verdict {
    const Complex up = z + kI * kPi;
    const auto all = [&](Complex w) { return std::array{value(mathieu_m(1, nu, h, w)), value(mathieu_m(2, nu, h, w))}; };
    const auto [j, y] = all(z);
    const auto [j_up, y_up] = all(up);
    const Complex h1 = value(mathieu_m(3, nu, h, z));
    const Complex e = turn(nu);
    const double size = (std::abs(j) + std::abs(y)) * (1.0 + h * std::cosh(z.real()) + std::abs(nu));
    if (!(size < 1e290)) {
        return fuzz::skip();
    }
    const auto near = [&](Complex a, std::string_view what) { return std::abs(a) <= 1e-14 * size ? fuzz::pass() : fuzz::Verdict{std::string{what}}; };
    return both(both(near(j_up - e * j, "M^(1)"), near(y_up - std::conj(e) * y - 2.0 * kI * e.real() * j, "M^(2)")),
                both(near(h1 - j - kI * y, "M^(3)"), both(near(value(mathieu_m(4, nu, h, z)) - j + kI * y, "M^(4)"), nu == std::round(nu) ? fuzz::pass() : near(value(mathieu_m(3, -nu, h, z)) - e * h1, "-nu"))));
}
auto integer_radial(int kind, std::int64_t order, double h, Complex z) -> fuzz::Verdict {
    const int n = static_cast<int>(order);
    const double sign = n % 2 == 0 ? 1.0 : -1.0;
    const auto mc = mathieu_mc(kind, n, h, z);
    const auto ms = mathieu_ms(kind, n, h, z);
    const bool same = mathieu_m(kind, n, h, z) == mc && (!ms || value(mathieu_m(kind, -n, h, z)) == sign * *ms);
    return same ? continued(sign > 0.0 ? n : -n, h, z) : fuzz::Verdict{"M of an integer order"};
}
// 10.34.1 and 10.34.2 for z -> z + pi i.
template <class I, class K>
auto exponential(I first, K second, std::int64_t order, double h, Complex z) -> fuzz::Verdict {
    const int n = static_cast<int>(order);
    const double sign = n % 2 == 0 ? 1.0 : -1.0;
    const Complex up = z + kI * kPi;
    const Complex i = value(first(n, h, z));
    const Complex k = value(second(n, h, z));
    const double size = (std::abs(i) + std::abs(k)) * (1.0 + h * std::cosh(z.real()) + n);
    if (!(size < 1e290)) {
        return fuzz::skip();
    }
    const auto near = [&](Complex a, std::string_view what) { return std::abs(a) <= 1e-14 * size ? fuzz::pass() : fuzz::Verdict{std::string{what}}; };
    return both(near(value(first(n, h, up)) - sign * i, "I"), near(value(second(n, h, up)) - sign * k + kI * kPi * i, "K"));
}
// 28.22.1 to 28.22.4 at z = 0, where the second kind of the sines is -(2 / pi)^(1/2) g (28.22.11).
auto joining(std::int64_t order, double h) -> fuzz::Verdict {
    const int n = static_cast<int>(order);
    const double root = std::sqrt(2.0 / kPi);
    const double ge = mathieu_joining_ge(n, h).value_or(std::nan(""));
    const double go = mathieu_joining_go(n, h).value_or(std::nan(""));
    const double fe = mathieu_joining_fe(n, h).value_or(std::nan(""));
    const Complex one = value(mathieu_mc(1, n, h, 0.0));
    const Complex two = value(mathieu_mc(2, n, h, 0.0));
    const auto even = both(cancels({ge * one, -root}, 1e-14, "g_e"), cancels({fe * root, ge * two}, 1e-14, "f_e"));
    const auto odd = cancels({value(mathieu_ms(2, n, h, 0.0)), root * go}, 1e-14, "g_o");
    // f_o from Ms^(2) near 0: Ms^(2)(z) + Ms^(2)(-z) = 2 Ms^(2)(0) C(z), and the odd part is f_o Ms^(1)(z).
    const double fo = mathieu_joining_fo(n, h).value_or(std::nan(""));
    const Complex up = value(mathieu_ms(2, n, h, 0.25));
    const Complex down = value(mathieu_ms(2, n, h, -0.25));
    const Complex first = value(mathieu_ms(1, n, h, 0.25));
    const auto last = std::abs(up) + std::abs(down) < 1e280 && std::isfinite(fo) ? (std::abs(up - down + 2.0 * fo * first) <= 1e-14 * (std::abs(up) + std::abs(down)) ? fuzz::pass() : fuzz::Verdict{"f_o"}) : fuzz::skip();
    return both(both(even, odd), last);
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto nu = fuzz::mixed(grid(500), fuzz::mapped(fuzz::integers(-7, 7), [](std::int64_t n) { return static_cast<double>(n); }), 0.3);
    const auto q = fuzz::mixed(grid(1000), grid(64), 0.4);
    const auto x = grid(200);
    const auto n = fuzz::integers(1, 9);
    const auto h = fuzz::mapped(fuzz::integers(1, 200), [](std::int64_t k) { return static_cast<double>(k) / 64.0; });
    const auto z = fuzz::complex_of(grid(100), grid(100));
    const auto wild = fuzz::mixed(grid(300), fuzz::any_real(), 0.4);
    const auto wild_z = fuzz::mixed(z, any, 0.3);
    const auto order_or_not = fuzz::mixed(fuzz::integers(-2, 12), fuzz::integers(-2, 320), 0.3);
    const auto kind = fuzz::integers(1, 4);
    return fuzz::Suite("fuzz: nimblecas.mathieu_functions", 12)
        .function("mathieu_lambda", eigenvalue, nu, q)
        .function("mathieu_me", floquet, nu, q, x)
        .function("mathieu_ce_of_order", floquet, nu, q, x)
        .function("mathieu_se_of_order", floquet, nu, q, x)
        .function("mathieu_fe", [](std::int64_t k, double p, double a, double b) { return secular(mathieu_fe, mathieu_ce_of_order, k, p, a, b); }, n, q, x, x)
        .function("mathieu_ge", [](std::int64_t k, double p, double a, double b) { return secular(mathieu_ge, mathieu_se_of_order, k, p, a, b); }, n, q, x, x)
        .function("mathieu_modified_ce", [](double v, double p, Complex w) { return rotated(mathieu_modified_ce, mathieu_ce_of_order, v, p, w, 1.0, kI * w); }, nu, q, z)
        .function("mathieu_modified_se", [](double v, double p, Complex w) { return rotated(mathieu_modified_se, mathieu_se_of_order, v, p, w, -kI, kI * w); }, nu, q, z)
        .function("mathieu_modified_me", [](double v, double p, Complex w) { return rotated(mathieu_modified_me, mathieu_me, v, p, w, 1.0, -kI * w); }, nu, q, z)
        .function("mathieu_modified_fe", [](std::int64_t k, double p, Complex w) { return rotated(mathieu_modified_fe, mathieu_fe, static_cast<double>(k), p, w, -kI, kI * w); }, n, q, z)
        .function("mathieu_modified_ge", [](std::int64_t k, double p, Complex w) { return rotated(mathieu_modified_ge, mathieu_ge, static_cast<double>(k), p, w, 1.0, kI * w); }, n, q, z)
        .function("mathieu_m", [](double v, double a, Complex w) { return continued(v == std::round(v) ? v + 0.25 : v, a, w); }, grid(300), h, z)
        .function("mathieu_mc", [](std::int64_t j, std::int64_t k, double a, Complex w) { return integer_radial(static_cast<int>(j), 2 * k, a, w); }, kind, fuzz::integers(0, 4), h, z)
        .function("mathieu_ms", [](std::int64_t j, std::int64_t k, double a, Complex w) { return integer_radial(static_cast<int>(j), 2 * k - 1, a, w); }, kind, fuzz::integers(1, 4), h, z)
        .function("mathieu_ie", [](std::int64_t k, double a, Complex w) { return exponential(mathieu_ie, mathieu_ke, k, a, w); }, n, h, z)
        .function("mathieu_io", [](std::int64_t k, double a, Complex w) { return exponential(mathieu_io, mathieu_ko, k, a, w); }, n, h, z)
        .function("mathieu_ke", [](std::int64_t k, double a, Complex w) { return exponential(mathieu_ie, mathieu_ke, k, a, w); }, fuzz::integers(0, 9), h, z)
        .function("mathieu_ko", [](std::int64_t k, double a, Complex w) { return exponential(mathieu_io, mathieu_ko, k, a, w); }, n, h, z)
        .function("mathieu_joining_ge", joining, n, h)
        .function("mathieu_joining_go", joining, n, h)
        .function("mathieu_joining_fe", joining, n, h)
        .function("mathieu_joining_fo", joining, n, h)
        .function("mathieu_lambda", mathieu_lambda, wild, wild)
        .function("mathieu_me", mathieu_me, wild, wild, wild_z)
        .function("mathieu_ce_of_order", mathieu_ce_of_order, wild, wild, wild_z)
        .function("mathieu_se_of_order", mathieu_se_of_order, wild, wild, wild_z)
        .function("mathieu_fe", mathieu_fe, order_or_not, wild, wild_z)
        .function("mathieu_ge", mathieu_ge, order_or_not, wild, wild_z)
        .function("mathieu_modified_ce", mathieu_modified_ce, wild, wild, wild_z)
        .function("mathieu_modified_se", mathieu_modified_se, wild, wild, wild_z)
        .function("mathieu_modified_me", mathieu_modified_me, wild, wild, wild_z)
        .function("mathieu_modified_fe", mathieu_modified_fe, order_or_not, wild, wild_z)
        .function("mathieu_modified_ge", mathieu_modified_ge, order_or_not, wild, wild_z)
        .function("mathieu_m", mathieu_m, fuzz::integers(0, 5), wild, wild, wild_z)
        .function("mathieu_mc", mathieu_mc, fuzz::integers(0, 5), fuzz::integers(-2, 40), wild, wild_z)
        .function("mathieu_ms", mathieu_ms, fuzz::integers(0, 5), fuzz::integers(-2, 40), wild, wild_z)
        .function("mathieu_ie", mathieu_ie, fuzz::integers(-2, 40), wild, wild_z)
        .function("mathieu_io", mathieu_io, fuzz::integers(-2, 40), wild, wild_z)
        .function("mathieu_ke", mathieu_ke, fuzz::integers(-2, 40), wild, wild_z)
        .function("mathieu_ko", mathieu_ko, fuzz::integers(-2, 40), wild, wild_z)
        .function("mathieu_joining_ge", mathieu_joining_ge, fuzz::integers(-2, 40), wild)
        .function("mathieu_joining_go", mathieu_joining_go, fuzz::integers(-2, 40), wild)
        .function("mathieu_joining_fe", mathieu_joining_fe, fuzz::integers(-2, 40), wild)
        .function("mathieu_joining_fo", mathieu_joining_fo, fuzz::integers(-2, 40), wild)
        .run();
}
