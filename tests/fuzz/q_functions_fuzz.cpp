// Fuzz tests for nimblecas.q_functions (Code Policy Rule 76).
// The laws are functional equations, summation and transformation formulas of DLMF 5.18 and 17; the
// implementation adds or multiplies the terms of the definitions.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.q_functions;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

const Complex kNone{std::nan(""), 0.0};
using Function = Result<Complex>;

auto or_none(const Function& v) -> Complex { return v.value_or(kNone); }
auto close(Complex a, Complex b, double tolerance, double floor = 0.0) -> bool {
    return std::abs(a - b) <= tolerance * std::max({std::abs(a), std::abs(b), floor});
}
auto verdict(bool holds, std::string_view what) -> fuzz::Verdict { return holds ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto infinite(Complex a, Complex q) -> Complex { return or_none(q_pochhammer_infinite(a, q)); }
// The distance of a q^k from 1 for k = 0, 1, ..: products lose that many digits when a is rounded.
auto margin(Complex a, Complex q) -> double {
    double least = 1.0;
    for (int k = 0; k < 2000 && std::abs(a) > 1e-3; ++k) {
        least = std::min(least, std::abs(1.0 - a));
        a *= q;
    }
    return least;
}
auto phi(std::vector<Complex> a, std::vector<Complex> b, Complex q, Complex z) -> Complex { return or_none(basic_hypergeometric(a, b, q, z)); }

auto finite_factorials(Complex a, Complex q, std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    if (std::abs(q) < 0.05) {
        return fuzz::skip();
    }
    const Complex moved = a * std::pow(q, static_cast<double>(m));
    const auto whole = q_pochhammer(a, q, m + n);
    const auto first = q_pochhammer(a, q, m);
    const auto rest = q_pochhammer(moved, q, n);
    // Near a zero of one of the factors 1 - moved q^k the rounding of `moved` counts.
    double least = std::min(margin(moved, q), margin(moved / std::pow(q, 12.0), q));
    for (const int k : std::views::iota(-7, 8)) {
        least = std::min(least, std::abs(1.0 - moved * std::pow(q, static_cast<double>(k))));
    }
    if (!whole || !first || !rest || least < 1e-6 || std::abs(*rest) > 1e150 || std::abs(*first) > 1e150) {
        return fuzz::skip();
    }
    if (!close(*whole, *first * *rest, 1e-13 / least)) {
        return "(a; q)_(m + n)";
    }
    return verdict(m < 0 || std::abs(q) > 0.9 || margin(a, q) < 1e-6 || close(infinite(a, q), *first * infinite(moved, q), 1e-13 / least), "the infinite product");
}
auto infinite_products(Complex a, Complex q) -> fuzz::Verdict {
    const double least = std::min({margin(a, q), margin(-a, q), margin(a * a, q * q)});
    if (least < 1e-8) {
        return fuzz::skip();
    }
    if (!close(infinite(a, q), (1.0 - a) * infinite(a * q, q), 1e-14 / least)) {
        return "the first factor";
    }
    return verdict(close(infinite(a * a, q * q), infinite(a, q) * infinite(-a, q), 1e-13 / least), "(a^2; q^2)");
}
auto gamma(Complex z, double q) -> fuzz::Verdict {
    const auto g = [&](Complex w, double base) { return or_none(q_gamma(w, base)); };
    const Complex bracket = (1.0 - std::pow(Complex{q}, z)) / (1.0 - q);
    const double least = std::min(1.0, std::abs(z - std::round(z.real())));
    if (least < 1e-6 || std::abs(2.0 * z - std::round(2.0 * z.real())) < 1e-6) {
        return fuzz::skip();
    }
    // 5.18.5, and the duplication formula of Legendre in base q^2.
    if (!close(g(z + 1.0, q), bracket * g(z, q), 1e-12 / least / (1.0 - q))) {
        return "Gamma(z + 1)";
    }
    const double base = q * q;
    const Complex left = g(z, base) * g(z + 0.5, base) * std::pow(Complex{1.0 + q}, 2.0 * z - 1.0);
    return verdict(close(left, g(2.0 * z, q) * g(0.5, base), 1e-11 / least / (1.0 - q)), "the duplication");
}
// (e^w - 1) without a loss for small w.
auto exponential_less_one(Complex w) -> Complex { return 2.0 * std::exp(0.5 * w) * std::sinh(0.5 * w); }
// 5.18.5 for q = 1 - 2^-e.
auto gamma_near_one(Complex z, std::int64_t e) -> fuzz::Verdict {
    const double small = std::exp2(-static_cast<double>(e));
    const double q = 1.0 - small;
    const auto here = q_gamma(z, q);
    const auto next = q_gamma(z + 1.0, q);
    const double log = std::log1p(-small);
    return here && next ? verdict(close(*next, exponential_less_one(z * log) / std::expm1(log) * *here, 1e-14), "Gamma(z + 1) near q = 1") : fuzz::skip();
}
// q beta_n(x + 1) - beta_n(x) = n q^x [x]^(n - 1) - (1 - q) [x]^n with [x] = (1 - q^x) / (1 - q), from the sums over r of 17.3.7.
auto bernoulli(std::int64_t n, Complex x, double q) -> fuzz::Verdict {
    const auto here = q_bernoulli(n, x, q);
    const auto next = q_bernoulli(n, x + 1.0, q);
    if (!here || !next) {
        return fuzz::skip();
    }
    const Complex log = x * std::log(q);
    const Complex bracket = q == 1.0 ? x : exponential_less_one(log) / (q - 1.0);
    const auto power = [&](std::int64_t k) { return k < 0 ? Complex{} : k == 0 ? Complex{1.0} : std::pow(bracket, static_cast<double>(k)); };
    const Complex first = static_cast<double>(n) * std::exp(log) * power(n - 1);
    const Complex second = (1.0 - q) * power(n);
    const double size = std::abs(first) + std::abs(second) + std::abs(q * *next) + std::abs(*here);
    return verdict(close(q * *next - *here, first - second, 1e-13 * (1.0 + static_cast<double>(n)), size), "the difference");
}
auto beta(Complex a, Complex b, double q) -> fuzz::Verdict {
    const auto v = q_beta(a, b, q);
    const auto g = [&](Complex w) { return q_gamma(w, q); };
    if (!v || !g(a) || !g(b) || !g(a + b)) {
        return fuzz::skip();
    }
    const Complex s = a + b;
    const double least = std::min(1.0, std::abs(s - std::round(s.real())));
    // 5.18.11, and symmetry.
    return verdict(close(*v * *g(s), *g(a) * *g(b), 1e-13 * (1.0 + std::abs(s)) / std::max(least, 1e-300)) && close(*v, or_none(q_beta(b, a, q)), 1e-15), "B(a, b)");
}
auto exponentials(Complex x, Complex q) -> fuzz::Verdict {
    const auto small = small_q_exponential(x, q);
    const auto big = big_q_exponential(x, q);
    const double least = std::min(margin((1.0 - q) * x, q), margin((q - 1.0) * x, q));
    if (least < 1e-6 || !small || !big) {
        return fuzz::skip();
    }
    if (!close(*small * or_none(big_q_exponential(-x, q)), 1.0, 1e-15)) {
        return "e(x) E(-x) = 1";
    }
    // The q-derivatives: D e = e and D E = E(qx).
    const double size = (std::abs(*small) + std::abs(*big)) * (1.0 + std::abs(x)) / least;
    return verdict(close(*small - or_none(small_q_exponential(q * x, q)), (1.0 - q) * x * *small, 1e-13, size) &&
                       close(*big - or_none(big_q_exponential(q * x, q)), (1.0 - q) * x * or_none(big_q_exponential(q * x, q)), 1e-13, size),
                   "the q-derivative");
}
auto trigonometric(Complex x, Complex q) -> fuzz::Verdict {
    const Complex i{0.0, 1.0};
    // e_q(ix) and e_q(-ix) have their poles at the zeros of E_q.
    const bool pole = big_q_exponential(i * x, q) == Complex{} || big_q_exponential(-i * x, q) == Complex{};
    return zip_results(small_q_sine(x, q), small_q_cosine(x, q), big_q_sine(x, q), big_q_cosine(x, q))
        .transform([&](const auto& values) {
            const auto& [s, c, big_s, big_c] = values;
            const double size = (std::abs(s) + std::abs(c)) * (std::abs(big_s) + std::abs(big_c));
            return verdict(!pole && close(s * big_s + c * big_c, 1.0, 1e-14, size) && close(s * big_c, c * big_s, 1e-14, size) &&
                               close(c + i * s, or_none(small_q_exponential(i * x, q)), 1e-14, std::abs(c) + std::abs(s)) &&
                               close(big_c + i * big_s, or_none(big_q_exponential(i * x, q)), 1e-14, std::abs(big_c) + std::abs(big_s)),
                           "17.3.3 - 17.3.6");
        })
        .value_or(verdict(pole, "no value"));
}
// The q-binomial theorem 17.5.2 at every z, and Heine's transformation 17.9.1, whose right side converges
// for |b| < 1.
auto heine(Complex a, Complex b, Complex c, Complex q, Complex z) -> fuzz::Verdict {
    const double least = std::min({margin(c, q), margin(z, q), margin(a * z, q), margin(b, q)});
    if (least < 1e-3 || std::abs(b) > 0.9 || std::abs(b) < 1e-3) {
        return fuzz::skip();
    }
    if (!close(phi({a}, {}, q, z), infinite(a * z, q) / infinite(z, q), 1e-13 / least)) {
        return "the q-binomial theorem";
    }
    const auto left = basic_hypergeometric(std::array{a, b}, std::array{c}, q, z);
    const auto right = basic_hypergeometric(std::array{c / b, z}, std::array{a * z}, q, b);
    if (!left || !right) {
        return fuzz::skip();
    }
    // The sizes of the terms on both sides bound the effect of rounding the parameters.
    const Complex front = infinite(b, q) * infinite(a * z, q) / (infinite(c, q) * infinite(z, q));
    const double size = std::abs(front) * std::abs(phi({-std::abs(c / b), -std::abs(z)}, {-std::abs(a * z)}, std::abs(q), std::abs(b)));
    return verdict(close(*left, front * *right, 1e-12 / (least * least), 1e2 * size / least), "Heine's transformation");
}
// The q-difference equation of 3 phi 2 joins the values at z, qz, q^2 z, q^3 z.
auto difference(Complex a, Complex b, Complex c, Complex d, Complex q, Complex z) -> fuzz::Verdict {
    if (std::abs(q) < 0.05 || std::min({margin(c, q), margin(d, q), margin(z, q)}) < 1e-2) {
        return fuzz::skip();
    }
    // prod (1 - (d_j / q) T)(1 - T) f = z prod (1 - a_i T) f, T f(z) = f(qz).
    const auto expanded = [](Complex x, Complex y, Complex w) { return std::array{Complex{1.0}, -(x + y + w), x * y + x * w + y * w, -x * y * w}; };
    const Complex e{0.5, 0.25};
    const auto left = expanded(c / q, d / q, 1.0);
    const auto right = expanded(a, b, e);
    Complex sum;
    double size = 0.0;
    Complex at = z;
    for (const auto& [l, r] : std::views::zip(left, right)) {
        const auto f = basic_hypergeometric(std::array{a, b, e}, std::array{c, d}, q, at);
        if (!f) {
            return fuzz::skip();
        }
        sum += (l - z * r) * *f;
        size += (std::abs(l) + std::abs(z * r)) * std::abs(*f) * (1.0 + std::abs(*f));
        at *= q;
    }
    return verdict(std::abs(sum) <= 1e-10 * size, "the q-difference equation");
}
auto inverted(Complex a, Complex b, Complex c, Complex q, Complex z) -> fuzz::Verdict {
    // 17.4.1 in the base 1/q.
    if (std::min({std::abs(a), std::abs(b), std::abs(c), std::abs(q)}) < 0.05) {
        return fuzz::skip();
    }
    const auto left = basic_hypergeometric(std::array{a, b}, std::array{c}, 1.0 / q, z);
    const Complex argument = z * a * b / c * q;
    const auto right = basic_hypergeometric(std::array{1.0 / a, 1.0 / b}, std::array{1.0 / c}, q, argument);
    const double least = std::min(margin(1.0 / c, q), margin(argument, q));
    if (!left || !right || least < 1e-3) {
        return fuzz::skip();
    }
    return verdict(close(*left, *right, 1e-11 / (least * least), 1.0), "the base 1/q");
}
// 17.6.2, 17.6.3 and the reversal of the q-binomial theorem.
auto finite_sums(std::int64_t n, Complex b, Complex c, Complex q) -> fuzz::Verdict {
    const double least = margin(c, q);
    if (std::abs(q) < 0.3 || std::abs(b) < 0.1 || least < 1e-3) {
        return fuzz::skip();
    }
    const auto sum = terminating_basic_hypergeometric(n, std::array{b}, std::array{c}, q, q);
    const auto top = q_pochhammer(c / b, q, n);
    const auto bottom = q_pochhammer(c, q, n);
    const double order = static_cast<double>(n);
    if (!sum || !top || !bottom) {
        return "no value";
    }
    // The loss of digits in the rounded c / b.
    const double loss = 1e-13 * std::pow(std::max(std::abs(q), 1.0 / std::abs(q)), order) / (least * std::max(1e-8, margin(c / b, q)));
    // The sum is 0 for b = c, where the rounded c / b leaves a rest.
    const Complex size = std::pow(b, order) / *bottom;
    if (!close(*sum, *top * size, loss, std::abs(size))) {
        return "Vandermonde's sum";
    }
    const auto power = terminating_basic_hypergeometric(n, {}, {}, q, c);
    const auto product = q_pochhammer(c * std::pow(q, -order), q, n);
    return verdict(power && product && close(*power, *product, 1e-12 / std::max(1e-10, margin(c * std::pow(q, -order), q))), "the q-binomial theorem");
}
// Ramanujan's sum 17.8.2.
auto ramanujan(Complex a, Complex b, Complex q, Complex z) -> fuzz::Verdict {
    const auto sum = bilateral_basic_hypergeometric(std::array{a}, std::array{b}, q, z);
    if (!sum || std::abs(q) < 0.02) {
        return fuzz::skip();
    }
    const std::array bottoms{b, q / a, z, b / (a * z)};
    const std::array tops{q, b / a, a * z, q / (a * z)};
    Complex want = 1.0;
    double least = 1.0;
    double size = 1.0;
    // Every factor 1 - x q^k with a large x q^k takes over the relative error of x.
    const auto factors = [&](Complex x) { return 1.0 + std::max(0.0, std::log(std::abs(x) + 1e-300) / -std::log(std::abs(q))); };
    for (const auto& [x, y] : std::views::zip(tops, bottoms)) {
        want *= infinite(x, q) / infinite(y, q);
        least = std::min({least, margin(y, q), margin(x, q)});
        size += factors(x) + factors(y);
    }
    // The products alone may be out of range.
    return least < 1e-4 || !std::isfinite(std::abs(want)) ? fuzz::skip() : verdict(close(*sum, want, 1e-13 * size / least), "Ramanujan's sum");
}

// --- Appell --------------------------------------------------------------------------------

// A factor (p; q)_N gives (1 - p) F(pq; x, y) = F(p; x, y) - p F(p; .., ..), where the arguments that N counts
// get a factor q; for a lower parameter p and p / q change places.
template <class F>
auto contiguous(F f, Complex p, Complex q, bool upper) -> bool {
    const Complex low = upper ? p : p / q;
    const Function plain = f(p, false);
    const Function turned = f(p, true);
    const Function next = f(upper ? p * q : low, false);
    if (!plain || !turned || !next) {
        return true;
    }
    const double size = (std::abs(*plain) + std::abs(low * *turned) + 1.0) * (1.0 + std::norm(*plain)) / std::abs(q);
    return close((1.0 - low) * *next, *plain - low * *turned, 1e-11, size * (1.0 + std::norm(*next)));
}
auto away(std::initializer_list<Complex> lower, Complex q) -> bool {
    return std::abs(q) > 0.05 && std::ranges::all_of(lower, [&](Complex c) { return margin(c, q) > 0.05 && margin(c / q, q) > 0.05; });
}
auto appell_1(Complex a, Complex b, Complex b2, Complex c, std::array<Complex, 3> at) -> fuzz::Verdict {
    const auto& [q, x, y] = at;
    if (!away({c}, q)) {
        return fuzz::skip();
    }
    const auto v = q_appell_1(a, b, b2, c, q, x, y);
    if (!v) {
        return "no value";
    }
    // 17.11.1, whose right side converges for |a| < 1.
    if (std::abs(a) < 0.9 && std::abs(a) > 0.05 && std::min({margin(b * x, q), margin(b2 * y, q), margin(x, q), margin(y, q)}) > 0.02) {
        const Complex front = infinite(a, q) * infinite(b * x, q) * infinite(b2 * y, q) / (infinite(c, q) * infinite(x, q) * infinite(y, q));
        const Complex sum = phi({c / a, x, y}, {b * x, b2 * y}, q, a);
        const double size = std::abs(front) * (1.0 + std::norm(sum)) * 1e3;
        if (std::isfinite(std::abs(sum)) && !close(*v, front * sum, 1e-11, size)) {
            return "17.11.1";
        }
    }
    return verdict(contiguous([&](Complex p, bool t) { return q_appell_1(p, b, b2, c, q, t ? q * x : x, t ? q * y : y); }, a, q, true) &&
                       contiguous([&](Complex p, bool t) { return q_appell_1(a, p, b2, c, q, t ? q * x : x, y); }, b, q, true) &&
                       contiguous([&](Complex p, bool t) { return q_appell_1(a, b, b2, p, q, t ? q * x : x, t ? q * y : y); }, c, q, false),
                   "a contiguous relation");
}
// At y = 0 they are 2 phi 1.
auto single(const Function& v, Complex a, Complex b, Complex c, Complex q, Complex x) -> bool {
    return v && close(*v, phi({a, b}, {c}, q, x), 1e-14, 1.0);
}
auto appell_2(Complex a, Complex b, Complex b2, Complex c, Complex c2, std::array<Complex, 3> at) -> fuzz::Verdict {
    const auto& [q, x, y] = at;
    if (!away({c, c2}, q)) {
        return fuzz::skip();
    }
    if (!single(q_appell_2(a, b, b2, c, c2, q, x, 0.0), a, b, c, q, x)) {
        return "y = 0";
    }
    const auto swapped = q_appell_2(a, b2, b, c2, c, q, y, x);
    const auto v = q_appell_2(a, b, b2, c, c2, q, x, y);
    if (v.has_value() != swapped.has_value() || (v && !close(*v, *swapped, 1e-14))) {
        return "the exchange of x and y";
    }
    return verdict(contiguous([&](Complex p, bool t) { return q_appell_2(p, b, b2, c, c2, q, t ? q * x : x, t ? q * y : y); }, a, q, true) &&
                       contiguous([&](Complex p, bool t) { return q_appell_2(a, b, p, c, c2, q, x, t ? q * y : y); }, b2, q, true) &&
                       contiguous([&](Complex p, bool t) { return q_appell_2(a, b, b2, p, c2, q, t ? q * x : x, y); }, c, q, false),
                   "a contiguous relation");
}
auto appell_3(Complex a, Complex a2, Complex b, Complex b2, Complex c, std::array<Complex, 3> at) -> fuzz::Verdict {
    const auto& [q, x, y] = at;
    if (!away({c}, q)) {
        return fuzz::skip();
    }
    if (!single(q_appell_3(a, a2, b, b2, c, q, x, 0.0), a, b, c, q, x) || !single(q_appell_3(a, a2, b, b2, c, q, 0.0, y), a2, b2, c, q, y)) {
        return "y = 0";
    }
    return verdict(contiguous([&](Complex p, bool t) { return q_appell_3(p, a2, b, b2, c, q, t ? q * x : x, y); }, a, q, true) &&
                       contiguous([&](Complex p, bool t) { return q_appell_3(a, a2, b, p, c, q, x, t ? q * y : y); }, b2, q, true) &&
                       contiguous([&](Complex p, bool t) { return q_appell_3(a, a2, b, b2, p, q, t ? q * x : x, t ? q * y : y); }, c, q, false),
                   "a contiguous relation");
}
auto appell_4(Complex a, Complex b, Complex c, Complex c2, std::array<Complex, 3> at) -> fuzz::Verdict {
    const auto& [q, x, y] = at;
    if (!away({c, c2}, q)) {
        return fuzz::skip();
    }
    if (!single(q_appell_4(a, b, c, c2, q, x, 0.0), a, b, c, q, x)) {
        return "y = 0";
    }
    return verdict(contiguous([&](Complex p, bool t) { return q_appell_4(p, b, c, c2, q, t ? q * x : x, t ? q * y : y); }, a, q, true) &&
                       contiguous([&](Complex p, bool t) { return q_appell_4(a, b, c, p, q, x, t ? q * y : y); }, c2, q, false),
                   "a contiguous relation");
}
// One contiguous relation or an exchange for |x| or |y| near 1.
auto appell_near_one(std::int64_t law, Complex a, Complex b, Complex b2, Complex c, Complex c2, std::array<Complex, 3> at) -> fuzz::Verdict {
    const auto& [q, x, y] = at;
    if (!away({c, c2}, q)) {
        return fuzz::skip();
    }
    const auto same = [](const Result<Complex>& u, const Result<Complex>& v) { return u.has_value() == v.has_value() && (!u || close(*u, *v, 1e-14)); };
    switch (law) {
        case 0: return verdict(contiguous([&](Complex p, bool t) { return q_appell_2(p, b, b2, c, c2, q, t ? q * x : x, t ? q * y : y); }, a, q, true), "a of 2");
        case 1: return verdict(contiguous([&](Complex p, bool t) { return q_appell_2(a, b, b2, p, c2, q, t ? q * x : x, y); }, c, q, false), "c of 2");
        case 2: return verdict(same(q_appell_2(a, b, b2, c, c2, q, x, y), q_appell_2(a, b2, b, c2, c, q, y, x)), "the exchange in 2");
        case 3: return verdict(contiguous([&](Complex p, bool t) { return q_appell_3(p, b, b2, c2, c, q, t ? q * x : x, y); }, a, q, true), "a of 3");
        case 4: return verdict(contiguous([&](Complex p, bool t) { return q_appell_3(a, b, b2, c2, p, q, t ? q * x : x, t ? q * y : y); }, c, q, false), "c of 3");
        case 5: return verdict(contiguous([&](Complex p, bool t) { return q_appell_4(p, b, c, c2, q, t ? q * x : x, t ? q * y : y); }, a, q, true), "a of 4");
        default: return verdict(same(q_appell_4(a, b, c, c2, q, x, y), q_appell_4(b, a, c2, c, q, y, x)), "the exchange in 4");
    }
}

}  // namespace

auto main() -> int {
    const auto disk = [](double radius) {
        return fuzz::mapped(fuzz::complex_of(fuzz::reals(0.0, 1.0), fuzz::reals(-3.2, 3.2)), [radius](Complex v) { return std::polar(radius * v.real(), v.imag()); });
    };
    const auto a = disk(2.0);
    const auto q = fuzz::mixed(disk(0.95), fuzz::complex_of(fuzz::reals(0.1, 0.97), fuzz::reals(0.0, 0.0)), 0.5);
    const auto real = fuzz::reals(0.05, 0.98);
    const auto wide = fuzz::complex_of(fuzz::reals(-4.0, 4.0), fuzz::reals(-3.0, 3.0));
    const auto appell = fuzz::mapped(fuzz::vectors_of(disk(0.5), 3, 3), [](const std::vector<Complex>& v) {
        return std::array<Complex, 3>{v.front() * 1.6, v.at(1), v.back()};
    });
    const auto outer = fuzz::mapped(fuzz::vectors_of(disk(1.0), 3, 3), [](const std::vector<Complex>& v) {
        const auto edge = [](Complex z) { return z == Complex{} ? z : z / std::abs(z) * (0.6 + 0.39 * std::abs(z)); };
        return std::array<Complex, 3>{v.front() * 0.9, edge(v.at(1)), edge(v.back())};
    });
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto order = fuzz::integers(-6, 6);
    return fuzz::Suite("fuzz: nimblecas.q_functions", 80)
        .function("q_pochhammer", finite_factorials, a, fuzz::mixed(q, a, 0.3), order, order)
        .function("q_pochhammer", q_pochhammer, fuzz::mixed(a, any, 0.3), fuzz::mixed(q, any, 0.3), fuzz::mixed(order, fuzz::Arbitrary<std::int64_t>::make(), 0.2))
        .function("q_pochhammer_infinite", infinite_products, a, q)
        .function("q_pochhammer_infinite", q_pochhammer_infinite, fuzz::mixed(a, any, 0.3), fuzz::mixed(q, any, 0.2))
        .function("q_gamma", gamma, wide, real)
        .function("q_gamma", q_gamma, fuzz::mixed(wide, any, 0.3), fuzz::mixed(real, fuzz::any_real(), 0.2))
        .function("q_beta", beta, wide, wide, real)
        .function("q_gamma", gamma_near_one, fuzz::mapped(wide, [](Complex z) { return Complex{std::round(z.real() * 512.0) / 512.0, z.imag()}; }), fuzz::integers(14, 50))
        .function("q_bernoulli", bernoulli, fuzz::integers(0, 12), fuzz::mapped(wide, [](Complex z) { return Complex{std::round(z.real() * 512.0) / 512.0, z.imag()}; }), fuzz::mixed(fuzz::mixed(real, fuzz::reals(1.0, 1.0), 0.1), fuzz::reals(0.999, 1.5), 0.4))
        .function("q_bernoulli", q_bernoulli, fuzz::Arbitrary<std::int64_t>::make(), any, fuzz::any_real())
        .function("q_appell_2", appell_near_one, fuzz::integers(0, 6), a, a, a, a, a, outer)
        .function("small_q_exponential", exponentials, wide, q)
        .function("big_q_exponential", exponentials, wide, q)
        .function("small_q_sine", trigonometric, wide, q)
        .function("small_q_cosine", trigonometric, wide, q)
        .function("big_q_sine", trigonometric, wide, q)
        .function("big_q_cosine", trigonometric, wide, q)
        .function("basic_hypergeometric", heine, a, a, a, q, a)
        .function("basic_hypergeometric", difference, a, a, a, a, disk(0.9), a)
        .function("basic_hypergeometric", inverted, a, a, a, q, a)
        .function("terminating_basic_hypergeometric", finite_sums, fuzz::integers(0, 8), a, a, fuzz::mixed(q, a, 0.4))
        .function("bilateral_basic_hypergeometric", ramanujan, a, disk(1.0), q, disk(1.0))
        .function("q_appell_1", appell_1, a, a, a, a, appell)
        .function("q_appell_2", appell_2, a, a, a, a, a, appell)
        .function("q_appell_3", appell_3, a, a, a, a, a, appell)
        .function("q_appell_4", appell_4, a, a, a, a, appell)
        .run();
}
