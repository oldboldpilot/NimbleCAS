// Fuzz tests for nimblecas.linear_systems (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed. The systems are built from it, so that a failure is reproduced by its call.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.linear_systems;
import nimblecas.linear_systems.symbolic;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::lti;
using fuzz::Verdict;
using std::numbers::pi;

namespace {

auto holds(bool condition, std::string_view what) -> Verdict {
    return condition ? fuzz::pass() : Verdict{std::string{what}};
}

struct Random {
    explicit Random(std::int64_t seed) : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto integer(std::int64_t lo, std::int64_t hi) -> std::int64_t {
        return lo + static_cast<std::int64_t>(below(static_cast<std::uint64_t>(hi - lo + 1)));
    }
    auto quarters() -> double { return static_cast<double>(integer(-8, 8)) / 4.0; }
    std::mt19937_64 engine;
};

auto random_matrix(Random& r, std::size_t rows, std::size_t cols, int sparse = 0) -> RealMatrix {
    auto m = lti::zeros(rows, cols);
    for (double& v : m.values) {
        v = r.below(4) < static_cast<std::uint64_t>(sparse) ? 0.0 : r.quarters();
    }
    return m;
}

// Shifted so that every eigenvalue has a real part below -margin.
auto make_stable(StateSpace s, double margin) -> StateSpace {
    double top = -margin;
    for (const Complex& z : eigenvalues(s.a).value_or(std::vector<Complex>{std::numeric_limits<double>::infinity()})) {
        top = std::max(top, z.real());
    }
    for (std::size_t i = 0; i < s.a.rows; ++i) {
        s.a.ref(i, i) -= top + margin;
    }
    return s;
}

auto random_system(Random& r, std::size_t n, std::size_t m, std::size_t p) -> StateSpace {
    auto a = random_matrix(r, n, n);
    auto b = random_matrix(r, n, m);
    auto c = random_matrix(r, p, n);
    auto d = random_matrix(r, p, m, 2);
    return make_state_space(std::move(a), std::move(b), std::move(c), std::move(d)).value_or(StateSpace{});
}

auto stable_system(Random& r, std::size_t n, std::size_t m, std::size_t p) -> StateSpace {
    const auto s = random_system(r, n, m, p);
    return make_stable(s, 0.25 + 0.25 * static_cast<double>(r.below(4)));
}

// Roots on a half-integer grid, so that repeated and cancelling ones are common.
auto random_roots(Random& r, std::size_t count, int low, int high) -> std::vector<Complex> {
    std::vector<Complex> out;
    while (out.size() < count) {
        const double re = 0.5 * static_cast<double>(r.integer(low, high));
        if (out.size() + 1 < count && r.below(3) == 0) {
            const double im = 0.5 * static_cast<double>(r.integer(1, 5));
            out.emplace_back(re, im);
            out.emplace_back(re, -im);
        } else {
            out.emplace_back(re, 0.0);
        }
    }
    return out;
}

auto random_transfer(Random& r, int high = 6) -> Result<TransferFunction> {
    const std::size_t n = 1 + r.below(4);
    const std::size_t m = r.below(n + 1);
    ZeroPoleGain g{.zeros = random_roots(r, m, -6, 6), .poles = random_roots(r, n, -6, high),
                   .gain = (r.below(2) == 0 ? 1.0 : -1.0) * 0.25 * static_cast<double>(r.integer(1, 20))};
    return to_transfer(g);
}

auto size_of(const RealMatrix& m) -> double {
    double sum = 0.0;
    for (const double v : m.values) {
        sum = std::hypot(sum, v);
    }
    return sum;
}

auto close(Complex a, Complex b, double tol = 1e-7) -> bool {
    return std::abs(a - b) <= tol * std::max({1.0, std::abs(a), std::abs(b)});
}

auto close(const RealMatrix& a, const RealMatrix& b, double tol = 1e-7) -> bool {
    if (a.rows != b.rows || a.cols != b.cols) {
        return false;
    }
    return lti::add(a, b, -1.0).transform([&](const auto& d) -> bool {
        return size_of(d) <= tol * std::max({1.0, size_of(a), size_of(b)});
    }).value_or(false);
}

// A test point away from the poles of everything built from half-integers.
auto point(Random& r) -> Complex {
    return {0.3137 * static_cast<double>(r.integer(-7, 7)) + 0.0311,
            0.2718 * static_cast<double>(r.integer(1, 12))};
}

auto at(const StateSpace& s, double w) -> std::optional<std::vector<Complex>> {
    const auto h = frequency_response(s, w);
    return h ? std::optional{*h} : std::nullopt;
}

auto same_response(const StateSpace& a, const StateSpace& b, double tol = 1e-6) -> Verdict {
    for (const double w : {0.0713, 0.93, 4.7}) {
        const auto x = at(a, w);
        const auto y = at(b, w);
        if (!x || !y) {
            continue;
        }
        double size = 1.0;
        for (const auto& v : *x) {
            size = std::max(size, std::abs(v));
        }
        for (std::size_t k = 0; k < x->size(); ++k) {
            if (!(std::abs(x->at(k) - y->at(k)) <= tol * size)) {
                return std::format("responses differ by {} at {}", std::abs(x->at(k) - y->at(k)), w);
            }
        }
    }
    return fuzz::pass();
}

// --- Linear algebra ----------------------------------------------------------

auto zeros_law(std::int64_t rows, std::int64_t cols) -> Verdict {
    const auto m = lti::zeros(static_cast<std::size_t>(rows), static_cast<std::size_t>(cols));
    return holds(m.values.size() == static_cast<std::size_t>(rows * cols) && size_of(m) == 0.0, "zeros");
}

// The zeros of D + sum c_i b_i / (s - p_i), for poles and direct terms of any size and the
// states in any units: as many as the relative degree leaves, and the function vanishes there.
auto transfer_zeros_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 1 + r.below(4);
    const double rate = std::pow(10.0, static_cast<double>(r.integer(0, 6)));
    const double gain = std::pow(10.0, static_cast<double>(r.integer(-2, 3)));
    const bool direct = r.below(4) != 0;
    const double d =
        direct ? std::pow(10.0, static_cast<double>(r.integer(-6, 0))) : 0.0;
    auto a = lti::zeros(n, n);
    auto b = lti::zeros(n, 1);
    auto c = lti::zeros(1, n);
    std::vector<double> poles;
    std::vector<double> weights;  // c_i b_i
    for (std::size_t i = 0; i < n; ++i) {
        const double pole =
            -rate * (static_cast<double>(2 * i + 1) + 0.5 * static_cast<double>(r.integer(0, 2)));
        const double weight = gain * gain * static_cast<double>(r.integer(1, 4));
        const double unit = std::pow(10.0, static_cast<double>(r.integer(-4, 4)));
        a.ref(i, i) = pole;
        b.ref(i, 0) = gain * unit;
        c.ref(0, i) = weight / (gain * unit);
        poles.push_back(pole);
        weights.push_back(weight);
    }
    const auto system = make_state_space(a, b, c, lti::RealMatrix{.rows = 1, .cols = 1, .values = {d}});
    if (!system) {
        return "no system";
    }
    const auto found = lti::zeros(*system);
    if (!found) {
        return "refused";
    }
    const std::size_t want = direct ? n : n - 1;
    if (found->size() != want) {
        return std::format("{} zeros, not {}: n {} rate {} gain {} d {}", found->size(), want, n,
                           rate, gain, d);
    }
    for (const auto& z : *found) {
        std::complex<double> value = d;
        double size = std::abs(d);
        for (std::size_t i = 0; i < n; ++i) {
            const auto term = weights.at(i) / (z - poles.at(i));
            value += term;
            size += std::abs(term);
        }
        // The distance to the true zero, by Newton's step on G, is small beside the zero.
        std::complex<double> slope = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            slope -= weights.at(i) / ((z - poles.at(i)) * (z - poles.at(i)));
        }
        if (!(std::abs(value) <= 1e-7 * std::abs(slope) * (std::abs(z) + rate) + 1e-12 * size)) {
            return std::format("G({}) = {} of {}: rate {} gain {} d {}", z.real(),
                               std::abs(value), size, rate, gain, d);
        }
    }
    return fuzz::pass();
}

// Two inputs and two outputs: as many zeros as states when D is regular, each a zero of
// det (D + sum c_i b_i' / (s - p_i)) by Newton's step on it.
auto square_zeros_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 1 + r.below(4);
    const double rate = std::pow(10.0, static_cast<double>(r.integer(0, 6)));
    const double small = std::pow(10.0, static_cast<double>(r.integer(-4, 0)));
    auto a = lti::zeros(n, n);
    auto b = lti::zeros(n, 2);
    auto c = lti::zeros(2, n);
    const double corner = static_cast<double>(r.integer(-1, 1));
    const lti::RealMatrix d{.rows = 2, .cols = 2,
                            .values = {small, small * corner, 0.0, small * 2.0}};
    std::vector<double> poles;
    for (std::size_t i = 0; i < n; ++i) {
        poles.push_back(-rate * static_cast<double>(2 * i + 1));
        a.ref(i, i) = poles.back();
        const double unit = std::pow(10.0, static_cast<double>(r.integer(-4, 4)));
        for (std::size_t k = 0; k < 2; ++k) {
            b.ref(i, k) = unit * static_cast<double>(r.integer(-3, 3));
        }
        for (std::size_t k = 0; k < 2; ++k) {
            c.ref(k, i) = static_cast<double>(r.integer(-3, 3)) / unit;
        }
    }
    const auto system = make_state_space(a, b, c, d);
    if (!system) {
        return "no system";
    }
    const auto found = lti::zeros(*system);
    if (!found) {
        return "refused";
    }
    if (found->size() != n) {
        return std::format("{} zeros, not {}: rate {} d {}", found->size(), n, rate, small);
    }
    for (const auto& z : *found) {
        using Two = std::array<std::complex<double>, 4>;
        Two g{d.values.at(0), d.values.at(1), d.values.at(2), d.values.at(3)};
        Two slope{};
        double size = 2.0 * small * small;
        bool at_pole = false;
        for (std::size_t i = 0; i < n; ++i) {
            const auto gap = z - poles.at(i);
            // A mode that no input or output sees keeps its pole as a zero.
            at_pole = at_pole || std::abs(gap) <= 1e-9 * rate;
            for (std::size_t k = 0; k < 4; ++k) {
                const double weight = c.at(k / 2, i) * b.at(i, k % 2);
                g.at(k) += weight / gap;
                slope.at(k) -= weight / (gap * gap);
                size += std::norm(weight / gap);
            }
        }
        if (at_pole) {
            continue;
        }
        const auto det = g[0] * g[3] - g[1] * g[2];
        const auto change = slope[0] * g[3] + g[0] * slope[3] - slope[1] * g[2] - g[1] * slope[2];
        if (!(std::abs(det) <= 1e-6 * std::abs(change) * (std::abs(z) + rate) + 1e-10 * size)) {
            return std::format("det G({}, {}) = {}: rate {} d {} n {}", z.real(), z.imag(),
                               std::abs(det), rate, small, n);
        }
    }
    return fuzz::pass();
}

auto identity_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.below(6);
    const auto a = random_matrix(r, n, n);
    return zip_results(lti::multiply(a, identity(n)), lti::multiply(identity(n), a)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(first == a && second == a,
                 "identity"); })).value_or(fuzz::Verdict{"multiply gives an error"});
}

auto from_rows_law(const std::vector<std::vector<double>>& rows) -> Verdict {
    const auto m = from_rows(rows);
    const bool even = std::ranges::all_of(rows, [&](const auto& v) { return v.size() == rows.front().size(); });
    if (m.has_value() != even) {
        return "shape check";
    }
    return holds(!m || m->values.size() == m->rows * m->cols, "size");
}

auto multiply_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.below(5);
    const std::size_t m = r.below(5);
    const std::size_t k = r.below(5);
    const auto a = random_matrix(r, n, m);
    const auto b = random_matrix(r, m, k);
    const auto ab = lti::multiply(a, b);
    // (a b)' = b' a'
    if (!ab) {
        return "transpose of a product";
    }
    const auto transpose_result = lti::transpose(*ab);
    const auto zip_results_result = zip_results(lti::transpose(b), lti::transpose(a)).and_then(unpacked([&](const auto& first, const auto& second) { return lti::multiply(first, second); }));
    if (!transpose_result || !zip_results_result) { return "transpose or zip_results gives an error"; }
    if (!close(*transpose_result,
                      *zip_results_result, 0.0)) {
        return "transpose of a product";
    }
    return holds(k == m || !lti::multiply(b, b).has_value() || b.rows == b.cols, "shape");
}

auto add_law(std::int64_t seed, double f) -> Verdict {
    Random r(seed);
    const std::size_t rows = r.below(4);
    const std::size_t cols = r.below(4);
    const auto a = random_matrix(r, rows, cols);
    const auto b = random_matrix(r, a.rows, a.cols);
    const auto s = lti::add(a, b, f);
    if (!s) {
        return holds(!std::isfinite(f) || std::abs(f) > 1e300, "refused");
    }
    if (!(std::abs(f) < 1e6)) { return fuzz::pass(); }
    return lti::add(*s, b, -f).transform([&](const auto& value) -> fuzz::Verdict { return holds(close(value, a, 1e-9 * (1.0 + std::abs(f))), "add"); }).value_or(fuzz::Verdict{"add gives an error"});
}

auto transpose_law(std::int64_t rows, std::int64_t cols, std::int64_t extra) -> Verdict {
    RealMatrix m{.rows = static_cast<std::size_t>(rows), .cols = static_cast<std::size_t>(cols),
                 .values = std::vector<double>(static_cast<std::size_t>(rows * cols + extra), 1.0)};
    const auto t = lti::transpose(m);
    return holds(t.has_value() == (extra == 0), "malformed matrix");
}

auto solve_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 1 + r.below(5);
    const auto a = random_matrix(r, n, n, 1);
    const auto b = random_matrix(r, n, 2);
    const auto x = lti::solve(a, b);
    if (!x) {
        return fuzz::skip();
    }
    const auto residual = lti::multiply(a, *x).and_then([&](const auto& value) { return lti::add(value, b, -1.0); });
    if (!residual) { return "multiply gives an error"; }
    return holds(size_of(*residual) <= 1e-10 * (size_of(a) * size_of(*x) + size_of(b)), "residual");
}

auto expm_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 1 + r.below(5);
    const auto a = random_matrix(r, n, n);
    auto minus = a;
    auto twice = a;
    for (double& v : minus.values) {
        v = -v;
    }
    for (double& v : twice.values) {
        v *= 2.0;
    }
    const auto e = expm(a);
    const auto f = expm(minus);
    const auto g = expm(twice);
    if (!e || !f || !g) {
        return "refused";
    }
    const auto one = lti::multiply(*e, *f);
    if (!one) { return "multiply gives an error"; }
    const auto add_result = lti::add(*one, identity(n), -1.0);
    if (!add_result) { return "add gives an error"; }
    if (size_of(*add_result) > 1e-11 * size_of(*e) * size_of(*f)) {
        return "exp(a) exp(-a) is not the identity";
    }
    return lti::multiply(*e, *e).transform([&](const auto& value) -> fuzz::Verdict { return holds(close(value, *g, 1e-9), "exp(2a)"); }).value_or(fuzz::Verdict{"multiply gives an error"});
}

auto eigenvalues_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 1 + r.below(6);
    const auto a = random_matrix(r, n, n, 2);
    const auto e = eigenvalues(a);
    if (!e) {
        return "not converged";
    }
    Complex sum{};
    double trace = 0.0;
    for (const auto& z : *e) {
        sum += z;
    }
    for (std::size_t i = 0; i < n; ++i) {
        trace += a.at(i, i);
    }
    return holds(e->size() == n && close(sum, trace, 1e-8), "trace");
}

auto rank_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 1 + r.below(5);
    const std::size_t m = 1 + r.below(5);
    const std::size_t k = r.below(std::min(n, m) + 1);
    // A product of integer factors has at most rank k; with identity blocks it has exactly k.
    auto a = random_matrix(r, n, k);
    auto b = random_matrix(r, k, m);
    for (std::size_t i = 0; i < k; ++i) {
        for (std::size_t j = 0; j < k; ++j) {
            a.ref(i, j) = i == j ? 1.0 : 0.0;
            b.ref(i, j) = i == j ? 1.0 : 0.0;
        }
    }
    const auto multiply_result = lti::multiply(a, b);
    if (!multiply_result) { return "multiply gives an error"; }
    const auto d = rank_of(*multiply_result);
    return holds(d && d->rank == k && d->largest_dropped <= d->threshold &&
                     (k == 0 || d->smallest_kept > d->threshold),
                 std::format("rank {} instead of {}", d ? d->rank : 99, k));
}

// --- Models and conversions --------------------------------------------------

auto make_state_space_law(std::int64_t n, std::int64_t m, std::int64_t k, double v, double dt) -> Verdict {
    auto a = lti::zeros(static_cast<std::size_t>(n), static_cast<std::size_t>(n));
    if (!a.values.empty()) {
        a.values.front() = v;
    }
    const auto s = make_state_space(a, lti::zeros(static_cast<std::size_t>(m), 1),
                                    lti::zeros(1, static_cast<std::size_t>(k)), lti::zeros(1, 1), dt);
    const bool good = n == m && n == k && (n == 0 || std::isfinite(v)) && dt >= 0.0 && std::isfinite(dt);
    return holds(s.has_value() == good, "validation");
}

auto validate_law(std::int64_t seed, double delay) -> Verdict {
    Random r(seed);
    auto s = random_system(r, r.below(4), 2, 2);
    s.input_delay = {0.0, delay};
    return holds(validate(s).has_value() == (delay >= 0.0 && std::isfinite(delay)), "delay check");
}

auto make_transfer_law(const std::vector<double>& num, const std::vector<double>& den) -> Verdict {
    const auto g = make_transfer(num, den);
    const bool good = std::ranges::any_of(den, [](double v) { return v != 0.0; }) &&
                      std::ranges::all_of(num, [](double v) { return std::isfinite(v); }) &&
                      std::ranges::all_of(den, [](double v) { return std::isfinite(v); });
    return holds(g.has_value() == good && (!g || (g->den.back() != 0.0 && !g->num.empty())), "normal form");
}

auto to_state_space_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    if (r.below(2) == 0) {
        const auto g = random_transfer(r);
        if (!g) { return "random_transfer gives an error"; }
        const auto s = to_state_space(*g);
        if (!s) {
            return "refused a proper function";
        }
        const double w = 0.0713 + 0.41 * static_cast<double>(r.below(9));
        const auto want = evaluate(*g, {0.0, w});
        const auto got = frequency_response(*s, w);
        return !want || !got ? fuzz::skip() : holds(close(got->front(), *want), "realization");
    }
    const std::size_t p = 1 + r.below(2);
    const std::size_t m = 1 + r.below(2);
    TransferMatrix g{.outputs = p, .inputs = m, .entries = {}};
    for (std::size_t k = 0; k < p * m; ++k) {
        ZeroPoleGain z{.zeros = {}, .poles = random_roots(r, 1 + r.below(2), -5, -1), .gain = 1.0 + r.quarters() * r.quarters()};
        const auto to_transfer_result = to_transfer(z);
        if (!to_transfer_result) { return "to_transfer gives an error"; }
        g.entries.push_back(*to_transfer_result);
    }
    const auto s = to_state_space(g);
    if (!s) {
        return "refused a matrix";
    }
    for (const double w : {0.1, 1.3}) {
        const auto h = frequency_response(*s, w);
        if (!h) { return "frequency_response gives an error"; }
        for (std::size_t k = 0; k < p * m; ++k) {
            const auto evaluate_result = evaluate(g.entries.at(k), {0.0, w});
            if (!evaluate_result) { return "evaluate gives an error"; }
            if (!close(h->at(k), *evaluate_result, 1e-5)) {
                return "matrix realization";
            }
        }
    }
    return fuzz::pass();
}

auto to_transfer_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t order = r.below(5);
    const std::size_t inputs = 1 + r.below(2);
    const std::size_t outputs = 1 + r.below(2);
    const auto s = random_system(r, order, inputs, outputs);
    const auto g = to_transfer(s);
    if (!g) {
        return std::format("refused: {}", to_string_view(g.error()));
    }
    const double w = 0.0713 + 0.41 * static_cast<double>(r.below(9));
    const auto h = frequency_response(s, w);
    if (!h) {
        return fuzz::skip();
    }
    for (std::size_t k = 0; k < h->size(); ++k) {
        const auto v = evaluate(g->entries.at(k), {0.0, w});
        if (v && !close(*v, h->at(k), 1e-4)) {
            return std::format("entry {} differs by {}", k, std::abs(*v - h->at(k)));
        }
    }
    return fuzz::pass();
}

auto to_zpk_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = random_transfer(r);
    if (!g) { return "random_transfer gives an error"; }
    const auto z = to_zpk(*g);
    if (!z) {
        return "refused";
    }
    const auto back = to_transfer(*z);
    if (!back) {
        return "roots not closed under conjugation";
    }
    const auto s = point(r);
    const auto a = evaluate(*g, s);
    const auto b = evaluate(*back, s);
    return !a || !b ? fuzz::skip() : holds(close(*a, *b, 1e-5), "value changed");
}

auto series_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = random_transfer(r);
    const auto h = random_transfer(r);
    if (!g || !h) { return "random_transfer gives an error"; }
    const auto s = point(r);
    const auto gh = series(*g, *h);
    const auto a = evaluate(*g, s);
    const auto b = evaluate(*h, s);
    if (!gh || !a || !b) {
        return fuzz::skip();
    }
    const auto both = evaluate(*gh, s);
    if (both && !close(*both, *a * *b, 1e-6)) {
        return "transfer functions";
    }
    const std::size_t m = 1 + r.below(2);
    const auto x = random_system(r, r.below(4), m, 2);
    const auto y = random_system(r, r.below(4), 2, m);
    const auto z = series(x, y);
    const auto hx = at(x, 0.77);
    const auto hy = at(y, 0.77);
    const auto hz = z ? at(*z, 0.77) : std::nullopt;
    if (!hx || !hy || !hz) {
        return fuzz::skip();
    }
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            Complex sum{};
            for (std::size_t k = 0; k < 2; ++k) {
                sum += hy->at(i * 2 + k) * hx->at(k * m + j);
            }
            if (!close(sum, hz->at(i * m + j), 1e-6)) {
                return "state space";
            }
        }
    }
    return fuzz::pass();
}

auto parallel_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = random_transfer(r);
    const auto h = random_transfer(r);
    if (!g || !h) { return "random_transfer gives an error"; }
    const auto s = point(r);
    const auto sum = parallel(*g, *h);
    const auto a = evaluate(*g, s);
    const auto b = evaluate(*h, s);
    if (!sum || !a || !b) {
        return fuzz::skip();
    }
    const auto c = evaluate(*sum, s);
    if (!c) {
        return fuzz::skip();
    }
    if (!close(*c, *a + *b, 1e-6)) {
        return "transfer functions";
    }
    const auto x = random_system(r, r.below(4), 2, 1);
    const auto y = random_system(r, r.below(4), 2, 1);
    const auto z = parallel(x, y);
    if (!z) { return "parallel gives an error"; }
    const auto hx = at(x, 0.77);
    const auto hy = at(y, 0.77);
    const auto hz = at(*z, 0.77);
    return !hx || !hy || !hz
               ? fuzz::skip()
               : holds(close(hz->at(0), hx->at(0) + hy->at(0)) && close(hz->at(1), hx->at(1) + hy->at(1)),
                       "state space");
}

auto feedback_law(std::int64_t seed, bool positive) -> Verdict {
    Random r(seed);
    const int sign = positive ? 1 : -1;
    const auto g = random_transfer(r);
    const auto h = random_transfer(r);
    if (!g || !h) { return "random_transfer gives an error"; }
    const auto s = point(r);
    const auto loop = feedback(*g, *h, sign);
    const auto a = evaluate(*g, s);
    const auto b = evaluate(*h, s);
    if (loop && a && b) {
        const auto c = evaluate(*loop, s);
        if (c && std::abs(1.0 - static_cast<double>(sign) * *a * *b) > 1e-3 &&
            !close(*c, *a / (1.0 - static_cast<double>(sign) * *a * *b), 1e-6)) {
            return "g / (1 - s g h)";
        }
    }
    // Two inputs and outputs: y = G (r + s H y).
    const auto x = random_system(r, r.below(4), 2, 2);
    const auto y = random_system(r, r.below(4), 2, 2);
    const auto z = feedback(x, y, sign);
    const auto hx = at(x, 0.77);
    const auto hy = at(y, 0.77);
    const auto hz = z ? at(*z, 0.77) : std::nullopt;
    if (!hx || !hy || !hz) {
        return fuzz::skip();
    }
    double size = 1.0;
    for (const auto& v : *hz) {
        size = std::max(size, std::abs(v));
    }
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 0; j < 2; ++j) {
            std::array<Complex, 2> inner{};
            for (std::size_t k = 0; k < 2; ++k) {
                Complex back{};
                for (std::size_t l = 0; l < 2; ++l) {
                    back += hy->at(k * 2 + l) * hz->at(l * 2 + j);
                }
                inner.at(k) = (k == j ? 1.0 : 0.0) + static_cast<double>(sign) * back;
            }
            const Complex out = hx->at(i * 2) * inner[0] + hx->at(i * 2 + 1) * inner[1];
            if (!(std::abs(out - hz->at(i * 2 + j)) <= 1e-6 * size * size)) {
                return "the loop equation";
            }
        }
    }
    return fuzz::pass();
}

auto pade_law(double delay, std::int64_t order, double w) -> Verdict {
    const auto g = pade(delay, static_cast<std::size_t>(order));
    if (!g) {
        return holds(!(delay > 1e-20 && delay < 1e3 && order >= 1 && order <= 10), "refused");
    }
    const auto v = evaluate(*g, {0.0, w});
    if (!v) {
        return fuzz::skip();
    }
    if (!(std::abs(std::abs(*v) - 1.0) < 1e-6)) {
        return "not all-pass";
    }
    return holds(std::abs(w * delay) > 0.5 || order < 4 || close(*v, std::polar(1.0, -w * delay), 1e-7), "phase");
}

auto absorb_delays_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    auto s = stable_system(r, r.below(3), 2, 2);
    const bool discrete = r.below(2) == 0;
    s.dt = discrete ? 0.5 : 0.0;
    const double unit = discrete ? 0.5 : 0.0625;
    s.input_delay = {unit * static_cast<double>(r.below(3)), unit * static_cast<double>(r.below(3))};
    s.output_delay = {unit * static_cast<double>(r.below(3)), 0.0};
    const auto a = absorb_delays(s, 6);
    if (!a) {
        return "refused";
    }
    const auto x = at(s, 0.9);
    const auto y = at(*a, 0.9);
    if (!x || !y) {
        return fuzz::skip();
    }
    for (std::size_t k = 0; k < 4; ++k) {
        if (!close(x->at(k), y->at(k), 1e-7)) {
            return "response";
        }
    }
    return fuzz::pass();
}

// --- Structure ---------------------------------------------------------------

// An integer system with decoupled parts, so that subspace dimensions are not trivial.
struct Integer {
    ExactStateSpace exact;
    StateSpace real;
};

auto integer_system(Random& r) -> Result<Integer> {
    const std::size_t n = 1 + r.below(5);
    const std::size_t m = 1 + r.below(2);
    const std::size_t p = 1 + r.below(2);
    auto a = lti::zeros(n, n);
    auto b = lti::zeros(n, m);
    auto c = lti::zeros(p, n);
    const std::size_t split = r.below(n + 1);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            // Block triangular: the states from `split` on are not driven by the first ones.
            a.ref(i, j) = (i >= split && j < split) || r.below(2) == 0 ? 0.0 : static_cast<double>(r.integer(-2, 2));
        }
        for (std::size_t j = 0; j < m; ++j) {
            b.ref(i, j) = i >= split ? 0.0 : static_cast<double>(r.integer(-1, 1));
        }
        for (std::size_t j = 0; j < p; ++j) {
            c.ref(j, i) = r.below(2) == 0 ? 0.0 : static_cast<double>(r.integer(-1, 1));
        }
    }
    // A change of basis by a unit triangular integer matrix hides the structure.
    auto t = identity(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            t.ref(i, j) = static_cast<double>(r.integer(-1, 1));
        }
    }
    const auto turned = zip_results(lti::multiply(a, t).and_then([&](const auto& value) { return lti::solve(t, value); }), lti::solve(t, b), lti::multiply(c, t));
    const auto exact = [](const RealMatrix& v) -> Result<BigMatrix> {
        if (v.rows == 0 || v.cols == 0) {
            return BigMatrix::zero(v.rows, v.cols);
        }
        std::vector<std::vector<BigRational>> rows(v.rows);
        for (std::size_t i = 0; i < v.rows; ++i) {
            for (std::size_t j = 0; j < v.cols; ++j) {
                rows.at(i).push_back(BigRational::from_int(std::llround(v.at(i, j))));
            }
        }
        return BigMatrix::from_rows(std::move(rows));
    };
    const auto d = lti::zeros(p, m);
    return turned.and_then(unpacked([&](const RealMatrix& at, const RealMatrix& bt, const RealMatrix& ct) {
        return zip_results(make_state_space(at, bt, ct, d), exact(at), exact(bt), exact(ct), exact(d)).transform(unpacked([](const auto& real, const auto& ae, const auto& be, const auto& ce, const auto& de) {
            return Integer{.exact = {.a = ae, .b = be, .c = ce, .d = de}, .real = real};
        }));
    }));
}

auto controllability_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = integer_system(r);
    if (!s) { return "integer_system gives an error"; }
    const auto want = controllability_rank(s->exact);
    if (!want) { return "controllability_rank gives an error"; }
    const auto got = controllability(s->real);
    return holds(got && got->rank == *want,
                 std::format("rank {} instead of {}", got ? got->rank : 99, *want));
}

auto observability_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = integer_system(r);
    if (!s) { return "integer_system gives an error"; }
    const auto want = observability_rank(s->exact);
    if (!want) { return "observability_rank gives an error"; }
    const auto got = observability(s->real);
    return holds(got && got->rank == *want,
                 std::format("rank {} instead of {}", got ? got->rank : 99, *want));
}

auto controllability_matrix_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = integer_system(r);
    if (!s) { return "integer_system gives an error"; }
    const auto m = controllability_matrix(s->real);
    const auto o = observability_matrix(s->real);
    if (!m || !o) {
        return "refused";
    }
    const std::size_t n = s->real.a.rows;
    return zip_results(rank_of(*m, 1e-12), controllability_rank(s->exact)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(m->rows == n && m->cols == n * s->real.b.cols && o->cols == n &&
                     o->rows == n * s->real.c.rows &&
                     first.rank == second,
                 "shape or rank"); })).value_or(fuzz::Verdict{"rank_of or controllability_rank gives an error"});
}

auto observability_matrix_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = integer_system(r);
    if (!s) { return "integer_system gives an error"; }
    return zip_results(observability_matrix(s->real).and_then([&](const auto& value) { return rank_of(value, 1e-12); }), observability_rank(s->exact)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(first.rank ==
                     second,
                 "rank"); })).value_or(fuzz::Verdict{"observability_matrix or observability_rank gives an error"});
}

auto kalman_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = integer_system(r);
    if (!s) { return "integer_system gives an error"; }
    const auto k = kalman_decomposition(s->real);
    if (!k) {
        return std::format("refused: {}", to_string_view(k.error()));
    }
    const std::size_t c = k->controllable_observable + k->controllable_unobservable;
    const std::size_t o = k->controllable_observable + k->uncontrollable_observable;
    const auto controllability_rank_result = controllability_rank(s->exact);
    if (!controllability_rank_result) { return "controllability_rank gives an error"; }
    if (c != *controllability_rank_result) {
        return "block sizes";
    }
    const auto observability_rank_result = observability_rank(s->exact);
    if (!observability_rank_result) { return "observability_rank gives an error"; }
    if (o != *observability_rank_result) {
        return "block sizes";
    }
    const auto minimal_realization_result = minimal_realization(s->exact);
    if (!minimal_realization_result) { return "minimal_realization gives an error"; }
    if (k->controllable_observable != minimal_realization_result->a.rows()) {
        return "block sizes";
    }
    // The zero blocks of the canonical form.
    const std::size_t a = k->controllable_observable;
    const std::size_t b = k->controllable_unobservable;
    const std::size_t d = k->uncontrollable_observable;
    const std::size_t n = k->system.a.rows;
    const auto group = [&](std::size_t i) { return i < a ? 0 : i < a + b ? 1 : i < a + b + d ? 2 : 3; };
    const double small = 1e-7 * std::max(1.0, size_of(s->real.a));
    constexpr std::array<std::array<bool, 4>, 4> zero{{{false, true, false, true},
                                                       {false, false, false, false},
                                                       {true, true, false, true},
                                                       {true, true, false, false}}};
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (zero.at(group(i)).at(group(j)) && std::abs(k->system.a.at(i, j)) > small) {
                return "a block that should vanish";
            }
        }
    }
    return same_response(s->real, k->system);
}

auto minimal_realization_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = integer_system(r);
    if (!s) { return "integer_system gives an error"; }
    const auto m = minimal_realization(s->real);
    const auto e = minimal_realization(s->exact);
    if (!m || !e) {
        return "refused";
    }
    if (m->system.a.rows != e->a.rows() || m->removed != s->real.a.rows - e->a.rows()) {
        return std::format("order {} instead of {}", m->system.a.rows, e->a.rows());
    }
    const auto full = to_transfer(s->exact);
    const auto less = to_transfer(*e);
    if (!full || !less) { return "to_transfer gives an error"; }
    if (!full->num.multiply(less->den).is_equal(less->num.multiply(full->den))) {
        return "the exact reduction changes the function";
    }
    return same_response(s->real, m->system);
}

auto balance_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    auto s = random_system(r, r.below(5), 2, 2);
    for (std::size_t i = 0; i < s.a.rows; ++i) {
        const double k = std::ldexp(1.0, static_cast<int>(r.integer(-12, 12)));
        for (std::size_t j = 0; j < s.a.rows; ++j) {
            s.a.ref(i, j) *= k;
        }
        for (std::size_t j = 0; j < s.a.rows; ++j) {
            s.a.ref(j, i) /= k;
        }
        for (std::size_t j = 0; j < 2; ++j) {
            s.b.ref(i, j) *= k;
            s.c.ref(j, i) /= k;
        }
    }
    const auto b = balance(s);
    if (!b) {
        return "refused";
    }
    for (std::size_t i = 0; i < s.a.rows; ++i) {
        for (std::size_t j = 0; j < s.a.rows; ++j) {
            if (b->system.a.at(i, j) != s.a.at(i, j) * b->scaling.at(j) / b->scaling.at(i)) {
                return "not the stated similarity";
            }
        }
    }
    return fuzz::pass();
}

auto poles_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = random_transfer(r);
    if (!g) { return "random_transfer gives an error"; }
    const auto p = poles(*g);
    const auto s = to_state_space(*g);
    if (!p || !s) {
        return "refused";
    }
    const auto q = poles(*s);
    if (!q || p->size() != q->size()) {
        return "count";
    }
    Complex a{};
    Complex b{};
    for (std::size_t k = 0; k < p->size(); ++k) {
        a += p->at(k) * p->at(k);
        b += q->at(k) * q->at(k);
    }
    return holds(close(a, b, 1e-6), "the two pole sets differ");
}

auto smallest_of_pencil(const StateSpace& s, Complex z) -> double {
    const std::size_t n = s.a.rows;
    const std::size_t m = s.b.cols;
    // The determinant of [zI - A, -B; C, D] by elimination, over the product of the row norms.
    std::vector<std::vector<Complex>> a(n + m, std::vector<Complex>(n + m));
    for (std::size_t i = 0; i < n + m; ++i) {
        for (std::size_t j = 0; j < n + m; ++j) {
            a.at(i).at(j) = i < n ? (j < n ? (i == j ? z : Complex{}) - s.a.at(i, j) : -s.b.at(i, j - n))
                                  : (j < n ? Complex{s.c.at(i - n, j)} : Complex{s.d.at(i - n, j - n)});
        }
    }
    double measure = 1.0;
    for (std::size_t k = 0; k < n + m; ++k) {
        std::size_t best = k;
        for (std::size_t i = k + 1; i < n + m; ++i) {
            if (std::abs(a.at(i).at(k)) > std::abs(a.at(best).at(k))) {
                best = i;
            }
        }
        std::swap(a.at(k), a.at(best));
        double norm = 0.0;
        for (const auto& v : a.at(k)) {
            norm = std::max(norm, std::abs(v));
        }
        measure = std::min(measure, std::abs(a.at(k).at(k)) / std::max(1.0, norm));
        if (a.at(k).at(k) == Complex{}) {
            return 0.0;
        }
        for (std::size_t i = k + 1; i < n + m; ++i) {
            const Complex f = a.at(i).at(k) / a.at(k).at(k);
            for (std::size_t j = k; j < n + m; ++j) {
                a.at(i).at(j) -= f * a.at(k).at(j);
            }
        }
    }
    return measure;
}

auto zeros_of_system_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t m = 1 + r.below(2);
    const auto a = random_matrix(r, 3, 3, 1);
    const auto b = random_matrix(r, 3, m, 1);
    const auto c = random_matrix(r, m, 3, 1);
    const auto d = random_matrix(r, m, m, 3);
    const auto s = make_state_space(a, b, c, d);
    if (!s) { return "s gives an error"; }
    const auto z = lti::zeros(*s, 1e-9);
    if (!z) {
        return std::format("refused: {}", to_string_view(z.error()));
    }
    for (const Complex& v : *z) {
        if (std::abs(v) < 1e4 && smallest_of_pencil(*s, v) > 1e-5 * (1.0 + std::abs(v))) {
            return std::format("the system matrix is regular at the zero {} {}", v.real(), v.imag());
        }
    }
    if (m == 1) {
        const auto to_transfer_result = to_transfer(*s);
        if (!to_transfer_result) { return "to_transfer gives an error"; }
        const auto g = to_transfer_result->entries.front();
        const auto ranks = zip_results(controllability(*s), observability(*s));
        if (!ranks) { return "controllability or observability gives an error"; }
        const auto full = std::get<0>(*ranks).rank == 3 && std::get<1>(*ranks).rank == 3;
        const bool nonzero = std::ranges::any_of(g.num, [](double v) { return std::abs(v) > 1e-9; });
        if (full && nonzero) {
            const auto zeros_result = lti::zeros(g);
            if (!zeros_result) { return "zeros gives an error"; }
            if (zeros_result->size() != z->size()) {
                return std::format("{} zeros, the numerator has {}", z->size(), lti::zeros(g)->size());
            }
        }
    }
    return fuzz::pass();
}

// --- Frequency domain ----------------------------------------------------------

auto evaluate_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = random_transfer(r);
    if (!g) { return "random_transfer gives an error"; }
    const auto s = point(r);
    const auto a = evaluate(*g, s);
    const auto b = evaluate(*g, std::conj(s));
    return !a || !b ? fuzz::skip() : holds(close(*a, std::conj(*b), 1e-9), "conjugation");
}

auto frequency_response_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = random_system(r, r.below(4), 2, 2);
    const double w = r.quarters();
    const auto a = frequency_response(s, w);
    const auto b = frequency_response(s, -w);
    if (!a || !b) {
        return fuzz::skip();
    }
    for (std::size_t k = 0; k < 4; ++k) {
        if (!close(a->at(k), std::conj(b->at(k)), 1e-9)) {
            return "conjugation";
        }
    }
    return fuzz::pass();
}

auto frequencies() -> std::vector<double> {
    std::vector<double> w;
    for (int i = 0; i <= 120; ++i) {
        w.push_back(std::pow(10.0, -2.0 + i / 30.0));
    }
    return w;
}

auto bode_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    auto g = random_transfer(r);
    if (!g) { return "random_transfer gives an error"; }
    g->delay = 0.25 * static_cast<double>(r.below(3));
    const auto w = frequencies();
    const auto b = bode(*g, w);
    if (!b) {
        return fuzz::skip();
    }
    for (std::size_t k = 0; k < w.size(); ++k) {
        const auto v = evaluate(*g, {0.0, w[k]});
        if (!v) { return "evaluate gives an error"; }
        const auto rebuilt = std::polar(b->at(k).magnitude, b->at(k).phase_deg * pi / 180.0);
        if (!close(*v, rebuilt, 1e-8)) {
            return "magnitude and phase";
        }
    }
    // A coarse grid gives the same unwrapped phase as a fine one.
    const std::vector<double> ends{w.front(), w.back()};
    const auto coarse = bode(*g, ends);
    if (!coarse) { return "bode gives an error"; }
    const auto all_poles = poles(*g);
    const auto factored = to_zpk(*g);
    if (!all_poles || !factored) { return "poles or to_zpk gives an error"; }
    const auto on_axis = [](Complex p) { return std::abs(p.real()) < 1e-3; };
    const bool jumps = std::ranges::any_of(*all_poles, on_axis) || std::ranges::any_of(factored->zeros, on_axis);
    return holds(jumps || std::abs(coarse->back().phase_deg - b->back().phase_deg) < 1e-6, "unwrapping");
}

auto nichols_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = random_transfer(r);
    if (!g) { return "random_transfer gives an error"; }
    const auto w = frequencies();
    const auto a = nichols(*g, w);
    const auto b = bode(*g, w);
    if (!a || !b) {
        return holds(a.has_value() == b.has_value(), "one refused");
    }
    return holds(a->back().phase_deg == b->back().phase_deg && a->back().magnitude_db == b->back().magnitude_db,
                 "differs from Bode");
}

// Roots of den + num for negative feedback, unless one is near the stability boundary.
auto closed_unstable(const TransferFunction& g) -> std::optional<int> {
    const auto loop = make_transfer({1.0}, {1.0}, g.dt).and_then([&](const auto& one) { return feedback(g, one); });
    if (!loop) {
        return std::nullopt;
    }
    const auto p = poles(*loop);
    if (!p || p->size() + 1 != g.den.size()) {
        return std::nullopt;
    }
    int count = 0;
    for (const Complex& z : *p) {
        const double outside = g.dt > 0.0 ? std::abs(z) - 1.0 : z.real();
        if (std::abs(outside) < 2e-3) {
            return std::nullopt;
        }
        count += outside > 0.0 ? 1 : 0;
    }
    return count;
}

auto nyquist_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    auto g = random_transfer(r);
    if (!g) { return "random_transfer gives an error"; }
    g->dt = r.below(3) == 0 ? 0.5 : 0.0;
    const auto want = closed_unstable(*g);
    if (!want) {
        return fuzz::skip();
    }
    const auto n = nyquist(*g);
    if (!n) {
        return fuzz::skip();
    }
    return holds(n->closed_loop_unstable == *want,
                 std::format("{} unstable closed-loop poles instead of {}", n->closed_loop_unstable, *want));
}

// Orthonormal factors that give the matrix back, also when rows repeat or are rounding noise.
auto thin_svd_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto rows = static_cast<std::size_t>(r.integer(1, 5));
    const auto cols = static_cast<std::size_t>(r.integer(1, 5));
    const double scale = r.integer(0, 3) == 0 ? 1e-16 : 1.0;
    auto a = lti::zeros(rows, cols);
    for (std::size_t i = 0; i < rows; ++i) {
        const bool copy = i > 0 && r.integer(0, 2) == 0;
        for (std::size_t j = 0; j < cols; ++j) {
            a.ref(i, j) = copy ? 2.0 * a.at(i - 1, j) : scale * static_cast<double>(r.integer(-3, 3));
        }
    }
    const auto d = lti::thin_svd(a);
    if (!d) {
        return "no decomposition";
    }
    const std::size_t k = std::min(rows, cols);
    double size = 0.0;
    for (const double v : a.values) {
        size = std::hypot(size, v);
    }
    if (d->s.size() != k || !std::ranges::is_sorted(d->s, std::greater<>{})) {
        return "singular values";
    }
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            double sum = 0.0;
            for (std::size_t c = 0; c < k; ++c) {
                sum += d->u.at(i, c) * d->s.at(c) * d->v.at(j, c);
            }
            if (std::abs(sum - a.at(i, j)) > 1e-13 * size) {
                return "the factors do not give the matrix";
            }
        }
    }
    // The factor on the longer side is orthonormal wherever the value is not zero.
    const auto& q = rows < cols ? d->v : d->u;
    for (std::size_t c = 0; c < k; ++c) {
        for (std::size_t e = 0; e < k; ++e) {
            if (d->s.at(c) <= 1e-12 * size || d->s.at(e) <= 1e-12 * size) {
                continue;
            }
            double dot = 0.0;
            for (std::size_t i = 0; i < q.rows; ++i) {
                dot += q.at(i, c) * q.at(i, e);
            }
            if (std::abs(dot - (c == e ? 1.0 : 0.0)) > 1e-12) {
                return "not orthonormal";
            }
        }
    }
    return fuzz::pass();
}

auto margins_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    auto g = random_transfer(r, 1);
    if (!g) { return "random_transfer gives an error"; }
    // A common factor can leave a constant loop, which has a crossover but no unstable side.
    const auto z = lti::zeros(*g);
    const auto p = poles(*g);
    if (!z || !p || std::ranges::any_of(*z, [&](Complex a) {
            return std::ranges::any_of(*p, [&](Complex b) { return std::abs(a - b) < 1e-3; });
        })) {
        return fuzz::skip();
    }
    const auto m = margins(*g);
    if (!m) {
        return fuzz::skip();
    }
    const auto scaled = [&](double k) {
        auto h = *g;
        for (double& v : h.num) {
            v *= k;
        }
        return h;
    };
    for (const auto& c : m->phase_crossovers) {
        const auto v = evaluate(*g, {0.0, c.omega});
        if (v && !close(*v * c.gain_factor, -1.0, 1e-5)) {
            return "a phase crossover that is not one";
        }
    }
    for (const auto& c : m->gain_crossovers) {
        const auto v = evaluate(*g, {0.0, c.omega});
        if (v && !close(*v * std::polar(1.0, -c.phase_margin_deg * pi / 180.0), -1.0, 1e-5)) {
            return "a phase margin that does not reach -1";
        }
    }
    const auto here = closed_unstable(*g);
    if (!m->closed_loop_stable) {
        return holds(!here || *here > 0 || g->num.size() == g->den.size(), "reported unstable");
    }
    if (here && *here != 0) {
        return "reported stable";
    }
    // Inside the gain margins the loop stays stable, just outside it does not.
    const auto check = [&](double k, bool stable) -> Verdict {
        const auto n = closed_unstable(scaled(k));
        return n ? holds((*n == 0) == stable, std::format("gain {} is {}stable", k, stable ? "un" : ""))
                 : fuzz::pass();
    };
    if (m->gain_margin && *m->gain_margin < 1e4) {
        for (const auto& v : {check(1.0 + 0.9 * (*m->gain_margin - 1.0), true), check(*m->gain_margin * 0.999, true),
                             check(*m->gain_margin * 1.001, false)}) {
            if (v) {
                return v;
            }
        }
    }
    if (m->lower_gain_margin && *m->lower_gain_margin > 1e-4) {
        for (const auto& v : {check(1.0 - 0.9 * (1.0 - *m->lower_gain_margin), true),
                              check(*m->lower_gain_margin * 1.001, true),
                              check(*m->lower_gain_margin * 0.999, false)}) {
            if (v) {
                return v;
            }
        }
    }
    if (m->delay_margin && *m->delay_margin < 20.0 && g->num.size() < g->den.size()) {
        auto late = *g;
        late.delay = 0.97 * *m->delay_margin;
        auto later = *g;
        later.delay = 1.03 * *m->delay_margin;
        const auto a = nyquist(late);
        const auto b = nyquist(later);
        if (a && a->closed_loop_unstable != 0) {
            return "unstable inside the delay margin";
        }
        if (b && b->closed_loop_unstable == 0 && m->gain_crossovers.size() == 1) {
            return "stable beyond the delay margin";
        }
    }
    return fuzz::pass();
}

auto root_locus_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = random_transfer(r);
    if (!g) { return "random_transfer gives an error"; }
    std::vector<double> k{0.0};
    for (int i = 0; i < 6; ++i) {
        k.push_back(k.back() + 0.37 * static_cast<double>(1 + r.below(12)));
    }
    const auto locus = root_locus(*g, k);
    if (!locus) {
        return fuzz::skip();
    }
    const auto residual = [&](Complex s, double gain) {
        Complex value{};
        double size = 0.0;
        for (std::size_t i = g->den.size(); i-- > 0;) {
            const double c = g->den[i] + gain * (i < g->num.size() ? g->num[i] : 0.0);
            value = value * s + c;
            size = size * std::abs(s) + std::abs(g->den[i]) + std::abs(gain * (i < g->num.size() ? g->num[i] : 0.0));
        }
        return std::abs(value) / std::max(size, 1e-300);
    };
    for (std::size_t i = 0; i < locus->gains.size(); ++i) {
        for (const auto& branch : locus->branches) {
            if (residual(branch.at(i), locus->gains[i]) > 1e-6) {
                return "a point that is not on the locus";
            }
        }
    }
    for (const auto& b : locus->breakaway) {
        if (residual(b.point, b.gain) > 1e-6) {
            return "a breakaway point that is not on the locus";
        }
    }
    return holds(locus->branches.size() + 1 == g->den.size() &&
                     locus->asymptote_angles_deg.size() + g->num.size() == g->den.size(),
                 "counts");
}

// --- Time responses -----------------------------------------------------------

auto grid(double step, std::size_t count) -> std::vector<double> {
    std::vector<double> t;
    for (std::size_t k = 0; k < count; ++k) {
        t.push_back(step * static_cast<double>(k));
    }
    return t;
}

// The responses at the samples against the recursion of simulate(), which is another route.
auto against_simulation(std::int64_t seed, int kind) -> Verdict {
    Random r(seed);
    auto s = random_system(r, r.below(4), 2, 2);
    s.dt = r.below(3) == 0 ? 0.25 : 0.0;
    s.input_delay = {0.25 * static_cast<double>(r.below(3)), 0.0};
    s.output_delay = {0.0, 0.25 * static_cast<double>(r.below(3))};
    if (kind == 1 && s.dt == 0.0) {
        s.d = lti::zeros(2, 2);
    }
    const std::size_t count = 9;
    const auto t = grid(0.25, count);
    const auto want = kind == 0 ? step_response(s, t) : kind == 1 ? impulse_response(s, t) : ramp_response(s, t);
    if (!want) {
        return std::format("refused: {}", to_string_view(want.error()));
    }
    for (std::size_t j = 0; j < 2; ++j) {
        auto u = lti::zeros(count, 2);
        std::vector<double> x0;
        for (std::size_t k = 0; k < count; ++k) {
            u.ref(k, j) = kind == 0 ? 1.0 : kind == 2 ? t[k] : (s.dt > 0.0 && k == 0 ? 1.0 : 0.0);
        }
        if (kind == 1 && s.dt == 0.0) {
            // The impulse sets the state to b_j, which simulate() takes only without delays.
            s.input_delay = {};
            s.output_delay = {};
            for (std::size_t i = 0; i < s.a.rows; ++i) {
                x0.push_back(s.b.at(i, j));
            }
            const auto again = impulse_response(s, t);
            if (!again) { return "impulse_response gives an error"; }
            const auto got = simulate(s, u, 0.25, x0);
            if (!got) {
                return "refused";
            }
            for (std::size_t k = 0; k < count; ++k) {
                for (std::size_t i = 0; i < 2; ++i) {
                    if (!close(again->outputs.at(k, i * 2 + j), got->outputs.at(k, i), 1e-8)) {
                        return "impulse";
                    }
                }
            }
            continue;
        }
        const auto got = simulate(s, u, 0.25, {}, kind == 2 ? Hold::first_order : Hold::zero_order);
        if (!got) {
            return "refused";
        }
        for (std::size_t k = 0; k < count; ++k) {
            for (std::size_t i = 0; i < 2; ++i) {
                // The interpolated delayed input differs from the delayed ramp only before it starts.
                if (!close(want->outputs.at(k, i * 2 + j), got->outputs.at(k, i), 1e-8)) {
                    return std::format("sample {} output {}: {} and {}", k, i,
                                       want->outputs.at(k, i * 2 + j), got->outputs.at(k, i));
                }
            }
        }
    }
    return fuzz::pass();
}

auto step_law(std::int64_t seed) -> Verdict { return against_simulation(seed, 0); }
auto impulse_law(std::int64_t seed) -> Verdict { return against_simulation(seed, 1); }
auto ramp_law(std::int64_t seed) -> Verdict { return against_simulation(seed, 2); }

auto simulate_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = random_system(r, 1 + r.below(3), 1, 1);
    const auto u = random_matrix(r, 8, 1);
    const auto v = random_matrix(r, 8, 1);
    const auto hold = r.below(2) == 0 ? Hold::zero_order : Hold::first_order;
    const auto a = simulate(s, u, 0.25, {}, hold);
    const auto b = simulate(s, v, 0.25, {}, hold);
    const auto add_result = lti::add(u, v);
    if (!add_result) { return "add gives an error"; }
    const auto sum = simulate(s, *add_result, 0.25, {}, hold);
    if (!a || !b || !sum) {
        return "refused";
    }
    // Superposition, and half steps of a held input reach the same states.
    const auto add_result_2 = lti::add(a->outputs, b->outputs);
    if (!add_result_2) { return "add gives an error"; }
    if (!close(*add_result_2, sum->outputs, 1e-9)) {
        return "superposition";
    }
    if (hold == Hold::zero_order) {
        auto twice = lti::zeros(16, 1);
        for (std::size_t k = 0; k < 16; ++k) {
            twice.ref(k, 0) = u.at(k / 2, 0);
        }
        const auto fine = simulate(s, twice, 0.125);
        if (!fine) { return "simulate gives an error"; }
        for (std::size_t k = 0; k < 8; ++k) {
            if (!close(fine->outputs.at(2 * k, 0), a->outputs.at(k, 0), 1e-9)) {
                return "half steps";
            }
        }
    }
    return fuzz::pass();
}

auto step_info_law(const std::vector<double>& values, double final_value) -> Verdict {
    const auto t = grid(0.5, values.size());
    const auto i = step_info(t, values, final_value);
    if (!i) {
        return holds(values.size() < 2 || final_value == 0.0 || !std::isfinite(final_value) ||
                         !std::ranges::all_of(values, [](double v) { return std::isfinite(v); }) ||
                         i == std::unexpected(MathError::overflow),
                     "refused");
    }
    return holds(i->overshoot_percent >= 0.0 && i->peak >= 0.0 && (!i->rise_time || *i->rise_time >= 0.0) &&
                     (!i->settling_time || (*i->settling_time >= 0.0 && *i->settling_time <= t.back())),
                 "ranges");
}

auto dc_gain_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    auto s = stable_system(r, r.below(4), 2, 2);
    const auto k = dc_gain(s);
    const auto h = at(s, 0.0);
    if (!k || !h) {
        return "refused a stable system";
    }
    for (std::size_t i = 0; i < 4; ++i) {
        if (!close(h->at(i), k->values.at(i), 1e-8)) {
            return "gain at 0";
        }
    }
    return fuzz::pass();
}

// --- Equations, norms -------------------------------------------------------------

auto sylvester_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 1 + r.below(4);
    const std::size_t m = 1 + r.below(4);
    const auto left = random_matrix(r, n, n, 1);
    const auto right = random_matrix(r, m, m, 1);
    const auto c = random_matrix(r, n, m);
    const auto x = sylvester(left, right, c);
    if (!x) {
        return fuzz::skip();
    }
    const auto residual = zip_results(lti::multiply(left, *x), lti::multiply(*x, right)).and_then(unpacked([&](const auto& first, const auto& second) { return lti::add(first, second); })).and_then([&](const auto& value) { return lti::add(value, c, -1.0); });
    if (!residual) { return "zip_results gives an error"; }
    return holds(size_of(*residual) <= 1e-9 * ((size_of(left) + size_of(right)) * size_of(*x) + size_of(c)), "residual");
}

auto lyapunov_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 1 + r.below(4);
    const auto a = stable_system(r, n, 1, 1).a;
    const auto b = random_matrix(r, n, 2);
    const auto q = lti::transpose(b).and_then([&](const auto& value) { return lti::multiply(b, value); });
    if (!q) { return "transpose gives an error"; }
    const auto x = lyapunov(a, *q);
    if (!x) {
        return "refused a stable matrix";
    }
    const auto residual = zip_results(lti::multiply(a, *x), lti::transpose(a).and_then([&](const auto& value) { return lti::multiply(*x, value); })).and_then(unpacked([&](const auto& first, const auto& second) { return lti::add(first, second); })).and_then([&](const auto& got) { return lti::add(got, *q); });
    if (!residual) { return "zip_results gives an error"; }
    if (size_of(*residual) > 1e-9 * (size_of(a) * size_of(*x) + size_of(*q))) {
        return "residual";
    }
    double trace = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        if (x->at(i, i) < -1e-9 * size_of(*x)) {
            return "not positive";
        }
        trace += x->at(i, i);
    }
    return holds(trace >= 0.0, "trace");
}

auto discrete_lyapunov_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 1 + r.below(4);
    const auto a = random_matrix(r, n, n, 1);
    const auto q = random_matrix(r, n, n);
    const auto x = discrete_lyapunov(a, q);
    if (!x) {
        return fuzz::skip();
    }
    const auto axa = lti::transpose(a).and_then([&](const auto& value) { return lti::multiply(*x, value); }).and_then([&](const auto& got) { return lti::multiply(a, got); });
    if (!axa) { return "transpose gives an error"; }
    const auto residual = lti::add(*axa, *x, -1.0).and_then([&](const auto& value) { return lti::add(value, q); });
    if (!residual) { return "add gives an error"; }
    return holds(size_of(*residual) <= 1e-9 * (size_of(a) * size_of(a) * size_of(*x) + size_of(*x) + size_of(q)), "residual");
}

auto gramians_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = stable_system(r, 1 + r.below(4), 2, 2);
    const auto g = gramians(s);
    if (!g) {
        return "refused";
    }
    const auto q = lti::transpose(s.c).and_then([&](const auto& value) { return lti::multiply(value, s.c); });
    const auto at_a = lti::transpose(s.a);
    if (!q || !at_a) { return "transpose gives an error"; }
    const auto residual = zip_results(lti::multiply(*at_a, g->observability), lti::multiply(g->observability, s.a)).and_then(unpacked([&](const auto& first, const auto& second) { return lti::add(first, second); })).and_then([&](const auto& value) { return lti::add(value, *q); });
    if (!residual) { return "zip_results gives an error"; }
    return holds(size_of(*residual) <= 1e-9 * (size_of(s.a) * size_of(g->observability) + size_of(*q)), "residual");
}

auto hankel_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = stable_system(r, 1 + r.below(4), 2, 2);
    const auto h = hankel_singular_values(s);
    const auto b = balance(s);
    if (!h || !b) {
        return "refused";
    }
    // They do not depend on the coordinates.
    auto t = identity(s.a.rows);
    for (std::size_t i = 0; i < t.rows; ++i) {
        for (std::size_t j = i + 1; j < t.rows; ++j) {
            t.ref(i, j) = r.quarters();
        }
    }
    auto moved = s;
    const auto multiply_result = lti::multiply(s.a, t).and_then([&](const auto& value) { return lti::solve(t, value); });
    if (!multiply_result) { return "multiply gives an error"; }
    moved.a = *multiply_result;
    const auto solve_result = lti::solve(t, s.b);
    if (!solve_result) { return "solve gives an error"; }
    moved.b = *solve_result;
    const auto multiply_result_2 = lti::multiply(s.c, t);
    if (!multiply_result_2) { return "multiply gives an error"; }
    moved.c = *multiply_result_2;
    const auto other = hankel_singular_values(moved);
    if (!other) { return "hankel_singular_values gives an error"; }
    for (std::size_t k = 0; k < h->size(); ++k) {
        if (std::abs(h->at(k) - other->at(k)) > 1e-5 * (1.0 + h->front())) {
            return "depends on the basis";
        }
    }
    return holds(std::ranges::is_sorted(*h, std::greater<>{}), "order");
}

// (1 / 2 pi) times the integral of |G|^2 over the line, with w = tan(t).
auto h2_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    auto s = make_stable(random_system(r, 1 + r.below(3), 2, 1), 1.0);
    s.d = lti::zeros(1, 2);
    const auto n = h2_norm(s);
    if (!n) {
        return "refused";
    }
    double sum = 0.0;
    const int steps = 4000;
    for (int k = 0; k < steps; ++k) {
        const double t = -0.5 * pi + pi * (k + 0.5) / steps;
        const auto h = frequency_response(s, std::tan(t));
        if (!h) { return "frequency_response gives an error"; }
        const double weight = 1.0 / (std::cos(t) * std::cos(t));
        sum += (std::norm(h->at(0)) + std::norm(h->at(1))) * weight;
    }
    const double integral = std::sqrt(sum * (pi / steps) / (2.0 * pi));
    return holds(std::abs(integral - *n) <= 2e-3 * (1.0 + *n), std::format("{} against {}", *n, integral));
}

auto peak_by_samples(const StateSpace& s) -> double {
    double best = 0.0;
    double where = 0.0;
    const auto gain = [&](double w) {
        return frequency_response(s, w).transform([](const auto& h) {
            double sum = 0.0;
            for (const auto& v : h) {
                sum += std::norm(v);
            }
            return std::sqrt(sum);  // one input or one output: the largest singular value
        }).value_or(std::numeric_limits<double>::infinity());
    };
    for (int i = -1; i <= 1200; ++i) {
        const double w = i < 0 ? 0.0 : std::pow(10.0, -3.0 + i / 200.0);
        if (gain(w) > best) {
            best = gain(w);
            where = w;
        }
    }
    for (double width = 0.012 * where; width > 1e-9 * (1.0 + where); width *= 0.5) {
        for (const double w : {where - width, where + width}) {
            if (gain(w) > best) {
                best = gain(w);
                where = w;
            }
        }
    }
    return best;
}

auto hinf_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t order = 1 + r.below(4);
    const std::size_t inputs = 1 + r.below(2);
    auto s = stable_system(r, order, inputs, 1);
    if (r.below(3) == 0) {
        const auto c2d_result = c2d(s, 0.25, Discretization::tustin);
        if (!c2d_result) { return "c2d gives an error"; }
        s = *c2d_result;
    }
    const auto n = hinf_norm(s);
    if (!n) {
        return std::format("refused: {}", to_string_view(n.error()));
    }
    const auto continuous = s.dt == 0.0 ? Result<StateSpace>{s} : d2c(s);
    if (!continuous) { return "d2c gives an error"; }
    const double sampled = peak_by_samples(*continuous);
    double direct = 0.0;
    for (const double v : continuous->d.values) {
        direct = std::hypot(direct, v);
    }
    const double reference = std::max(sampled, direct);
    return holds(n->norm >= reference * (1.0 - 1e-6) - 1e-12 && n->norm <= reference * (1.0 + 1e-3) + 1e-9,
                 std::format("{} against {}", n->norm, reference));
}

// --- Discretization ------------------------------------------------------------

auto c2d_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = random_system(r, r.below(4), 1, 1);
    const auto t = grid(0.25, 7);
    const auto zoh = c2d(s, 0.25, Discretization::zero_order_hold);
    const auto foh = c2d(s, 0.25, Discretization::first_order_hold);
    if (!zoh || !foh) {
        return "refused";
    }
    const auto step_response_result = step_response(*zoh, t);
    if (!step_response_result) { return "step_response gives an error"; }
    const auto held = step_response_result->outputs;
    const auto step_response_result_2 = step_response(s, t);
    if (!step_response_result_2) { return "step_response gives an error"; }
    const auto exact = step_response_result_2->outputs;
    if (!close(held, exact, 1e-8)) {
        return "zero-order hold step";
    }
    const auto ramp_response_result = ramp_response(*foh, t);
    const auto ramp_response_result_2 = ramp_response(s, t);
    if (!ramp_response_result || !ramp_response_result_2) { return "ramp_response gives an error"; }
    if (!close(ramp_response_result->outputs, ramp_response_result_2->outputs, 1e-8)) {
        return "first-order hold ramp";
    }
    // Tustin maps s = i w to z = exp(i v dt) with w = (2 / dt) tan(v dt / 2).
    const auto tustin = c2d(s, 0.25, Discretization::tustin);
    if (tustin) {
        const double v = 0.1 + 0.3 * static_cast<double>(r.below(8));
        const auto a = at(*tustin, v);
        const auto b = at(s, 8.0 * std::tan(0.125 * v));
        if (a && b && !close(a->front(), b->front(), 1e-8)) {
            return "Tustin";
        }
    }
    // Transfer functions agree with state space, and matched keeps the gain and maps the poles.
    const auto g = random_transfer(r, -1);
    if (!g) { return "random_transfer gives an error"; }
    for (const auto method : {Discretization::zero_order_hold, Discretization::tustin, Discretization::matched}) {
        const auto d = c2d(*g, 0.25, method);
        if (!d) {
            return "refused a transfer function";
        }
        const auto a = evaluate(*d, {1.0, 0.0});
        const auto b = evaluate(*g, {0.0, 0.0});
        if (a && b && !close(*a, *b, 1e-6)) {
            return "gain at 0";
        }
    }
    const auto m = c2d(*g, 0.25, Discretization::matched);
    if (!m) { return "c2d gives an error"; }
    const auto s1 = point(r);
    const auto c2d_result = c2d(*g, 0.25, Discretization::tustin);
    if (!c2d_result) { return "c2d gives an error"; }
    const auto a = evaluate(*c2d_result, (8.0 + s1) / (8.0 - s1));
    const auto b = evaluate(*g, s1);
    return holds(m->den.size() == g->den.size() && (!a || !b || close(*a, *b, 1e-6)), "Tustin of a transfer function");
}

auto d2c_law(std::int64_t seed, double prewarp) -> Verdict {
    Random r(seed);
    const auto s = random_system(r, r.below(4), 2, 2);
    const auto d = c2d(s, 0.25, Discretization::tustin, prewarp);
    if (!d) {
        return fuzz::skip();
    }
    const auto back = d2c(*d, prewarp);
    if (!back) {
        return "refused";
    }
    return holds(close(back->a, s.a, 1e-8) && close(back->b, s.b, 1e-8) && close(back->c, s.c, 1e-8) &&
                     close(back->d, s.d, 1e-8),
                 "round trip");
}

// --- Reduction -----------------------------------------------------------------

auto difference_norm(const StateSpace& a, StateSpace b) -> Result<double> {
    for (double& v : b.c.values) {
        v = -v;
    }
    for (double& v : b.d.values) {
        v = -v;
    }
    return parallel(a, b).and_then([](const auto& both) { return hinf_norm(both, 1e-7); }).transform([](const auto& found) { return found.norm; });
}

auto reduction_law(std::int64_t seed, int kind) -> Verdict {
    Random r(seed);
    const std::size_t io = kind == 2 ? 1 : 1 + r.below(2);
    auto s = stable_system(r, 2 + r.below(3), io, io);
    if (kind != 2 && r.below(3) == 0) {
        const auto c2d_result = c2d(s, 0.5, Discretization::tustin);
        if (!c2d_result) { return "c2d gives an error"; }
        s = *c2d_result;
    }
    const std::size_t order = r.below(s.a.rows);
    const auto reduced = kind == 0   ? balanced_truncation(s, order)
                         : kind == 1 ? singular_perturbation(s, order)
                                     : hankel_reduction(s, order);
    if (!reduced) {
        return fuzz::skip();
    }
    const auto error = difference_norm(s, reduced->system);
    if (!error) {
        return std::format("no norm of the difference: {}", to_string_view(error.error()));
    }
    const double size = reduced->hankel.empty() ? 0.0 : reduced->hankel.front();
    if (*error > reduced->error_bound * (1.0 + 1e-5) + 1e-6 * (1.0 + size)) {
        return std::format("error {} above the bound {}", *error, reduced->error_bound);
    }
    return holds(kind != 2 || *error >= reduced->hankel.at(order) * (1.0 - 1e-5) - 1e-7,
                 "below the best possible");
}

auto balanced_truncation_law(std::int64_t seed) -> Verdict { return reduction_law(seed, 0); }
auto singular_perturbation_law(std::int64_t seed) -> Verdict {
    Random r(seed + 1);
    const auto s = stable_system(r, 3, 1, 1);
    const auto a = singular_perturbation(s, 1);
    if (a) {
        const auto x = dc_gain(a->system);
        if (x) {
            const auto dc_gain_result = dc_gain(s);
            if (!dc_gain_result) { return "dc_gain gives an error"; }
            if (!close(*x, *dc_gain_result, 1e-6)) {
                return "gain at 0";
            }
        }
    }
    return reduction_law(seed, 1);
}
auto hankel_reduction_law(std::int64_t seed) -> Verdict { return reduction_law(seed, 2); }

auto moments_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = stable_system(r, 1 + r.below(3), 1, 1);
    const auto m = moments(s, 2);
    if (!m) {
        return "refused";
    }
    // m_0 = -G(0) + D, and m_1 = -G'(0).
    const auto dc_gain_result = dc_gain(s);
    if (!dc_gain_result) { return "dc_gain gives an error"; }
    const auto k = dc_gain_result->at(0, 0);
    const double w = 1e-5;
    const auto at_result = at(s, w);
    if (!at_result) { return "at gives an error"; }
    const auto h = at_result->front();
    return holds(std::abs(-m->at(0) - (k - s.d.at(0, 0))) <= 1e-9 * (1.0 + std::abs(k)) &&
                     std::abs(-m->at(1) - h.imag() / w) <= 1e-4 * (1.0 + std::abs(m->at(1))),
                 "derivative at 0");
}

auto moment_matching_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = stable_system(r, 1 + r.below(4), 1, 1);
    const std::size_t order = r.below(s.a.rows + 1);
    const auto q = moment_matching(s, order);
    if (!q) {
        return fuzz::skip();
    }
    const auto a = moments(s, order);
    if (!a) { return "moments gives an error"; }
    const auto b = moments(*q, order);
    if (!b) {
        return fuzz::skip();
    }
    for (std::size_t k = 0; k < order; ++k) {
        if (std::abs(a->at(k) - b->at(k)) > 1e-5 * (1.0 + std::abs(a->at(k)))) {
            return std::format("moment {}: {} and {}", k, a->at(k), b->at(k));
        }
    }
    return holds(q->a.rows == order, "order");
}

// --- Exact models -----------------------------------------------------------------

auto exact_poly(Random& r, std::size_t degree) -> BigRationalPoly {
    std::vector<BigRational> c;
    for (std::size_t k = 0; k <= degree; ++k) {
        c.push_back(BigRational::from_int(r.integer(-4, 4)));
    }
    c.back() = BigRational::from_int(1 + static_cast<std::int64_t>(r.below(3)));
    return BigRationalPoly::from_coeffs(std::move(c));
}

auto exact_transfer(Random& r) -> ExactTransfer {
    const std::size_t n = r.below(4);
    return {.num = exact_poly(r, r.below(n + 1)), .den = exact_poly(r, n)};
}

// Exact and floating arithmetic on the same model.
auto agrees(const Result<ExactTransfer>& exact, const Result<TransferFunction>& real, Complex s) -> Verdict {
    if (!exact || !real) {
        return holds(exact.has_value() == real.has_value(), "one refused");
    }
    const auto d = to_double(*exact);
    if (!d) {
        return "no double form";
    }
    const auto a = evaluate(*d, s);
    const auto b = evaluate(*real, s);
    return !a || !b ? fuzz::skip() : holds(close(*a, *b, 1e-6), "exact and floating differ");
}

auto to_double_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = exact_transfer(r);
    const auto d = to_double(g);
    if (!d) {
        return "refused";
    }
    const auto s = integer_system(r);
    if (!s) { return "integer_system gives an error"; }
    const auto x = to_double(s->exact);
    return holds(x && close(x->a, s->real.a, 0.0) && d->den.size() == static_cast<std::size_t>(g.den.degree() + 1), "copy");
}

auto reduce_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto common = exact_poly(r, r.below(3));
    auto g = exact_transfer(r);
    const ExactTransfer padded{.num = g.num.multiply(common), .den = g.den.multiply(common)};
    const auto a = reduce(padded);
    const auto b = reduce(g);
    if (!a || !b) {
        return "refused";
    }
    return holds(a->num.is_equal(b->num) && a->den.is_equal(b->den) &&
                     a->num.multiply(g.den).is_equal(g.num.multiply(a->den)),
                 "not the lowest terms");
}

auto exact_series_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = exact_transfer(r);
    const auto h = exact_transfer(r);
    const auto s = point(r);
    return zip_results(to_double(g), to_double(h)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return agrees(series(g, h), series(first, second), s); })).value_or(fuzz::Verdict{"to_double gives an error"});
}
auto exact_parallel_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = exact_transfer(r);
    const auto h = exact_transfer(r);
    const auto s = point(r);
    return zip_results(to_double(g), to_double(h)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return agrees(parallel(g, h), parallel(first, second), s); })).value_or(fuzz::Verdict{"to_double gives an error"});
}
auto exact_feedback_law(std::int64_t seed, bool positive) -> Verdict {
    Random r(seed);
    const auto g = exact_transfer(r);
    const auto h = exact_transfer(r);
    const int sign = positive ? 1 : -1;
    const auto s = point(r);
    return zip_results(to_double(g), to_double(h)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return agrees(feedback(g, h, sign), feedback(first, second, sign), s); })).value_or(fuzz::Verdict{"to_double gives an error"});
}
auto exact_to_state_space_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto g = exact_transfer(r);
    const auto s = to_state_space(g);
    if (!s) {
        return "refused";
    }
    const auto back = to_transfer(*s);
    return holds(back && back->num.multiply(g.den).is_equal(g.num.multiply(back->den)), "round trip");
}
auto exact_to_transfer_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = integer_system(r);
    if (!s) { return "integer_system gives an error"; }
    const auto g = to_transfer(s->exact);
    if (!g) {
        return "refused";
    }
    const auto to_double_result = to_double(*g);
    if (!to_double_result) { return "to_double gives an error"; }
    const auto v = evaluate(*to_double_result, {0.137, 2.9});
    const auto h = lti::frequency_response(s->real, 2.9);
    if (!v || !h) {
        return fuzz::skip();
    }
    const auto to_double_result_2 = to_double(*g);
    if (!to_double_result_2) { return "to_double gives an error"; }
    const auto on_axis = evaluate(*to_double_result_2, {0.0, 2.9});
    return holds(!on_axis || close(*on_axis, h->front(), 1e-6), "differs from the response");
}

auto rank_exact_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto s = integer_system(r);
    if (!s) { return "integer_system gives an error"; }
    const auto c = controllability_rank(s->exact);
    // Invariant under the dual: controllability of (A', C') is observability.
    const auto transpose_result = s->exact.a.transpose();
    const auto transpose_result_2 = s->exact.c.transpose();
    const auto transpose_result_3 = s->exact.b.transpose();
    const auto transpose_result_4 = s->exact.d.transpose();
    if (!transpose_result || !transpose_result_2 || !transpose_result_3 || !transpose_result_4) { return "transpose gives an error"; }
    const ExactStateSpace dual{.a = *transpose_result, .b = *transpose_result_2,
                               .c = *transpose_result_3, .d = *transpose_result_4};
    const auto o = observability_rank(dual);
    return holds(c && o && *c == *o, "duality");
}

// A polynomial from factors whose roots are known.
struct Known {
    BigRationalPoly p;
    RootDistribution count;
};

auto known_poly(Random& r, bool discrete) -> Known {
    Known out{.p = BigRationalPoly::constant(BigRational::from_int(1 + static_cast<std::int64_t>(r.below(3)))), .count = {}};
    const auto factor = [&](std::initializer_list<std::int64_t> c, std::size_t stable, std::size_t marginal, std::size_t unstable) {
        std::vector<BigRational> v;
        for (const auto x : c) {
            v.push_back(BigRational::from_int(x));
        }
        out.p = out.p.multiply(BigRationalPoly::from_coeffs(std::move(v)));
        out.count.stable += stable;
        out.count.marginal += marginal;
        out.count.unstable += unstable;
    };
    const std::size_t factors = r.below(5);
    for (std::size_t k = 0; k < factors; ++k) {
        const auto a = static_cast<std::int64_t>(1 + r.below(3));
        const auto b = static_cast<std::int64_t>(1 + r.below(3));
        if (discrete) {
            switch (r.below(6)) {
                case 0: factor({-a, a + b}, 1, 0, 0); break;          // z = a / (a + b)
                case 1: factor({a + b, a}, 0, 0, 1); break;           // z = -(a + b) / a
                case 2: factor({-1, 1}, 0, 1, 0); break;
                case 3: factor({1, 1}, 0, 1, 0); break;
                case 4: factor({1, 0, 1}, 0, 2, 0); break;
                default: factor({1, 0, a + 1}, 2, 0, 0); break;
            }
        } else {
            switch (r.below(7)) {
                case 0: factor({a, 1}, 1, 0, 0); break;
                case 1: factor({-a, 1}, 0, 0, 1); break;
                case 2: factor({0, 1}, 0, 1, 0); break;
                case 3: factor({a, 0, 1}, 0, 2, 0); break;            // +- i sqrt(a)
                case 4: factor({-a, 0, 1}, 1, 0, 1); break;           // +- sqrt(a)
                case 5: factor({a * a + b * b, 2 * a, 1}, 2, 0, 0); break;
                default: factor({a * a + b * b, -2 * a, 1}, 0, 0, 2); break;
            }
        }
    }
    return out;
}

auto counted(const Result<RootDistribution>& got, const RootDistribution& want) -> Verdict {
    return holds(got && got->stable == want.stable && got->marginal == want.marginal && got->unstable == want.unstable,
                 std::format("{} {} {} instead of {} {} {}", got ? got->stable : 0, got ? got->marginal : 0,
                             got ? got->unstable : 0, want.stable, want.marginal, want.unstable));
}

auto root_distribution_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto k = known_poly(r, false);
    return counted(root_distribution(k.p), k.count);
}

auto unit_circle_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto k = known_poly(r, true);
    return counted(unit_circle_distribution(k.p), k.count);
}

// The number of sign changes of the first column is the number of roots in the right half-plane.
auto table_against_count(std::int64_t seed, bool discrete) -> Verdict {
    Random r(seed);
    const auto p = exact_poly(r, 1 + r.below(4));
    std::vector<Expr> c;
    for (const auto& v : p.coefficients()) {
        c.push_back(Expr::integer(std::llround(v.to_double())));
    }
    const auto table = discrete ? jury_table(c) : routh_table(c);
    if (!table) {
        return fuzz::skip();
    }
    std::size_t changes = 0;
    double last = 0.0;
    for (const auto& e : table->first_column) {
        const auto v = eval_double(e, "x", 0.0);
        if (!v || *v == 0.0) {
            return fuzz::skip();
        }
        changes += last != 0.0 && (last > 0.0) != (*v > 0.0) ? 1 : 0;
        last = *v;
    }
    const auto want = discrete ? unit_circle_distribution(p) : root_distribution(p);
    if (!want) { return "the distribution of the roots gives an error"; }
    return holds(changes == want->unstable, std::format("{} sign changes, {} roots outside", changes, want->unstable));
}

auto routh_law(std::int64_t seed) -> Verdict { return table_against_count(seed, false); }
auto jury_law(std::int64_t seed) -> Verdict { return table_against_count(seed, true); }

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    const auto size = fuzz::integers(0, 4);
    const auto real = fuzz::any_real();
    const auto small = fuzz::reals(-4.0, 4.0);
    const auto coefficients = fuzz::vectors_of(fuzz::mixed(small, fuzz::any_real(), 0.05), 0, 5);
    return fuzz::Suite("fuzz: nimblecas.linear_systems", 120)
        .function("zeros", zeros_law, size, size)
        .function("zeros", transfer_zeros_law, seed)
        .function("zeros", square_zeros_law, seed)
        .function("identity", identity_law, seed)
        .function("from_rows", from_rows_law, fuzz::vectors_of(fuzz::vectors_of(small, 0, 3), 0, 4))
        .function("multiply", multiply_law, seed)
        .function("add", add_law, seed, real)
        .function("transpose", transpose_law, size, size, fuzz::integers(0, 1))
        .function("solve", solve_law, seed)
        .function("expm", expm_law, seed)
        .function("eigenvalues", eigenvalues_law, seed)
        .function("rank_of", rank_law, seed)
        .function("make_state_space", make_state_space_law, size, size, size, real, real)
        .function("validate", validate_law, seed, real)
        .function("make_transfer", make_transfer_law, coefficients, coefficients)
        .function("to_state_space", to_state_space_law, seed)
        .function("to_transfer", to_transfer_law, seed)
        .function("to_zpk", to_zpk_law, seed)
        .function("series", series_law, seed)
        .function("parallel", parallel_law, seed)
        .function("feedback", feedback_law, seed, fuzz::Arbitrary<bool>::make())
        .function("pade", pade_law, fuzz::mixed(fuzz::reals(0.0, 3.0), real, 0.1), fuzz::integers(0, 11), small)
        .function("absorb_delays", absorb_delays_law, seed)
        .function("controllability", controllability_law, seed)
        .function("observability", observability_law, seed)
        .function("controllability_matrix", controllability_matrix_law, seed)
        .function("observability_matrix", observability_matrix_law, seed)
        .function("kalman_decomposition", kalman_law, seed)
        .function("minimal_realization", minimal_realization_law, seed)
        .function("balance", balance_law, seed)
        .function("poles", poles_law, seed)
        .function("zeros", zeros_of_system_law, seed)
        .function("evaluate", evaluate_law, seed)
        .function("frequency_response", frequency_response_law, seed)
        .function("bode", bode_law, seed)
        .function("nichols", nichols_law, seed)
        .function("nyquist", nyquist_law, seed)
        .function("thin_svd", thin_svd_law, seed)
        .function("margins", margins_law, seed)
        .function("root_locus", root_locus_law, seed)
        .function("step_response", step_law, seed)
        .function("impulse_response", impulse_law, seed)
        .function("ramp_response", ramp_law, seed)
        .function("simulate", simulate_law, seed)
        .function("step_info", step_info_law, fuzz::vectors_of(fuzz::mixed(small, real, 0.02), 0, 8), small)
        .function("dc_gain", dc_gain_law, seed)
        .function("sylvester", sylvester_law, seed)
        .function("lyapunov", lyapunov_law, seed)
        .function("discrete_lyapunov", discrete_lyapunov_law, seed)
        .function("gramians", gramians_law, seed)
        .function("hankel_singular_values", hankel_law, seed)
        .function("h2_norm", h2_law, seed)
        .function("hinf_norm", hinf_law, seed)
        .function("c2d", c2d_law, seed)
        .function("d2c", d2c_law, seed, fuzz::mixed(fuzz::reals(0.0, 12.0), real, 0.1))
        .function("balanced_truncation", balanced_truncation_law, seed)
        .function("singular_perturbation", singular_perturbation_law, seed)
        .function("hankel_reduction", hankel_reduction_law, seed)
        .function("moments", moments_law, seed)
        .function("moment_matching", moment_matching_law, seed)
        .function("to_double", to_double_law, seed)
        .function("reduce", reduce_law, seed)
        .function("series", exact_series_law, seed)
        .function("parallel", exact_parallel_law, seed)
        .function("feedback", exact_feedback_law, seed, fuzz::Arbitrary<bool>::make())
        .function("to_state_space", exact_to_state_space_law, seed)
        .function("to_transfer", exact_to_transfer_law, seed)
        .function("controllability_rank", rank_exact_law, seed)
        .function("observability_rank", rank_exact_law, seed)
        .function("root_distribution", root_distribution_law, seed)
        .function("unit_circle_distribution", unit_circle_law, seed)
        .law("mobius_coefficients",
             [](std::int64_t n, std::int64_t k, double w) -> fuzz::Verdict {
                 const auto c = mobius_coefficients(static_cast<std::size_t>(n), static_cast<std::size_t>(k));
                 if (k > n) {
                     return c.empty() ? fuzz::pass() : fuzz::Verdict{"a power above n"};
                 }
                 double value = 0.0;
                 for (const std::int64_t a : c | std::views::reverse) {
                     value = value * w + static_cast<double>(a);
                 }
                 const double expected = std::pow(1.0 + w, static_cast<double>(k)) * std::pow(1.0 - w, static_cast<double>(n - k));
                 return std::abs(value - expected) <= 1e-9 * std::pow(1.0 + std::abs(w), static_cast<double>(n)) ? fuzz::pass() : fuzz::Verdict{std::format("{}, not {}", value, expected)};
             },
             fuzz::integers(0, 20), fuzz::integers(0, 21), fuzz::reals(-1, 1))
        .function("routh_table", routh_law, seed)
        .function("jury_table", jury_law, seed)
        .run();
}
