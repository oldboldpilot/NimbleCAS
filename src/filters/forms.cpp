// Conversions, responses, stability, lattices and filtering of nimblecas.filters.
// @author Olumuyiwa Oluwasanmi

module nimblecas.filters;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.bigint;
import nimblecas.numeigen;

namespace nimblecas::filters {
namespace {

using Complex = std::complex<double>;
using CVector = std::vector<Complex>;
using RVector = std::vector<double>;
using Sections = std::vector<Section>;

constexpr std::size_t kMaxSamples = std::size_t{1} << 24U;
constexpr double kEps = std::numeric_limits<double>::epsilon();

[[nodiscard]] auto finite(double v) -> bool { return std::isfinite(v); }
[[nodiscard]] auto finite(Complex v) -> bool {
    return std::isfinite(v.real()) && std::isfinite(v.imag());
}
template <class Range>
[[nodiscard]] auto all_finite(const Range& values) -> bool {
    return std::ranges::all_of(values, [](const auto& v) { return finite(v); });
}
[[nodiscard]] auto finite_section(const Section& s) -> bool {
    return finite(s.b0) && finite(s.b1) && finite(s.b2) && finite(s.a1) && finite(s.a2);
}
[[nodiscard]] auto finite_sections(std::span<const Section> s) -> bool {
    return !s.empty() && s.size() <= 1024 && std::ranges::all_of(s, finite_section);
}
[[nodiscard]] auto finite_transfer(const TransferFunction& f) -> bool {
    return !f.a.empty() && !f.b.empty() && f.a.size() <= 1025 && f.b.size() <= 1025 &&
           all_finite(f.a) && all_finite(f.b) && f.a.front() != 0.0;
}

// The coefficients of prod (z - r), highest power first.
[[nodiscard]] auto expand(std::span<const Complex> roots) -> CVector {
    CVector c{1.0};
    for (const Complex& r : roots) {
        c.push_back(0.0);
        for (std::size_t i = c.size() - 1; i > 0; --i) {
            c[i] -= r * c.at(i - 1);
        }
    }
    return c;
}

// The real coefficients, or nothing when the roots are not closed under conjugation.
[[nodiscard]] auto real_expand(std::span<const Complex> roots) -> std::optional<RVector> {
    const CVector c = expand(roots);
    double largest = 0.0;
    for (const Complex& v : c) {
        largest = std::max(largest, std::abs(v));
    }
    RVector out;
    for (const Complex& v : c) {
        if (std::abs(v.imag()) > 1e-7 * largest) {
            return std::nullopt;
        }
        out.push_back(v.real());
    }
    return out;
}

// sum c_k x^k and the same with k c_k, for the delay.
[[nodiscard]] auto evaluate(std::span<const double> c, Complex x) -> std::pair<Complex, Complex> {
    Complex value{};
    Complex ramp{};
    Complex power{1.0, 0.0};
    for (std::size_t k = 0; k < c.size(); ++k) {
        value += c[k] * power;
        ramp += static_cast<double>(k) * c[k] * power;
        power *= x;
    }
    return {value, ramp};
}

[[nodiscard]] auto coefficients(const Section& s) -> std::pair<std::array<double, 3>, std::array<double, 3>> {
    return {{s.b0, s.b1, s.b2}, {1.0, s.a1, s.a2}};
}

template <class Response>
[[nodiscard]] auto over(std::span<const double> omega, Response response) -> Result<CVector> {
    if (omega.empty() || !all_finite(omega)) {
        return make_error<CVector>(MathError::domain_error);
    }
    CVector out;
    for (double w : omega) {
        auto h = response(std::polar(1.0, w));
        if (!h) {
            return make_error<CVector>(MathError::undefined_value);
        }
        if (!finite(*h)) {
            return make_error<CVector>(MathError::overflow);
        }
        out.push_back(*h);
    }
    return out;
}

[[nodiscard]] auto zpk_at(const Zpk& f, Complex z) -> std::optional<Complex> {
    Complex h{f.gain, 0.0};
    // Alternate factors so that the product stays in range.
    for (std::size_t i = 0; i < std::max(f.zeros.size(), f.poles.size()); ++i) {
        if (i < f.zeros.size()) {
            h *= z - f.zeros[i];
        }
        if (i < f.poles.size()) {
            if (z == f.poles[i]) {
                return std::nullopt;
            }
            h /= z - f.poles[i];
        }
    }
    return h;
}

[[nodiscard]] auto transfer_at(const TransferFunction& f, Complex z) -> std::optional<Complex> {
    const Complex inverse = 1.0 / z;
    const Complex den = evaluate(f.a, inverse).first;
    if (den == Complex{}) {
        return std::nullopt;
    }
    return evaluate(f.b, inverse).first / den;
}

[[nodiscard]] auto state_shape(const StateSpace& s) -> bool {
    const std::size_t n = s.a.size();
    return n <= 256 && s.b.size() == n && s.c.size() == n && finite(s.d) && all_finite(s.b) &&
           all_finite(s.c) && std::ranges::all_of(s.a, [n](const RVector& row) {
               return row.size() == n && all_finite(row);
           });
}

[[nodiscard]] auto state_at(const StateSpace& s, Complex z) -> std::optional<Complex> {
    const std::size_t n = s.a.size();
    std::vector<CVector> m(n, CVector(n + 1));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            m[i][j] = (i == j ? z : Complex{}) - s.a[i][j];
        }
        m[i].back() = s.b[i];
    }
    for (std::size_t k = 0; k < n; ++k) {
        const auto pivot = std::ranges::max_element(
            m.begin() + static_cast<std::ptrdiff_t>(k), m.end(), {},
            [k](const CVector& row) { return std::abs(row[k]); });
        std::swap(*pivot, m[k]);
        if (m[k][k] == Complex{}) {
            return std::nullopt;
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const Complex factor = m[i][k] / m[k][k];
            for (std::size_t j = k; j <= n; ++j) {
                m[i][j] -= factor * m[k][j];
            }
        }
    }
    CVector x(n);
    Complex y{s.d, 0.0};
    for (std::size_t i = n; i-- > 0;) {
        Complex v = m[i].back();
        for (std::size_t j = i + 1; j < n; ++j) {
            v -= m[i][j] * x[j];
        }
        x[i] = v / m[i][i];
        y += s.c[i] * x[i];
    }
    return y;
}

// Whether two responses agree at points of the unit circle away from the angles of the roots.
template <class First, class Second>
[[nodiscard]] auto same_response(First first, Second second) -> bool {
    double largest = 0.0;
    double difference = 0.0;
    for (int i = 0; i < 48; ++i) {
        const Complex z = std::polar(1.0, std::numbers::pi * (i + 0.37) / 48.0);
        const std::optional<Complex> a = first(z);
        const std::optional<Complex> b = second(z);
        if (!a || !b || !finite(*a) || !finite(*b)) {
            continue;
        }
        largest = std::max(largest, std::abs(*a));
        difference = std::max(difference, std::abs(*a - *b));
    }
    return difference <= 1e-6 * largest;
}

// Companion-matrix roots of a polynomial with non-zero ends, checked against the coefficients.
[[nodiscard]] auto roots_of(std::span<const double> c) -> Result<CVector> {
    std::size_t first = 0;
    while (first < c.size() && c[first] == 0.0) {
        ++first;
    }
    std::size_t last = c.size();
    while (last > first && c.subspan(last - 1, 1).front() == 0.0) {
        --last;
    }
    CVector roots;
    if (first >= last) {
        return roots;
    }
    const auto core = c.subspan(first, last - first);
    const std::size_t n = core.size() - 1;
    if (n > 64) {
        return make_error<CVector>(MathError::not_implemented);
    }
    if (n > 0) {
        std::vector<double> companion(n * n, 0.0);
        for (std::size_t j = 0; j < n; ++j) {
            companion[j] = -core.subspan(1)[j] / core.front();
        }
        for (std::size_t i = 1; i < n; ++i) {
            companion.at(i * n + i - 1) = 1.0;
        }
        if (!all_finite(companion)) {
            return make_error<CVector>(MathError::overflow);
        }
        auto found = eigenvalues_qr(companion, n, 1e-15, 2000);
        if (!found) {
            return make_error<CVector>(MathError::not_converged);
        }
        roots = std::move(*found);
        const CVector back = expand(roots);
        double largest = 0.0;
        for (double v : core) {
            largest = std::max(largest, std::abs(v / core.front()));
        }
        for (std::size_t i = 0; i <= n; ++i) {
            if (!(std::abs(back[i] - core[i] / core.front()) <= 1e-8 * largest)) {
                return make_error<CVector>(MathError::not_converged);
            }
        }
    }
    // Roots at zero come from trailing zero coefficients.
    roots.resize(roots.size() + (c.size() - last), Complex{});
    return roots;
}

struct RootGroup {
    CVector roots;  // one real root, two real roots, or a conjugate pair
    double radius{};
};

// Conjugate pairs, then real roots two at a time by size; nothing if a conjugate is missing.
[[nodiscard]] auto group(std::span<const Complex> roots) -> std::optional<std::vector<RootGroup>> {
    CVector upper;
    CVector lower;
    RVector real;
    for (const Complex& r : roots) {
        if (std::abs(r.imag()) <= 1e-9 * std::max(1.0, std::abs(r))) {
            real.push_back(r.real());
        } else {
            (r.imag() > 0.0 ? upper : lower).push_back(r);
        }
    }
    if (upper.size() != lower.size()) {
        return std::nullopt;
    }
    std::vector<RootGroup> out;
    for (const Complex& r : upper) {
        const auto partner = std::ranges::min_element(
            lower, {}, [&r](const Complex& s) { return std::abs(s - std::conj(r)); });
        if (std::abs(*partner - std::conj(r)) > 1e-7 * std::max(1.0, std::abs(r))) {
            return std::nullopt;
        }
        lower.erase(partner);
        out.push_back({{r, std::conj(r)}, std::abs(r)});
    }
    std::ranges::sort(real, std::greater{}, [](double v) { return std::abs(v); });
    for (std::size_t i = 0; i < real.size(); i += 2) {
        RootGroup g{{real[i]}, std::abs(real[i])};
        if (i + 1 < real.size()) {
            g.roots.emplace_back(real.at(i + 1));
        }
        out.push_back(std::move(g));
    }
    return out;
}

// --- Exact stability -------------------------------------------------------------

// Jury's recursion on integers: |a_n| < |a_0|, then b_i = a_0 a_i - a_n a_{n-i}.
[[nodiscard]] auto jury_integers(std::vector<BigInt> a) -> bool {
    while (a.size() > 1) {
        const BigInt& lead = a.front();
        const BigInt& tail = a.back();
        if (!(tail.abs() < lead.abs())) {
            return false;
        }
        std::vector<BigInt> next;
        const std::size_t n = a.size() - 1;
        BigInt common;
        for (std::size_t i = 0; i < n; ++i) {
            next.push_back(lead * a[i] - tail * a.at(n - i));
            common = BigInt::gcd(common, next.back());
        }
        if (common > BigInt::from_i64(1)) {
            for (BigInt& v : next) {
                if (auto q = v.divide(common)) {
                    v = std::move(*q);
                }
            }
        }
        a = std::move(next);
    }
    return true;
}

[[nodiscard]] auto check_filtering(std::span<const Section> sections, std::span<const double> x)
    -> bool {
    return finite_sections(sections) && all_finite(x);
}

// One direct form II transposed section over the signal, in place.
auto run_section(const Section& s, RVector& x, std::array<double, 2>& z) -> void {
    for (double& v : x) {
        const double in = v;
        const double out = s.b0 * in + z[0];
        z[0] = s.b1 * in - s.a1 * out + z[1];
        z[1] = s.b2 * in - s.a2 * out;
        v = out;
    }
}

}  // namespace

auto zpk_to_transfer(const Zpk& f) -> Result<TransferFunction> {
    if (!all_finite(f.zeros) || !all_finite(f.poles) || !finite(f.gain) ||
        f.zeros.size() > f.poles.size()) {
        return make_error<TransferFunction>(MathError::domain_error);
    }
    if (f.poles.size() > 64) {
        return make_error<TransferFunction>(MathError::not_implemented);
    }
    auto num = real_expand(f.zeros);
    auto den = real_expand(f.poles);
    if (!num || !den) {
        return make_error<TransferFunction>(MathError::domain_error);
    }
    TransferFunction out{.b = RVector(f.poles.size() - f.zeros.size(), 0.0), .a = std::move(*den)};
    for (double v : *num) {
        out.b.push_back(f.gain * v);
    }
    if (!all_finite(out.a) || !all_finite(out.b)) {
        return make_error<TransferFunction>(MathError::overflow);
    }
    if (!same_response([&](Complex z) { return zpk_at(f, z); },
                       [&](Complex z) { return transfer_at(out, z); })) {
        return make_error<TransferFunction>(MathError::inexact);
    }
    return out;
}

auto transfer_to_zpk(const TransferFunction& f) -> Result<Zpk> {
    if (!finite_transfer(f)) {
        return make_error<Zpk>(MathError::domain_error);
    }
    // In powers of z both polynomials need the same length.
    RVector b = f.b;
    RVector a = f.a;
    b.resize(std::max(f.a.size(), f.b.size()), 0.0);
    a.resize(b.size(), 0.0);
    return zip_results(roots_of(b), roots_of(a)).and_then(unpacked([&](auto zeros, auto poles) -> Result<Zpk> {
        const auto leading = std::ranges::find_if(b, [](double v) { return v != 0.0; });
        Zpk out{.zeros = std::move(zeros),
                .poles = std::move(poles),
                .gain = leading == b.end() ? 0.0 : *leading / a.front()};
        if (leading == b.end()) {
            out.zeros.clear();
        }
        if (!finite(out.gain)) {
            return make_error<Zpk>(MathError::overflow);
        }
        return std::move(out);
    }));
}

auto zpk_to_sections(const Zpk& f) -> Result<Sections> {
    if (!all_finite(f.zeros) || !all_finite(f.poles) || !finite(f.gain) ||
        f.zeros.size() > f.poles.size()) {
        return make_error<Sections>(MathError::domain_error);
    }
    if (f.poles.size() > 256) {
        return make_error<Sections>(MathError::not_implemented);
    }
    auto poles = group(f.poles);
    auto zeros = group(f.zeros);
    if (!poles || !zeros) {
        return make_error<Sections>(MathError::domain_error);
    }
    // A lone real pole can only take a lone zero, so it chooses first; then the sharpest.
    std::ranges::stable_sort(*poles, [](const RootGroup& x, const RootGroup& y) {
        if ((x.roots.size() == 1) != (y.roots.size() == 1)) {
            return x.roots.size() == 1;
        }
        return std::abs(1.0 - x.radius) < std::abs(1.0 - y.radius);
    });
    std::vector<std::pair<double, Section>> made;
    for (const RootGroup& p : *poles) {
        auto best = zeros->end();
        for (auto z = zeros->begin(); z != zeros->end(); ++z) {
            if (z->roots.size() <= p.roots.size() &&
                (best == zeros->end() || std::abs(z->roots.front() - p.roots.front()) <
                                             std::abs(best->roots.front() - p.roots.front()))) {
                best = z;
            }
        }
        const CVector num = best == zeros->end() ? CVector{1.0} : expand(best->roots);
        if (best != zeros->end()) {
            zeros->erase(best);
        }
        const CVector den = expand(p.roots);
        std::array<double, 3> b{};
        std::array<double, 3> a{};
        // Fewer zeros than poles is a delay.
        for (std::size_t i = 0; i < num.size(); ++i) {
            b.at(i + den.size() - num.size()) = num[i].real();
        }
        for (std::size_t i = 0; i < den.size(); ++i) {
            a.at(i) = den[i].real();
        }
        made.emplace_back(std::abs(1.0 - p.radius), Section{b[0], b[1], b[2], a[1], a[2]});
    }
    if (!zeros->empty()) {
        return make_error<Sections>(MathError::not_implemented);
    }
    std::ranges::stable_sort(made, std::greater{}, [](const auto& e) { return e.first; });
    Sections out;
    for (const auto& [distance, s] : made) {
        out.push_back(s);
    }
    if (out.empty()) {
        out.push_back({});
    }
    out.front().b0 *= f.gain;
    out.front().b1 *= f.gain;
    out.front().b2 *= f.gain;
    if (!std::ranges::all_of(out, finite_section)) {
        return make_error<Sections>(MathError::overflow);
    }
    return out;
}

auto sections_to_zpk(std::span<const Section> sections) -> Result<Zpk> {
    if (!finite_sections(sections)) {
        return make_error<Zpk>(MathError::domain_error);
    }
    Zpk out;
    const auto quadratic = [](double b, double c, CVector& into) {
        // Roots of z^2 + b z + c, the larger first to avoid cancellation.
        const Complex root = std::sqrt(Complex{0.25 * b * b - c, 0.0});
        const Complex big = b <= 0.0 ? -0.5 * b + root : -0.5 * b - root;
        into.push_back(big);
        into.push_back(big == Complex{} ? Complex{} : c / big);
    };
    for (const Section& s : sections) {
        const auto [b, a] = coefficients(s);
        // Degrees in z of the two polynomials once common factors of z are dropped.
        const std::size_t order = s.b2 != 0.0 || s.a2 != 0.0 ? 2 : s.b1 != 0.0 || s.a1 != 0.0 ? 1 : 0;
        const auto lead = static_cast<std::size_t>(
            std::ranges::find_if(b, [](double v) { return v != 0.0; }) - b.begin());
        if (lead > order) {
            out.gain = 0.0;
            continue;
        }
        out.gain *= b.at(lead);
        const std::size_t degree = order - lead;
        if (degree == 2) {
            quadratic(s.b1 / s.b0, s.b2 / s.b0, out.zeros);
        } else if (degree == 1) {
            out.zeros.emplace_back(-b.at(lead + 1) / b.at(lead));
        }
        if (order == 2) {
            quadratic(s.a1, s.a2, out.poles);
        } else if (order == 1) {
            out.poles.emplace_back(-s.a1);
        }
    }
    if (!all_finite(out.zeros) || !all_finite(out.poles) || !finite(out.gain)) {
        return make_error<Zpk>(MathError::overflow);
    }
    return out;
}

auto transfer_to_state_space(const TransferFunction& f) -> Result<StateSpace> {
    if (!finite_transfer(f)) {
        return make_error<StateSpace>(MathError::domain_error);
    }
    const std::size_t length = std::max(f.a.size(), f.b.size());
    if (length > 257) {
        return make_error<StateSpace>(MathError::not_implemented);
    }
    RVector a = f.a;
    RVector b = f.b;
    a.resize(length, 0.0);
    b.resize(length, 0.0);
    const double lead = f.a.front();
    for (std::size_t i = 0; i < length; ++i) {
        a[i] /= lead;
        b[i] /= lead;
    }
    const std::size_t n = length - 1;
    StateSpace s{.a = std::vector<RVector>(n, RVector(n, 0.0)), .b = RVector(n, 0.0),
                 .c = RVector(n, 0.0), .d = b.front()};
    for (std::size_t j = 0; j < n; ++j) {
        s.a.front()[j] = -a.at(j + 1);
        s.c[j] = b.at(j + 1) - s.d * a.at(j + 1);
    }
    for (std::size_t i = 1; i < n; ++i) {
        s.a[i].at(i - 1) = 1.0;
    }
    if (n > 0) {
        s.b.front() = 1.0;
    }
    if (!state_shape(s)) {
        return make_error<StateSpace>(MathError::overflow);
    }
    return s;
}

auto state_space_to_transfer(const StateSpace& s) -> Result<TransferFunction> {
    if (!state_shape(s)) {
        return make_error<TransferFunction>(MathError::domain_error);
    }
    const std::size_t n = s.a.size();
    if (n > 32) {
        return make_error<TransferFunction>(MathError::not_implemented);
    }
    if (n == 0) {
        return TransferFunction{.b = {s.d}, .a = {1.0}};
    }
    RVector plain;
    RVector closed;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            plain.push_back(s.a[i][j]);
            closed.push_back(s.a[i][j] - s.b[i] * s.c[j]);
        }
    }
    if (!all_finite(closed)) {
        return make_error<TransferFunction>(MathError::overflow);
    }
    const auto characteristic = [n](const RVector& m) -> std::optional<RVector> {
        auto values = eigenvalues_qr(m, n, 1e-15, 2000);
        if (!values) {
            return std::nullopt;
        }
        return real_expand(*values);
    };
    auto den = characteristic(plain);
    auto other = characteristic(closed);
    if (!den || !other) {
        return make_error<TransferFunction>(MathError::not_converged);
    }
    // det(zI - A + B C) = det(zI - A) (1 + C (zI - A)^-1 B).
    TransferFunction out{.b = {}, .a = std::move(*den)};
    for (std::size_t i = 0; i <= n; ++i) {
        out.b.push_back((*other)[i] + (s.d - 1.0) * out.a[i]);
    }
    if (!all_finite(out.a) || !all_finite(out.b)) {
        return make_error<TransferFunction>(MathError::overflow);
    }
    if (!same_response([&](Complex z) { return state_at(s, z); },
                       [&](Complex z) { return transfer_at(out, z); })) {
        return make_error<TransferFunction>(MathError::inexact);
    }
    return out;
}

auto sections_response(std::span<const Section> sections, std::span<const double> omega)
    -> Result<CVector> {
    if (!finite_sections(sections)) {
        return make_error<CVector>(MathError::domain_error);
    }
    return over(omega, [sections](Complex z) -> std::optional<Complex> {
        const Complex inverse = std::conj(z);
        Complex h{1.0, 0.0};
        for (const Section& s : sections) {
            const auto [b, a] = coefficients(s);
            const Complex den = evaluate(a, inverse).first;
            if (den == Complex{}) {
                return std::nullopt;
            }
            h *= evaluate(b, inverse).first / den;
        }
        return h;
    });
}

auto zpk_response(const Zpk& f, std::span<const double> omega) -> Result<CVector> {
    if (!all_finite(f.zeros) || !all_finite(f.poles) || !finite(f.gain)) {
        return make_error<CVector>(MathError::domain_error);
    }
    return over(omega, [&f](Complex z) { return zpk_at(f, z); });
}

auto transfer_response(const TransferFunction& f, std::span<const double> omega) -> Result<CVector> {
    if (!finite_transfer(f)) {
        return make_error<CVector>(MathError::domain_error);
    }
    return over(omega, [&f](Complex z) { return transfer_at(f, z); });
}

auto state_space_response(const StateSpace& s, std::span<const double> omega) -> Result<CVector> {
    if (!state_shape(s)) {
        return make_error<CVector>(MathError::domain_error);
    }
    return over(omega, [&s](Complex z) { return state_at(s, z); });
}

auto group_delay(std::span<const Section> sections, std::span<const double> omega)
    -> Result<RVector> {
    if (!finite_sections(sections) || omega.empty() || !all_finite(omega)) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector out;
    for (double w : omega) {
        const Complex inverse = std::polar(1.0, -w);
        double delay = 0.0;
        for (const Section& s : sections) {
            const auto [b, a] = coefficients(s);
            const auto num = evaluate(b, inverse);
            const auto den = evaluate(a, inverse);
            const auto vanishes = [](Complex v, const std::array<double, 3>& c) {
                return std::abs(v) <= 64.0 * kEps * (std::abs(c[0]) + std::abs(c[1]) + std::abs(c[2]));
            };
            if (vanishes(num.first, b) || vanishes(den.first, a)) {
                return make_error<RVector>(MathError::undefined_value);
            }
            delay += (num.second / num.first).real() - (den.second / den.first).real();
        }
        if (!finite(delay)) {
            return make_error<RVector>(MathError::overflow);
        }
        out.push_back(delay);
    }
    return out;
}

auto impulse_response(std::span<const Section> sections, std::size_t count) -> Result<RVector> {
    if (!finite_sections(sections) || count == 0) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (count > kMaxSamples) {
        return make_error<RVector>(MathError::not_implemented);
    }
    RVector x(count, 0.0);
    x.front() = 1.0;
    for (const Section& s : sections) {
        std::array<double, 2> state{};
        run_section(s, x, state);
    }
    if (!all_finite(x)) {
        return make_error<RVector>(MathError::overflow);
    }
    return x;
}

auto impulse_invariance(const TransferFunction& analog, double period) -> Result<TransferFunction> {
    // Here b and a are in descending powers of s.
    if (!finite_transfer(analog) || !finite(period) || !(period > 0.0) ||
        analog.b.size() >= analog.a.size()) {
        return make_error<TransferFunction>(MathError::domain_error);
    }
    const std::size_t n = analog.a.size() - 1;
    if (n > 24) {
        return make_error<TransferFunction>(MathError::not_implemented);
    }
    return roots_of(analog.a).and_then([&](const auto& poles) -> Result<TransferFunction> {
        // Residues r_i = b(p_i) / a'(p_i); a(s) = a0 prod (s - p).
        CVector residues;
        CVector images;
        for (std::size_t i = 0; i < n; ++i) {
            const Complex p = poles[i];
            Complex numerator{};
            for (double v : analog.b) {
                numerator = numerator * p + v;
            }
            Complex derivative{analog.a.front(), 0.0};
            for (std::size_t j = 0; j < n; ++j) {
                if (j != i) {
                    const Complex gap = p - poles[j];
                    if (std::abs(gap) <= 1e-5 * std::max(1.0, std::abs(p))) {
                        return make_error<TransferFunction>(MathError::not_implemented);
                    }
                    derivative *= gap;
                }
            }
            residues.push_back(numerator / derivative);
            images.push_back(std::exp(p * period));
        }
        // sum r_i T / (1 - e^{p_i T} z^-1) over a common denominator.
        CVector numerator(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            CVector others = images;
            others.erase(others.begin() + static_cast<std::ptrdiff_t>(i));
            const CVector part = expand(others);
            for (std::size_t k = 0; k < n; ++k) {
                numerator[k] += period * residues[i] * part[k];
            }
        }
        auto den = real_expand(images);
        if (!den) {
            return make_error<TransferFunction>(MathError::not_converged);
        }
        TransferFunction out{.b = {}, .a = std::move(*den)};
        for (const Complex& v : numerator) {
            out.b.push_back(v.real());
        }
        if (!all_finite(out.a) || !all_finite(out.b)) {
            return make_error<TransferFunction>(MathError::overflow);
        }
        return std::move(out);
    });
}

auto jury_stable(std::span<const double> denominator) -> Result<bool> {
    if (denominator.empty() || !all_finite(denominator) || denominator.front() == 0.0) {
        return make_error<bool>(MathError::domain_error);
    }
    if (denominator.size() > 33) {
        return make_error<bool>(MathError::not_implemented);
    }
    // Every finite double is an integer times a power of two.
    int lowest = std::numeric_limits<int>::max();
    std::vector<std::pair<std::int64_t, int>> parts;
    for (double v : denominator) {
        int exponent = 0;
        const double mantissa = std::frexp(v, &exponent);
        const auto whole = static_cast<std::int64_t>(std::ldexp(mantissa, 53));
        parts.emplace_back(whole, exponent - 53);
        if (whole != 0) {
            lowest = std::min(lowest, exponent - 53);
        }
    }
    const BigInt two = BigInt::from_i64(2);
    std::vector<BigInt> a;
    for (const auto& [whole, exponent] : parts) {
        a.push_back(whole == 0 ? BigInt{}
                               : BigInt::from_i64(whole) *
                                     two.pow(static_cast<std::uint64_t>(exponent - lowest)));
    }
    return jury_integers(std::move(a));
}

auto jury_stable_exact(std::span<const Rational> denominator) -> Result<bool> {
    if (denominator.empty() || denominator.front().numerator() == 0) {
        return make_error<bool>(MathError::domain_error);
    }
    if (denominator.size() > 33) {
        return make_error<bool>(MathError::not_implemented);
    }
    std::vector<BigInt> a;
    for (std::size_t i = 0; i < denominator.size(); ++i) {
        BigInt v = BigInt::from_i64(denominator[i].numerator());
        for (std::size_t j = 0; j < denominator.size(); ++j) {
            if (j != i) {
                v = v * BigInt::from_i64(denominator[j].denominator());
            }
        }
        a.push_back(std::move(v));
    }
    return jury_integers(std::move(a));
}

auto sections_stable(std::span<const Section> sections) -> Result<bool> {
    if (!finite_sections(sections)) {
        return make_error<bool>(MathError::domain_error);
    }
    for (const Section& s : sections) {
        const std::array<double, 3> a{1.0, s.a1, s.a2};
        auto stable = jury_stable(a);
        if (!stable || !*stable) {
            return stable;
        }
    }
    return true;
}

auto minimum_phase(const Zpk& f) -> Result<Zpk> {
    if (!all_finite(f.zeros) || !all_finite(f.poles) || !finite(f.gain)) {
        return make_error<Zpk>(MathError::domain_error);
    }
    Zpk out = f;
    for (Complex& z : out.zeros) {
        const double radius = std::abs(z);
        if (radius > 1.0) {
            // |e^{iw} - z| = |z| |e^{iw} - 1 / conj(z)|
            out.gain *= radius;
            z = 1.0 / std::conj(z);
        }
    }
    if (!finite(out.gain)) {
        return make_error<Zpk>(MathError::overflow);
    }
    return out;
}

auto reflection_coefficients(std::span<const double> polynomial) -> Result<RVector> {
    if (polynomial.empty() || !all_finite(polynomial) || polynomial.front() == 0.0) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (polynomial.size() > 257) {
        return make_error<RVector>(MathError::not_implemented);
    }
    RVector a(polynomial.begin(), polynomial.end());
    const double lead = a.front();
    std::ranges::for_each(a, [lead](double& v) { v /= lead; });
    RVector k(a.size() - 1);
    for (std::size_t m = k.size(); m > 0; --m) {
        const double reflection = a.at(m);
        k.at(m - 1) = reflection;
        const double scale = (1.0 - reflection) * (1.0 + reflection);
        if (m > 1 && scale == 0.0) {
            return make_error<RVector>(MathError::undefined_value);
        }
        RVector lower(m);
        lower.front() = 1.0;
        for (std::size_t i = 1; i < m; ++i) {
            lower[i] = (a[i] - reflection * a.at(m - i)) / scale;
        }
        a = std::move(lower);
    }
    if (!all_finite(k)) {
        return make_error<RVector>(MathError::overflow);
    }
    return k;
}

auto from_reflection_coefficients(std::span<const double> k) -> Result<RVector> {
    if (!all_finite(k)) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (k.size() > 256) {
        return make_error<RVector>(MathError::not_implemented);
    }
    RVector a{1.0};
    for (double reflection : k) {
        RVector next = a;
        next.push_back(0.0);
        for (std::size_t i = 1; i < next.size(); ++i) {
            next[i] += reflection * a.at(a.size() - i);
        }
        a = std::move(next);
    }
    if (!all_finite(a)) {
        return make_error<RVector>(MathError::overflow);
    }
    return a;
}

auto lattice_fir(std::span<const double> k, std::span<const double> x) -> Result<RVector> {
    if (!all_finite(k) || !all_finite(x)) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (k.size() > 256 || x.size() > kMaxSamples / 16) {
        return make_error<RVector>(MathError::not_implemented);
    }
    RVector delayed(k.size(), 0.0);
    RVector out;
    for (double v : x) {
        double forward = v;
        double backward = v;
        for (std::size_t m = 0; m < k.size(); ++m) {
            const double previous = delayed[m];
            delayed[m] = backward;
            backward = k[m] * forward + previous;
            forward += k[m] * previous;
        }
        out.push_back(forward);
    }
    if (!all_finite(out)) {
        return make_error<RVector>(MathError::overflow);
    }
    return out;
}

auto lattice_all_pole(std::span<const double> k, std::span<const double> x) -> Result<RVector> {
    if (!all_finite(k) || !all_finite(x)) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (k.size() > 256 || x.size() > kMaxSamples / 16) {
        return make_error<RVector>(MathError::not_implemented);
    }
    // delayed[m] is the backward signal of stage m from the previous sample.
    RVector delayed(k.size() + 1, 0.0);
    RVector out;
    for (double v : x) {
        double forward = v;
        for (std::size_t m = k.size(); m-- > 0;) {
            forward -= k[m] * delayed[m];
            delayed.at(m + 1) = k[m] * forward + delayed[m];
        }
        delayed.front() = forward;
        out.push_back(forward);
    }
    if (!all_finite(out)) {
        return make_error<RVector>(MathError::overflow);
    }
    return out;
}

auto filter_sections(std::span<const Section> sections, std::span<const double> x,
                     std::span<const std::array<double, 2>> state) -> Result<Filtered> {
    if (!check_filtering(sections, x) || (!state.empty() && state.size() != sections.size()) ||
        !std::ranges::all_of(state, [](const auto& z) { return all_finite(z); })) {
        return make_error<Filtered>(MathError::domain_error);
    }
    if (x.size() > kMaxSamples) {
        return make_error<Filtered>(MathError::not_implemented);
    }
    Filtered out{.output = RVector(x.begin(), x.end()),
                 .state = {state.begin(), state.end()}};
    out.state.resize(sections.size());
    for (std::size_t i = 0; i < sections.size(); ++i) {
        run_section(sections[i], out.output, out.state[i]);
    }
    if (!all_finite(out.output) ||
        !std::ranges::all_of(out.state, [](const auto& z) { return all_finite(z); })) {
        return make_error<Filtered>(MathError::overflow);
    }
    return out;
}

auto steady_state(std::span<const Section> sections)
    -> Result<std::vector<std::array<double, 2>>> {
    using States = std::vector<std::array<double, 2>>;
    if (!finite_sections(sections)) {
        return make_error<States>(MathError::domain_error);
    }
    States out;
    double level = 1.0;
    for (const Section& s : sections) {
        const double den = 1.0 + s.a1 + s.a2;
        if (den == 0.0) {
            return make_error<States>(MathError::undefined_value);
        }
        const double y = level * (s.b0 + s.b1 + s.b2) / den;
        const std::array<double, 2> z{y - s.b0 * level, s.b2 * level - s.a2 * y};
        if (!all_finite(z) || !finite(y)) {
            return make_error<States>(MathError::overflow);
        }
        out.push_back(z);
        level = y;
    }
    return out;
}

auto filter_forward_backward(std::span<const Section> sections, std::span<const double> x)
    -> Result<RVector> {
    if (!check_filtering(sections, x)) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (x.size() > kMaxSamples) {
        return make_error<RVector>(MathError::not_implemented);
    }
    const auto b_short = std::ranges::count_if(sections, [](const Section& s) { return s.b2 == 0.0; });
    const auto a_short = std::ranges::count_if(sections, [](const Section& s) { return s.a2 == 0.0; });
    const std::size_t pad =
        3 * (2 * sections.size() + 1 - static_cast<std::size_t>(std::min(b_short, a_short)));
    if (x.size() <= pad) {
        return make_error<RVector>(MathError::domain_error);
    }
    return steady_state(sections).and_then([&](const auto& rest) -> Result<RVector> {
        RVector extended;
        for (std::size_t i = pad; i > 0; --i) {
            extended.push_back(2.0 * x.front() - x[i]);
        }
        extended.insert(extended.end(), x.begin(), x.end());
        for (std::size_t i = 1; i <= pad; ++i) {
            extended.push_back(2.0 * x.back() - x.subspan(x.size() - 1 - i, 1).front());
        }
        for (int pass = 0; pass < 2; ++pass) {
            const double first = extended.front();
            for (std::size_t i = 0; i < sections.size(); ++i) {
                std::array<double, 2> state{rest[i][0] * first, rest[i][1] * first};
                run_section(sections[i], extended, state);
            }
            std::ranges::reverse(extended);
        }
        const auto middle = std::span<const double>{extended}.subspan(pad, x.size());
        RVector out(middle.begin(), middle.end());
        if (!all_finite(out)) {
            return make_error<RVector>(MathError::overflow);
        }
        return std::move(out);
    });
}

auto filter_transfer(const TransferFunction& f, std::span<const double> x) -> Result<RVector> {
    if (!finite_transfer(f) || !all_finite(x)) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (x.size() > kMaxSamples / 16) {
        return make_error<RVector>(MathError::not_implemented);
    }
    RVector out(x.size(), 0.0);
    for (std::size_t n = 0; n < x.size(); ++n) {
        double sum = 0.0;
        for (std::size_t k = 0; k < std::min(f.b.size(), n + 1); ++k) {
            sum += f.b[k] * x.subspan(n - k, 1).front();
        }
        for (std::size_t k = 1; k < std::min(f.a.size(), n + 1); ++k) {
            sum -= f.a[k] * out.at(n - k);
        }
        out[n] = sum / f.a.front();
    }
    if (!all_finite(out)) {
        return make_error<RVector>(MathError::overflow);
    }
    return out;
}

}  // namespace nimblecas::filters
