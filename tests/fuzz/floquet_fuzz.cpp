// Fuzz tests for nimblecas.floquet (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.odesolve;
import nimblecas.special;
import nimblecas.floquet;

using namespace nimblecas;
using std::numbers::pi;

namespace {

using Complex = std::complex<double>;
using fuzz::Verdict;
using Values = std::vector<double>;

constexpr std::size_t kN = 3;

auto entry(Values& m, std::size_t i, std::size_t j) -> double& { return m.at(i * kN + j); }
auto entry(std::span<const double> m, std::size_t i, std::size_t j) -> double { return m.subspan(i * kN).subspan(j).front(); }

auto times(std::span<const double> a, std::span<const double> b) -> Values {
    Values r(kN * kN, 0.0);
    for (std::size_t i = 0; i < kN; ++i) {
        for (std::size_t j = 0; j < kN; ++j) {
            for (std::size_t k = 0; k < kN; ++k) {
                entry(r, i, j) += entry(a, i, k) * entry(b, k, j);
            }
        }
    }
    return r;
}
auto identity() -> Values { return {1, 0, 0, 0, 1, 0, 0, 0, 1}; }
auto frobenius_gap(std::span<const double> a, std::span<const double> b) -> double {
    double sum = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        sum += (a[i] - b[i]) * (a[i] - b[i]);
    }
    return std::sqrt(sum);
}
// Taylor series with squaring: an implementation independent of the module's.
auto expm(Values a) -> Values {
    for (double& x : a) {
        x /= 1024.0;
    }
    Values sum = identity();
    Values term = identity();
    for (int k = 1; k < 16; ++k) {
        term = times(term, a);
        for (std::size_t i = 0; i < term.size(); ++i) {
            term[i] /= k;
            sum[i] += term[i];
        }
    }
    for (int k = 0; k < 10; ++k) {
        sum = times(sum, sum);
    }
    return sum;
}

auto matrices(double bound) -> fuzz::Domain<Values> {
    return fuzz::vectors_of(fuzz::reals(-bound, bound), kN * kN, kN * kN);
}
auto periods() -> fuzz::Domain<double> { return fuzz::reals(0.1, 3.0); }

// A(t) = c + s sin(2 pi t / T) + d cos(4 pi t / T).
auto periodic(Values c, Values s, Values d, double period) -> PeriodicCoefficient {
    return [=](double t, std::span<double> a) -> Result<void> {
        const double w = 2 * pi * t / period;
        for (std::size_t i = 0; i < a.size(); ++i) {
            a[i] = c[i] + s[i] * std::sin(w) + d[i] * std::cos(2 * w);
        }
        return {};
    };
}

auto constant_is_exponential(const Values& a, double period) -> Verdict {
    const auto m = monodromy(periodic(a, Values(9, 0.0), Values(9, 0.0), period), kN, period);
    if (!m) {
        return std::string{to_string_view(m.error())};
    }
    Values at = a;
    for (double& x : at) {
        x *= period;
    }
    const Values expected = expm(at);
    double size = 0.0;
    for (const double x : expected) {
        size += std::abs(x);
    }
    const double off = frobenius_gap(m->matrix(), expected);
    if (off > 10 * m->error_estimate() + 1e-9 * size) {
        return std::format("off by {} with estimate {}", off, m->error_estimate());
    }
    if (m->error_estimate() > 1e-5 * (1 + size)) {
        return std::format("estimate {}", m->error_estimate());
    }
    return fuzz::pass();
}

// Liouville, the group property Phi(t + T) = Phi(t) M through the factorisation, and P periodic.
auto liouville_and_factorisation(const Values& c, const Values& s, const Values& d, double period,
                                 double t) -> Verdict {
    const auto a = periodic(c, s, d, period);
    const auto m = monodromy(a, kN, period);
    if (!m) {
        return std::string{to_string_view(m.error())};
    }
    double size = 0.0;
    for (const double x : m->matrix()) {
        size = std::max(size, std::abs(x));
    }
    const double expected_trace = period * (c[0] + c[4] + c[8]);
    if (std::abs(m->trace_integral() - expected_trace) > 1e-8) {
        return "trace integral";
    }
    // det M is only as good as M is, relative to the smallest multiplier.
    const auto values = floquet_multipliers(m->matrix(), kN);
    if (!values) {
        return std::string{to_string_view(values.error())};
    }
    if (std::abs(values->back()) > 1e-3 && size < 1e3) {
        const auto defect = m->liouville_defect();
        if (!defect || *defect > 1e-5) {
            return std::format("Liouville defect {}", defect ? *defect : -1.0);
        }
    }
    const auto f = floquet_factorisation(*m);
    if (!f) {
        return fuzz::skip();
    }
    if (f->residual() > 1e-6) {
        return "residual";
    }
    const double tau = t * period;
    const auto p = f->periodic_factor(tau);
    const auto q = f->periodic_factor(tau + static_cast<double>(f->period_multiple()) * period);
    const auto phi = m->fundamental(tau);
    if (!p || !q || !phi) {
        return "P or Phi";
    }
    double scale = 0.0;
    for (const double x : *p) {
        scale = std::max(scale, std::abs(x));
    }
    if (frobenius_gap(*p, *q) > 1e-6 * (1 + scale)) {
        return std::format("P not periodic: {}", frobenius_gap(*p, *q));
    }
    Values r(f->exponent_matrix().begin(), f->exponent_matrix().end());
    for (double& x : r) {
        x *= tau;
    }
    const Values back = times(*p, expm(r));
    if (frobenius_gap(back, *phi) > 1e-5 * (1 + scale * std::exp(3 * std::abs(tau) * frobenius_gap(r, Values(9, 0.0))) * 1e-3 + size)) {
        return std::format("P exp(Rt) != Phi: {}", frobenius_gap(back, *phi));
    }
    return fuzz::pass();
}

// A(t) = Q B Q^T + Q' Q^T with Q the rotation by pi t / T in the first two coordinates has
// Phi(t) = Q(t) exp(B t), so M = diag(-1, -1, 1) exp(B T). A has period T only for B that commutes
// with that diagonal matrix.
auto rotating_frame(const Values& drawn, double period, double t) -> Verdict {
    Values b = drawn;
    b[2] = b[5] = b[6] = b[7] = 0.0;
    const auto q = [period](double s) {
        const double c = std::cos(pi * s / period);
        const double n = std::sin(pi * s / period);
        return Values{c, -n, 0, n, c, 0, 0, 0, 1};
    };
    const PeriodicCoefficient a = [=](double s, std::span<double> out) -> Result<void> {
        const Values r = q(s);
        const Values transpose{r[0], r[3], 0, r[1], r[4], 0, 0, 0, 1};
        Values full = times(times(r, b), transpose);
        full[1] -= pi / period;
        full[3] += pi / period;
        std::ranges::copy(full, out.begin());
        return {};
    };
    const auto exact = [&](double s) {
        Values scaled = b;
        for (double& x : scaled) {
            x *= s;
        }
        return times(q(s), expm(scaled));
    };
    const auto m = monodromy(a, kN, period);
    if (!m) {
        return std::string{to_string_view(m.error())};
    }
    const Values whole = exact(period);
    double size = 0.0;
    for (const double x : whole) {
        size += std::abs(x);
    }
    if (frobenius_gap(m->matrix(), whole) > 10 * m->error_estimate() + 1e-9 * size) {
        return "monodromy";
    }
    const auto f = floquet_factorisation(*m);
    if (!f) {
        return fuzz::skip();
    }
    // Inside the first period, and in a later one, where P needs the half turn.
    for (const double s : {t * period, (1 + t) * period, (t - 1) * period}) {
        const auto p = f->periodic_factor(s);
        if (!p) {
            return "P";
        }
        Values r(f->exponent_matrix().begin(), f->exponent_matrix().end());
        for (double& x : r) {
            x *= s;
        }
        const Values want = exact(s);
        double scale = 1.0;
        for (const double x : want) {
            scale += std::abs(x);
        }
        const Values back = times(*p, expm(r));
        if (frobenius_gap(back, want) > 1e-5 * scale * scale) {
            return std::format("P exp(Rt) != Phi at {}: {}", s, frobenius_gap(back, want));
        }
    }
    return fuzz::pass();
}

// Phi(t1, t0) = Phi(t1, s) Phi(s, t0), and the complex normal form reproduces Phi.
auto fundamental_composes(const Values& c, const Values& s, double t0, double mid, double t1) -> Verdict {
    const auto a = periodic(c, s, Values(9, 0.0), 2.0);
    const auto whole = principal_fundamental_matrix(a, kN, t0, t1);
    const auto first = principal_fundamental_matrix(a, kN, t0, mid);
    const auto second = principal_fundamental_matrix(a, kN, mid, t1);
    if (!whole || !first || !second) {
        return fuzz::skip();
    }
    double size = 1.0;
    for (const double x : *first) {
        size += std::abs(x);
    }
    double other = 1.0;
    for (const double x : *second) {
        other += std::abs(x);
    }
    if (frobenius_gap(times(*second, *first), *whole) > 1e-8 * size * other) {
        return "does not compose";
    }
    return fuzz::pass();
}

auto complex_form(const Values& c, const Values& s, double period, double t) -> Verdict {
    const auto a = periodic(c, s, Values(9, 0.0), period);
    const auto m = monodromy(a, kN, period);
    if (!m) {
        return std::string{to_string_view(m.error())};
    }
    const auto f = complex_floquet_factorisation(*m);
    if (!f) {
        return fuzz::skip();
    }
    const auto p = f->periodic_factor(t * period);
    const auto q = f->periodic_factor((t + 1) * period);
    const auto phi = m->fundamental(t * period);
    if (!p || !q || !phi || f->residual() > 1e-6) {
        return "P or residual";
    }
    const auto multiply = [](const std::vector<Complex>& x, const std::vector<Complex>& y) {
        std::vector<Complex> r(9, 0.0);
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                for (std::size_t k = 0; k < 3; ++k) {
                    r.at(i * 3 + j) += x.at(i * 3 + k) * y.at(k * 3 + j);
                }
            }
        }
        return r;
    };
    // exp(z B) by its series.
    const auto power = [&](double z) {
        std::vector<Complex> sum(9, 0.0);
        sum[0] = sum[4] = sum[8] = 1.0;
        auto term = sum;
        std::vector<Complex> scaled(f->exponent_matrix().begin(), f->exponent_matrix().end());
        for (Complex& x : scaled) {
            x *= z / 64.0;
        }
        for (int n = 1; n < 30; ++n) {
            term = multiply(term, scaled);
            for (std::size_t i = 0; i < 9; ++i) {
                term[i] /= static_cast<double>(n);
                sum[i] += term[i];
            }
        }
        for (int n = 0; n < 6; ++n) {
            sum = multiply(sum, sum);
        }
        return sum;
    };
    const auto size = [](const auto& values) {
        double sum = 0.0;
        for (const auto& x : values) {
            sum += std::norm(x);
        }
        return std::sqrt(sum);
    };
    const auto forward = power(t * period);
    const auto back = multiply(*p, forward);
    // P = Phi exp(-Bt) is rounded relative to the sizes of its factors, and exp(Bt) enlarges that.
    const double rounding = 1e-13 * size(*phi) * size(power(-t * period)) * size(forward);
    double scale = 1.0;
    double off = 0.0;
    double drift = 0.0;
    for (std::size_t i = 0; i < 9; ++i) {
        scale = std::max(scale, std::abs((*p)[i]));
        off = std::max(off, std::abs(back[i] - (*phi)[i]));
        drift = std::max(drift, std::abs((*p)[i] - (*q)[i]));
    }
    if (off > 1e-9 * scale * scale + rounding || drift > 1e-6 * scale) {
        return std::format("off {} drift {}", off, drift);
    }
    return fuzz::pass();
}

// Uncoupled oscillators in symplectically sheared coordinates: the multipliers are e^{+-i a} and
// e^{+-i b}, and the signatures come from the signs of a and b.
auto krein(double a, double b, double shear) -> Verdict {
    const auto rotation = [](double x, double y) {
        return Values{std::cos(x), 0, std::sin(x), 0, 0, std::cos(y), 0, std::sin(y),
                      -std::sin(x), 0, std::cos(x), 0, 0, -std::sin(y), 0, std::cos(y)};
    };
    const auto multiply = [](const Values& x, const Values& y) {
        Values r(16, 0.0);
        for (std::size_t i = 0; i < 4; ++i) {
            for (std::size_t j = 0; j < 4; ++j) {
                for (std::size_t k = 0; k < 4; ++k) {
                    r.at(i * 4 + j) += x.at(i * 4 + k) * y.at(k * 4 + j);
                }
            }
        }
        return r;
    };
    // q' = S q, p' = S^-T p is symplectic.
    const Values s{1, shear, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, -shear, 1};
    const Values inverse{1, -shear, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, shear, 1};
    const auto spectrum = hamiltonian_spectrum(multiply(multiply(s, rotation(a, b)), inverse), 4, 1e-12);
    if (!spectrum) {
        return std::string{to_string_view(spectrum.error())};
    }
    const double apart = std::min({std::abs(std::sin(a)), std::abs(std::sin(b)),
                                   std::abs(std::cos(a) - std::cos(b))});
    if (spectrum->reciprocal_defect > 1e-6) {
        return "not reciprocal";
    }
    if (spectrum->stability == HamiltonianStability::unstable) {
        return "called unstable";
    }
    if (apart > 0.05) {
        if (spectrum->stability != HamiltonianStability::strongly_stable) {
            return "undecided although apart";
        }
        int total = 0;
        for (const auto& mu : spectrum->multipliers) {
            const bool first = std::abs(mu.value.real() - std::cos(a)) < std::abs(mu.value.real() - std::cos(b));
            const double angle = first ? a : b;
            const int wanted = (mu.value.imag() > 0) == (std::sin(angle) > 0) ? -1 : 1;
            total += mu.krein_signature == wanted ? 1 : 0;
        }
        // e^{i a} belongs to the first oscillator with the sign of sin a.
        if (total != 4) {
            return std::format("{} signatures right", total);
        }
    }
    return fuzz::pass();
}

// S diag(values) S^-1: the verdict may be undecided, never wrong.
auto verdict_is_never_wrong(const Values& s, const Values& lambda, double noise) -> Verdict {
    Values basis = identity();
    for (std::size_t i = 0; i < basis.size(); ++i) {
        basis[i] += 0.2 * s[i];
    }
    // The inverse by the Neumann series: ||0.2 s|| < 1 for the entries drawn.
    Values inverse = identity();
    Values power = identity();
    Values small(9);
    for (std::size_t i = 0; i < 9; ++i) {
        small[i] = -0.2 * s[i];
    }
    for (int k = 0; k < 80; ++k) {
        power = times(power, small);
        for (std::size_t i = 0; i < 9; ++i) {
            inverse[i] += power[i];
        }
    }
    const Values diagonal{lambda[0], 0, 0, 0, lambda[1], 0, 0, 0, lambda[2]};
    Values m = times(times(basis, diagonal), inverse);
    m[1] += noise;
    const auto v = floquet_stability(m, kN, std::abs(noise) + 1e-12);
    if (!v) {
        return std::string{to_string_view(v.error())};
    }
    const bool stable = std::ranges::all_of(lambda, [](double x) { return std::abs(x) < 1.0; });
    const bool unstable = std::ranges::any_of(lambda, [](double x) { return std::abs(x) > 1.0; });
    if (v->stability == FloquetStability::asymptotically_stable && !stable) {
        return "called stable";
    }
    if (v->stability == FloquetStability::unstable && !unstable) {
        return "called unstable";
    }
    const bool clear = std::ranges::all_of(lambda, [](double x) { return std::abs(std::abs(x) - 1.0) > 0.2; });
    if (clear && std::abs(noise) < 1e-6 && v->stability == FloquetStability::undecided) {
        return "undecided although clear";
    }
    return fuzz::pass();
}

auto mathieu_region_matches_discriminant(double a, double q) -> Verdict {
    const auto region = mathieu_region(a, q);
    const auto d = mathieu_discriminant(a, q);
    if (!region || !d) {
        return fuzz::skip();
    }
    if (region->kind == MathieuKind::stable_band && d->stability == HillStability::unstable) {
        return std::format("band {} but trace {}", region->index, d->discriminant);
    }
    if (region->kind == MathieuKind::tongue && d->stability == HillStability::stable) {
        return std::format("tongue {} but trace {}", region->index, d->discriminant);
    }
    const auto nu = mathieu_exponent(a, q);
    if (!nu) {
        return "no exponent";
    }
    if (region->kind != MathieuKind::boundary) {
        const Complex c = std::cos(pi * *nu);
        const double half = 0.5 * d->discriminant;
        // Where rounding puts the trace on the wrong side of +-2 the exponent is clamped.
        if (std::abs(c - half) > 1e-6 * (1 + std::abs(half))) {
            return std::format("cos(pi nu) = {} against {}", c.real(), half);
        }
    }
    return fuzz::pass();
}

// Next to the poles a = k^2 the two ways still agree within their own estimates.
auto determinant_next_to_poles(std::int64_t k, double exponent, double side, double t) -> Verdict {
    const double a = static_cast<double>(k * k) + (side < 0 ? -1.0 : 1.0) * std::pow(10.0, -exponent);
    const std::vector<double> theta{t};
    const auto h = hill_determinant(a, theta);
    const auto d = hill_discriminant([&](double x) -> Result<double> { return a + 2 * t * std::cos(2 * x); }, pi);
    if (!h || !d) {
        return fuzz::skip();
    }
    if (std::abs(h->discriminant - d->discriminant) > 3 * (h->error_estimate + d->error_estimate) + 2e-10) {
        return std::format("a = {}: {} against {} with {} and {}", a, h->discriminant, d->discriminant,
                           h->error_estimate, d->error_estimate);
    }
    return fuzz::pass();
}

// Every point of the stated range has a region.
auto region_in_stated_range(double q, double share) -> Verdict {
    const double a = std::lerp(-2.0 * std::abs(q), 1500.0, share);
    const auto region = mathieu_region(a, q);
    if (!region) {
        return std::format("a = {}, q = {}: {}", a, q, to_string_view(region.error()));
    }
    return fuzz::pass();
}

auto determinant_matches_integration(double a, const Values& theta) -> Verdict {
    const auto h = hill_determinant(a, theta);
    const auto d = hill_discriminant(
        [&](double x) -> Result<double> {
            double sum = a;
            for (std::size_t k = 0; k < theta.size(); ++k) {
                sum += 2 * theta[k] * std::cos(2 * static_cast<double>(k + 1) * x);
            }
            return sum;
        },
        pi);
    if (!h || !d) {
        return fuzz::skip();
    }
    const double off = std::abs(h->discriminant - d->discriminant);
    if (off > 10 * (h->error_estimate + d->error_estimate) + 1e-9 * (1 + std::abs(d->discriminant))) {
        return std::format("{} against {} with {} and {}", h->discriminant, d->discriminant,
                           h->error_estimate, d->error_estimate);
    }
    return fuzz::pass();
}

auto characteristic_values_are_edges(const Values& theta) -> Verdict {
    const auto values = hill_characteristic_values(theta, 5);
    if (!values) {
        return std::string{to_string_view(values.error())};
    }
    if (!std::ranges::is_sorted(*values)) {
        return "not sorted";
    }
    for (std::size_t n = 0; n < values->size(); ++n) {
        const double a = values->at(n);
        const auto d = hill_determinant(a, theta);
        const auto i = hill_discriminant(
            [&](double x) -> Result<double> {
                double sum = a;
                for (std::size_t k = 0; k < theta.size(); ++k) {
                    sum += 2 * theta[k] * std::cos(2 * static_cast<double>(k + 1) * x);
                }
                return sum;
            },
            pi);
        if (!i) {
            return std::string{to_string_view(i.error())};
        }
        // Value 0 and the pairs (2m-1, 2m): the sign of the trace is (-1)^m.
        const double expected = ((n + 1) / 2) % 2 == 0 ? 2.0 : -2.0;
        if (std::abs(i->discriminant - expected) > 1e-5) {
            return std::format("value {} = {}: trace {}", n, a, i->discriminant);
        }
    }
    return fuzz::pass();
}

// r' = k r (1 - r^2), theta' = w has the unit circle with period 2 pi / w and multiplier
// exp(-4 pi k / w).
auto circle_orbit(double k, double w, double angle) -> Verdict {
    const OdeRhs f = [=](double, std::span<const double> y, std::span<double> dy) -> Result<void> {
        const double g = k * (1 - y[0] * y[0] - y[1] * y[1]);
        dy[0] = g * y[0] - w * y[1];
        dy[1] = g * y[1] + w * y[0];
        return {};
    };
    const Values guess{1.03 * std::cos(angle), 1.03 * std::sin(angle)};
    const auto orbit = find_periodic_orbit(f, guess, 1.05 * 2 * pi / w);
    if (!orbit) {
        return std::string{to_string_view(orbit.error())};
    }
    const double mu = std::exp(-4 * pi * k / w);
    if (std::abs(orbit->period - 2 * pi / w) > 1e-7 || orbit->multipliers.size() != 1 ||
        std::abs(orbit->multipliers[0] - mu) > 1e-5 * (1 + mu)) {
        return std::format("period {}, multiplier {}", orbit->period, orbit->multipliers[0].real());
    }
    const auto expected = k > 0 ? FloquetStability::asymptotically_stable : FloquetStability::unstable;
    if (std::abs(k) / w > 0.02 && orbit->stability != expected) {
        return "stability";
    }
    return fuzz::pass();
}

auto gauss_is_symplectic(double a, double q) -> Verdict {
    const PeriodicCoefficient hill = [=](double s, std::span<double> out) -> Result<void> {
        out[0] = 0.0;
        out[1] = 1.0;
        out[2] = -(a - 2 * q * std::cos(2 * s));
        out[3] = 0.0;
        return {};
    };
    const auto m = monodromy(hill, 2, pi, {.symplectic_steps = 40});
    if (!m) {
        return fuzz::skip();
    }
    const auto defect = symplectic_defect(m->matrix(), 2);
    double size = 1.0;
    for (const double x : m->matrix()) {
        size += x * x;
    }
    if (!defect || *defect > 1e-11 * size) {
        return std::format("defect {}", defect ? *defect : -1.0);
    }
    const auto d = mathieu_discriminant(a, q);
    if (d && std::abs(m->matrix()[0] + m->matrix()[3] - d->discriminant) > 1e-5 * size) {
        return "discriminant";
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto any = fuzz::vectors_of(fuzz::any_real(), 0, 10);
    const auto theta = fuzz::vectors_of(fuzz::reals(-3, 3), 0, 3);
    const auto size = fuzz::integers(0, 5);
    const auto wide = fuzz::mixed(fuzz::reals(-5, 30), fuzz::any_real(), 0.1);
    const auto q_values = fuzz::mixed(fuzz::reals(-8, 8), fuzz::any_real(), 0.1);
    return fuzz::Suite("fuzz: nimblecas.floquet", 60)
        .function("floquet_multipliers",
                  [](const Values& m, std::int64_t n) {
                      return floquet_multipliers(m, static_cast<std::size_t>(n));
                  },
                  any, size)
        .function("floquet_exponents",
                  [](double re, double im, double t) {
                      return floquet_exponents(std::vector<Complex>{{re, im}}, t);
                  },
                  fuzz::any_real(), fuzz::any_real(), fuzz::any_real())
        .function("floquet_stability",
                  [](const Values& m, double e) -> Result<double> {
                      const auto v = floquet_stability(m, kN, e);
                      if (!v) {
                          return make_error<double>(v.error());
                      }
                      return v->spectral_radius;
                  },
                  fuzz::vectors_of(fuzz::mixed(fuzz::reals(-3, 3), fuzz::any_real(), 0.03), 8, 9),
                  fuzz::mixed(fuzz::magnitudes(-14, 1), fuzz::any_real(), 0.2))
        .function("symplectic_defect",
                  [](const Values& m, std::int64_t n) {
                      return symplectic_defect(m, static_cast<std::size_t>(n));
                  },
                  any, size)
        .function("monodromy",
                  [](double a, double t) -> Result<double> {
                      const auto m = monodromy(
                          [a](double, std::span<double> out) -> Result<void> {
                              out[0] = a;
                              return {};
                          },
                          1, t, {.max_steps = 2000});
                      if (!m) {
                          return make_error<double>(m.error());
                      }
                      return m->matrix()[0] + m->error_estimate();
                  },
                  fuzz::any_real(), fuzz::any_real())
        .function("hill_determinant",
                  [](double a, const Values& t) -> Result<double> {
                      const auto h = hill_determinant(a, t, 8);
                      if (!h) {
                          return make_error<double>(h.error());
                      }
                      return h->discriminant + h->error_estimate;
                  },
                  fuzz::any_real(), any)
        .function("hill_characteristic_values",
                  [](const Values& t, std::int64_t n) {
                      return hill_characteristic_values(t, static_cast<std::size_t>(n));
                  },
                  fuzz::vectors_of(fuzz::mixed(fuzz::reals(-3, 3), fuzz::any_real(), 0.1), 0, 3),
                  fuzz::integers(0, 8))
        .function("mathieu_tongue",
                  [](std::int64_t n, double q) -> Result<double> {
                      const auto r = mathieu_tongue(static_cast<int>(n), q);
                      if (!r) {
                          return make_error<double>(r.error());
                      }
                      if (!(r->lower <= r->upper)) {
                          return make_error<double>(MathError::gpu_error);
                      }
                      return r->upper - r->lower;
                  },
                  fuzz::integers(-2, 45), q_values)
        .function("mathieu_discriminant",
                  [](double a, double q) -> Result<double> {
                      const auto d = mathieu_discriminant(a, q);
                      if (!d) {
                          return make_error<double>(d.error());
                      }
                      return d->discriminant + d->error_estimate + d->wronskian_defect;
                  },
                  wide, q_values)
        .function("hill_discriminant",
                  [](double a) -> Result<double> {
                      const auto d = hill_discriminant([a](double) -> Result<double> { return a; }, 1.0,
                                                       {.max_steps = 2000});
                      if (!d) {
                          return make_error<double>(d.error());
                      }
                      return d->discriminant;
                  },
                  fuzz::any_real())
        .function("mathieu_region",
                  [](double a, double q) -> Result<int> {
                      const auto r = mathieu_region(a, q);
                      if (!r) {
                          return make_error<int>(r.error());
                      }
                      return r->index;
                  },
                  wide, q_values)
        .function("mathieu_exponent", [](double a, double q) { return mathieu_exponent(a, q); }, wide,
                  q_values)
        .function("mathieu_stability_chart",
                  [](double a, double b, double q, std::int64_t n) -> Result<std::size_t> {
                      const auto c = mathieu_stability_chart(a, b, static_cast<std::size_t>(n), 0.0, q, 2);
                      if (!c) {
                          return make_error<std::size_t>(c.error());
                      }
                      return c->regions.size();
                  },
                  wide, wide, q_values, fuzz::integers(0, 6))
        .function("floquet_factorisation",
                  [](const Values& a) -> Result<Values> {
                      const auto m = monodromy(periodic(a, Values(9, 0.0), Values(9, 0.0), 1.0), kN, 1.0);
                      if (!m) {
                          return make_error<Values>(m.error());
                      }
                      const auto f = floquet_factorisation(*m);
                      if (!f) {
                          return make_error<Values>(f.error());
                      }
                      return f->periodic_factor(0.5);
                  },
                  matrices(4))
        .function("find_periodic_orbit",
                  [](double x, double y, double t) -> Result<double> {
                      const OdeRhs f = [](double, std::span<const double> s, std::span<double> d) -> Result<void> {
                          d[0] = s[1];
                          d[1] = (1 - s[0] * s[0]) * s[1] - s[0];
                          return {};
                      };
                      const auto o = find_periodic_orbit(f, Values{x, y}, t,
                                                         {.max_newton = 6, .integration = {.tolerance = 1e-9, .max_steps = 600}});
                      if (!o) {
                          return make_error<double>(o.error());
                      }
                      return o->period;
                  },
                  fuzz::mixed(fuzz::reals(-3, 3), fuzz::any_real(), 0.1), fuzz::reals(-3, 3),
                  fuzz::mixed(fuzz::reals(0.5, 9), fuzz::any_real(), 0.1))
        .function("principal_fundamental_matrix",
                  [](double a, double t0, double t) {
                      return principal_fundamental_matrix(
                          [a](double, std::span<double> out) -> Result<void> {
                              out[0] = a;
                              return {};
                          },
                          1, t0, t, {.max_steps = 2000});
                  },
                  fuzz::any_real(), fuzz::any_real(), fuzz::any_real())
        .function("hamiltonian_spectrum",
                  [](const Values& m, double e) -> Result<double> {
                      const auto r = hamiltonian_spectrum(m, 2, e);
                      if (!r) {
                          return make_error<double>(r.error());
                      }
                      return r->reciprocal_defect;
                  },
                  fuzz::vectors_of(fuzz::mixed(fuzz::one_of(std::vector<double>{1, 0, -1, 2, 0.5}), fuzz::any_real(), 0.05), 4, 4),
                  fuzz::mixed(fuzz::magnitudes(-14, 1), fuzz::any_real(), 0.2))
        .function("complex_floquet_factorisation",
                  [](const Values& a) -> Result<std::vector<Complex>> {
                      const auto m = monodromy(periodic(a, Values(9, 0.0), Values(9, 0.0), 1.0), kN, 1.0);
                      if (!m) {
                          return make_error<std::vector<Complex>>(m.error());
                      }
                      const auto f = complex_floquet_factorisation(*m);
                      if (!f) {
                          return make_error<std::vector<Complex>>(f.error());
                      }
                      return f->periodic_factor(0.5);
                  },
                  matrices(4))
        .function("orbit_monodromy",
                  [](double x, double t) -> Result<double> {
                      const OdeRhs f = [](double, std::span<const double> y, std::span<double> d) -> Result<void> {
                          d[0] = y[1];
                          d[1] = -y[0];
                          return {};
                      };
                      const auto r = orbit_monodromy(f, Values{x, 0.0}, t, {.integration = {.max_steps = 3000}});
                      if (!r) {
                          return make_error<double>(r.error());
                      }
                      return r->matrix[0] + r->error_estimate + r->closing_defect;
                  },
                  fuzz::any_real(), fuzz::any_real())
        // ComplexFloquetFactorisation::exponent_matrix, ComplexFloquetFactorisation::residual,
        // ComplexFloquetFactorisation::periodic_factor
        .law("Hill determinant next to its poles", determinant_next_to_poles, fuzz::integers(0, 6),
             fuzz::reals(1.5, 5.9), fuzz::reals(-1, 1), fuzz::reals(-1.5, 1.5))
        .law("a region everywhere in the stated range", region_in_stated_range, fuzz::reals(-400, 400),
             fuzz::reals(0, 1))
        .law("the fundamental matrices compose", fundamental_composes, matrices(1.5), matrices(1.5),
             fuzz::reals(-2, 2), fuzz::reals(-2, 2), fuzz::reals(-2, 2))
        .law("complex normal form", complex_form, matrices(2), matrices(1.5), periods(), fuzz::reals(0, 1))
        .law("Krein signatures of sheared oscillators", krein, fuzz::reals(-3, 3), fuzz::reals(-3, 3),
             fuzz::reals(-2, 2))
        // Monodromy::dimension, Monodromy::period, Monodromy::matrix, Monodromy::error_estimate
        .law("constant A gives exp(AT)", constant_is_exponential, matrices(3), periods())
        // Monodromy::trace_integral, Monodromy::liouville_defect, Monodromy::fundamental,
        // FloquetFactorisation::exponent_matrix, FloquetFactorisation::period_multiple,
        // FloquetFactorisation::residual, FloquetFactorisation::periodic_factor
        .law("Liouville and Floquet-Lyapunov", liouville_and_factorisation, matrices(2), matrices(1.5),
             matrices(1.5), periods(), fuzz::reals(0, 1))
        .law("rotating frame: negative multipliers", rotating_frame, matrices(1), periods(),
             fuzz::reals(0, 1))
        .law("the stability verdict is never wrong", verdict_is_never_wrong, matrices(1),
             fuzz::vectors_of(fuzz::mixed(fuzz::reals(-3, 3), fuzz::one_of(std::vector<double>{1.0, -1.0, 1.0 + 1e-9}), 0.2), 3, 3),
             fuzz::mixed(fuzz::magnitudes(-14, -2, true), fuzz::one_of(std::vector<double>{0.0}), 0.5))
        .law("Mathieu region, trace and exponent", mathieu_region_matches_discriminant,
             fuzz::reals(-10, 40), fuzz::reals(-10, 10))
        .law("Hill determinant against integration", determinant_matches_integration,
             fuzz::reals(-3, 20), theta)
        .law("characteristic values are tongue edges", characteristic_values_are_edges, theta)
        .law("limit circle: period and multiplier", circle_orbit,
             fuzz::mixed(fuzz::reals(0.03, 0.4), fuzz::reals(-0.15, -0.03), 0.3), fuzz::reals(0.7, 3),
             fuzz::reals(0, 6))
        .law("Gauss keeps the symplectic form", gauss_is_symplectic, fuzz::reals(-3, 10), fuzz::reals(-3, 3))
        .run();
}
