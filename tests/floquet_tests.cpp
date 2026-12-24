// Tests for nimblecas.floquet: closed solutions (constant and triangular systems, the
// Markus-Yamabe example, Meissner's square wave), scipy 1.16 (mathieu_a, mathieu_b, DOP853 at
// rtol 1e-13), and the Van der Pol period and multiplier from the same integrator.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.special;
import nimblecas.floquet;
import nimblecas.testing;

using namespace nimblecas;
using std::numbers::pi;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Complex = std::complex<double>;

auto near(double a, double b, double tolerance) -> bool {
    return std::abs(a - b) <= tolerance * (1.0 + std::abs(b));
}

auto constant_system(std::vector<double> values) -> PeriodicCoefficient {
    return [values = std::move(values)](double, std::span<double> a) -> Result<void> {
        std::ranges::copy(values, a.begin());
        return {};
    };
}

// e^{t/2} (-cos t, sin t) and e^{-t} (sin t, cos t) solve it; both frozen eigenvalues have
// negative real part.
auto markus_yamabe(double t, std::span<double> a) -> Result<void> {
    const double c = std::cos(t);
    const double s = std::sin(t);
    a[0] = -1.0 + 1.5 * c * c;
    a[1] = 1.0 - 1.5 * s * c;
    a[2] = -1.0 - 1.5 * s * c;
    a[3] = -1.0 + 1.5 * s * s;
    return {};
}

auto constant_and_triangular(TestContext& t) -> void {
    // A rotation: M = [[cos T, sin T], [-sin T, cos T]], multipliers exp(+-iT).
    const auto rotation = monodromy(constant_system({0, 1, -1, 0}), 2, 1.0);
    t.expect(rotation.has_value(), "rotation");
    if (!rotation) {
        return;
    }
    const auto m = rotation->matrix();
    t.expect(near(m[0], std::cos(1.0), 1e-10) && near(m[1], std::sin(1.0), 1e-10) &&
                 near(m[2], -std::sin(1.0), 1e-10),
             "rotation matrix");
    t.expect(rotation->error_estimate() < 1e-7, "error estimate");
    const auto verdict = floquet_stability(m, 2, rotation->error_estimate());
    t.expect(verdict && verdict->stability == FloquetStability::undecided, "a centre is undecided");
    const auto values = floquet_multipliers(m, 2);
    const auto exponents = floquet_exponents(*values, 1.0);
    t.expect(exponents && near(std::abs(exponents->at(0).imag()), 1.0, 1e-9) &&
                 std::abs(exponents->at(0).real()) < 1e-9,
             "exponents +-i");

    // Upper triangular: the diagonal of M is exp of the integrals of the diagonal of A.
    const auto triangular = monodromy(
        [](double s, std::span<double> a) -> Result<void> {
            a[0] = -1.0 + std::cos(s);
            a[1] = 3.0 * std::sin(s);
            a[2] = 0.0;
            a[3] = -0.5;
            return {};
        },
        2, 2 * pi);
    t.expect(triangular.has_value(), "triangular");
    if (triangular) {
        const auto v = floquet_multipliers(triangular->matrix(), 2);
        t.expect(near(v->at(0).real(), std::exp(-pi), 1e-9) &&
                     near(v->at(1).real(), std::exp(-2 * pi), 1e-9),
                 "multipliers");
        t.expect(near(triangular->trace_integral(), -3 * pi, 1e-10), "trace integral");
        const auto defect = triangular->liouville_defect();
        t.expect(defect && *defect < 1e-6, "Liouville");
        const auto s = floquet_stability(triangular->matrix(), 2, triangular->error_estimate());
        t.expect(s && s->stability == FloquetStability::asymptotically_stable && s->inside == 2, "stable");
    }
}

auto markus_yamabe_example(TestContext& t) -> void {
    const auto m = monodromy(markus_yamabe, 2, pi);
    t.expect(m.has_value(), "monodromy");
    if (!m) {
        return;
    }
    const auto v = floquet_multipliers(m->matrix(), 2);
    t.expect(near(v->at(0).real(), -std::exp(pi / 2), 1e-9) && near(v->at(1).real(), -std::exp(-pi), 1e-9),
             "multipliers -e^{pi/2}, -e^{-pi}");
    const auto s = floquet_stability(m->matrix(), 2, m->error_estimate());
    t.expect(s && s->stability == FloquetStability::unstable && s->outside == 1, "unstable");
    const auto f = floquet_factorisation(*m);
    t.expect(f.has_value(), "factorisation");
    if (!f) {
        return;
    }
    t.expect(f->period_multiple() == 2, "real form needs period 2T");
    // R is similar to diag(1/2, -1): trace -1/2, determinant -1/2.
    const auto r = f->exponent_matrix();
    t.expect(near(r[0] + r[3], -0.5, 1e-8) && near(r[0] * r[3] - r[1] * r[2], -0.5, 1e-8), "exponent matrix");
    const auto p = f->periodic_factor(0.3);
    const auto again = f->periodic_factor(0.3 + 2 * pi);
    const auto half = f->periodic_factor(0.3 + pi);
    t.expect(p && again && half, "P(t)");
    if (p && again && half) {
        for (std::size_t i = 0; i < 4; ++i) {
            t.expect(near(p->at(i), again->at(i), 1e-9), "period 2 pi");
        }
        t.expect(!near(p->at(0), half->at(0), 1e-3), "not period pi");
    }
}

auto factorisation_shapes(TestContext& t) -> void {
    // Constant A: P is the identity and R = A.
    const std::vector<double> a{-1, 2, 0, -3};
    const auto m = monodromy(constant_system(a), 2, 0.5);
    const auto f = m ? floquet_factorisation(*m) : make_error<FloquetFactorisation>(m.error());
    t.expect(f && f->period_multiple() == 1, "period T");
    if (f) {
        for (std::size_t i = 0; i < 4; ++i) {
            t.expect(near(f->exponent_matrix()[i], a.at(i), 1e-8), "R = A");
        }
    }
    // Multipliers -1 (twice, a Jordan block) together with a positive one.
    const auto jordan = monodromy(
        [](double, std::span<double> out) -> Result<void> {
            std::ranges::fill(out, 0.0);
            out[1] = pi;
            out[2] = 1.0;  // e2' = e0
            out[3] = -pi;
            out[8] = 0.25;
            return {};
        },
        3, 1.0);
    const auto g = jordan ? floquet_factorisation(*jordan) : make_error<FloquetFactorisation>(jordan.error());
    t.expect(g && g->period_multiple() == 2 && g->residual() < 1e-6, "defective negative multiplier");
}

auto symplectic(TestContext& t) -> void {
    const PeriodicCoefficient hill = [](double s, std::span<double> a) -> Result<void> {
        a[0] = 0.0;
        a[1] = 1.0;
        a[2] = -(2.0 - 2.0 * std::cos(2 * s));
        a[3] = 0.0;
        return {};
    };
    const auto m = monodromy(hill, 2, pi, {.symplectic_steps = 100});
    t.expect(m.has_value(), "Gauss");
    if (m) {
        const auto defect = symplectic_defect(m->matrix(), 2);
        t.expect(defect && *defect < 1e-12, "M^T J M = J");
        t.expect(near(m->matrix()[0] + m->matrix()[3], -1.554649354176512, 1e-9), "scipy discriminant");
    }
    const std::vector<double> not_symplectic{2, 0, 0, 1};
    const auto defect = symplectic_defect(not_symplectic, 2);
    t.expect(defect && near(*defect, std::sqrt(2.0), 1e-12), "defect of diag(2, 1)");
}

auto meissner(TestContext& t) -> void {
    // y'' + (a + b sign(sin t)) y = 0.
    const double a = 1.3;
    const double b = 0.7;
    const auto r = hill_discriminant(
        [&](double s) -> Result<double> { return std::fmod(s, 2 * pi) < pi ? a + b : a - b; }, 2 * pi);
    const double u = std::sqrt(a + b);
    const double v = std::sqrt(a - b);
    const double expected = 2 * std::cos(pi * u) * std::cos(pi * v) -
                            (u / v + v / u) * std::sin(pi * u) * std::sin(pi * v);
    t.expect(r.has_value(), "discriminant");
    if (r) {
        t.expect(std::abs(r->discriminant - expected) <= r->error_estimate + 1e-9, "within its error");
        t.expect(r->error_estimate < 1e-5, "a usable error");
    }
}

auto mathieu(TestContext& t) -> void {
    const std::array<std::array<double, 3>, 6> reference{{{2.0, 1.0, -1.554649354176512},
                                                          {0.5, 0.3, -1.528875921618856},
                                                          {1.0, 0.5, -2.6124189066246517},
                                                          {-1.0, 1.0, 14.256804960616716},
                                                          {10.0, 5.0, -2.523257698715717},
                                                          {3.0, 1.0, 1.0266210862899958}}};
    for (const auto& [a, q, trace] : reference) {
        const auto d = mathieu_discriminant(a, q);
        t.expect(d && near(d->discriminant, trace, 1e-9), "discriminant against scipy");
        const std::vector<double> theta{-q};
        const auto h = hill_determinant(a, theta);
        if (std::abs(a - std::round(a)) > 1e-3 || a < 0) {
            t.expect(h && std::abs(h->discriminant - trace) <= 10 * h->error_estimate + 1e-9 &&
                         h->error_estimate < 1e-5 * (1 + std::abs(trace)),
                     "Hill determinant");
        }
    }
    // Next to the poles (mpmath, 50 digits).
    for (const auto& [a, exact] : {std::pair{4.0000015, 2.02131469182609}, std::pair{16.0000015, 1.99982704565866}}) {
        const auto h = hill_determinant(a, std::vector<double>{1.0});
        t.expect(h && std::abs(h->discriminant - exact) <= h->error_estimate + 2e-14 && h->error_estimate < 1e-8,
                 "next to a pole");
    }
    t.expect(mathieu_region(800.0, 400.0).has_value(), "q = 400");
    t.expect(mathieu_region(800.0, 500.0) == std::unexpected(MathError::domain_error), "past the range of q");
    t.expect(!hill_determinant(4.0, std::vector<double>{1.0}), "pole");
    const auto region = [](double a, double q) { return mathieu_region(a, q); };
    t.expect_that(region(-6.0, 5.0), [&](const auto& value) { return value.kind == MathieuKind::tongue && value.index == 0; }, "below a0");
    t.expect_that(region(-5.795, 5.0), [&](const auto& value) { return value.kind == MathieuKind::stable_band && value.index == 0; }, "band 0");
    t.expect_that(region(0.0, 5.0), [&](const auto& value) { return value.kind == MathieuKind::tongue && value.index == 1; }, "tongue 1");
    t.expect_that(region(2.0, 5.0), [&](const auto& value) { return value.kind == MathieuKind::stable_band && value.index == 1; }, "band 1");
    t.expect_that(region(*mathieu_a(2, 5.0), 5.0), [&](const auto& value) { return value.kind == MathieuKind::boundary; }, "boundary");
    t.expect_that(region(4.0, 0.0), [&](const auto& value) { return value.kind == MathieuKind::boundary; }, "closed tongue");
    const auto tongue = mathieu_tongue(3, 2.0);
    t.expect(tongue && near(tongue->lower, 9.14062773776644, 1e-9) && near(tongue->upper, 9.370322483621104, 1e-9),
             "tongue 3");
    // nu from the discriminant: cos(pi nu) = trace / 2.
    const auto inside = mathieu_exponent(3.0, 1.0);
    t.expect(inside && inside->imag() == 0.0 && inside->real() > 1.0 && inside->real() < 2.0 &&
                 near(std::cos(pi * inside->real()), 0.5133105431449979, 1e-9),
             "exponent in band 1");
    const auto growing = mathieu_exponent(1.0, 0.5);
    t.expect(growing && growing->real() == 1.0 &&
                 near(growing->imag(), std::acosh(1.30620945331232585) / pi, 1e-9),
             "exponent in tongue 1");
    const auto chart = mathieu_stability_chart(-6.0, 6.0, 7, 0.0, 5.0, 3);
    t.expect(chart && chart->regions.size() == 21, "chart size");
    if (chart) {
        for (std::size_t j = 0; j < 3; ++j) {
            for (std::size_t i = 0; i < 7; ++i) {
                const auto single = mathieu_region(chart->a.at(i), chart->q.at(j));
                const auto& c = chart->regions.at(j * 7 + i);
                t.expect(single && single->kind == c.kind && single->index == c.index, "chart entry");
            }
        }
    }
}

auto characteristic_values(TestContext& t) -> void {
    const auto v = hill_characteristic_values(std::vector<double>{-5.0}, 5);
    t.expect(v.has_value(), "values");
    if (v) {
        const std::array<double, 5> expected{-5.800046020851508, -5.790080598637771, 1.8581875415477505,
                                             2.0994604454866654, 7.449109739529178};
        for (std::size_t i = 0; i < 5; ++i) {
            t.expect(near(v->at(i), expected.at(i), 1e-9), "scipy a_n, b_n");
        }
    }
    // Two harmonics: each value has |trace| = 2.
    const std::vector<double> theta{0.3, 0.2};
    const auto w = hill_characteristic_values(theta, 7);
    t.expect(w.has_value(), "two harmonics");
    if (w) {
        for (const double a : *w) {
            const auto d = hill_discriminant(
                [&](double x) -> Result<double> { return a + 0.6 * std::cos(2 * x) + 0.4 * std::cos(4 * x); },
                pi);
            t.expect(d && std::abs(std::abs(d->discriminant) - 2.0) < 1e-7, "on the boundary");
        }
    }
    const auto d = hill_discriminant(
        [](double x) -> Result<double> { return 2.0 + 0.6 * std::cos(2 * x) + 0.4 * std::cos(4 * x); }, pi);
    t.expect(d && near(d->discriminant, -0.6216771229930829, 1e-10) && d->stability == HillStability::stable,
             "Hill against scipy");
}

auto periodic_orbits(TestContext& t) -> void {
    const OdeRhs vdp = [](double, std::span<const double> y, std::span<double> dy) -> Result<void> {
        dy[0] = y[1];
        dy[1] = (1 - y[0] * y[0]) * y[1] - y[0];
        return {};
    };
    const std::vector<double> guess{2.0, 0.0};
    const auto orbit = find_periodic_orbit(vdp, guess, 6.5);
    t.expect(orbit.has_value(), "Van der Pol");
    if (orbit) {
        t.expect(near(orbit->period, 6.663286859323122, 1e-9), "period");
        t.expect(orbit->multipliers.size() == 1 && near(orbit->multipliers.at(0).real(), 0.0008596950636040147, 1e-6),
                 "multiplier");
        t.expect(near(orbit->trivial_multiplier.real(), 1.0, 1e-5), "trivial multiplier");
        t.expect(orbit->stability == FloquetStability::asymptotically_stable, "stable");
    }
    // r' = r (r^2 - 1) / 10, theta' = 1: the circle r = 1 repels.
    const OdeRhs circle = [](double, std::span<const double> y, std::span<double> dy) -> Result<void> {
        const double r2 = y[0] * y[0] + y[1] * y[1];
        dy[0] = 0.1 * y[0] * (r2 - 1) - y[1];
        dy[1] = 0.1 * y[1] * (r2 - 1) + y[0];
        return {};
    };
    const auto unstable = find_periodic_orbit(circle, std::vector<double>{1.02, 0.01}, 6.2);
    t.expect(unstable && near(unstable->period, 2 * pi, 1e-9) &&
                 near(unstable->multipliers.at(0).real(), std::exp(0.4 * pi), 1e-7) &&
                 unstable->stability == FloquetStability::unstable,
             "repelling circle, multiplier e^{0.4 pi}");
    const auto rest = find_periodic_orbit(vdp, std::vector<double>{0.001, 0.0}, 6.3);
    t.expect(!rest, "an equilibrium is not an orbit");
}

// Multipliers from 1.7e5 down to 2.4e-3. The reference is a 22-digit integration with Richardson
// extrapolation and the principal logarithm of M.
auto spread_complex_form(TestContext& t) -> void {
    const PeriodicCoefficient a = [](double s, std::span<double> out) -> Result<void> {
        const double w = std::sin(2.0 * pi * s / 3.0);
        const std::array values{2.0, 0.0, -2.0, 0.0, 2.0 + w, 2.0, -2.0, 2.0, w};
        std::ranges::copy(values, out.begin());
        return {};
    };
    const auto m = monodromy(a, 3, 3.0);
    const auto f = m ? complex_floquet_factorisation(*m) : make_error<ComplexFloquetFactorisation>(m.error());
    const auto p = f.and_then([](const auto& form) { return form.periodic_factor(2.7); });
    t.expect(p.has_value(), "P(2.7)");
    if (!p) {
        return;
    }
    constexpr std::array expected{1.0346366024379,   -0.049372746802808, -0.059404961108069,
                                  0.014738923708344, 1.0735478744209,    -0.028870498057819,
                                  0.059762775719498, 0.029908858153279,  1.0754334227405};
    double off = 0.0;
    for (const auto& [got, want] : std::views::zip(*p, expected)) {
        off = std::max(off, std::abs(got - want));
    }
    t.expect(off < 1e-6, std::format("P(2.7) off by {}", off));
}

auto fundamental_and_complex_form(TestContext& t) -> void {
    // A = [[0, 1], [0, 0]] t-independent: Phi(t, t0) = [[1, t - t0], [0, 1]].
    const auto shear = constant_system({0, 1, 0, 0});
    const auto ahead = principal_fundamental_matrix(shear, 2, 1.0, 3.5);
    const auto back = principal_fundamental_matrix(shear, 2, 1.0, -1.0);
    t.expect(ahead && near(ahead->at(1), 2.5, 1e-10) && back && near(back->at(1), -2.0, 1e-10), "shear");
    const auto same = principal_fundamental_matrix(shear, 2, 1.0, 1.0);
    t.expect(same && same->at(0) == 1.0 && same->at(1) == 0.0, "identity at t0");

    // Markus-Yamabe has negative multipliers: a complex B with P of period pi.
    const auto m = monodromy(markus_yamabe, 2, pi);
    const auto f = m ? complex_floquet_factorisation(*m) : make_error<ComplexFloquetFactorisation>(m.error());
    t.expect(f && f->residual() < 1e-8, "complex form");
    if (f) {
        const auto b = f->exponent_matrix();
        t.expect(near(std::real(b[0] + b[3]), -0.5, 1e-8), "trace of B");
        const auto p = f->periodic_factor(0.4);
        const auto again = f->periodic_factor(0.4 + pi);
        t.expect(p && again, "P");
        if (p && again) {
            for (std::size_t i = 0; i < 4; ++i) {
                t.expect(std::abs(p->at(i) - again->at(i)) < 1e-9, "period pi");
            }
        }
    }
}

auto hamiltonian(TestContext& t) -> void {
    // Two oscillators q_i' = w_i p_i, p_i' = -w_i q_i: rotations by w_i.
    const auto pair = [](double a, double b) {
        return std::vector<double>{std::cos(a), 0, std::sin(a), 0, 0, std::cos(b), 0, std::sin(b),
                                   -std::sin(a), 0, std::cos(a), 0, 0, -std::sin(b), 0, std::cos(b)};
    };
    const auto stable = hamiltonian_spectrum(pair(1.0, 2.0), 4, 1e-12);
    t.expect(stable && stable->stability == HamiltonianStability::strongly_stable &&
                 stable->reciprocal_defect < 1e-12,
             "strongly stable");
    if (stable) {
        for (const auto& mu : stable->multipliers) {
            // e^{+i w} with 0 < w < pi has negative signature for positive frequency.
            t.expect(mu.krein_signature == (mu.value.imag() > 0 ? -1 : 1), "signature");
        }
    }
    // Frequencies of opposite sign that collide: exp(i) with both signatures.
    const auto collision = hamiltonian_spectrum(pair(1.0, -1.0), 4, 1e-12);
    t.expect(collision && collision->stability == HamiltonianStability::undecided, "Krein collision");
    const auto same = hamiltonian_spectrum(pair(1.0, 1.0), 4, 1e-12);
    t.expect(same && same->stability == HamiltonianStability::undecided, "repeated");
    const auto hyperbolic = hamiltonian_spectrum(std::vector<double>{2, 0, 0, 0.5}, 2, 1e-12);
    t.expect(hyperbolic && hyperbolic->stability == HamiltonianStability::unstable &&
                 !hyperbolic->multipliers.at(0).on_circle,
             "saddle");
    t.expect(!hamiltonian_spectrum(std::vector<double>{2, 0, 0, 2}, 2, 1e-12), "not symplectic");
}

auto variational(TestContext& t) -> void {
    const OdeRhs oscillator = [](double, std::span<const double> y, std::span<double> d) -> Result<void> {
        d[0] = y[1];
        d[1] = -y[0];
        return {};
    };
    const auto m = orbit_monodromy(oscillator, std::vector<double>{1.0, 0.0}, 2 * pi);
    t.expect(m && m->closing_defect < 1e-9 && near(m->matrix.at(0), 1.0, 1e-8) && near(m->matrix.at(1), 0.0, 1e-8),
             "identity over a period");
}

auto errors(TestContext& t) -> void {
    const auto id = constant_system({0, 1, -1, 0});
    t.expect(monodromy(id, 0, 1.0) == std::unexpected(MathError::domain_error), "size 0");
    t.expect(monodromy(id, 2, -1.0) == std::unexpected(MathError::domain_error), "period");
    t.expect(monodromy(id, 33, 1.0) == std::unexpected(MathError::not_implemented), "too large");
    const auto bad = monodromy(
        [](double, std::span<double> a) -> Result<void> {
            a[0] = std::numeric_limits<double>::quiet_NaN();
            return {};
        },
        1, 1.0);
    t.expect(!bad && bad == std::unexpected(MathError::undefined_value), "NaN coefficient");
    t.expect(!symplectic_defect(std::vector<double>{1.0}, 1), "odd");
    t.expect(!floquet_exponents(std::vector<Complex>{0.0}, 1.0), "zero multiplier");
    t.expect(mathieu_region(1.0, 1e6) == std::unexpected(MathError::domain_error), "q range");
    t.expect(mathieu_region(1e6, 1.0) == std::unexpected(MathError::not_implemented), "high tongue");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.floquet")
        .test("constant and triangular systems", constant_and_triangular)
        .test("Markus-Yamabe", markus_yamabe_example)
        .test("Floquet-Lyapunov", factorisation_shapes)
        .test("symplectic", symplectic)
        .test("Meissner", meissner)
        .test("Mathieu", mathieu)
        .test("characteristic values", characteristic_values)
        .test("periodic orbits", periodic_orbits)
        .test("fundamental matrix and complex form", fundamental_and_complex_form)
        .test("complex form with multipliers far apart", spread_complex_form)
        .test("Hamiltonian spectrum", hamiltonian)
        .test("variational equation", variational)
        .test("errors", errors)
        .run();
}
