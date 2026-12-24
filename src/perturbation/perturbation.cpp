// The implementation of nimblecas.perturbation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.perturbation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.powerseries;

namespace nimblecas {

namespace {

// Coefficient-wise sum of the components, all required to share `order`.
auto sum_components(const std::vector<PowerSeries>& comps, std::size_t order)
    -> Result<PowerSeries> {
    return PowerSeries::zero(order).and_then([&](const auto& acc) -> Result<PowerSeries> {
        PowerSeries s = acc;
        return try_for_each(comps, [&](const auto& c) -> Result<void> {
            if (c.order() != order) {
                return make_error<void>(MathError::domain_error);
            }
            return s.add(c).transform(assign_to(s));
        }).and_then([&]() -> Result<PowerSeries> { return std::move(s); });
    });
}

// The work of a solve grows as order^3, and of the graded products as order^5.
constexpr std::size_t max_order = 512;
constexpr std::size_t max_graded_order = 32;

// The homogeneous monomial c * x^degree in the order-`order` ring (0 when degree >= order).
auto homogeneous_monomial(const Rational& c, std::size_t degree, std::size_t order)
    -> Result<PowerSeries> {
    std::vector<Rational> v(order);
    if (degree < order) {
        v[degree] = c;
    }
    return PowerSeries::from_coeffs(std::move(v), order);
}

}  // namespace

auto adomian_polynomials(const SeriesOperator& N, const std::vector<PowerSeries>& components)
    -> Result<std::vector<PowerSeries>> {
    using Polys = std::vector<PowerSeries>;
    if (components.empty() || !N) {
        return make_error<Polys>(MathError::domain_error);
    }
    const std::size_t order = components.front().order();
    for (std::size_t i = 0; i < components.size(); ++i) {
        const auto& c = components.at(i);
        for (std::size_t k = 0; k < c.order(); ++k) {
            if (k != i && !c.coefficient(k).is_zero()) {
                return make_error<Polys>(MathError::domain_error);
            }
        }
    }

    // Partial sum P = Σ u_i. Components of index > m are of degree > m and so do not
    // affect [x^m]; projecting N of the full sum is exact for every A_m with m <= k.
    return sum_components(components, order).and_then([&](const auto& sum) { return N(sum); }).and_then([&](const auto& image) -> Result<Polys> {
        if (image.order() != order) {
            return make_error<Polys>(MathError::domain_error);  // f must preserve the order
        }

        const std::size_t k = components.size() - 1;
        Polys polys;
        polys.reserve(components.size());
        return try_for_each(std::views::iota(0UZ, k + 1), [&](std::size_t m) -> Result<void> {
            // A_m = Π_m N(P) = ([x^m] N(P)) x^m.
            return homogeneous_monomial(image.coefficient(m), m, order).transform([&](auto a_m) { polys.push_back(std::move(a_m)); });
        }).and_then([&]() -> Result<Polys> { return std::move(polys); });
    });
}

namespace {

// Shared graded Picard/Taylor recursion underlying both ADM and HPM: u_0 = u0 and
// u_{n+1} = L^{-1}[A_n]. Each component is homogeneous of degree n, so Σ u_n is the exact
// Taylor polynomial of the solution to `order` coefficients.
//
// EFFICIENCY. The partial sum P = u_0 + ... + u_k is maintained INCREMENTALLY, and each
// step extracts only the single coefficient A_k = ([x^k] f(P)) it needs. This is the
// difference between O(n) and O(n^2) bookkeeping: calling adomian_polynomials in the loop
// would re-sum all components AND build every A_0..A_k monomial only to discard all but the
// last, on every step. It is exact to do so because u_{k+1} is homogeneous of degree k+1,
// so folding it into P cannot change [x^m] f(P) for any m <= k already consumed. One
// evaluation of f per order (the irreducible cost) is retained.
auto graded_series_solve(const SeriesOperator& f, const Rational& u0, std::size_t order)
    -> Result<PowerSeries> {
    if (order == 0 || !f) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    if (order > max_order) {
        return make_error<PowerSeries>(MathError::not_implemented);
    }
    const std::size_t n = order;
    // running partial sum P = u_0
    return PowerSeries::constant(u0, n).and_then([&](auto p0) -> Result<PowerSeries> {
        PowerSeries partial = std::move(p0);

        // Build u_1..u_{n-1}, folding each into P; the step at k supplies the x^{k+1} coefficient.
        std::size_t k = 0;
        return try_repeat([&] { return k + 1 < n; }, [&]() -> Result<void> {
            // single f-evaluation on the sum so far
            return f(partial).and_then([&](const auto& image) -> Result<void> {
                if (image.order() != n) {
                    return make_error<void>(MathError::domain_error);  // f must preserve order
                }
                // A_k = ([x^k] f(P)) x^k, then u_{k+1} = L^{-1}[A_k] = integrate(A_k).
                return homogeneous_monomial(image.coefficient(k), k, n).and_then([&](const auto& a_k) { return a_k.integrate(); }).and_then([&](const auto& u_next) {
                    // fold u_{k+1} into the running sum P
                    return partial.add(u_next);
                }).transform([&](auto grown) {
                    partial = std::move(grown);
                    ++k;
                });
            });
        }).and_then([&]() -> Result<PowerSeries> { return std::move(partial); });
    });
}

}  // namespace

auto adm_solve(const SeriesOperator& f, Rational u0, std::size_t order) -> Result<PowerSeries> {
    return graded_series_solve(f, u0, order);
}

auto hpm_solve(const SeriesOperator& f, Rational u0, std::size_t order) -> Result<PowerSeries> {
    // The homotopy collapses to v' = p f(v); collecting powers of p gives v_0 = u0 and
    // v_n' = A_{n-1}, i.e. the same graded recursion as ADM — hence an identical series.
    return graded_series_solve(f, u0, order);
}

namespace {

// f(v) rebuilt from taylor = f(u0 + x), by Horner in v - u0.
[[nodiscard]] auto from_taylor(const PowerSeries& taylor, const PowerSeries& shift)
    -> Result<PowerSeries> {
    Result<PowerSeries> acc = PowerSeries::zero(taylor.order());
    for (std::size_t r = taylor.order(); r-- > 0;) {
        acc = acc.and_then([&](const PowerSeries& a) { return a.multiply(shift); })
                  .and_then([&](const PowerSeries& a) {
                      return PowerSeries::constant(taylor.coefficient(r), taylor.order())
                          .and_then([&](const PowerSeries& c) { return a.add(c); });
                  });
    }
    return acc;
}

// HAM with the q-graded Adomian terms. power[r][n] is the coefficient of q^n in W^r, where
// W = q u_1 + q^2 u_2 + ..., so A_n = sum_r taylor_r power[r][n].
[[nodiscard]] auto graded_ham_solve(const SeriesOperator& f, const Rational& u0,
                                    const Rational& hbar, std::size_t n) -> Result<PowerSeries> {
    const auto u0_series = PowerSeries::constant(u0, n);
    const auto zero = PowerSeries::zero(n);
    const auto variable = PowerSeries::variable(n);
    if (!u0_series || !zero || !variable) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    const auto taylor = u0_series->add(*variable).and_then(f);
    if (!taylor || taylor->order() != n) {
        return taylor ? make_error<PowerSeries>(MathError::domain_error) : taylor;
    }
    std::vector<PowerSeries> u{*u0_series};
    std::vector<std::vector<PowerSeries>> power(n, std::vector<PowerSeries>(n, *zero));
    return PowerSeries::one(n).and_then([&](auto one) -> Result<PowerSeries> {
        power.at(0).at(0) = std::move(one);
        PowerSeries partial = *u0_series;

        return try_find_first(std::views::iota(1UZ, std::max<std::size_t>(1, n)), [&](std::size_t m) -> Result<std::optional<PowerSeries>> {
            const std::size_t grade = m - 1;
            for (std::size_t r = 1; r <= grade; ++r) {
                Result<PowerSeries> acc = *zero;
                for (std::size_t j = 1; j + r <= grade + 1; ++j) {
                    acc = acc.and_then([&](const PowerSeries& a) {
                        return u.at(j)
                            .multiply(power.at(r - 1).at(grade - j))
                            .and_then([&](const PowerSeries& t) { return a.add(t); });
                    });
                }
                if (!acc) {
                    return std::move(acc);
                }
                power.at(r).at(grade) = std::move(*acc);
            }
            Result<PowerSeries> adomian = *zero;
            for (std::size_t r = 0; r <= grade; ++r) {
                adomian = adomian.and_then([&](const PowerSeries& a) {
                    return power.at(r).at(grade).scale(taylor->coefficient(r)).and_then(
                        [&](const PowerSeries& t) { return a.add(t); });
                });
            }
            // u_m = chi_m u_{m-1} + hbar L^{-1}[u_{m-1}' - A_{m-1}]
            return u.back()
                    .derivative()
                    .and_then([&](const PowerSeries& d) {
                        return adomian.and_then(
                            [&](const PowerSeries& a) { return d.subtract(a); });
                    })
                    .and_then([](const PowerSeries& r) { return r.integrate(); })
                    .and_then([&](const PowerSeries& l) { return l.scale(hbar); })
                    .and_then([&](const PowerSeries& l) -> Result<PowerSeries> {
                        return m >= 2 ? u.back().add(l) : Result<PowerSeries>{l};
                    }).and_then([&](const auto& next) -> Result<std::optional<PowerSeries>> {
                return partial.add(next).and_then([&](const auto& grown) -> Result<std::optional<PowerSeries>> {
                    partial = grown;
                    u.push_back(next);
                    return {};
                });
            });
        }).and_then([&](auto decided) -> Result<PowerSeries> {
            if (decided) {
                return *std::move(decided);
            }

            // A forcing term in f would not show in its Taylor series.
            const auto direct = f(partial);
            const auto rebuilt = partial.subtract(*u0_series).and_then(
                [&](const PowerSeries& shift) { return from_taylor(*taylor, shift); });
            if (!direct || !rebuilt) {
                return direct ? rebuilt : direct;
            }
            if (!direct->is_equal(*rebuilt)) {
                return make_error<PowerSeries>(MathError::not_implemented);
            }
            return std::move(partial);
        });
    });
}

}  // namespace

auto ham_solve(const SeriesOperator& f, Rational u0, Rational hbar, std::size_t order)
    -> Result<PowerSeries> {
    if (order == 0 || !f) {
        return make_error<PowerSeries>(MathError::domain_error);
    }
    if (hbar != Rational::from_int(-1)) {
        return order > max_graded_order ? make_error<PowerSeries>(MathError::not_implemented)
                                        : graded_ham_solve(f, u0, hbar, order);
    }
    if (order > max_order) {
        return make_error<PowerSeries>(MathError::not_implemented);
    }
    const std::size_t n = order;
    return PowerSeries::constant(u0, n).and_then([&](const auto& u0_series) -> Result<PowerSeries> {
        // With hbar = -1 component m is a multiple of x^m, so the projection is the Adomian term.
        // As in graded_series_solve, keep the running partial sum P incrementally (avoiding the
        // O(n^2) re-summation) and keep only the previous component u_{m-1} (needed for the
        // deformation's u_{m-1}' term and the χ_m u_{m-1} term). One f-evaluation per order.
        PowerSeries partial = u0_series;  // P = Σ_{j<m} u_j, starts at u_0
        PowerSeries prev = u0_series;     // u_{m-1}, starts at u_0

        return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, n)), [&](std::size_t m) -> Result<void> {
            // A_{m-1} = Π_{m-1} f(Σ_{j<m} u_j): the grade-(m-1) projection of f on the sum so far.
            return f(partial).and_then([&](const auto& image) -> Result<void> {
                if (image.order() != n) {
                    return make_error<void>(MathError::domain_error);
                }
                return homogeneous_monomial(image.coefficient(m - 1), m - 1, n).and_then([&](const auto& a_prev) -> Result<void> {

                    // R_m = u_{m-1}' - A_{m-1}, then L^{-1}[R_m] and its ħ-scaling.
                    return prev.derivative().and_then([&](const auto& u_deriv) { return u_deriv.subtract(a_prev); }).and_then([&](const auto& r_m) { return r_m.integrate(); }).and_then([&](const auto& linv) { return linv.scale(hbar); }).and_then([&](const auto& scaled) -> Result<void> {

                        // u_m = χ_m u_{m-1} + ħ L^{-1}[R_m]; χ_m = 0 for m == 1, else 1.
                        PowerSeries u_m = scaled;
                        return (m >= 2 ? prev.add(scaled).transform(assign_to(u_m)) : Result<void>{}).and_then([&] {
                            // fold u_m into the running sum P
                            return partial.add(u_m);
                        }).transform([&](auto grown) {
                            partial = std::move(grown);
                            prev = std::move(u_m);
                        });
                    });
                });
            });
        }).and_then([&]() -> Result<PowerSeries> { return std::move(partial); });
    });
}

}  // namespace nimblecas
