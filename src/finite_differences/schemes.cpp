// Stencils and the exact analysis of one-step schemes of nimblecas.finite_differences.
// @author Olumuyiwa Oluwasanmi

module nimblecas.finite_differences;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.roots;
import nimblecas.stationary;
import nimblecas.sparse_solvers;

namespace nimblecas {
namespace {

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }

auto whole(std::int64_t n) -> BigRational { return BigRational::from_int(n); }
auto part(std::int64_t p, std::int64_t q) -> BigRational { return whole(p).divide(whole(q)).value_or(BigRational{}); }
auto operator+(const BigRational& a, const BigRational& b) -> BigRational { return a.add(b); }
auto operator-(const BigRational& a, const BigRational& b) -> BigRational { return a.subtract(b); }
auto operator*(const BigRational& a, const BigRational& b) -> BigRational { return a.multiply(b); }

auto good_terms(const std::vector<SchemeTerm>& terms) -> bool {
    std::set<std::int64_t> seen;
    return !terms.empty() && terms.size() <= 41 && std::ranges::all_of(terms, [&](const SchemeTerm& t) { return t.offset >= -20 && t.offset <= 20 && seen.insert(t.offset).second; });
}
auto good_scheme(const OneStepScheme& s) -> bool { return good_terms(s.next) && good_terms(s.known); }

// |sum w exp(i offset theta)|^2 = sum of w_j w_k T_|j - k|(cos theta).
auto square_modulus(const std::vector<SchemeTerm>& terms) -> BigRationalPoly {
    std::vector<BigRationalPoly> chebyshev{BigRationalPoly::constant(whole(1)), BigRationalPoly::monomial(whole(1), 1)};
    const auto twice = BigRationalPoly::monomial(whole(2), 1);
    while (chebyshev.size() <= 40) {
        const auto& before = chebyshev.at(chebyshev.size() - 2);
        chebyshev.push_back(twice.multiply(chebyshev.back()).subtract(before));
    }
    BigRationalPoly out;
    for (const SchemeTerm& a : terms) {
        for (const SchemeTerm& b : terms) {
            const auto apart = static_cast<std::size_t>(std::abs(a.offset - b.offset));
            out = out.add(chebyshev.at(apart).scale(a.weight * b.weight));
        }
    }
    return out;
}
// A point of (-1, 1) where p is negative.
auto negative_point(const BigRationalPoly& p) -> Result<std::optional<BigRational>> {
    using Out = std::optional<BigRational>;
    if (p.is_zero()) {
        return Out{};
    }
    // With the ends among the roots, p has one sign between any two neighbours.
    const auto ends = BigRationalPoly::from_coeffs({whole(-1), whole(0), whole(1)});
    const BigRationalPoly q = p.multiply(ends);
    return isolate_real_roots(q).and_then([&](std::vector<RootInterval> roots) -> Result<Out> {
        std::optional<BigRational> before;
        return try_find_first(roots, [&](RootInterval& root) -> Result<std::optional<Out>> {
            return try_repeat([&] { return before && !(root.lo > *before); }, [&]() -> Result<void> {
                return refine_root(q, root, (root.hi - root.lo) * part(1, 2)).transform(assign_to(root));
            }).and_then([&]() -> Result<std::optional<Out>> {
                if (before) {
                    const BigRational middle = (*before + root.lo) * part(1, 2);
                    const auto value = p.evaluate(middle);
                    if (!value) {
                        return make_error<std::optional<Out>>(value.error());
                    }
                    if (middle > whole(-1) && middle < whole(1) && value->sign() < 0) {
                        return Out{middle};
                    }
                }
                before = root.hi;
                return {};
            });
        }).and_then([&](auto settled) -> Result<Out> {
            if (settled) {
                return *std::move(settled);
            }
            return Out{};
        });
    });
}

// The coefficients of sum w exp(offset z) in z, up to z^count.
auto symbol_series(const std::vector<SchemeTerm>& terms, std::size_t count) -> std::vector<BigRational> {
    std::vector<BigRational> out(count + 1);
    for (const auto& [offset, weight] : terms) {
        BigRational power = weight;
        for (std::int64_t m = 0; BigRational& slot : out) {
            slot = slot + power;
            ++m;
            power = power * part(offset, m);
        }
    }
    return out;
}
// The coefficients of z times the logarithmic derivative: m l_m with a_0 m l_m = m a_m - sum_(0 < k < m) k l_k a_(m - k).
auto logarithm(const std::vector<BigRational>& a) -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    return a.front().reciprocal().transform([&](const BigRational& scale) {
        Out out{BigRational{}};
        for (std::size_t m = 1; m < a.size(); ++m) {
            BigRational sum = whole(static_cast<std::int64_t>(m)) * a.at(m);
            for (const auto& [l, back] : std::views::zip(out, a | std::views::take(m + 1) | std::views::reverse)) {
                sum = sum - l * back;
            }
            out.push_back(sum * scale);
        }
        for (std::int64_t m = 0; BigRational& slot : out) {
            slot = m == 0 ? slot : slot * part(1, m);
            ++m;
        }
        return out;
    });
}

// Terms whose weight is zero are left out.
auto terms(std::initializer_list<SchemeTerm> list) -> std::vector<SchemeTerm> {
    std::vector<SchemeTerm> out;
    std::ranges::copy_if(list, std::back_inserter(out), [](const SchemeTerm& t) { return !t.weight.is_zero(); });
    if (out.empty()) {
        out.push_back({0, BigRational{}});
    }
    return out;
}
auto mirrored(std::vector<SchemeTerm> list) -> std::vector<SchemeTerm> {
    std::ranges::for_each(list, [](SchemeTerm& t) { t.offset = -t.offset; });
    return list;
}

}  // namespace

auto stencil_weights(std::span<const BigRational> offsets, std::size_t order) -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    if (offsets.size() > 30 || order >= offsets.size()) {
        return domain<Out>();
    }
    Out weights;
    BigRational factorial = whole(1);
    for (std::size_t k = 2; k <= order; ++k) {
        factorial = factorial * whole(static_cast<std::int64_t>(k));
    }
    // The derivative at 0 of Lagrange's polynomial of each node.
    for (std::size_t i = 0; const BigRational& at : offsets) {
        BigRationalPoly product = BigRationalPoly::constant(factorial);
        for (std::size_t j = 0; const BigRational& other : offsets) {
            if (i != j) {
                const auto scale = (at - other).reciprocal();
                if (!scale) {
                    return domain<Out>();
                }
                product = product.multiply(BigRationalPoly::from_coeffs({other.negate() * *scale, *scale}));
            }
            ++j;
        }
        weights.push_back(product.coefficient(order));
        ++i;
    }
    return weights;
}

auto differentiate_samples(std::span<const double> values, double h, std::size_t order, std::size_t accuracy) -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (order > 4 || accuracy < 1 || accuracy > 8 || !(h > 0) || !std::isfinite(h) || !std::ranges::all_of(values, [](double v) { return std::isfinite(v); })) {
        return domain<Out>();
    }
    const std::size_t width = (order + accuracy) | 1UZ;  // odd, so that inner stencils are centred
    if (values.size() < width) {
        return domain<Out>();
    }
    // The weights for the node at each place of the window.
    std::vector<std::vector<double>> tables;
    return try_for_each(std::views::iota(0UZ, width), [&](std::size_t place) -> Result<void> {
        std::vector<BigRational> offsets;
        for (std::size_t k = 0; k < width; ++k) {
            offsets.push_back(whole(static_cast<std::int64_t>(k) - static_cast<std::int64_t>(place)));
        }
        return stencil_weights(offsets, order).and_then([&](auto exact) -> Result<void> {
            std::vector<double>& table = tables.emplace_back();
            std::ranges::transform(exact, std::back_inserter(table), [](const BigRational& w) { return w.to_double(); });
            return {};
        });
    }).and_then([&]() -> Result<Out> {
        const double scale = std::pow(h, static_cast<double>(order));
        Out out;
        for (std::size_t i = 0; i < values.size(); ++i) {
            const std::size_t first = std::min(i - std::min(i, width / 2), values.size() - width);
            const std::vector<double>& table = tables.at(i - first);
            out.push_back(std::transform_reduce(table.begin(), table.end(), values.subspan(first).begin(), 0.0) / scale);
        }
        return std::ranges::all_of(out, [](double v) { return std::isfinite(v); }) ? Result<Out>{std::move(out)} : domain<Out>();
    });
}

auto advection_scheme(AdvectionScheme kind, const BigRational& ratio) -> Result<OneStepScheme> {
    // For c < 0 the upwind side is the other one.
    if (ratio.sign() < 0) {
        return advection_scheme(kind, ratio.negate()).transform([](OneStepScheme s) { return OneStepScheme{mirrored(std::move(s.next)), mirrored(std::move(s.known))}; });
    }
    const BigRational one = whole(1);
    const BigRational half = part(1, 2) * ratio;
    const std::vector<SchemeTerm> here{{0, one}};
    const auto wendroff = terms({{-1, half * (one + ratio)}, {0, one - ratio * ratio}, {1, half * (ratio - one)}});
    const auto warming = terms({{-2, half * (ratio - one)}, {-1, ratio * (whole(2) - ratio)}, {0, (one - ratio) * (whole(2) - ratio) * part(1, 2)}});
    switch (kind) {
        case AdvectionScheme::central:
            return OneStepScheme{here, terms({{-1, half}, {0, one}, {1, half.negate()}})};
        case AdvectionScheme::upwind:
            return OneStepScheme{here, terms({{-1, ratio}, {0, one - ratio}})};
        case AdvectionScheme::lax_friedrichs:
            return OneStepScheme{here, terms({{-1, (one + ratio) * part(1, 2)}, {1, (one - ratio) * part(1, 2)}})};
        case AdvectionScheme::lax_wendroff:
            return OneStepScheme{here, wendroff};
        case AdvectionScheme::beam_warming:
            return OneStepScheme{here, warming};
        case AdvectionScheme::fromm: {
            std::map<std::int64_t, BigRational> mean;
            for (const auto& list : {wendroff, warming}) {
                for (const auto& [offset, weight] : list) {
                    mean[offset] = mean[offset] + weight * part(1, 2);
                }
            }
            std::vector<SchemeTerm> known;
            for (const auto& [offset, weight] : mean) {
                known.push_back({offset, weight});
            }
            return OneStepScheme{here, known};
        }
        case AdvectionScheme::backward_euler:
            return OneStepScheme{terms({{-1, half.negate()}, {0, one}, {1, half}}), here};
        case AdvectionScheme::crank_nicolson: {
            const BigRational quarter = half * part(1, 2);
            return OneStepScheme{terms({{-1, quarter.negate()}, {0, one}, {1, quarter}}), terms({{-1, quarter}, {0, one}, {1, quarter.negate()}})};
        }
    }
    return domain<OneStepScheme>();
}

auto diffusion_scheme(DiffusionScheme kind, const BigRational& ratio) -> Result<OneStepScheme> {
    if (ratio.sign() <= 0 || kind > DiffusionScheme::crandall) {
        return domain<OneStepScheme>();
    }
    // u + theta r (-u_- + 2 u - u_+) on the left, and the rest with 1 - theta on the right.
    const auto weighted = [&](const BigRational& implicit) {
        const BigRational known = ratio - implicit;
        return OneStepScheme{terms({{-1, implicit.negate()}, {0, whole(1) + whole(2) * implicit}, {1, implicit.negate()}}),
                             terms({{-1, known}, {0, whole(1) - whole(2) * known}, {1, known}})};
    };
    switch (kind) {
        case DiffusionScheme::forward_euler:
            return weighted(BigRational{});
        case DiffusionScheme::backward_euler:
            return weighted(ratio);
        case DiffusionScheme::crank_nicolson:
            return weighted(ratio * part(1, 2));
        default:
            return weighted(ratio * part(1, 2) - part(1, 12));
    }
}

auto amplification_factor(const OneStepScheme& scheme, double theta) -> Result<std::complex<double>> {
    using Out = std::complex<double>;
    if (!good_scheme(scheme) || !std::isfinite(theta)) {
        return domain<Out>();
    }
    const auto symbol = [&](const std::vector<SchemeTerm>& list) {
        return std::transform_reduce(list.begin(), list.end(), Out{}, std::plus{}, [&](const SchemeTerm& t) { return std::polar(1.0, static_cast<double>(t.offset) * theta) * t.weight.to_double(); });
    };
    const Out below = symbol(scheme.next);
    const Out out = below == Out{} ? Out{std::numeric_limits<double>::infinity()} : symbol(scheme.known) / below;
    return std::isfinite(out.real()) && std::isfinite(out.imag()) ? Result<Out>{out} : domain<Out>();
}

auto von_neumann(const OneStepScheme& scheme) -> Result<VonNeumann> {
    if (!good_scheme(scheme)) {
        return domain<VonNeumann>();
    }
    const BigRationalPoly below = square_modulus(scheme.next);
    const auto at_end = below.evaluate(whole(-1));
    const auto inside = below.degree() < 1 ? Result<std::size_t>{0} : count_real_roots(below, whole(-1), whole(1));
    if (!at_end || !inside) {
        return make_error<VonNeumann>(inside ? MathError::domain_error : inside.error());
    }
    if (below.is_zero() || at_end->is_zero() || *inside > 0) {
        return domain<VonNeumann>();
    }
    return negative_point(below.subtract(square_modulus(scheme.known))).transform([](const std::optional<BigRational>& at) { return VonNeumann{.stable = !at, .cos_theta = at}; });
}

auto modified_equation(const OneStepScheme& scheme, std::size_t count) -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    if (!good_scheme(scheme) || count > 20) {
        return domain<Out>();
    }
    const auto below = symbol_series(scheme.next, count);
    const auto above = symbol_series(scheme.known, count);
    if (below.front().is_zero() || !(below.front() == above.front())) {
        return domain<Out>();
    }
    return logarithm(below).and_then([&](const Out& b) {
        return logarithm(above).transform([&](Out a) {
            for (const auto& [slot, other] : std::views::zip(a, b)) {
                slot = slot - other;
            }
            return a;
        });
    });
}

auto scheme_order(const OneStepScheme& scheme, std::size_t derivative, const BigRational& coefficient) -> Result<std::size_t> {
    if (derivative < 1 || derivative > 4) {
        return domain<std::size_t>();
    }
    // The first coefficient that differs from the equation is nearly always an early one.
    return try_find_first(std::array{8UZ, 20UZ}, [&](const std::size_t count) -> Result<std::optional<std::size_t>> {
        return modified_equation(scheme, count).and_then([&](auto c) -> Result<std::optional<std::size_t>> {
            c.at(derivative) = c.at(derivative) - coefficient;
            const auto first = static_cast<std::size_t>(std::ranges::distance(c.begin(), std::ranges::find_if(c, [](const BigRational& v) { return !v.is_zero(); })));
            if (first <= derivative) {
                return domain<std::size_t>();
            }
            if (first <= count) {
                return first - derivative;
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<std::size_t> {
        if (decided) {
            return *std::move(decided);
        }
        return 20 - derivative;
    });
}

auto march_scheme(const OneStepScheme& scheme, std::vector<double> u, std::size_t steps, bool periodic) -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (!good_scheme(scheme) || u.size() > 1'000'000 || !std::ranges::all_of(u, [](double v) { return std::isfinite(v); })) {
        return domain<Out>();
    }
    const auto n = static_cast<std::int64_t>(u.size());
    std::int64_t reach = 0;
    for (const auto& list : {scheme.next, scheme.known}) {
        for (const SchemeTerm& t : list) {
            reach = std::max(reach, std::abs(t.offset));
        }
    }
    if (n < 2 * reach + 1 || (!periodic && reach > 1)) {
        return domain<Out>();
    }
    const auto matrix = [&](const std::vector<SchemeTerm>& list) {
        std::vector<MatrixEntry> entries;
        for (std::int64_t i = 0; i < n; ++i) {
            const auto row = static_cast<std::size_t>(i);
            if (!periodic && (i == 0 || i == n - 1)) {
                entries.push_back({row, row, 1});
                continue;
            }
            for (const auto& [offset, weight] : list) {
                entries.push_back({row, static_cast<std::size_t>((i + offset + n) % n), weight.to_double()});
            }
        }
        return assemble_rows(u.size(), u.size(), entries);
    };
    const auto left = matrix(scheme.next);
    const auto right = matrix(scheme.known);
    if (!left || !right) {
        return domain<Out>();
    }
    return SparseLu::factorize(*left).and_then([&](const auto& solver) -> Result<Out> {
        return try_find_first(std::views::iota(0UZ, steps), [&](std::size_t k) -> Result<std::optional<Out>> {
            return apply_rows(*right, u).and_then([&](const Out& b) { return solver.solve(b); }).and_then([&](auto next) -> Result<std::optional<Out>> {
                if (!std::ranges::all_of(next, [](double v) { return std::isfinite(v); })) {
                    return domain<Out>();
                }
                u = std::move(next);
                return {};
            });
        }).and_then([&](auto decided) -> Result<Out> {
            if (decided) {
                return *std::move(decided);
            }
            return u;
        });
    });
}

}  // namespace nimblecas
