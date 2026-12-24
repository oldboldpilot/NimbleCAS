// Implementation of nimblecas.pde_separation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pde_separation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.expand;
import nimblecas.evalnum;
import nimblecas.special;
import nimblecas.quadrature;
import nimblecas.eigensolve;
import nimblecas.tensor_algebra;
import nimblecas.collocation;
import nimblecas.pde_analysis;

namespace nimblecas {
namespace {

using std::numbers::pi;

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
template <class T>
auto unsupported() -> Result<T> { return make_error<T>(MathError::not_implemented); }

auto product(Expr a, Expr b) -> Expr { return Expr::product({std::move(a), std::move(b)}); }
auto negative(const Expr& a) -> Expr { return product(Expr::integer(-1), a); }
auto proved(const Expr& e) -> bool { return prove_zero(e) == Proof::yes; }

// c times the product over the variables of f_i^(orders_i) / f_i.
struct SeparableTerm {
    Expr coefficient;
    DerivativeOrders orders;
};

}  // namespace

auto separate_variables(const Pde& pde) -> Result<SeparatedEquations> {
    using Out = SeparatedEquations;
    const auto checked = make_pde(pde.equation, pde.variables, pde.unknown);
    if (!checked || pde.variables.size() < 2 || derivatives_in(*checked, checked->equation).empty() ||
        (pde.unknown != "f" && !free_of(pde.equation, Expr::symbol("f")))) {
        return domain<Out>();
    }
    const std::size_t n = pde.variables.size();
    const auto constant = [](std::size_t i) { return std::format("k{}", i); };
    for (std::size_t i = 1; i < n; ++i) {
        if (!free_of(pde.equation, Expr::symbol(constant(i)))) {
            return domain<Out>();
        }
    }
    std::vector<SeparableTerm> terms;
    std::vector<Expr> rest{checked->equation};
    const auto add_term = [&](const DerivativeOrders& orders, const Expr& name, const Expr& c) -> Result<void> {
        if (!derivatives_in(*checked, c).empty()) {
            return unsupported<void>();
        }
        rest.push_back(negative(product(c, name)));
        // A coefficient that is a sum, such as x^2 + y^2, separates term by term.
        const auto flat = expand(c);
        if (flat && std::holds_alternative<AddNode>(flat->node().value)) {
            for (const Expr& part : std::get<AddNode>(flat->node().value).terms) {
                terms.push_back({.coefficient = part, .orders = orders});
            }
        } else {
            terms.push_back({.coefficient = c, .orders = orders});
        }
        return {};
    };
    return try_for_each(derivatives_in(*checked, checked->equation), [&](const DerivativeOrders& orders) {
        return derivative_symbol(*checked, orders).and_then([&](const Expr& name) {
            return differentiate(checked->equation, name.to_string()).and_then(tidy).and_then([&](const Expr& slope) { return add_term(orders, name, slope); });
        });
    }).and_then([&]() -> Result<Out> {
        if (!proved(Expr::sum(std::move(rest)))) {  // not linear and homogeneous
            return unsupported<Out>();
        }
        const auto depends = [&](const SeparableTerm& t, std::size_t i) {
            return t.orders.at(i) > 0 || !differentiate(t.coefficient, pde.variables.at(i)).transform(proved).value_or(false);
        };
        Out out;
        std::set<std::size_t> left;
        for (std::size_t i = 0; i < n; ++i) {
            left.insert(i);
        }
        const auto factor = [&](std::size_t i, const std::vector<SeparableTerm>& part) -> Result<Pde> {
            std::vector<Expr> sum;
            for (const SeparableTerm& t : part) {
                const std::string name = t.orders.at(i) == 0 ? "f" : "f_" + std::string(t.orders.at(i), pde.variables.at(i).front());
                sum.push_back(product(t.coefficient, Expr::symbol(name)));
            }
            return tidy(Expr::sum(std::move(sum))).and_then([&](const Expr& e) { return make_pde(e, {pde.variables.at(i)}, "f"); });
        };
        std::optional<Result<Out>> decided;
        return try_repeat([&] { return !decided && left.size() > 1; }, [&]() -> Result<void> {
            bool split = false;
            std::vector<Expr> multipliers{Expr::integer(1)};
            for (const SeparableTerm& t : terms) {
                multipliers.push_back(Expr::power(t.coefficient, Expr::integer(-1)));
            }
            return try_find_first(multipliers, [&](const Expr& m) -> Result<std::optional<bool>> {
                std::vector<SeparableTerm> scaled;
                for (const SeparableTerm& t : terms) {
                    auto c = tidy(product(m, t.coefficient));
                    if (!c) {
                        break;
                    }
                    scaled.push_back({.coefficient = std::move(*c), .orders = t.orders});
                }
                if (scaled.size() != terms.size()) {
                    return {};
                }
                return try_find_first(left, [&](const std::size_t i) -> Result<std::optional<bool>> {
                    // The terms that contain x_i must contain no other variable.
                    std::vector<SeparableTerm> own;
                    std::vector<SeparableTerm> others;
                    const bool alone = std::ranges::all_of(scaled, [&](const SeparableTerm& t) {
                        const bool mine = depends(t, i);
                        (mine ? own : others).push_back(t);
                        return !mine || std::ranges::none_of(left, [&](std::size_t j) { return j != i && depends(t, j); });
                    });
                    if (!alone || own.empty() || others.empty()) {
                        return {};
                    }
                    // own = k, so others + k = 0.
                    const Expr k = Expr::symbol(constant(out.constants.size() + 1));
                    out.constants.push_back(constant(out.constants.size() + 1));
                    own.push_back({.coefficient = negative(k), .orders = DerivativeOrders(n, 0)});
                    others.push_back({.coefficient = k, .orders = DerivativeOrders(n, 0)});
                    return factor(i, own).and_then([&](auto equation) -> Result<std::optional<bool>> {
                        out.factors.push_back(std::move(equation));
                        terms = std::move(others);
                        left.erase(i);
                        split = true;
                        return true;
                    });
                }).and_then([&](const auto&) -> Result<std::optional<bool>> {
                    if (split) {
                        return true;
                    }
                    return {};
                });
            }).and_then([&](const auto&) -> Result<void> {
                if (!split) {
                    decided = unsupported<Out>();
                    return {};
                }
                return {};
            });
        }).and_then([&]() -> Result<Out> {
            if (decided) {
                return *std::move(decided);
            }
            return factor(*left.begin(), terms).transform([&](const Pde& last) {
                out.factors.push_back(last);
                return std::move(out);
            });
        });
    });
}

// --- Sturm-Liouville ------------------------------------------------------------------

auto sturm_liouville_modes(const SturmLiouville& problem, std::size_t count) -> Result<std::vector<SturmLiouvilleMode>> {
    using Out = std::vector<SturmLiouvilleMode>;
    const auto& [p, q, w, variable, a, b, left, right] = problem;
    const auto usable = [](const std::array<double, 2>& c) { return std::isfinite(c.front()) && std::isfinite(c.back()) && (c.front() != 0 || c.back() != 0); };
    if (count == 0 || count > 40 || !std::isfinite(a) || !std::isfinite(b) || !(a < b) || !std::isfinite(b - a) || !usable(left) || !usable(right)) {
        return domain<Out>();
    }
    return differentiate(p, variable).and_then([&](const auto& slope) -> Result<Out> {
        const auto at = [&](const Expr& e, double x) { return eval_double(e, variable, x); };
        for (int i = 0; i <= 1000; ++i) {
            const double x = std::min(b, a + (b - a) * i / 1000);
            const auto pv = at(p, x);
            const auto wv = at(w, x);
            if (!pv || !wv || !(*pv > 0) || !(*wv > 0) || !at(q, x) || !at(slope, x)) {
                return domain<Out>();
            }
        }
        const auto function = [&](const Expr& e, double sign) -> Coefficient {
            return [&at, e, sign](double x) -> ComplexDouble { return sign * at(e, x).value_or(std::numeric_limits<double>::quiet_NaN()); };
        };
        const DifferentialOperator l{function(q, 1), function(slope, -1), function(p, -1)};
        const DifferentialOperator m{function(w, 1)};
        const double pa = at(p, a).value_or(1);
        const double pb = at(p, b).value_or(1);
        const std::vector<LinearCondition> conditions{{.left = {left.front(), left.back() * pa}, .right = {}}, {.left = {}, .right = {right.front(), right.back() * pb}}};
        const auto smallest = [&](std::size_t n) -> Result<std::vector<CollocationMode>> {
            return collocation_eigenvalues(l, m, conditions, a, b, n).transform([&](std::vector<CollocationMode> modes) {
                // The discrete operator has spurious values, large or not real; a negative eigenvalue is of small modulus.
                std::erase_if(modes, [](const CollocationMode& e) { return std::abs(e.value.imag()) > 1e-6 * (1 + std::abs(e.value)); });
                std::ranges::sort(modes, {}, [](const CollocationMode& e) { return e.value.real(); });
                return modes;
            });
        };
        const std::size_t n = 24 + 4 * count;
        return zip_results(smallest(n), smallest(n + n / 2)).and_then(unpacked([&](const auto& coarse, const auto& fine) -> Result<Out> {
            if (coarse.size() < count || fine.size() < count) {
                return unsupported<Out>();
            }
            Out out;
            for (std::size_t k = 0; k < count; ++k) {
                SturmLiouvilleMode mode{.value = fine.at(k).value.real(),
                                        .error = std::abs(fine.at(k).value - coarse.at(k).value),
                                        .function = fine.at(k).function};
                // The phase that makes the function real, from its largest coefficient.
                const auto largest = std::ranges::max(mode.function.coefficients, {}, [](ComplexDouble c) { return std::abs(c); });
                if (std::abs(largest) == 0 || mode.error > 1e-6 * (1 + std::abs(mode.value))) {
                    return unsupported<Out>();
                }
                const auto turn = [&](ComplexDouble factor) { std::ranges::for_each(mode.function.coefficients, [&](ComplexDouble& c) { c *= factor; }); };
                turn(std::abs(largest) / largest);
                const auto value = [&](double x) {
                    return evaluate_solution(mode.function, x).transform([](ComplexDouble v) { return v.real(); }).value_or(std::numeric_limits<double>::quiet_NaN());
                };
                const auto norm = gauss_legendre(n + n / 2 + 32).transform([&](const GaussRule& rule) {
                    double sum = 0;
                    for (const auto& [x, weight] : std::views::zip(rule.nodes, rule.weights)) {
                        const double t = std::midpoint(a, b) + (b - a) / 2 * x;
                        sum += weight * (b - a) / 2 * at(w, t).value_or(0) * value(t) * value(t);
                    }
                    return sum;
                });
                if (!norm || !(*norm > 0)) {
                    return unsupported<Out>();
                }
                // Zeros inside, away from the ends by less than the smallest distance between two of them.
                const int points = static_cast<int>(200 * (count + 1));
                std::vector<double> samples;
                for (int i = 1; i < points; ++i) {
                    samples.push_back(value(a + (b - a) * i / points));
                }
                std::size_t zeros = 0;
                for (const auto& [u, v] : std::views::zip(samples, samples | std::views::drop(1))) {
                    zeros += (u < 0) != (v < 0) ? 1 : 0;
                }
                if (zeros != k) {
                    return unsupported<Out>();
                }
                turn((samples.front() < 0 ? -1 : 1) / std::sqrt(*norm));
                out.push_back(std::move(mode));
            }
            return std::move(out);
        }));
    });
}

auto bessel_j_zero(double nu, std::size_t k) -> Result<double> {
    if (!(nu >= 0 && nu <= 100) || k == 0 || k > 1000) {
        return domain<double>();
    }
    // The zeros are more than 2.4 apart and the first is above nu, so steps of 1 miss none.
    double x = std::max(nu, 0.5);
    auto here = bessel_j(nu, x);
    for (std::size_t found = 0; here;) {
        const auto next = bessel_j(nu, x + 1);
        if (!next) {
            return next;
        }
        if ((*here < 0) != (*next < 0) && ++found == k) {
            break;
        }
        x += 1;
        here = next;
    }
    return here.and_then([&](const auto& here) -> Result<double> {
        double low = x;
        double high = x + 1;
        const bool negative_below = here < 0;
        std::optional<Result<double>> decided;
        return try_repeat([&] { return !decided; }, [&]() -> Result<void> {
            const double middle = std::midpoint(low, high);
            if (!(low < middle && middle < high)) {
                decided = middle;
                return {};
            }
            return bessel_j(nu, middle).transform([&](const auto& v) { ((v < 0) == negative_below ? low : high) = middle; });
        }).and_then([&]() -> Result<double> { return *std::move(decided); });
    });
}

// --- Series ---------------------------------------------------------------------------------

namespace {

// The wave number and the value of the j-th normalized sine or cosine on (0, length).
struct LineMode {
    double wave = 0.0;
    double scale = 0.0;
    bool sine = false;
    [[nodiscard]] auto operator()(double x) const -> double { return scale * (sine ? std::sin(wave * x) : std::cos(wave * x)); }
};
auto line_mode(double length, const std::array<BoxEnd, 2>& ends, std::size_t j) -> LineMode {
    const bool sine = ends.front() == BoxEnd::dirichlet;
    const bool mixed = ends.front() != ends.back();
    const double count = static_cast<double>(j) + (mixed ? 0.5 : sine ? 1.0 : 0.0);
    return {.wave = count * pi / length, .scale = std::sqrt((count == 0 ? 1 : 2) / length), .sine = sine};
}
auto valid(const SpatialDomain& where) -> bool {
    const auto length = [](double v) { return v >= 1e-100 && v <= 1e100; };
    if (std::holds_alternative<DiskDomain>(where)) {
        return length(std::get<DiskDomain>(where).radius);
    }
    const auto& [lengths, ends] = std::get<BoxDomain>(where);
    return !lengths.empty() && lengths.size() <= 3 && ends.size() == lengths.size() && std::ranges::all_of(lengths, length);
}
auto dimension(const SpatialDomain& where) -> std::size_t {
    return std::holds_alternative<DiskDomain>(where) ? 2 : std::get<BoxDomain>(where).lengths.size();
}
auto inside(const SpatialDomain& where, std::span<const double> x) -> bool {
    if (x.size() != dimension(where)) {
        return false;
    }
    if (std::holds_alternative<DiskDomain>(where)) {
        return std::hypot(x.front(), x.back()) <= std::get<DiskDomain>(where).radius;
    }
    return std::ranges::all_of(std::views::zip(x, std::get<BoxDomain>(where).lengths), [](const auto& p) { return std::get<0>(p) >= 0 && std::get<0>(p) <= std::get<1>(p); });
}

auto expand_on_box(const BoxDomain& box, const SpatialFunction& f, std::size_t n) -> Result<EigenSeries> {
    const std::size_t d = box.lengths.size();
    return gauss_legendre(2 * n + 16).and_then([&](const GaussRule& rule) -> Result<EigenSeries> {
        EigenSeries out{.domain = box, .modes = {EigenMode{}}};
        std::vector<double> x(d);
        bool finite = true;
        const auto integrate = [&](auto&& self, std::size_t axis) -> std::vector<double> {
            // All coefficients in the axes from `axis` on, the last index fastest.
            if (axis == d) {
                const double v = f(x);
                finite = finite && std::isfinite(v);
                return {v};
            }
            const double length = box.lengths.at(axis);
            std::vector<double> sum;
            for (const auto& [node, weight] : std::views::zip(rule.nodes, rule.weights)) {
                x.at(axis) = length / 2 * (1 + node);
                const std::vector<double> inner = self(self, axis + 1);
                sum.resize(n * inner.size());
                auto slot = sum.begin();
                for (std::size_t j = 0; j < n; ++j) {
                    const double factor = weight * length / 2 * line_mode(length, box.ends.at(axis), j)(x.at(axis));
                    for (const double v : inner) {
                        *slot += factor * v;
                        ++slot;
                    }
                }
            }
            return sum;
        };
        const std::vector<double> coefficients = integrate(integrate, 0);
        for (std::size_t axis = 0; axis < d; ++axis) {
            std::vector<EigenMode> next;
            for (const EigenMode& mode : out.modes) {
                for (std::size_t j = 0; j < n; ++j) {
                    next.push_back(mode);
                    next.back().index.at(axis) = j;
                    next.back().eigenvalue += std::pow(line_mode(box.lengths.at(axis), box.ends.at(axis), j).wave, 2);
                }
            }
            out.modes = std::move(next);
        }
        for (const auto& [mode, c] : std::views::zip(out.modes, coefficients)) {
            mode.coefficient = c;
        }
        return finite ? Result<EigenSeries>{std::move(out)} : domain<EigenSeries>();
    });
}
// The radial function J_m(z r / R), normalized with its angular factor.
struct DiskMode {
    double zero = 0.0;
    double scale = 0.0;
};
auto disk_mode(double radius, std::size_t m, std::size_t k) -> Result<DiskMode> {
    const auto order = static_cast<double>(m);
    return bessel_j_zero(order, k + 1).and_then([&](double z) {
        return bessel_j(order + 1, z).transform([&](double slope) {
            return DiskMode{.zero = z, .scale = std::sqrt((m == 0 ? 1 : 2) / pi) / (radius * std::abs(slope))};
        });
    });
}
auto expand_on_disk(const DiskDomain& disk, const SpatialFunction& f, std::size_t n) -> Result<EigenSeries> {
    return gauss_legendre(2 * n + 24).and_then([&](auto rule) -> Result<EigenSeries> {
        const std::size_t turns = 4 * n + 8;
        // For each radius the integrals of f cos(m theta) and f sin(m theta).
        std::vector<double> radii;
        std::vector<std::vector<std::array<double, 2>>> angular;
        for (const auto& [node, weight] : std::views::zip(rule.nodes, rule.weights)) {
            const double r = disk.radius / 2 * (1 + node);
            radii.push_back(r);
            angular.emplace_back(n);
            for (std::size_t j = 0; j < turns; ++j) {
                const double theta = 2 * pi * static_cast<double>(j) / static_cast<double>(turns);
                const double v = f(std::array{r * std::cos(theta), r * std::sin(theta)});
                if (!std::isfinite(v)) {
                    return domain<EigenSeries>();
                }
                const double factor = v * weight * disk.radius / 2 * r * 2 * pi / static_cast<double>(turns);
                for (std::size_t m = 0; auto& entry : angular.back()) {
                    const double angle = 2 * pi * static_cast<double>(j * m % turns) / static_cast<double>(turns);
                    entry.front() += factor * std::cos(angle);
                    entry.back() += factor * std::sin(angle);
                    ++m;
                }
            }
        }
        EigenSeries out{.domain = disk};
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t m) -> Result<void> {
            return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
                return disk_mode(disk.radius, m, k).and_then([&](auto shape) -> Result<void> {
                    std::array<double, 2> sums{};
                    return try_for_each(std::views::zip(radii, angular), [&](const auto& ring) {
                        const auto& [r, entry] = ring;
                        return bessel_j(static_cast<double>(m), shape.zero * r / disk.radius).transform([&](double j) {
                            sums.front() += shape.scale * j * entry.at(m).front();
                            sums.back() += shape.scale * j * entry.at(m).back();
                        });
                    }).transform([&] {
                        const double eigenvalue = std::pow(shape.zero / disk.radius, 2);
                        out.modes.push_back({.index = {m, k, 0}, .eigenvalue = eigenvalue, .coefficient = sums.front()});
                        if (m > 0) {
                            out.modes.push_back({.index = {m, k, 1}, .eigenvalue = eigenvalue, .coefficient = sums.back()});
                        }
                    });
                });
            });
        }).and_then([&]() -> Result<EigenSeries> { return std::move(out); });
    });
}
auto rescaled(const EigenSeries& series, const std::function<double(double)>& factor) -> Result<EigenSeries> {
    if (!valid(series.domain)) {
        return domain<EigenSeries>();
    }
    EigenSeries out = series;
    for (EigenMode& mode : out.modes) {
        mode.coefficient *= factor(mode.eigenvalue);
        if (!std::isfinite(mode.coefficient) || !(mode.eigenvalue >= 0)) {
            return domain<EigenSeries>();
        }
    }
    return out;
}

}  // namespace

auto expand_in_modes(const SpatialDomain& where, const SpatialFunction& f, std::size_t n) -> Result<EigenSeries> {
    if (!valid(where) || !f || n == 0) {
        return domain<EigenSeries>();
    }
    const std::size_t d = dimension(where);
    if (n > (d == 1 ? 100U : d == 2 ? 40U : 16U)) {
        return domain<EigenSeries>();
    }
    return std::visit(
        [&]<typename T>(const T& shape) {
            if constexpr (std::is_same_v<T, BoxDomain>) {
                return expand_on_box(shape, f, n);
            } else {
                return expand_on_disk(shape, f, n);
            }
        },
        where);
}

auto evaluate_modes(const EigenSeries& series, std::span<const double> x) -> Result<double> {
    if (!valid(series.domain) || !inside(series.domain, x)) {
        return domain<double>();
    }
    double sum = 0;
    return try_find_first(series.modes, [&](const EigenMode& mode) -> Result<std::optional<double>> {
        if (std::ranges::any_of(mode.index, [](std::size_t j) { return j > 1'000'000; })) {
            return domain<double>();
        }
        if (mode.coefficient == 0) {
            return {};
        }
        double value = 1;
        const auto branch = [&]() -> Result<void> {
            if (std::holds_alternative<BoxDomain>(series.domain)) {
                const auto& [lengths, ends] = std::get<BoxDomain>(series.domain);
                for (const auto& [at, length, end, j] : std::views::zip(x, lengths, ends, mode.index)) {
                    value *= line_mode(length, end, j)(at);
                }
            } else {
                const double radius = std::get<DiskDomain>(series.domain).radius;
                const auto& [m, k, sine] = mode.index;
                const double r = std::hypot(x.front(), x.back());
                const double angle = static_cast<double>(m) * std::atan2(x.back(), x.front());
                return disk_mode(radius, m, k).and_then([&](const DiskMode& s) {
                    return bessel_j(static_cast<double>(m), s.zero * r / radius).transform([&](double j) { return s.scale * j * (sine == 1 ? std::sin(angle) : std::cos(angle)); });
                }).transform(assign_to(value));
            }
            return {};
        };
        return branch().and_then([&]() -> Result<std::optional<double>> {
            sum += mode.coefficient * value;
            return {};
        });
    }).and_then([&](auto decided) -> Result<double> {
        if (decided) {
            return *std::move(decided);
        }
        return std::isfinite(sum) ? Result<double>{sum} : domain<double>();
    });
}

auto diffuse_modes(const EigenSeries& initial, double diffusivity, double t) -> Result<EigenSeries> {
    if (!(diffusivity >= 0) || !(t >= 0) || !std::isfinite(diffusivity * t)) {
        return domain<EigenSeries>();
    }
    return rescaled(initial, [&](double eigenvalue) { return std::exp(-diffusivity * t * eigenvalue); });
}

auto oscillate_modes(const EigenSeries& displacement, const EigenSeries& velocity, double c, double t) -> Result<EigenSeries> {
    const auto same = [](const EigenMode& a, const EigenMode& b) { return a.index == b.index && a.eigenvalue == b.eigenvalue; };
    if (!std::isfinite(c * t) || !std::ranges::equal(displacement.modes, velocity.modes, same)) {
        return domain<EigenSeries>();
    }
    return rescaled(displacement, [&](double eigenvalue) { return std::cos(c * t * std::sqrt(eigenvalue)); }).and_then([&](auto out) -> Result<EigenSeries> {
        for (const auto& [mode, v] : std::views::zip(out.modes, velocity.modes)) {
            const double wave = c * std::sqrt(mode.eigenvalue);
            mode.coefficient += v.coefficient * (wave == 0 ? t : std::sin(wave * t) / wave);
            if (!std::isfinite(mode.coefficient)) {
                return domain<EigenSeries>();
            }
        }
        return out;
    });
}

auto solve_poisson_modes(const EigenSeries& f, double sigma) -> Result<EigenSeries> {
    if (!std::isfinite(sigma) || !valid(f.domain)) {
        return domain<EigenSeries>();
    }
    double largest = 0;
    for (const EigenMode& mode : f.modes) {
        largest = std::max(largest, std::abs(mode.coefficient));
    }
    EigenSeries out = f;
    for (EigenMode& mode : out.modes) {
        const double pivot = mode.eigenvalue + sigma;
        if (!(mode.eigenvalue >= 0) || !std::isfinite(mode.coefficient)) {
            return domain<EigenSeries>();
        }
        if (std::abs(pivot) <= 1e-14 * std::max(mode.eigenvalue, std::abs(sigma))) {
            if (std::abs(mode.coefficient) > 1e-12 * largest) {
                return domain<EigenSeries>();
            }
            mode.coefficient = 0;
        } else {
            mode.coefficient /= pivot;
            if (!std::isfinite(mode.coefficient)) {
                return domain<EigenSeries>();
            }
        }
    }
    return out;
}

auto disk_harmonic(const std::function<double(double)>& g, double radius, double r, double theta) -> Result<double> {
    if (!g || !(radius > 0) || !std::isfinite(radius) || !(r >= 0 && r < radius) || !std::isfinite(theta)) {
        return domain<double>();
    }
    const double ratio = r / radius;
    std::optional<double> before;
    for (std::size_t n = 64; n <= 65536; n *= 2) {
        // The mean of g times the kernel for the trigonometric interpolant: 1 + 2 sum over 0 < m < n/2 of
        // ratio^m cos m(theta - s), and half the term m = n/2.
        std::vector<double> samples;
        double scale = 0;
        for (std::size_t j = 0; j < n; ++j) {
            samples.push_back(g(2 * pi * static_cast<double>(j) / static_cast<double>(n)));
            scale = std::max(scale, std::abs(samples.back()));
        }
        if (!std::isfinite(scale) || std::ranges::any_of(samples, [](double v) { return !std::isfinite(v); })) {
            return domain<double>();
        }
        double sum = 0;
        for (std::size_t j = 0; const double v : samples) {
            const double angle = theta - 2 * pi * static_cast<double>(j++) / static_cast<double>(n);
            const std::complex<double> q = std::polar(ratio, angle);
            const auto half = static_cast<double>(n / 2);
            const std::complex<double> last = std::polar(std::pow(ratio, half), std::fmod(half * angle, 2 * pi));
            // sum over 1 <= m < n/2 of q^m = (q - q^(n/2)) / (1 - q)
            sum += v * (1 + 2 * ((q - last) / (1.0 - q)).real() + last.real());
        }
        const double value = sum / static_cast<double>(n);
        if (before && std::abs(value - *before) <= 1e-12 * std::max(scale, std::numeric_limits<double>::min())) {
            return value;
        }
        before = value;
    }
    return make_error<double>(MathError::not_converged);
}

auto ball_harmonic(const std::function<double(double)>& g, double radius, double r, double cos_theta) -> Result<double> {
    if (!g || !(radius > 0) || !std::isfinite(radius) || !(r >= 0 && r < radius) || !(cos_theta >= -1 && cos_theta <= 1)) {
        return domain<double>();
    }
    const double ratio = r / radius;
    std::optional<double> before;
    std::size_t n = 16;
    std::optional<Result<double>> decided;
    return try_repeat([&] { return !decided && n <= 512; }, [&]() -> Result<void> {
        return gauss_legendre(n).and_then([&](auto rule) -> Result<void> {
            double sum = 0;
            double scale = 0;
            for (const auto& [x, weight] : std::views::zip(rule.nodes, rule.weights)) {
                const double v = g(x);
                if (!std::isfinite(v)) {
                    decided = domain<double>();
                    return {};
                }
                scale = std::max(scale, std::abs(v));
                // sum over l < n of (2l + 1)/2 ratio^l P_l(x) P_l(cos theta)
                double kernel = 0;
                double power = 0.5;
                double px = 1;
                double px1 = 0;
                double pc = 1;
                double pc1 = 0;
                for (std::size_t l = 0; l < n; ++l) {
                    const auto degree = static_cast<double>(l);
                    kernel += (2 * degree + 1) * power * px * pc;
                    power *= ratio;
                    px1 = std::exchange(px, ((2 * degree + 1) * x * px - degree * px1) / (degree + 1));
                    pc1 = std::exchange(pc, ((2 * degree + 1) * cos_theta * pc - degree * pc1) / (degree + 1));
                }
                sum += weight * v * kernel;
            }
            if (before && std::abs(sum - *before) <= 1e-12 * std::max(scale, std::numeric_limits<double>::min())) {
                decided = sum;
                return {};
            }
            before = sum;
            n *= 2;
            return {};
        });
    }).and_then([&]() -> Result<double> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<double>(MathError::not_converged);
    });
}

}  // namespace nimblecas
