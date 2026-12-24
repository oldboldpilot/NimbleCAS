// NimbleCAS Green functions of delta potentials.
// @author Olumuyiwa Oluwasanmi

module nimblecas.point_interactions;

import std;
import nimblecas.core;
import nimblecas.bessel_complex_order;
import nimblecas.hypergeometric_functions;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.widefloat;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
using Point = std::span<const double>;
using WideRow = std::vector<WideBall>;
using WideMatrix = std::vector<WideRow>;
constexpr double kPi = std::numbers::pi;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto is_finite(Z z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto all_finite(Point v) -> bool {
    return std::ranges::all_of(v, [](double c) { return std::isfinite(c); });
}
auto wide(double v) -> WideComplex { return WideComplex{WideReal{v}}; }
auto wide(Z v) -> WideComplex { return WideComplex{WideReal{v.real()}, WideReal{v.imag()}}; }
auto rounded(const WideBall& z) -> Result<Z> { return z.rounded(); }
auto wide_distance(Point a, Point b) -> WideReal {
    return wide_sqrt(std::transform_reduce(a.begin(), a.end(), b.begin(), WideReal{0.0}, std::plus{}, [](double x, double y) {
        const WideReal d = WideReal{x} - WideReal{y};
        return d * d;
    }));
}

auto same_point(Point a, Point b) -> bool { return std::ranges::equal(a, b); }

// The centers that act, after all has been checked.
struct Centers {
    std::size_t dimension = 1;
    WideReal mass{1.0};
    std::vector<Point> points;
    std::vector<double> strengths;
};
auto acting(const PointInteractions& p) -> Result<Centers> {
    const std::size_t count = p.centers.size();
    return require(p.mass > 0.0 && std::isfinite(p.mass) && count >= 1 && count <= kMostCenters && p.strengths.size() == count && all_finite(p.strengths)).and_then([&]() -> Result<Centers> {
        Centers c{.dimension = p.centers.front().size(), .mass = WideReal{p.mass}, .points = {}, .strengths = {}};
        const bool good = c.dimension >= 1 && c.dimension <= 3 && std::ranges::all_of(p.centers, [&](const auto& a) { return a.size() == c.dimension && all_finite(a); }) &&
                          (c.dimension != 2 || std::ranges::all_of(p.strengths, [](double a) { return a > 0.0; }));
        auto sorted = p.centers;
        std::ranges::sort(sorted);
        return require(good && std::ranges::adjacent_find(sorted) == sorted.end()).transform([&] {
            for (const auto& [point, strength] : std::views::zip(p.centers, p.strengths)) {
                if (strength != 0.0) {
                    c.points.emplace_back(point);
                    c.strengths.push_back(strength);
                }
            }
            return c;
        });
    });
}

// sqrt(-2 m E) with the real part >= 0, and -i k for E = k^2 / (2 m) + i 0.
auto kappa_of(const Centers& c, Z energy) -> WideComplex {
    const WideComplex kappa = wide_sqrt(-(wide(2.0) * WideComplex{c.mass} * wide(energy)));
    return energy.imag() == 0.0 && energy.real() > 0.0 && kappa.im > WideReal{0.0} ? kappa.conj() : kappa;
}
// (E + Delta / (2 m)) G0 = delta.
auto free_wave(const Centers& c, const WideComplex& kappa, const WideReal& r) -> WideBall {
    const WideBall mass{WideComplex{c.mass}};
    if (c.dimension == 1) {
        return -(mass / kappa * ball_exp(-(kappa * WideComplex{r})));
    }
    if (c.dimension == 2) {
        return -(mass / ball_pi() * ball_bessel_k(wide(0.0), kappa * WideComplex{r}));
    }
    return -(mass / (wide(2.0) * ball_pi() * WideComplex{r}) * ball_exp(-(kappa * WideComplex{r})));
}
// The diagonal of T^-1: the inverse strength without the part of G0 that is regular at the center.
auto diagonal(const Centers& c, const WideComplex& kappa, double strength) -> WideBall {
    const WideBall mass{WideComplex{c.mass}};
    if (c.dimension == 1) {
        return WideBall{1.0} / strength + mass / kappa;
    }
    if (c.dimension == 2) {
        return -(mass / ball_pi() * (ball_log(kappa * wide(strength) / wide(2.0)) - ball_digamma(wide(1.0))));
    }
    return mass / (wide(2.0) * ball_pi()) * (WideBall{1.0} / strength - kappa);
}
auto inverse_t(const Centers& c, const WideComplex& kappa) -> WideMatrix {
    WideMatrix m;
    for (const auto& [i, a] : std::views::enumerate(c.points)) {
        WideRow row;
        for (const auto& [j, b] : std::views::enumerate(c.points)) {
            // Symmetric: what is above the diagonal is taken from the rows before.
            row.push_back(j < i ? m[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] : j == i ? diagonal(c, kappa, c.strengths[static_cast<std::size_t>(i)]) : -free_wave(c, kappa, wide_distance(a, b)));
        }
        m.push_back(std::move(row));
    }
    return m;
}

// The exponent of the largest inverse strength: T^-1 is small when it is small compared with that, also when it is 0 altogether.
auto scale_of(const Centers& c) -> std::int64_t {
    const WideBall unit = c.dimension == 1 ? WideBall{1.0} : WideBall{WideComplex{c.mass}} / ball_pi();
    return std::ranges::fold_left(c.strengths, std::int64_t{-1'000'000}, [&](std::int64_t most, double s) { return std::max(most, c.dimension == 2 ? unit.exponent() : (unit / s).exponent()); });
}
// The solutions of m x = b for the columns that follow the square matrix in each row, by elimination with a search for the largest pivot. domain_error where a
// pivot is only rounding.
auto solved(WideMatrix m, std::int64_t largest) -> Result<WideMatrix> {
    const std::size_t n = m.size();
    for (const WideRow& row : m) {
        for (const WideBall& v : row | std::views::take(n)) {
            largest = std::max(largest, v.exponent());
        }
    }
    return try_for_each(std::views::iota(std::size_t{0}, n), [&](std::size_t k) {
               const auto rest = std::ranges::subrange(std::next(m.begin(), static_cast<std::ptrdiff_t>(k)), m.end());
               const auto pivot = std::ranges::max_element(rest, {}, [&](const WideRow& row) { return row[k].exponent(); });
               return require((*pivot)[k].exponent() > largest - 440).transform([&] {
                   std::iter_swap(rest.begin(), pivot);
                   const WideRow& head = m[k];
                   for (auto&& [i, row] : std::views::enumerate(m)) {
                       if (static_cast<std::size_t>(i) == k) {
                           continue;
                       }
                       const WideBall factor = row[k] / head[k];
                       for (auto&& [target, source] : std::views::zip(row, head) | std::views::drop(k)) {
                           target = target - factor * source;
                       }
                   }
               });
           })
        .transform([&] {
            WideMatrix x;
            for (const auto& [k, row] : std::views::enumerate(m)) {
                WideRow out;
                for (const WideBall& v : row | std::views::drop(n)) {
                    out.push_back(v / row[static_cast<std::size_t>(k)]);
                }
                x.push_back(std::move(out));
            }
            return x;
        });
}
// sum left_i T_ij right_j.
auto sandwiched(const Centers& c, const WideComplex& kappa, const WideRow& left, const WideRow& right) -> Result<WideBall> {
    WideMatrix m = inverse_t(c, kappa);
    for (auto&& [row, value] : std::views::zip(m, right)) {
        row.push_back(value);
    }
    return solved(std::move(m), scale_of(c)).transform([&](const WideMatrix& x) {
        return std::transform_reduce(left.begin(), left.end(), x.begin(), WideBall{0.0}, std::plus{}, [](const WideBall& l, const WideRow& row) { return l * row.front(); });
    });
}

// The number of negative eigenvalues of a real symmetric matrix by the signs of its pivots. `negative` may refuse to decide; `seen` gets every number. A pivot
// for which `lost` holds counts as 0 with the rest of its row, so that nothing is eliminated.
template <typename T>
auto negative_pivots(std::vector<std::vector<T>> m, const std::function<std::optional<bool>(const T&)>& negative, const std::function<void(const T&)>& seen, const std::function<bool(std::span<const T>)>& lost) -> std::optional<std::size_t> {
    for (const auto& row : m) {
        std::ranges::for_each(row, seen);
    }
    std::size_t count = 0;
    for (const std::size_t k : std::views::iota(std::size_t{0}, m.size())) {
        const std::vector<T> head = m[k];
        if (lost(std::span{head}.subspan(k))) {
            continue;
        }
        const std::optional<bool> below = negative(head[k]);
        if (!below.has_value()) {
            return std::nullopt;
        }
        count += below == true ? 1 : 0;
        for (auto& row : m | std::views::drop(k + 1)) {
            const T factor = row[k] / head[k];
            for (auto&& [target, source] : std::views::zip(row, head) | std::views::drop(k + 1)) {
                target = target - factor * source;
                seen(target);
            }
        }
    }
    return count;
}
// The negative eigenvalues of T^-1, which decreases with kappa: one more for each level that kappa passes. Double precision decides nearly always.
auto negative_count(const Centers& c, double kappa, int tries = 4) -> Result<std::size_t> {
    const WideMatrix m = inverse_t(c, wide(kappa));
    return try_transform(m, [](const WideRow& row) { return try_transform(row, [](const WideBall& v) { return v.rounded_real(); }); }).and_then([&](std::vector<std::vector<double>> narrow) -> Result<std::size_t> {
        double largest = 0.0;
        const auto by_doubles = [&](const double& pivot) { return std::isfinite(largest) && std::abs(pivot) > 1e-8 * largest ? std::optional{pivot < 0.0} : std::nullopt; };
        const auto by_balls = [](const WideBall& pivot) { return pivot.rounded_real().transform([](double v) { return v == 0.0 ? std::nullopt : std::optional{v < 0.0}; }).value_or(std::nullopt); };
        const auto count = negative_pivots<double>(std::move(narrow), by_doubles, [&](const double& v) { largest = std::max(largest, std::abs(v)); }, [](std::span<const double>) { return false; }).or_else([&] {
            const std::int64_t tiny = scale_of(c) - 440;
            return negative_pivots<WideBall>(m, by_balls, [](const WideBall&) {}, [&](std::span<const WideBall> row) { return std::ranges::all_of(row, [&](const WideBall& v) { return !v.failure().has_value() && v.exponent() < tiny; }); });
        });
        // A pivot can be 0 where no level is, for two equal centers at kappa = m |g|: the next number decides then.
        return count.transform([](std::size_t n) { return Result<std::size_t>{n}; }).or_else([&] {
            return std::optional{tries == 0 ? Result<std::size_t>{std::unexpected(MathError::not_implemented)} : negative_count(c, std::nextafter(kappa, std::numeric_limits<double>::infinity()), tries - 1)};
        }).value_or(std::unexpected(MathError::not_implemented));
    });
}

struct Climb {
    double kappa;
    std::size_t count;
};
struct Bracket {
    double low;
    double high;
};

}  // namespace

auto point_green(const PointInteractions& p, Z energy, Point x, Point y) -> Result<Z> {
    return acting(p).and_then([&](const Centers& c) {
        const std::size_t n = c.dimension;
        const auto off_centers = [&](Point q) { return n == 1 || std::ranges::none_of(c.points, [&](Point a) { return same_point(a, q); }); };
        return require(is_finite(energy) && x.size() == n && y.size() == n && all_finite(x) && all_finite(y) && (n == 3 || energy != 0.0) && (n == 1 || !same_point(x, y)) && off_centers(x) && off_centers(y)).and_then([&] {
            const WideComplex kappa = kappa_of(c, energy);
            const auto from = [&](Point q) { return c.points | std::views::transform([&](Point a) { return free_wave(c, kappa, wide_distance(q, a)); }) | std::ranges::to<WideRow>(); };
            return sandwiched(c, kappa, from(x), from(y)).and_then([&](const WideBall& scattered) { return rounded(free_wave(c, kappa, wide_distance(x, y)) + scattered); });
        });
    });
}

auto point_t_matrix(const PointInteractions& p, Z energy) -> Result<std::vector<std::vector<Z>>> {
    return acting(p).and_then([&](const Centers& c) {
        return require(is_finite(energy) && (c.dimension == 3 || energy != 0.0)).and_then([&] {
            WideMatrix m = inverse_t(c, kappa_of(c, energy));
            for (auto&& [i, row] : std::views::enumerate(m)) {
                for (const std::size_t j : std::views::iota(std::size_t{0}, c.points.size())) {
                    row.emplace_back(static_cast<std::size_t>(i) == j ? 1.0 : 0.0);
                }
            }
            return solved(std::move(m), scale_of(c));
        }).and_then([&](const WideMatrix& t) {
            return try_transform(t, [](const WideRow& row) { return try_transform(row, rounded); });
        }).transform([&](const std::vector<std::vector<Z>>& t) {
            // A center that does nothing has a row and a column of zeros.
            std::vector<std::vector<Z>> all;
            auto next = t.begin();
            for (const double strength : p.strengths) {
                std::vector<Z> row(p.strengths.size());
                if (strength != 0.0) {
                    auto value = next->begin();
                    for (auto&& [target, other] : std::views::zip(row, p.strengths)) {
                        if (other != 0.0) {
                            target = *value++;
                        }
                    }
                    ++next;
                }
                all.push_back(std::move(row));
            }
            return all;
        });
    });
}

auto point_levels(const PointInteractions& p) -> Result<std::vector<double>> {
    return acting(p).and_then([&](const Centers& c) -> Result<std::vector<double>> {
        if (c.points.empty()) {
            return std::vector<double>{};
        }
        const auto sizes = c.strengths | std::views::transform([](double s) { return std::abs(s); });
        const std::size_t all = c.dimension == 1 ? static_cast<std::size_t>(std::ranges::count_if(c.strengths, [](double s) { return s < 0.0; })) : c.points.size();
        const double start = c.dimension == 1 ? p.mass * std::ranges::max(sizes) : 1.0 / std::ranges::min(sizes);
        const double low = start * 0x1p-200;
        return require(start < 1e200 && start > 1e-200 && low > 0.0, MathError::overflow)
            .and_then([&] {
                // Up to where all of them are negative.
                return negative_count(c, start).and_then([&](std::size_t n) {
                    return try_while(Climb{start, n}, [&](const Climb& at) { return at.count < all; }, [&](const Climb& at) {
                        return require(at.kappa < 1e250, MathError::overflow).and_then([&] { return negative_count(c, 2.0 * at.kappa); }).transform([&](std::size_t more) { return Climb{2.0 * at.kappa, more}; });
                    });
                });
            })
            .and_then([&](const Climb& top) {
                return negative_count(c, low).and_then([&](std::size_t first) {
                    // The deepest level is where the count reaches `all`, the highest one where it passes `first`.
                    return try_transform(std::views::iota(first, all) | std::views::reverse, [&](std::size_t j) {
                        const auto middle = [](const Bracket& b) { return b.high > 2.0 * b.low ? std::sqrt(b.low) * std::sqrt(b.high) : b.low + (b.high - b.low) / 2.0; };
                        return try_while(Bracket{low, top.kappa}, [&](const Bracket& b) { return middle(b) > b.low && middle(b) < b.high; }, [&](const Bracket& b) {
                                   const double k = middle(b);
                                   return negative_count(c, k).transform([&](std::size_t n) { return n > j ? Bracket{b.low, k} : Bracket{k, b.high}; });
                               })
                            .and_then([&](const Bracket& b) {
                                const double level = -(b.high * b.high / (2.0 * p.mass));
                                return require(std::isfinite(level), MathError::overflow).transform([&] { return level; });
                            });
                    });
                });
            });
    });
}

auto point_transition(const PointInteractions& p, Point out, Point in) -> Result<Z> {
    return acting(p).and_then([&](const Centers& c) {
        const auto origin = std::vector<double>(c.dimension);
        return require(in.size() == c.dimension && out.size() == c.dimension && all_finite(in) && all_finite(out)).and_then([&] {
            const WideReal k = wide_distance(in, origin);
            const double length = k.to_double();
            return require(length > 0.0 && std::isfinite(length) && std::abs(wide_distance(out, origin).to_double() - length) <= 1e-12 * length).and_then([&] {
                const auto waves = [&](Point q, double sign) {
                    return c.points | std::views::transform([&](Point a) {
                               const WideReal phase = std::transform_reduce(a.begin(), a.end(), q.begin(), WideReal{0.0}, std::plus{}, [](double u, double v) { return WideReal{u} * WideReal{v}; });
                               return ball_exp(WideComplex{WideReal{0.0}, WideReal{sign} * phase});
                           }) |
                           std::ranges::to<WideRow>();
                };
                return sandwiched(c, WideComplex{WideReal{0.0}, -k}, waves(out, -1.0), waves(in, 1.0)).and_then(rounded);
            });
        });
    });
}

auto delta_kernel(double mass, double strength, Z tau, double x, double y) -> Result<Z> {
    return require(mass > 0.0 && std::isfinite(mass) && std::isfinite(strength) && is_finite(tau) && tau.real() >= 0.0 && tau != 0.0 && std::isfinite(x) && std::isfinite(y)).and_then([&] {
        const double s = std::abs(x) + std::abs(y);
        const Z root = std::sqrt(mass / (2.0 * tau));
        const Z free = root / std::sqrt(kPi) * std::exp(-mass * (x - y) * (x - y) / (2.0 * tau));
        const Z gauss = std::exp(-mass * s * s / (2.0 * tau));
        const Z z = (s + strength * tau) * root;
        // exp(z^2) erfc(z) = w(i z) is bounded for Re z >= 0. On the other side the bound state comes out: 2 exp(z^2) minus the same at -z.
        const bool right = z.real() >= 0.0;
        const Z at = right ? z : -z;
        return faddeeva_w(Z{-at.imag(), at.real()}).and_then([&](Z w) {
            const Z tail = right ? gauss * w : 2.0 * std::exp(mass * strength * (s + strength * tau / 2.0)) - gauss * w;
            const Z value = free - mass * strength / 2.0 * tail;
            return require(is_finite(value), MathError::overflow).transform([&] { return value; });
        });
    });
}

}  // namespace nimblecas::green
