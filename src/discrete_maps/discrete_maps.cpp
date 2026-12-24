// @author Olumuyiwa Oluwasanmi

module nimblecas.discrete_maps;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.floquet;

namespace nimblecas {
namespace {

using Vec = std::vector<double>;
using Complex = std::complex<double>;
using Rows = std::vector<Vec>;

auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

auto step(const DiscreteMap& f, const Vec& x) -> Result<Vec> {
    Vec out(x.size());
    return f(x, out).and_then([&]() -> Result<Vec> {
        if (!finite(out)) {
            return make_error<Vec>(MathError::undefined_value);
        }
        return out;
    });
}

auto iterate(const DiscreteMap& f, const Vec& x, std::size_t count) -> Result<Vec> {
    Result<Vec> at = x;
    for (std::size_t k = 0; k < count && at; ++k) {
        at = at.and_then([&](const Vec& v) { return step(f, v); });
    }
    return at;
}

// A map defined for states of one size.
template <class F>
auto sized(std::size_t n, F body) -> DiscreteMap {
    return [n, body](std::span<const double> x, std::span<double> out) -> Result<void> {
        if (x.size() != n || out.size() != n) {
            return make_error<void>(MathError::domain_error);
        }
        body(x, out);
        return {};
    };
}

auto wrapped(double x, double period) -> double {
    const double r = std::fmod(x, period);
    return r < 0.0 ? r + period : r;
}

auto length(const Vec& v) -> double { return std::sqrt(std::inner_product(v.begin(), v.end(), v.begin(), 0.0)); }

auto gap(const Vec& a, const Vec& b) -> double {
    Vec d = a;
    std::ranges::transform(d, b, d.begin(), std::minus{});
    return length(d);
}

struct Quotient {
    Vec value;
    double image;  // the size of f there
};

auto quotient(const DiscreteMap& f, const Vec& x, std::size_t j, double h) -> Result<Quotient> {
    Vec high = x;
    Vec low = x;
    high[j] += h;
    low[j] -= h;
    const double width = high[j] - low[j];
    return step(f, high).and_then([&](Vec up) {
        return step(f, low).transform([&](const Vec& down) {
            const double image = std::max(length(up), length(down));
            std::ranges::transform(up, down, up.begin(), [width](double a, double b) { return (a - b) / width; });
            return Quotient{std::move(up), image};
        });
    });
}

// The derivative of f by x[j], by central differences. The step suits a map that varies over lengths of 1 + |x|; it is
// reduced until two shorter ones give the same, for a map that varies faster. One alone may agree by chance.
auto partial(const DiscreteMap& f, const Vec& x, std::size_t j) -> Result<Vec> {
    double h = 6e-6 * (1.0 + std::abs(x[j]));
    return quotient(f, x, j, h).and_then([&](Quotient wide) -> Result<Vec> {
        std::optional<Vec> agreed;
        return try_find_first(std::views::iota(0, 40), [&](int cut) -> Result<std::optional<Vec>> {
            const double shorter = h / 3.7;
            return quotient(f, x, j, shorter).and_then([&](auto next) -> Result<std::optional<Vec>> {
                const double change = gap(wide.value, next.value);
                if (change > 1e-6 * length(wide.value) && change * h > 1e-10 * wide.image) {
                    agreed.reset();
                } else if (agreed) {
                    return std::move(*agreed);
                } else {
                    agreed = std::move(wide.value);
                }
                h = shorter;
                wide = std::move(next);
                return {};
            });
        }).and_then([&](auto decided) -> Result<Vec> {
            if (decided) {
                return *std::move(decided);
            }
            return make_error<Vec>(MathError::not_converged);
        });
    });
}

// The Jacobian of one application of f at x.
auto jacobian(const DiscreteMap& f, const Vec& x) -> Result<Rows> {
    const std::size_t n = x.size();
    Rows out(n, Vec(n, 0.0));
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
        return partial(f, x, j).transform([&](const auto& column) {
            for (std::size_t i = 0; i < n; ++i) {
                out[i][j] = column[i];
            }
        });
    }).and_then([&]() -> Result<Rows> { return std::move(out); });
}

// The Jacobian of f^period at x, the factors multiplied up.
auto orbit_jacobian(const DiscreteMap& f, Vec x, std::size_t period) -> Result<Rows> {
    const std::size_t n = x.size();
    Rows total(n, Vec(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        total[i][i] = 1.0;
    }
    return try_for_each(std::views::iota(0UZ, period), [&](std::size_t k) -> Result<void> {
        return jacobian(f, x).and_then([&](const Rows& one) {
            Rows next(n, Vec(n, 0.0));
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    for (std::size_t m = 0; m < n; ++m) {
                        next[i][j] += one[i][m] * total[m][j];
                    }
                }
            }
            total = std::move(next);
            return step(f, x);
        }).transform(assign_to(x));
    }).and_then([&]() -> Result<Rows> {
        if (!std::ranges::all_of(total, [](const Vec& row) { return finite(row); })) {
            return make_error<Rows>(MathError::overflow);
        }
        return std::move(total);
    });
}

// Solve a d = b by Gaussian elimination with partial pivoting.
auto solve(Rows a, Vec b) -> Result<Vec> {
    const std::size_t n = b.size();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t best = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            best = std::abs(a[i][k]) > std::abs(a[best][k]) ? i : best;
        }
        std::swap(a[k], a[best]);
        std::swap(b[k], b[best]);
        if (!(std::abs(a[k][k]) > 1e-14)) {
            return make_error<Vec>(MathError::not_converged);
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const double factor = a[i][k] / a[k][k];
            for (std::size_t j = k; j < n; ++j) {
                a[i][j] -= factor * a[k][j];
            }
            b[i] -= factor * b[k];
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t j = i + 1; j < n; ++j) {
            b[i] -= a[i][j] * b[j];
        }
        b[i] /= a[i][i];
    }
    return b;
}

auto newton(const DiscreteMap& f, Vec x, std::size_t period) -> Result<Vec> {
    const std::size_t n = x.size();
    constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
    // Small beside x is good enough. Near 0 that may be out of reach; there, small beside 1 is good enough once a
    // step no longer halves it.
    const auto settled = [](double now, double before, double tolerance, double size) {
        return now <= tolerance * size || (now <= tolerance * (1.0 + size) && now > 0.5 * before);
    };
    double last_gap = std::numeric_limits<double>::infinity();
    double last_step = last_gap;
    Vec last = x;
    for (int iteration = 0; iteration < 40; ++iteration) {
        Vec r;
        bool closed = false;
        const auto correction = iterate(f, x, period).and_then([&](const Vec& image) {
            r = image;
            std::ranges::transform(r, x, r.begin(), std::minus{});
            // Already closed to rounding: a step computed from that noise would only move away,
            // without bound where the derivative is nearly singular.
            closed = settled(length(r), last_gap, 4.0 * kEpsilon, length(x));
            if (closed) {
                return Result<Vec>{Vec(n, 0.0)};
            }
            return orbit_jacobian(f, x, period).and_then([&](Rows a) {
                for (std::size_t i = 0; i < n; ++i) {
                    a[i][i] -= 1.0;
                }
                return solve(std::move(a), r);
            });
        });
        if (!correction) {
            // A singular derivative at a point that already closes is a solution all the same.
            const bool closes = !r.empty() && length(r) <= 1e-12 * (1.0 + length(x));
            return closes ? Result<Vec>{x} : make_error<Vec>(correction.error());
        }
        if (closed) {
            return length(r) <= last_gap ? x : last;
        }
        last = x;
        last_gap = length(r);
        std::ranges::transform(x, *correction, x.begin(), std::minus{});
        if (settled(length(*correction), last_step, 1e-12, length(x))) {
            return x;
        }
        last_step = length(*correction);
        if (!(length(x) < 1e12)) {
            break;
        }
    }
    return make_error<Vec>(MathError::not_converged);
}

// Sharkovskii's order as a key: n = 2^k * odd. Odd parts above 1 come first, by k then odd; the
// powers of two come last, largest first.
auto key(std::uint64_t n) -> std::tuple<int, int, std::uint64_t> {
    const int twos = std::countr_zero(n);
    const std::uint64_t odd = n >> twos;
    if (odd > 1) {
        return {0, twos, odd};
    }
    return {1, -twos, 0};
}

using Big = std::vector<std::vector<BigInt>>;

auto adjacency_matrix(std::span<const std::uint32_t> adjacency, std::size_t symbols) -> Result<Big> {
    if (symbols == 0 || adjacency.size() % symbols != 0 || adjacency.size() / symbols != symbols ||
        std::ranges::any_of(adjacency, [](std::uint32_t v) { return v > 1000; })) {
        return make_error<Big>(MathError::domain_error);
    }
    if (symbols > 32) {
        return make_error<Big>(MathError::not_implemented);
    }
    Big a(symbols);
    auto it = adjacency.begin();
    for (auto& row : a) {
        for (std::size_t j = 0; j < symbols; ++j, ++it) {
            row.push_back(BigInt::from_i64(*it));
        }
    }
    return a;
}

auto times(const Big& a, const Big& b) -> Big {
    const std::size_t n = a.size();
    Big out(n, std::vector<BigInt>(n, BigInt::from_i64(0)));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t k = 0; k < n; ++k) {
                out[i][j] = out[i][j].add(a[i][k].multiply(b[k][j]));
            }
        }
    }
    return out;
}

auto trace(const Big& a) -> BigInt {
    BigInt sum = BigInt::from_i64(0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        sum = sum.add(a[i][i]);
    }
    return sum;
}

// Bounds of the spectral radius of an irreducible block by Collatz and Wielandt, on A + I so that
// periodic blocks converge too.
auto radius_bounds(const Rows& a) -> std::pair<double, double> {
    const std::size_t n = a.size();
    Vec v(n, 1.0);
    double low = 0.0;
    double high = std::numeric_limits<double>::infinity();
    for (int iteration = 0; iteration < 20'000; ++iteration) {
        Vec w = v;
        for (std::size_t i = 0; i < n; ++i) {
            w[i] += std::inner_product(a[i].begin(), a[i].end(), v.begin(), 0.0);
        }
        double least = std::numeric_limits<double>::infinity();
        double most = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            least = std::min(least, w[i] / v[i]);
            most = std::max(most, w[i] / v[i]);
        }
        low = std::max(low, least - 1.0);
        high = std::min(high, most - 1.0);
        const double top = std::ranges::max(w);
        for (std::size_t i = 0; i < n; ++i) {
            v[i] = w[i] / top;
        }
        if (high - low <= 1e-13 * (1.0 + high)) {
            break;
        }
    }
    // Rounding of the sums and quotients above.
    const double slack = 8.0 * static_cast<double>(n + 2) * std::numeric_limits<double>::epsilon() * (1.0 + high);
    return {std::max(0.0, low - slack), high + slack};
}

}  // namespace

auto logistic_map(double r) -> DiscreteMap {
    return sized(1, [r](std::span<const double> x, std::span<double> out) {
        out.front() = r * x.front() * (1.0 - x.front());
    });
}

auto tent_map(double mu) -> DiscreteMap {
    return sized(1, [mu](std::span<const double> x, std::span<double> out) {
        out.front() = mu * std::min(x.front(), 1.0 - x.front());
    });
}

auto henon_map(double a, double b) -> DiscreteMap {
    return sized(2, [a, b](std::span<const double> x, std::span<double> out) {
        const double first = x.front();
        out.front() = 1.0 - a * first * first + x.back();
        out.back() = b * first;
    });
}

auto standard_map(double k) -> DiscreteMap {
    return sized(2, [k](std::span<const double> x, std::span<double> out) {
        const double turn = 2.0 * std::numbers::pi;
        const double q = x.front();
        const double p = wrapped(x.back() + k * std::sin(q), turn);
        out.front() = wrapped(q + p, turn);
        out.back() = p;
    });
}

auto baker_map() -> DiscreteMap {
    return sized(2, [](std::span<const double> x, std::span<double> out) {
        const double doubled = 2.0 * x.front();
        const double whole = std::floor(doubled);
        const double height = x.back();
        out.front() = doubled - whole;
        out.back() = 0.5 * (height + whole);
    });
}

auto map_orbit(const DiscreteMap& f, std::span<const double> x0, std::size_t count)
    -> Result<std::vector<std::vector<double>>> {
    using Out = std::vector<Vec>;
    if (!f || x0.empty() || !finite(x0)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (x0.size() > max_map_dimension || count > max_orbit_length) {
        return make_error<Out>(MathError::not_implemented);
    }
    Out out{Vec(x0.begin(), x0.end())};
    return try_for_each(std::views::iota(0UZ, count), [&](std::size_t k) -> Result<void> {
        return step(f, out.back()).transform([&](auto next) { out.push_back(std::move(next)); });
    }).and_then([&]() -> Result<Out> { return std::move(out); });
}

auto cobweb(const DiscreteMap& f, double x0, std::size_t count) -> Result<std::vector<CobwebPoint>> {
    return map_orbit(f, Vec{x0}, count).transform([](const std::vector<Vec>& orbit) {
        std::vector<CobwebPoint> out{{orbit.front().front(), 0.0}};
        for (auto it = std::next(orbit.begin()); it != orbit.end(); ++it) {
            const double from = std::prev(it)->front();
            out.push_back({from, it->front()});
            out.push_back({it->front(), it->front()});
        }
        return out;
    });
}

auto find_periodic_point(const DiscreteMap& f, std::span<const double> guess, std::size_t period)
    -> Result<PeriodicPoint> {
    using Out = PeriodicPoint;
    const std::size_t n = guess.size();
    if (!f || n == 0 || !finite(guess) || period == 0) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > max_map_dimension || period > 4096) {
        return make_error<Out>(MathError::not_implemented);
    }
    return newton(f, Vec(guess.begin(), guess.end()), period).and_then([&](const Vec& x) {
        return map_orbit(f, x, period).and_then([&](std::vector<Vec> orbit) -> Result<Out> {
            // Distances are judged by the size of the orbit and the guess. At 1e-15 even a point at 0 is only rounding.
            double scale = length(Vec(guess.begin(), guess.end()));
            for (const Vec& v : orbit) {
                scale = std::max(scale, length(v));
            }
            const double residual = gap(orbit.back(), orbit.front());
            if (!(residual <= std::max(1e-6 * scale, 1e-15))) {
                return make_error<Out>(MathError::not_converged);
            }
            // The least period: the first divisor that already brings the point back.
            std::size_t least = period;
            for (std::size_t d = 1; d < period; ++d) {
                if (period % d == 0 && gap(orbit[d], orbit.front()) <= std::max(1e-7 * scale, 1e-15)) {
                    least = d;
                    break;
                }
            }
            orbit.resize(least);
            if (least != period) {
                // At a doubling the longer search is degenerate and leaves the point poorly placed;
                // at its least period it is not.
                return find_periodic_point(f, x, least);
            }
            return orbit_jacobian(f, x, least).and_then([&](const Rows& j) {
                Vec flat;
                for (const Vec& row : j) {
                    flat.insert(flat.end(), row.begin(), row.end());
                }
                return floquet_multipliers(flat, n).and_then([&](std::vector<Complex> values) -> Result<Out> {
                    const auto inside =
                        std::ranges::count_if(values, [](Complex z) { return std::abs(z) < 1.0 - 1e-6; });
                    const auto outside =
                        std::ranges::count_if(values, [](Complex z) { return std::abs(z) > 1.0 + 1e-6; });
                    // With a multiplier at 1 the point is not isolated to working precision: the
                    // residual is small on a whole neighbourhood, so no point is reported.
                    if (std::ranges::any_of(values, [](Complex z) { return std::abs(z - 1.0) <= 1e-5; })) {
                        return make_error<Out>(MathError::not_converged);
                    }
                    const auto count = static_cast<std::ptrdiff_t>(n);
                    const MapStability stability =
                        inside == count             ? MapStability::attracting
                        : outside == count          ? MapStability::repelling
                        : inside + outside == count ? MapStability::saddle
                                                    : MapStability::undecided;
                    return Out{orbit, std::move(values), stability, residual};
                });
            });
        });
    });
}

auto rotation_number(const std::function<double(double)>& lift, double x0, std::size_t count)
    -> Result<RotationNumber> {
    if (!lift || !std::isfinite(x0) || count == 0) {
        return make_error<RotationNumber>(MathError::domain_error);
    }
    if (count > max_orbit_length) {
        return make_error<RotationNumber>(MathError::not_implemented);
    }
    // The position is kept in [0, 1) and the whole turns apart, so that no digits are lost.
    double position = x0 - std::floor(x0);
    const double start = position;
    double turns = 0.0;
    for (std::size_t k = 0; k < count; ++k) {
        const double next = lift(position);
        if (!std::isfinite(next)) {
            return make_error<RotationNumber>(MathError::undefined_value);
        }
        const double whole = std::floor(next);
        turns += whole;
        position = next - whole;
    }
    const auto n = static_cast<double>(count);
    const double value = (turns + (position - start)) / n;
    if (!std::isfinite(value)) {
        return make_error<RotationNumber>(MathError::overflow);
    }
    return RotationNumber{value, 1.0 / n};
}

auto sharkovskii_precedes(std::uint64_t m, std::uint64_t n) -> Result<bool> {
    if (m == 0 || n == 0) {
        return make_error<bool>(MathError::domain_error);
    }
    return key(m) < key(n);
}

auto sharkovskii_forced(std::uint64_t m, std::uint64_t limit) -> Result<std::vector<std::uint64_t>> {
    using Out = std::vector<std::uint64_t>;
    if (m == 0) {
        return make_error<Out>(MathError::domain_error);
    }
    if (limit > max_orbit_length) {
        return make_error<Out>(MathError::not_implemented);
    }
    Out out;
    for (std::uint64_t n = 1; n <= limit; ++n) {
        if (n == m || key(m) < key(n)) {
            out.push_back(n);
        }
    }
    return out;
}

auto subshift_entropy(std::span<const std::uint32_t> adjacency, std::size_t symbols) -> Result<EntropyBounds> {
    return adjacency_matrix(adjacency, symbols).and_then([&](const Big&) -> Result<EntropyBounds> {
        const std::size_t n = symbols;
        const auto edge = [&](std::size_t i, std::size_t j) { return adjacency.subspan(i * n).subspan(j).front(); };
        // The radius is the largest over the strongly connected blocks.
        std::vector<std::vector<bool>> reach(n, std::vector<bool>(n, false));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                reach[i][j] = edge(i, j) > 0;
            }
        }
        for (std::size_t k = 0; k < n; ++k) {
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    if (reach[i][k] && reach[k][j]) {
                        reach[i][j] = true;
                    }
                }
            }
        }
        std::vector<bool> done(n, false);
        double low = 0.0;
        double high = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            if (done[i] || !reach[i][i]) {
                continue;
            }
            std::vector<std::size_t> block;
            for (std::size_t j = 0; j < n; ++j) {
                if (reach[i][j] && reach[j][i]) {
                    block.push_back(j);
                    done[j] = true;
                }
            }
            Rows a;
            for (const std::size_t r : block) {
                Vec row;
                for (const std::size_t c : block) {
                    row.push_back(edge(r, c));
                }
                a.push_back(std::move(row));
            }
            const auto [l, h] = radius_bounds(a);
            low = std::max(low, l);
            high = std::max(high, h);
        }
        if (high == 0.0) {
            return make_error<EntropyBounds>(MathError::undefined_value);  // the shift is empty
        }
        // A block with a cycle has radius at least 1.
        return EntropyBounds{std::log(std::max(1.0, low)), std::log(std::max(1.0, high))};
    });
}

auto subshift_periodic_points(std::span<const std::uint32_t> adjacency, std::size_t symbols, std::size_t n)
    -> Result<BigInt> {
    if (n == 0 || n > 256) {
        return make_error<BigInt>(MathError::domain_error);
    }
    return adjacency_matrix(adjacency, symbols).transform([&](const Big& a) {
        Big power = a;
        for (std::size_t k = 1; k < n; ++k) {
            power = times(power, a);
        }
        return trace(power);
    });
}

auto subshift_zeta_denominator(std::span<const std::uint32_t> adjacency, std::size_t symbols)
    -> Result<std::vector<BigInt>> {
    using Out = std::vector<BigInt>;
    return adjacency_matrix(adjacency, symbols).and_then([&](const Big& a) -> Result<Out> {
        // Faddeev and LeVerrier: c_k = -trace(A M_k) / k, M_{k+1} = A M_k + c_k I.
        Out c{BigInt::from_i64(1)};
        Big m = a;
        return try_for_each(std::views::iota(0UZ, symbols), [&](std::size_t before) -> Result<void> {
            const std::size_t k = before + 1;
            return trace(m).negate().divmod(BigInt::from_i64(static_cast<std::int64_t>(k))).transform([&](const auto& quotient) {
                c.push_back(quotient.first);
                for (std::size_t i = 0; i < symbols; ++i) {
                    m[i][i] = m[i][i].add(c.back());
                }
                m = times(a, m);
            });
        }).and_then([&]() -> Result<Out> { return std::move(c); });
    });
}

auto kneading_sequence(const DiscreteMap& f, double critical, std::size_t count, double tolerance)
    -> Result<std::string> {
    if (!f || !std::isfinite(critical) || !(tolerance >= 0.0) || !std::isfinite(tolerance)) {
        return make_error<std::string>(MathError::domain_error);
    }
    if (count > max_orbit_length) {
        return make_error<std::string>(MathError::not_implemented);
    }
    std::string out;
    Vec x{critical};
    return try_for_each(std::views::iota(0UZ, count), [&](std::size_t k) -> Result<void> {
        return step(f, x).transform([&](auto next) {
            x = std::move(next);
            const double v = x.front();
            out.push_back(std::abs(v - critical) <= tolerance ? 'C' : (v < critical ? 'L' : 'R'));
        });
    }).and_then([&]() -> Result<std::string> { return std::move(out); });
}

auto kneading_determinant(std::string_view sequence) -> Result<std::vector<int>> {
    using Out = std::vector<int>;
    if (std::ranges::any_of(sequence, [](char c) { return c != 'L' && c != 'R' && c != 'C'; })) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out{1};
    for (const char c : sequence) {
        out.push_back(out.back() * (c == 'L' ? 1 : (c == 'R' ? -1 : 0)));
    }
    return out;
}

}  // namespace nimblecas
