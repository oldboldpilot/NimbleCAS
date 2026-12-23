// Fuzz tests for nimblecas.discrete_maps (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.discrete_maps;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Vec = std::vector<double>;
using Word = std::vector<std::int64_t>;

auto square(const Word& w) -> std::pair<std::vector<std::uint32_t>, std::size_t> {
    const auto n = static_cast<std::size_t>(std::sqrt(static_cast<double>(w.size())));
    std::vector<std::uint32_t> a;
    for (std::size_t i = 0; i < n * n; ++i) {
        a.push_back(static_cast<std::uint32_t>(w[i]));
    }
    return {a, n};
}

// The zeta function: log zeta = sum p_n t^n / n, so p_n = -sum_k k c_k ... (Newton's identities).
auto newton_identities(const Word& w) -> Verdict {
    const auto [a, n] = square(w);
    const auto c = subshift_zeta_denominator(a, n);
    if (!c) {
        return std::string{to_string_view(c.error())};
    }
    std::vector<BigInt> p{BigInt::from_i64(0)};
    for (std::size_t m = 1; m <= n + 3; ++m) {
        const auto points = subshift_periodic_points(a, n, m);
        if (!points) {
            return "no trace";
        }
        p.push_back(*points);
        // sum_{k < m} c_k p_{m-k} + m c_m = 0.
        BigInt sum = m <= n ? BigInt::from_i64(static_cast<std::int64_t>(m)).multiply((*c)[m]) : BigInt::from_i64(0);
        for (std::size_t k = 0; k < m && k <= n; ++k) {
            const std::size_t rest = m - k;
            sum = sum.add((*c)[k].multiply(p[rest]));
        }
        if (!(sum == BigInt::from_i64(0))) {
            return std::format("identity {} fails", m);
        }
    }
    return fuzz::pass();
}

// The entropy bounds hold the growth rate of the periodic points.
auto entropy_from_traces(const Word& w) -> Verdict {
    const auto [a, n] = square(w);
    const auto h = subshift_entropy(a, n);
    if (!h) {
        return h == std::unexpected(MathError::undefined_value) ? fuzz::skip() : Verdict{std::string{to_string_view(h.error())}};
    }
    // trace(A^m) <= n rho^m for every m.
    const auto p = subshift_periodic_points(a, n, 24);
    if (!p) {
        return "no trace";
    }
    const auto text = p->to_string();
    const double value = std::stod(text);
    if (value > static_cast<double>(n) * std::exp(24 * h->upper) * (1 + 1e-9)) {
        return std::format("trace {} above the bound {}", value, h->upper);
    }
    return h->lower <= h->upper && h->upper - h->lower < 1e-6 ? fuzz::pass() : Verdict{"wide bounds"};
}

auto logistic_cycles(double r, std::int64_t period) -> Verdict {
    const auto found = find_periodic_point(logistic_map(r), Vec{1.0 - 1.0 / r}, static_cast<std::size_t>(period));
    if (!found) {
        // Next to the doubling at r = 3 a longer period may be refused, never answered wrongly.
        return std::abs(r - 3.0) < 1e-3 ? fuzz::pass() : Verdict{std::string{to_string_view(found.error())}};
    }
    const double x = 1.0 - 1.0 / r;
    if (found->orbit.size() != 1 || std::abs(found->orbit[0][0] - x) > 1e-10 ||
        std::abs(found->multipliers[0].real() - (2.0 - r)) > 1e-6) {
        return std::format("x = {} multiplier {}", found->orbit[0][0], found->multipliers[0].real());
    }
    return fuzz::pass();
}

// The 2-cycle of r x (1 - x / S), with multiplier 4 + 2 r - r^2, for S of any size.
auto two_cycle_of_any_size(double r, double size) -> Verdict {
    const DiscreteMap f = [r, size](std::span<const double> x, std::span<double> out) -> Result<void> {
        out.front() = r * x.front() * (1.0 - x.front() / size);
        return {};
    };
    const double low = (r + 1.0 - std::sqrt((r + 1.0) * (r - 3.0))) / (2.0 * r);
    const auto found = find_periodic_point(f, Vec{1.001 * low * size}, 2);
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    if (found->orbit.size() != 2 || std::abs(found->orbit[0][0] / size - low) > 1e-9 ||
        std::abs(found->multipliers[0].real() - (4.0 + 2.0 * r - r * r)) > 1e-5) {
        return std::format("{} points, {} multiplier {}", found->orbit.size(), found->orbit[0][0], found->multipliers[0].real());
    }
    return fuzz::pass();
}

auto rigid(double alpha, double x0, std::int64_t count) -> Verdict {
    const auto found = rotation_number([alpha](double x) { return x + alpha; }, x0, static_cast<std::size_t>(count));
    if (!found) {
        return std::string{to_string_view(found.error())};
    }
    return std::abs(found->value - alpha) <= 1e-10 ? fuzz::pass()
                                                  : Verdict{std::format("{} against {}", found->value, alpha)};
}

// A total order on the positive integers: exactly one of m < n, n < m, m = n; and transitive.
auto total_order(std::int64_t a, std::int64_t b, std::int64_t c) -> Verdict {
    const auto less = [](std::int64_t m, std::int64_t n) {
        return sharkovskii_precedes(static_cast<std::uint64_t>(m), static_cast<std::uint64_t>(n)).value_or(false);
    };
    if ((less(a, b) ? 1 : 0) + (less(b, a) ? 1 : 0) + (a == b ? 1 : 0) != 1) {
        return "not total";
    }
    return less(a, b) && less(b, c) && !less(a, c) ? Verdict{"not transitive"} : fuzz::pass();
}

template <class T>
auto count(const Result<T>& r) -> Result<std::size_t> {
    if (!r) {
        return make_error<std::size_t>(r.error());
    }
    return std::size_t{1};
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(fuzz::reals(-2, 2), fuzz::any_real(), 0.1);
    const auto state = fuzz::vectors_of(wild, 0, 3);
    const auto kinds = fuzz::integers(0, 4);
    const auto small = fuzz::integers(0, 40);
    const auto words = fuzz::vectors_of(fuzz::integers(0, 3), 1, 16);
    const auto pick = [](std::int64_t kind, double p) -> DiscreteMap {
        switch (kind) {
            case 0: return logistic_map(p);
            case 1: return tent_map(p);
            case 2: return henon_map(p, 0.3);
            case 3: return standard_map(p);
            default: return baker_map();
        }
    };
    return fuzz::Suite("fuzz: nimblecas.discrete_maps", 100)
        .function("logistic_map", [](double r, double x) { return count(map_orbit(logistic_map(r), Vec{x}, 3)); },
                  wild, wild)
        .function("tent_map", [](double r, double x) { return count(map_orbit(tent_map(r), Vec{x}, 3)); }, wild, wild)
        .function("henon_map",
                  [](double a, double b, const Vec& x) { return count(map_orbit(henon_map(a, b), x, 3)); }, wild, wild,
                  state)
        .function("standard_map", [](double k, const Vec& x) { return count(map_orbit(standard_map(k), x, 3)); }, wild,
                  state)
        .function("baker_map", [](const Vec& x) { return count(map_orbit(baker_map(), x, 3)); }, state)
        .function("map_orbit",
                  [pick](std::int64_t k, double p, const Vec& x, std::int64_t n) {
                      return count(map_orbit(pick(k, p), x, static_cast<std::size_t>(n)));
                  },
                  kinds, wild, state, small)
        .function("cobweb",
                  [pick](double p, double x, std::int64_t n) {
                      return count(cobweb(pick(0, p), x, static_cast<std::size_t>(n)));
                  },
                  wild, wild, small)
        .function("find_periodic_point",
                  [pick](std::int64_t k, double p, const Vec& x, std::int64_t n) {
                      return count(find_periodic_point(pick(k, p), x, static_cast<std::size_t>(n)));
                  },
                  kinds, wild, state, fuzz::integers(0, 8))
        .function("rotation_number",
                  [](double a, double x, std::int64_t n) {
                      return count(rotation_number([a](double v) { return v + a; }, x, static_cast<std::size_t>(n)));
                  },
                  wild, wild, small)
        .function("sharkovskii_precedes",
                  [](std::int64_t m, std::int64_t n) {
                      return count(sharkovskii_precedes(static_cast<std::uint64_t>(m), static_cast<std::uint64_t>(n)));
                  },
                  small, small)
        .function("sharkovskii_forced",
                  [](std::int64_t m, std::int64_t n) {
                      return count(sharkovskii_forced(static_cast<std::uint64_t>(m), static_cast<std::uint64_t>(n)));
                  },
                  small, small)
        .function("subshift_entropy",
                  [](const Word& w, std::int64_t n) {
                      std::vector<std::uint32_t> a(w.begin(), w.end());
                      a.resize(std::min(a.size(), static_cast<std::size_t>(n * n)));
                      return count(subshift_entropy(a, static_cast<std::size_t>(n)));
                  },
                  words, fuzz::integers(0, 4))
        .function("subshift_periodic_points",
                  [](const Word& w, std::int64_t n, std::int64_t m) {
                      std::vector<std::uint32_t> a(w.begin(), w.end());
                      return count(subshift_periodic_points(a, static_cast<std::size_t>(n), static_cast<std::size_t>(m)));
                  },
                  words, fuzz::integers(0, 4), small)
        .function("subshift_zeta_denominator",
                  [](const Word& w, std::int64_t n) {
                      std::vector<std::uint32_t> a(w.begin(), w.end());
                      return count(subshift_zeta_denominator(a, static_cast<std::size_t>(n)));
                  },
                  words, fuzz::integers(0, 4))
        .function("kneading_sequence",
                  [pick](double p, double c, std::int64_t n, double tolerance) {
                      return count(kneading_sequence(pick(0, p), c, static_cast<std::size_t>(n), tolerance));
                  },
                  wild, wild, small, wild)
        .function("kneading_determinant",
                  [](const Word& w) {
                      std::string s;
                      for (const std::int64_t v : w) {
                          s.push_back("LRCX"[static_cast<std::size_t>(v)]);
                      }
                      return count(kneading_determinant(s));
                  },
                  words)
        .law("Newton's identities of the zeta function", newton_identities, words)
        .law("traces stay below the entropy bound", entropy_from_traces, words)
        .law("the fixed point of the logistic map", logistic_cycles, fuzz::reals(1.2, 3.8), fuzz::integers(1, 6))
        .law("the 2-cycle of a logistic map of any size", two_cycle_of_any_size, fuzz::reals(3.1, 4.0),
             fuzz::magnitudes(-12.0, 12.0))
        .law("rigid rotations", rigid, fuzz::reals(-3, 3), fuzz::reals(-5, 5), fuzz::integers(1, 500))
        .law("Sharkovskii's order is a total order", total_order, fuzz::integers(1, 200), fuzz::integers(1, 200),
             fuzz::integers(1, 200))
        .run();
}
