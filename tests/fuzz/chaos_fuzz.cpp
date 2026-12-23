// Fuzz tests for nimblecas.chaos (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.discrete_maps;
import nimblecas.chaos;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Vec = std::vector<double>;
using Points = std::vector<Vec>;

template <class T>
auto count(const Result<T>& r) -> Result<std::size_t> {
    if (!r) {
        return make_error<std::size_t>(r.error());
    }
    return std::size_t{1};
}

// x -> A x for the 2x2 matrix a b / c d.
auto linear(double a, double b, double c, double d) -> DiscreteMap {
    return [=](std::span<const double> x, std::span<double> out) -> Result<void> {
        if (x.size() != 2 || out.size() != 2) {
            return make_error<void>(MathError::domain_error);
        }
        out.front() = a * x.front() + b * x.back();
        out.back() = c * x.front() + d * x.back();
        return {};
    };
}

auto linear_flow(double a, double b, double c, double d) -> OdeRhs {
    return [=](double, std::span<const double> x, std::span<double> out) -> Result<void> {
        if (x.size() != 2 || out.size() != 2) {
            return make_error<void>(MathError::domain_error);
        }
        out.front() = a * x.front() + b * x.back();
        out.back() = c * x.front() + d * x.back();
        return {};
    };
}

// The exponents of a map sum to the average of log |det Df|.
auto determinant_law(double a, double b, double c, double d) -> Verdict {
    const double det = a * d - b * c;
    if (std::abs(det) < 0.05) {
        return fuzz::skip();
    }
    const auto s = map_lyapunov_spectrum(linear(a, b, c, d), Vec{0, 0}, 200, 0);
    if (!s) {
        return std::string{to_string_view(s.error())};
    }
    const double sum = s->exponents[0] + s->exponents[1];
    return std::abs(sum - std::log(std::abs(det))) < 1e-6
               ? fuzz::pass()
               : Verdict{std::format("sum {} against {}", sum, std::log(std::abs(det)))};
}

// A diagonal flow has its diagonal as exponents.
auto diagonal_flow(double a, double d) -> Verdict {
    const auto s = flow_lyapunov_spectrum(linear_flow(a, 0, 0, d), Vec{0, 0}, 5.0, {.transient = 0.0});
    if (!s) {
        return std::string{to_string_view(s.error())};
    }
    return std::abs(s->exponents[0] - std::max(a, d)) < 1e-4 && std::abs(s->exponents[1] - std::min(a, d)) < 1e-4
               ? fuzz::pass()
               : Verdict{std::format("{} {}", s->exponents[0], s->exponents[1])};
}

auto kaplan_law(const Vec& exponents) -> Verdict {
    const auto d = kaplan_yorke_dimension(exponents);
    if (!d) {
        return exponents.empty() ? fuzz::skip() : Verdict{"refused"};
    }
    Vec sorted = exponents;
    std::ranges::sort(sorted);
    const auto other = kaplan_yorke_dimension(sorted);
    if (!other || *other != *d || *d < 0.0 || *d > static_cast<double>(exponents.size())) {
        return std::format("dimension {}", *d);
    }
    // At d the sum of the exponents, the last one taken in part, is zero.
    std::ranges::sort(sorted, std::greater{});
    double rest = *d;
    double sum = 0.0;
    for (const double l : sorted) {
        sum += std::clamp(rest, 0.0, 1.0) * l;
        rest -= 1.0;
    }
    const bool interior = *d > 0.0 && *d < static_cast<double>(exponents.size());
    return interior && std::abs(sum) > 1e-9 ? Verdict{std::format("the sum at {} is {}", *d, sum)} : fuzz::pass();
}

auto pairs_of(const Vec& flat) -> Points {
    Points out;
    for (auto it = flat.begin(); it != flat.end() && std::next(it) != flat.end(); std::advance(it, 2)) {
        out.push_back({*it, *std::next(it)});
    }
    return out;
}

// Scaling the points and the radii together by a power of two changes neither dimension.
auto scale_law(const Vec& flat, std::int64_t exponent) -> Verdict {
    const double factor = std::ldexp(1.0, static_cast<int>(exponent));
    const Points points = pairs_of(flat);
    Points scaled = points;
    for (Vec& p : scaled) {
        for (double& v : p) {
            v *= factor;
        }
    }
    const auto a = box_counting_dimension(points, 0.125, 1.0, 4);
    const auto b = box_counting_dimension(scaled, 0.125 * factor, factor, 4);
    if (!a || !b) {
        return a.has_value() == b.has_value() ? fuzz::skip() : Verdict{"one refused"};
    }
    if (std::abs(a->value - b->value) > 1e-9) {
        return std::format("box {} against {}", a->value, b->value);
    }
    const auto c = correlation_dimension(points, 0.125, 1.0, 4);
    const auto d = correlation_dimension(scaled, 0.125 * factor, factor, 4);
    if (!c || !d) {
        return c.has_value() == d.has_value() ? fuzz::skip() : Verdict{"one refused"};
    }
    return std::abs(c->value - d->value) < 1e-9 && c->value >= -1e-12
               ? fuzz::pass()
               : Verdict{std::format("correlation {} against {}", c->value, d->value)};
}

// The 0-1 statistic is a correlation and does not see the unit of measurement, nor where 0 is.
auto zero_one_law(double r, double x0, double factor, double offset) -> Verdict {
    const auto orbit = map_orbit(logistic_map(r), Vec{x0}, 400);
    if (!orbit) {
        return fuzz::skip();
    }
    Vec series;
    Vec twice;
    for (const Vec& p : *orbit) {
        series.push_back(p.front());
        twice.push_back(factor * (p.front() + offset));
    }
    const auto a = zero_one_test(series);
    const auto b = zero_one_test(twice);
    if (!a || !b) {
        return "refused";
    }
    return std::abs(*a - *b) < 1e-5 && std::abs(*a) <= 1.0 + 1e-12 ? fuzz::pass()
                                                                   : Verdict{std::format("{} against {}", *a, *b)};
}

// x -> S a sin(pi x / S), against the average of the exact logarithm along the same orbit.
auto sine_of_any_size(double a, double x0, double size) -> Verdict {
    double x = x0 * size;
    double sum = 0.0;
    for (int k = 0; k < 100; ++k) {
        const double slope = std::abs(a * std::numbers::pi * std::cos(std::numbers::pi * x / size));
        if (slope < 1e-3) {
            return fuzz::skip();
        }
        sum += std::log(slope);
        x = size * a * std::sin(std::numbers::pi * x / size);
    }
    const DiscreteMap sine = [a, size](std::span<const double> from, std::span<double> to) -> Result<void> {
        to.front() = size * a * std::sin(std::numbers::pi * from.front() / size);
        return {};
    };
    const auto s = map_lyapunov_spectrum(sine, Vec{x0 * size}, 100, 0);
    return s ? fuzz::agree(s->exponents.front(), sum / 100, 1e-3, 1.0) : Verdict{std::string{to_string_view(s.error())}};
}

auto embedding_law(const Vec& series, std::int64_t dimension, std::int64_t lag) -> Verdict {
    const auto m = static_cast<std::size_t>(dimension);
    const auto tau = static_cast<std::size_t>(lag);
    const auto e = delay_embedding(series, m, tau);
    if (!e) {
        return series.size() > (m - 1) * tau && !series.empty() ? Verdict{"refused"} : fuzz::skip();
    }
    if (e->size() != series.size() - (m - 1) * tau) {
        return "count";
    }
    for (std::size_t i = 0; i < e->size(); ++i) {
        const std::size_t last = i + (m - 1) * tau;
        if ((*e)[i].size() != m || (*e)[i].front() != series[i] || (*e)[i].back() != series[last]) {
            return "entries";
        }
    }
    const auto fractions = false_neighbour_fractions(series, m, tau);
    if (fractions &&
        !std::ranges::all_of(*fractions, [](double f) { return f >= 0.0 && f <= 1.0; })) {
        return "fraction outside [0, 1]";
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(fuzz::reals(-2, 2), fuzz::any_real(), 0.1);
    const auto entry = fuzz::reals(-2, 2);
    const auto few = fuzz::vectors_of(wild, 0, 3);
    const auto series = fuzz::vectors_of(wild, 0, 60);
    const auto numbers = fuzz::vectors_of(fuzz::reals(-2, 2), 0, 120);
    const auto small = fuzz::integers(0, 40);
    const auto length = fuzz::integers(0, 600);
    const auto radius = fuzz::mixed(fuzz::reals(0.0, 2.0), fuzz::any_real(), 0.1);
    const auto step = fuzz::mixed(fuzz::reals(0.02, 0.5), fuzz::reals(-1.0, 0.0), 0.2);
    return fuzz::Suite("fuzz: nimblecas.chaos", 60)
        .function("map_lyapunov_spectrum",
                  [](double a, const Vec& x, std::int64_t n, std::int64_t skip) {
                      return count(map_lyapunov_spectrum(logistic_map(a), x, static_cast<std::size_t>(n),
                                                         static_cast<std::size_t>(skip)));
                  },
                  wild, few, small, small)
        .function("flow_lyapunov_spectrum",
                  [](double a, const Vec& x, double time, double h, std::int64_t every) {
                      return count(flow_lyapunov_spectrum(linear_flow(a, 1, -1, a), x, time,
                                                          {.step = h,
                                                           .transient = 0.5,
                                                           .renormalise = static_cast<std::size_t>(every)}));
                  },
                  wild, few, fuzz::reals(-1.0, 5.0), step, fuzz::integers(0, 12))
        .function("kaplan_yorke_dimension", [](const Vec& l) { return count(kaplan_yorke_dimension(l)); }, series)
        .function("correlation_dimension",
                  [](const Vec& flat, double low, double high, std::int64_t n) {
                      return count(correlation_dimension(pairs_of(flat), low, high, static_cast<std::size_t>(n)));
                  },
                  series, radius, radius, small)
        .function("box_counting_dimension",
                  [](const Vec& flat, double low, double high, std::int64_t n) {
                      return count(box_counting_dimension(pairs_of(flat), low, high, static_cast<std::size_t>(n)));
                  },
                  series, radius, radius, small)
        .function("delay_embedding",
                  [](const Vec& s, std::int64_t m, std::int64_t lag) {
                      return count(delay_embedding(s, static_cast<std::size_t>(m), static_cast<std::size_t>(lag)));
                  },
                  series, small, small)
        .function("false_neighbour_fractions",
                  [](const Vec& s, std::int64_t m, std::int64_t lag, double ratio) {
                      return count(false_neighbour_fractions(s, static_cast<std::size_t>(m),
                                                             static_cast<std::size_t>(lag), ratio));
                  },
                  series, fuzz::integers(0, 14), fuzz::integers(0, 8), wild)
        .function("zero_one_test",
                  [](double a, double b, std::int64_t n) {
                      Vec s;
                      for (std::int64_t i = 0; i < n; ++i) {
                          s.push_back(a * std::sin(b * static_cast<double>(i)));
                      }
                      return count(zero_one_test(s));
                  },
                  wild, wild, length)
        .law("exponents sum to log determinant", determinant_law, entry, entry, entry, entry)
        .law("a diagonal flow", diagonal_flow, fuzz::reals(-1.5, 1.5), fuzz::reals(-1.5, 1.5))
        .law("Kaplan-Yorke bounds", kaplan_law, numbers)
        .law("dimensions are scale free", scale_law, numbers, fuzz::integers(-900, 900))
        .law("the 0-1 statistic is scale free", zero_one_law, fuzz::reals(3.2, 4.0), fuzz::reals(0.05, 0.95),
             fuzz::magnitudes(-200.0, 200.0), fuzz::reals(-1e4, 1e4))
        .law("the exponent of a sine map of any size", sine_of_any_size, fuzz::reals(0.3, 1.0), fuzz::reals(0.05, 0.95),
             fuzz::magnitudes(-12.0, 12.0))
        .law("delay vectors", embedding_law, numbers, fuzz::integers(1, 6), fuzz::integers(1, 6))
        .run();
}
