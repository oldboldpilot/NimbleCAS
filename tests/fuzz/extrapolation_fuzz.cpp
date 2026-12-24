// Fuzz tests for nimblecas.extrapolation.
// @author Olumuyiwa Oluwasanmi
//
// Each transformation has a class of sequences it sums exactly; the limit of such a sequence
// is known without the transformation.

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.extrapolation;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;
using Rats = std::vector<Rational>;
using Doubles = std::vector<double>;

[[nodiscard]] auto rat(std::int64_t p, std::int64_t q = 1) -> Rational {
    return Rational::make(p, q).value_or(Rational{});
}

[[nodiscard]] auto is(const Result<Rational>& got, const Rational& want) -> bool {
    return got && *got == want;
}

// L + c q^n for n < count, q = 1 / base.
[[nodiscard]] auto geometric(std::int64_t limit, std::int64_t c, std::int64_t base,
                             std::size_t count) -> Rats {
    Rats out;
    std::int64_t power = 1;
    for (std::size_t n = 0; n < count; ++n) {
        out.push_back(rat(limit * power + c, power));
        power *= base;
    }
    return out;
}

auto richardson_law(std::int64_t limit, std::int64_t c, std::int64_t d, std::int64_t r,
                    std::int64_t p) -> fuzz::Verdict {
    std::int64_t factor = 1;
    for (std::int64_t i = 0; i < p; ++i) {
        factor *= r;
    }
    // A(h / r^i) = L + c / factor^i + d / factor^(2 i).
    Rats a;
    std::int64_t power = 1;
    for (std::int64_t i = 0; i < 3; ++i) {
        a.push_back(rat(limit * power * power + c * power + d, power * power));
        power *= factor;
    }
    const auto table = richardson_tableau(std::span<const Rational>{a}, r, p);
    if (!table || table->best != rat(limit)) {
        return "tableau";
    }
    const auto two = geometric(limit, c, factor, 2);
    return is(richardson_step(two.at(0), two.at(1), r, p), rat(limit))
               ? fuzz::pass()
               : fuzz::Verdict{"step"};
}

auto accelerated(std::int64_t c, std::int64_t base, std::int64_t length) -> fuzz::Verdict {
    if (c == 0 || base == 1 || base == 0) {
        return fuzz::skip();
    }
    // Partial sums of c q^n, q = 1 / base: the sum is c base / (base - 1).
    const auto n = static_cast<std::size_t>(length);
    Rats s;
    std::int64_t power = 1;
    std::int64_t top = 0;
    for (std::size_t i = 0; i < n; ++i) {
        top = top * base + c;
        s.push_back(rat(top, power));
        power *= base;
    }
    const Rational limit = rat(c * base, base - 1);
    const std::span<const Rational> v{s};
    for (const auto& [name, got] :
         {std::pair{"wynn", wynn_epsilon(v.first(3))}, std::pair{"levin_t", levin_t(v)},
          std::pair{"levin_u", levin_u(v)}, std::pair{"theta", theta(v)}}) {
        if (got && *got != limit) {
            return std::format("{} gives {}/{}", name, got->numerator(), got->denominator());
        }
    }
    if (const auto v_form = levin_v(v); v_form && *v_form != limit) {
        return "levin_v";
    }
    const auto shanks = aitken(v);
    if (shanks && std::ranges::any_of(*shanks, [&](const Rational& x) { return x != limit; })) {
        return "aitken";
    }
    return shanks ? fuzz::pass() : fuzz::Verdict{"aitken refused"};
}

// Two geometric modes need the fourth column of wynn; L + c / (n + a) the second of rho.
auto higher(std::int64_t limit, std::int64_t c, std::int64_t d, std::int64_t shift)
    -> fuzz::Verdict {
    Rats two;
    Rats harmonic;
    std::int64_t p = 1;
    std::int64_t q = 1;
    for (std::int64_t n = 0; n < 5; ++n) {
        two.push_back(rat(limit * p * q + c * q + d * p, p * q));
        harmonic.push_back(rat(limit * (n + shift) + c, n + shift));
        p *= 2;
        q *= 3;
    }
    const auto wynn = wynn_epsilon(std::span<const Rational>{two});
    // Two equal neighbours stall the table, which it reports.
    if (c != 0 && d != 0 && wynn && *wynn != rat(limit)) {
        return "wynn on two modes";
    }
    const auto got = rho(std::span<const Rational>{harmonic}.first(3));
    return c == 0 || is(got, rat(limit)) ? fuzz::pass() : fuzz::Verdict{"rho"};
}

// For a_i = q^i the transform is the partial geometric sum of (1 - q) / 2.
auto euler_law(std::int64_t q, std::int64_t length) -> fuzz::Verdict {
    Rats a;
    std::int64_t power = 1;
    std::int64_t top = 0;
    std::int64_t two = 1;
    std::int64_t step = 1;
    for (std::int64_t i = 0; i < length; ++i) {
        a.push_back(rat(power));
        power *= q;
        two *= 2;
        top = top * 2 + step;
        step *= 1 - q;
    }
    return is(euler_transform(std::span<const Rational>{a}), rat(top, two))
               ? fuzz::pass()
               : fuzz::Verdict{"euler"};
}

auto condensed(const Ints& v) -> fuzz::Verdict {
    if (v.empty()) {
        return fuzz::skip();
    }
    Rats a;
    Doubles d;
    for (const std::int64_t x : v) {
        a.push_back(rat(x));
        d.push_back(static_cast<double>(x));
    }
    const auto got = van_wijngaarden(std::span<const Rational>{a});
    const auto numeric = van_wijngaarden(std::span<const double>{d});
    if (!got || !numeric || got->size() != v.size() || numeric->size() != v.size()) {
        return "refused";
    }
    for (std::size_t k = 1; k <= v.size(); ++k) {
        std::int64_t sum = 0;
        std::int64_t weight = 1;
        for (std::size_t at = k; at <= v.size(); at *= 2) {
            sum += weight * v.at(at - 1);
            weight *= 2;
        }
        if (got->at(k - 1) != rat(sum) || numeric->at(k - 1) != static_cast<double>(sum)) {
            return std::format("term {}", k);
        }
    }
    return fuzz::pass();
}

// Romberg integrates a cubic exactly from one refinement on, and one Richardson level of
// central differences gives its derivative.
auto cubic(const Ints& c, std::int64_t a, std::int64_t width, std::int64_t levels)
    -> fuzz::Verdict {
    const auto value = [c](double x) {
        double acc = 0.0;
        for (const std::int64_t k : std::views::reverse(c)) {
            acc = acc * x + static_cast<double>(k);
        }
        return acc;
    };
    const ExactFunction exact = [c](const Rational& x) -> Result<Rational> {
        Result<Rational> acc = Rational{};
        for (const std::int64_t k : std::views::reverse(c)) {
            acc = acc.and_then([&](const Rational& s) { return s.multiply(x); })
                      .and_then([&](const Rational& s) { return s.add(Rational::from_int(k)); });
        }
        return acc;
    };
    const std::int64_t b = a + width;
    std::int64_t integral = 0;  // times 12
    std::int64_t upper = 1;
    std::int64_t lower = 1;
    std::int64_t slope = 0;
    std::int64_t power = 1;
    for (std::size_t k = 0; k < c.size(); ++k) {
        upper *= b;
        lower *= a;
        integral += c.at(k) * (upper - lower) * (12 / static_cast<std::int64_t>(k + 1));
        if (k + 1 < c.size()) {
            slope += c.at(k + 1) * static_cast<std::int64_t>(k + 1) * power;
            power *= a;
        }
    }
    const auto n = static_cast<std::size_t>(levels);
    const auto area = romberg_exact(exact, rat(a), rat(b), n);
    const auto near = romberg(value, static_cast<double>(a), static_cast<double>(b), n);
    if (!area || area->best != rat(integral, 12) || !near ||
        std::abs(near->best - static_cast<double>(integral) / 12.0) > 1e-9) {
        return "integral";
    }
    const auto derivative = richardson_derivative_exact(exact, rat(a), rat(1, 2), n);
    const auto rough =
        richardson_derivative(value, static_cast<double>(a), 0.5, n);
    return derivative && derivative->best == rat(slope) && rough &&
                   std::abs(rough->best - static_cast<double>(slope)) <= 1e-7
               ? fuzz::pass()
               : fuzz::Verdict{"derivative"};
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    const auto entry = fuzz::mixed(fuzz::integers(-20, 20),
                                   fuzz::one_of(Ints{least, -most, 62, 1'000'000'000, most}), 0.2);
    const auto rationals = fuzz::mapped(fuzz::vectors_of(entry, 0, 8), [](const Ints& v) {
        Rats out;
        for (const std::int64_t x : v) {
            out.push_back(Rational::from_int(x));
        }
        return out;
    });
    const auto real = fuzz::mixed(
        fuzz::reals(-10.0, 10.0),
        fuzz::one_of(Doubles{0.0, 1.0, 1e-308, 1e308, -1e308,
                             std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()}),
        0.2);
    const auto reals = fuzz::vectors_of(real, 0, 9);
    const auto levels = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 3, 6, 61, 1000, std::numeric_limits<std::size_t>::max()});

    const auto one = [](const Result<Rational>& r) {
        return r.transform([](const Rational& v) { return v.numerator(); });
    };
    // Each name has an exact and a double form; both are run.
    const auto both = [one](auto exact, auto rough) {
        return [one, exact, rough](const Rats& a, const Doubles& d) {
            const auto x = one(exact(std::span<const Rational>{a}));
            const auto y = rough(std::span<const double>{d});
            return std::format("{} {}", x.has_value(), y.has_value() ? *y : 0.0);
        };
    };
    const ExactFunction inverse = [](const Rational& x) { return Rational::from_int(1).divide(x); };
    const auto reciprocal = [](double x) { return 1.0 / x; };

    return fuzz::Suite("fuzz: nimblecas.extrapolation", 300)
        .function("richardson_step",
                  [](std::int64_t a, std::int64_t b, std::int64_t r, std::int64_t p, double x,
                     double y) {
                      const bool exact =
                          richardson_step(Rational::from_int(a), Rational::from_int(b), r, p)
                              .has_value();
                      return std::format("{} {}", exact,
                                         richardson_step(x, y, x, y).value_or(0.0));
                  },
                  entry, entry, entry, entry, real, real)
        .function("richardson_tableau",
                  [](const Rats& a, const Doubles& d, std::int64_t r, std::int64_t p, double x) {
                      const bool exact =
                          richardson_tableau(std::span<const Rational>{a}, r, p).has_value();
                      const auto rough =
                          richardson_tableau(std::span<const double>{d}, x, x);
                      return std::format("{} {}", exact, rough ? rough->best : 0.0);
                  },
                  rationals, reals, entry, entry, real)
        .function("richardson_derivative",
                  [reciprocal](double x, double h, std::size_t n) {
                      return richardson_derivative(reciprocal, x, h, n)
                          .transform([](const DoubleTableau& t) { return t.best; });
                  },
                  real, real, levels)
        .function("richardson_derivative_exact",
                  [inverse, one](std::int64_t x, std::int64_t h, std::size_t n) {
                      return one(richardson_derivative_exact(inverse, Rational::from_int(x),
                                                             Rational::from_int(h), n)
                                     .transform([](const RationalTableau& t) { return t.best; }));
                  },
                  entry, entry, levels)
        .function("romberg",
                  [reciprocal](double a, double b, std::size_t n) {
                      return romberg(reciprocal, a, b, n > 6 && n < 61 ? 6 : n)
                          .transform([](const DoubleTableau& t) { return t.best; });
                  },
                  real, real, levels)
        .function("romberg_exact",
                  [inverse, one](std::int64_t a, std::int64_t b, std::size_t n) {
                      return one(romberg_exact(inverse, Rational::from_int(a),
                                               Rational::from_int(b), n)
                                     .transform([](const RationalTableau& t) { return t.best; }));
                  },
                  entry, entry, levels)
        .function("aitken",
                  [](const Rats& a, const Doubles& d) {
                      const auto x = aitken(std::span<const Rational>{a});
                      const auto y = aitken(std::span<const double>{d});
                      return std::format("{} {}", x.has_value(), y ? y->size() : 0U);
                  },
                  rationals, reals)
        .function("wynn_epsilon",
                  both([](auto s) { return wynn_epsilon(s); },
                       [](std::span<const double> s) { return wynn_epsilon(s); }),
                  rationals, reals)
        .function("levin_t",
                  both([](auto s) { return levin_t(s); },
                       [](std::span<const double> s) { return levin_t(s); }),
                  rationals, reals)
        .function("levin_u",
                  both([](auto s) { return levin_u(s); },
                       [](std::span<const double> s) { return levin_u(s); }),
                  rationals, reals)
        .function("levin_v",
                  both([](auto s) { return levin_v(s); },
                       [](std::span<const double> s) { return levin_v(s); }),
                  rationals, reals)
        .function("euler_transform",
                  both([](auto s) { return euler_transform(s); },
                       [](std::span<const double> s) { return euler_transform(s); }),
                  rationals, reals)
        .function("theta",
                  both([](auto s) { return theta(s); },
                       [](std::span<const double> s) { return theta(s); }),
                  rationals, reals)
        .function("rho",
                  both([](auto s) { return rho(s); },
                       [](std::span<const double> s) { return rho(s); }),
                  rationals, reals)
        .function("van_wijngaarden",
                  [](const Rats& a, const Doubles& d) {
                      const auto x = van_wijngaarden(std::span<const Rational>{a});
                      const auto y = van_wijngaarden(std::span<const double>{d});
                      return std::format("{} {}", x.has_value(), y ? y->size() : 0U);
                  },
                  rationals, reals)
        .law("richardson", richardson_law, fuzz::integers(-50, 50), fuzz::integers(-50, 50),
             fuzz::integers(-50, 50), fuzz::integers(2, 4), fuzz::integers(1, 3))
        .law("accelerated", accelerated, fuzz::integers(-9, 9), fuzz::integers(-4, 4),
             fuzz::integers(4, 6))
        .law("higher", higher, fuzz::integers(-20, 20), fuzz::integers(-9, 9),
             fuzz::integers(-9, 9), fuzz::integers(1, 5))
        .law("euler", euler_law, fuzz::integers(-3, 3), fuzz::integers(1, 9))
        .law("condensed", condensed, fuzz::vectors_of(fuzz::integers(-99, 99), 0, 20))
        .law("cubic", cubic, fuzz::vectors_of(fuzz::integers(-5, 5), 1, 4),
             fuzz::integers(-4, 4), fuzz::integers(1, 4), fuzz::integers(1, 4))
        .run();
}
