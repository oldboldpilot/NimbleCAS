// Fuzz tests for nimblecas.perturbation.
// @author Olumuyiwa Oluwasanmi
//
// For f(u) = a u^2 + b u + c the homotopy components are computed here on plain coefficient
// lists, with the q-graded term of u^2 written out as the sum of u_i u_{m-1-i}.

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.powerseries;
import nimblecas.perturbation;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

[[nodiscard]] auto quadratic(std::int64_t a, std::int64_t b, std::int64_t c) -> SeriesOperator {
    return [a, b, c](const PowerSeries& u) -> Result<PowerSeries> {
        const std::size_t n = u.order();
        const auto times = [n](std::int64_t k, const PowerSeries& s) {
            return PowerSeries::constant(Rational::from_int(k), n).and_then(
                [&](const PowerSeries& q) { return q.multiply(s); });
        };
        const auto square = u.multiply(u).and_then(
            [&](const PowerSeries& s) { return times(a, s); });
        const auto linear = times(b, u);
        const auto constant = PowerSeries::constant(Rational::from_int(c), n);
        if (!square || !linear || !constant) {
            return std::unexpected(MathError::overflow);
        }
        return square->add(*linear).and_then(
            [&](const PowerSeries& s) { return s.add(*constant); });
    };
}

using Values = std::vector<double>;

// sum of u_0..u_{n-1} for the homotopy with parameter hbar, in doubles.
[[nodiscard]] auto reference(double a, double b, double c, double u0, double hbar, std::size_t n)
    -> Values {
    std::vector<Values> u{Values(n, 0.0)};
    u.front().at(0) = u0;
    Values total = u.front();
    for (std::size_t m = 1; m < n; ++m) {
        Values adomian(n, 0.0);
        if (m == 1) {
            adomian.at(0) = c;
        }
        for (std::size_t k = 0; k < n; ++k) {
            adomian.at(k) += b * u.at(m - 1).at(k);
        }
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t k = 0; k < n; ++k) {
                for (std::size_t l = 0; k + l < n; ++l) {
                    adomian.at(k + l) += a * u.at(i).at(k) * u.at(m - 1 - i).at(l);
                }
            }
        }
        Values next(n, 0.0);
        for (std::size_t k = 1; k < n; ++k) {
            const auto before = static_cast<double>(k);
            next.at(k) =
                hbar * (u.back().at(k) * before - adomian.at(k - 1)) / before;
        }
        for (std::size_t k = 0; k < n; ++k) {
            next.at(k) += m >= 2 ? u.back().at(k) : 0.0;
            total.at(k) += next.at(k);
        }
        u.push_back(next);
    }
    return total;
}

[[nodiscard]] auto close(const Result<PowerSeries>& got, const Values& want) -> fuzz::Verdict {
    if (!got) {
        return fuzz::skip();
    }
    for (std::size_t k = 0; k < want.size(); ++k) {
        const auto c = got->coefficient(k);
        const double have =
            static_cast<double>(c.numerator()) / static_cast<double>(c.denominator());
        if (std::abs(have - want.at(k)) > 1e-7 * (1.0 + std::abs(want.at(k)))) {
            return std::format("coefficient {}: {} and {}", k, have, want.at(k));
        }
    }
    return fuzz::pass();
}

auto homotopy_law(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t u0,
                  std::int64_t p, std::int64_t q, std::int64_t order) -> fuzz::Verdict {
    const auto hbar = Rational::make(p, q);
    if (!hbar) {
        return fuzz::skip();
    }
    const auto n = static_cast<std::size_t>(order);
    const auto got = ham_solve(quadratic(a, b, c), Rational::from_int(u0), *hbar, n);
    return close(got, reference(static_cast<double>(a), static_cast<double>(b),
                                static_cast<double>(c), static_cast<double>(u0),
                                static_cast<double>(p) / static_cast<double>(q), n));
}

auto decomposition_law(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t u0,
                       std::int64_t order) -> fuzz::Verdict {
    const auto f = quadratic(a, b, c);
    const auto n = static_cast<std::size_t>(order);
    const auto adm = adm_solve(f, Rational::from_int(u0), n);
    const auto hpm = hpm_solve(f, Rational::from_int(u0), n);
    if (adm && hpm && !adm->is_equal(*hpm)) {
        return "ADM and HPM differ";
    }
    // The exact solution is the homotopy at hbar = -1.
    const auto want = reference(static_cast<double>(a), static_cast<double>(b),
                                static_cast<double>(c), static_cast<double>(u0), -1.0, n);
    const auto first = close(adm, want);
    return first == fuzz::pass() ? close(hpm, want) : first;
}

// For u^2 and components t_i x^i the term of grade m is (sum t_i t_{m-i}) x^m.
auto polynomials_law(const std::vector<std::int64_t>& t) -> fuzz::Verdict {
    const std::size_t n = t.size() + 1;
    std::vector<PowerSeries> components;
    for (std::size_t i = 0; i < t.size(); ++i) {
        std::vector<Rational> c(n);
        c.at(i) = Rational::from_int(t.at(i));
        const auto s = PowerSeries::from_coeffs(c, n);
        if (!s) {
            return "no series";
        }
        components.push_back(*s);
    }
    const auto got = adomian_polynomials(quadratic(1, 0, 0), components);
    if (t.empty()) {
        return got == std::unexpected(MathError::domain_error) ? fuzz::pass()
                                                               : fuzz::Verdict{"empty"};
    }
    if (!got || got->size() != t.size()) {
        return "refused";
    }
    for (std::size_t m = 0; m < t.size(); ++m) {
        std::int64_t sum = 0;
        for (std::size_t i = 0; i <= m; ++i) {
            sum += t.at(i) * t.at(m - i);
        }
        if (got->at(m).coefficient(m) != Rational::from_int(sum)) {
            return std::format("term {}", m);
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto orders = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 2, 5, 33, 513, std::size_t{1} << 22U, std::numeric_limits<std::size_t>::max()});
    const auto wild = fuzz::one_of(std::vector<std::int64_t>{
        0, 1, -1, 2, std::numeric_limits<std::int64_t>::min(),
        std::numeric_limits<std::int64_t>::max()});
    const auto solve = [](auto solver) {
        return [solver](std::int64_t a, std::int64_t u0, std::size_t order) {
            const std::size_t n = order == 513 || order > 4096 ? order : std::min<std::size_t>(order, 5);
            return solver(quadratic(1, a % 3, 1), Rational::from_int(u0), n)
                .transform([](const PowerSeries& s) { return s.order(); });
        };
    };
    const auto small = fuzz::integers(-3, 3);

    return fuzz::Suite("fuzz: nimblecas.perturbation", 200)
        .function("adm_solve", solve(adm_solve), wild, wild, orders)
        .function("hpm_solve", solve(hpm_solve), wild, wild, orders)
        .function("ham_solve",
                  [](std::int64_t u0, std::int64_t p, std::size_t order) {
                      return Rational::make(p, 3)
                          .and_then([&](const Rational& hbar) {
                              return ham_solve(quadratic(1, 0, 1), Rational::from_int(u0), hbar,
                                               order > 32 ? order : std::min<std::size_t>(order, 5));
                          })
                          .transform([](const PowerSeries& s) { return s.order(); });
                  },
                  wild, wild, orders)
        .function("adomian_polynomials",
                  [](std::int64_t t, std::size_t count) {
                      const auto s = PowerSeries::constant(Rational::from_int(t), 4);
                      if (!s) {
                          return Result<std::size_t>{std::unexpected(s.error())};
                      }
                      return adomian_polynomials(quadratic(1, 1, 1),
                                                 std::vector<PowerSeries>(count, *s))
                          .transform([](const auto& v) { return v.size(); });
                  },
                  wild, fuzz::one_of(std::vector<std::size_t>{0, 1, 2, 7}))
        .law("homotopy", homotopy_law, small, small, small, small, small,
             fuzz::integers(1, 4), fuzz::integers(1, 6))
        .law("decomposition", decomposition_law, small, small, small, small,
             fuzz::integers(1, 7))
        .law("polynomials", polynomials_law, fuzz::vectors_of(small, 0, 7))
        .run();
}
