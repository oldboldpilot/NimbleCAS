// The implementation of nimblecas.fractional_brownian.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fractional_brownian;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.fft;
import nimblecas.rng;
import nimblecas.special;
import nimblecas.symbolic;

namespace nimblecas {

namespace {

constexpr std::size_t kMaxSteps = std::size_t{1} << 20;

auto number(std::int64_t n) -> Expr { return Expr::integer(n); }
auto half() -> Expr { return number(1) / number(2); }

// domain_error for a number outside (0, 1); a symbol passes.
auto check_hurst(const Expr& hurst) -> Result<void> {
    const auto value = eval_double(hurst, {});
    return value && !(*value > 0.0 && *value < 1.0) ? make_error<void>(MathError::domain_error) : Result<void>{};
}
auto check_names(std::string_view time, std::string_view path) -> Result<void> {
    return time.empty() || path.empty() || time == path ? make_error<void>(MathError::domain_error) : Result<void>{};
}
auto variance(const Expr& hurst, const Expr& t) -> Expr { return Expr::power(t, number(2) * hurst); }

auto draw_normal(Rng& rng) -> Result<double> {
    double u = 0.0;
    while (u <= 0.0) {
        u = rng.next_unit();
    }
    return normal_quantile(u);
}

}  // namespace

auto fractional_covariance(const Expr& hurst, const Expr& s, const Expr& t) -> Result<Expr> {
    return check_hurst(hurst).and_then([&] { return elementary_form(half() * (variance(hurst, s) + variance(hurst, t) - variance(hurst, t - s))); });
}

auto fractional_noise_covariance(double hurst, std::uint64_t lag) -> Result<double> {
    if (!(hurst > 0.0 && hurst < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    if (lag == 0) {
        return 1.0;
    }
    const double k = static_cast<double>(lag);
    const double p = 2.0 * hurst;
    if (lag == 1) {
        return std::expm1((p - 1.0) * std::numbers::ln2);
    }
    // k^p times the even part of the binomial series of (1 + 1/k)^p - 1, which loses no digits: its terms after the
    // first have one sign, and fall at least like 4^-j.
    double term = p * (p - 1.0) / (2.0 * k * k);
    double sum = term;
    for (int j = 2; std::abs(term) > 0.01 * std::numeric_limits<double>::epsilon() * std::abs(sum); ++j) {
        const double i = 2.0 * j;
        term *= (p - i + 2.0) * (p - i + 1.0) / ((i - 1.0) * i * k * k);
        sum += term;
    }
    return std::pow(k, p) * sum;
}

auto draw_fractional_noise(double hurst, std::size_t n, double step, Rng& rng) -> Result<std::vector<double>> {
    if (!(hurst > 0.0 && hurst < 1.0) || !(step > 0.0) || !std::isfinite(step) || n == 0) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (n > kMaxSteps) {
        return make_error<std::vector<double>>(MathError::not_implemented);
    }
    // The covariance matrix of the n increments is a corner of the circulant matrix of order 2 n with this first row.
    using Z = std::complex<double>;
    std::vector<Z> row(2 * n);
    return try_for_each(std::views::iota(0UZ, n + 1), [&](std::size_t j) -> Result<void> {
        return fractional_noise_covariance(hurst, j).transform([&](const auto& c) {
            row.at(j) = c;
            if (j > 0) {
                row.at(row.size() - j) = c;
            }
        });
    }).and_then([&]() -> Result<std::vector<double>> {
        return fft(row).and_then([&](std::vector<Z> eigenvalues) -> Result<std::vector<double>> {
            // They are not negative for any H; rounding may leave a small negative one.
            const double largest = std::ranges::max(eigenvalues | std::views::transform([](const Z& z) { return z.real(); }));
            return try_for_each(eigenvalues, [&](Z& value) -> Result<void> {
                if (value.real() < -1e-9 * largest) {
                    return make_error<void>(MathError::not_converged);
                }
                return zip_results(draw_normal(rng), draw_normal(rng)).and_then(unpacked([&](const auto& a, const auto& b) -> Result<void> {
                    value = std::sqrt(std::max(value.real(), 0.0) / static_cast<double>(row.size())) * Z{a, b};
                    return {};
                }));
            }).and_then([&]() -> Result<std::vector<double>> {
                return fft(eigenvalues).transform([&](const std::vector<Z>& sums) {
                    const double scale = std::pow(step, hurst);
                    return sums | std::views::take(n) | std::views::transform([&](const Z& z) { return scale * z.real(); }) | std::ranges::to<std::vector<double>>();
                });
            });
        });
    });
}

auto young_integral(std::span<const double> y, std::span<const double> x) -> Result<YoungIntegral> {
    const auto finite = [](double v) { return std::isfinite(v); };
    if (x.size() != y.size() || x.size() < 3 || x.size() % 2 == 0 || !std::ranges::all_of(x, finite) || !std::ranges::all_of(y, finite)) {
        return make_error<YoungIntegral>(MathError::domain_error);
    }
    const auto sum = [](std::span<const double> ys, std::span<const double> xs) {
        double total = 0.0;
        for (const auto& [a, b, u, v] : std::views::zip(ys, ys | std::views::drop(1), xs, xs | std::views::drop(1))) {
            total += 0.5 * (a + b) * (v - u);
        }
        return total;
    };
    const auto thinned = [](std::span<const double> all) {
        std::vector<double> out;
        for (auto rest = all; !rest.empty(); rest = rest.subspan(std::min<std::size_t>(2, rest.size()))) {
            out.push_back(rest.front());
        }
        return out;
    };
    const double fine = sum(y, x);
    const YoungIntegral out{.value = fine, .difference = std::abs(fine - sum(thinned(y), thinned(x)))};
    return std::isfinite(out.value) && std::isfinite(out.difference) ? Result<YoungIntegral>{out} : make_error<YoungIntegral>(MathError::overflow);
}

auto fractional_ito_formula(const Expr& f, const Expr& hurst, FractionalIntegral integral, std::string_view time, std::string_view path)
    -> Result<FractionalDifferential> {
    return check_names(time, path)
        .and_then([&] { return check_hurst(hurst); })
        .and_then([&] { return differentiate(f, path); })
        .and_then([&](const Expr& slope) {
            return differentiate(f, time).and_then([&](const Expr& rate) {
                return differentiate(slope, path).and_then([&](const Expr& curvature) {
                    const Expr power = Expr::power(Expr::symbol(std::string{time}), number(2) * hurst - number(1));
                    return elementary_form(integral == FractionalIntegral::young ? rate : rate + hurst * power * curvature);
                });
            }).and_then([&](const Expr& drift) {
                return elementary_form(slope).transform([&](const Expr& noise) { return FractionalDifferential{.drift = drift, .noise = noise}; });
            });
        });
}

auto fractional_mean(const Expr& f, const Expr& hurst, std::string_view time, std::string_view path) -> Result<Expr> {
    return check_names(time, path).and_then([&] { return check_hurst(hurst); }).and_then([&] {
        return gaussian_mean(f, path, number(0), variance(hurst, Expr::symbol(std::string{time})));
    });
}

auto fractional_geometric_motion(const Expr& m, const Expr& s, const Expr& x0, const Expr& hurst, FractionalIntegral integral, std::string_view time,
                                 std::string_view path) -> Result<Expr> {
    return check_names(time, path).and_then([&] { return check_hurst(hurst); }).and_then([&] {
        const Expr t = Expr::symbol(std::string{time});
        const Expr exponent = m * t + s * Expr::symbol(std::string{path});
        return elementary_form(x0 * exp_of(integral == FractionalIntegral::young ? exponent : exponent - half() * s * s * variance(hurst, t)));
    });
}

}  // namespace nimblecas
