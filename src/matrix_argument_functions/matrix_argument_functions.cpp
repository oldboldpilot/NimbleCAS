// Implementation of nimblecas.matrix_argument_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matrix_argument_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.bessel_complex_order;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
using Partition = std::vector<int>;  // falling, without zeros
using Reals = std::vector<WideReal>;

constexpr int kMostSize = 1000;
constexpr std::int64_t kNothing = -(std::int64_t{1} << 60);

auto wide(double v) -> WideReal { return WideReal{v}; }
auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

auto gamma_m(std::span<const WideComplex> s) -> WideBall {
    const auto m = static_cast<double>(s.size());
    WideBall out = ball_pow(ball_pi().value(), WideComplex{0.25 * m * (m - 1.0)}).widened(-400);
    for (const auto& [j, v] : s | std::views::enumerate) {
        out = out * ball_gamma(v - WideComplex{0.5 * static_cast<double>(j)});
    }
    return out;
}
auto gamma_m(std::size_t m, const WideReal& a) -> WideBall { return gamma_m(std::vector<WideComplex>(m, WideComplex{a})); }

// kappa without its first columns: P_kappa of as many variables as kappa has rows is a power of the determinant times
// P of the rest.
auto without_columns(const Partition& kappa, int columns) -> Partition {
    Partition out = kappa | std::views::transform([&](int k) { return k - columns; }) | std::ranges::to<std::vector>();
    std::erase(out, 0);
    return out;
}

// Gamma(n + d / 2 + 1) / Gamma(n + d / 2 + 1 / 2) and its reciprocal, up to a factor that depends on d only and
// cancels in the quotients of Jack.
class HalfSteps {
public:
    auto ratio(int n, std::size_t d) -> const WideReal& { return grown(n, d).ratio.at(static_cast<std::size_t>(n)); }
    auto inverse(int n, std::size_t d) -> const WideReal& { return grown(n, d).inverse.at(static_cast<std::size_t>(n)); }

private:
    struct Row {
        // Deques: a reference to an element stays valid when they grow.
        std::deque<WideReal> ratio{WideReal{1.0}};
        std::deque<WideReal> inverse{WideReal{1.0}};
    };
    auto grown(int n, std::size_t d) -> Row& {
        if (rows_.size() <= d) {
            rows_.resize(d + 1);
        }
        Row& row = rows_[d];
        while (std::cmp_less_equal(row.ratio.size(), n)) {
            const double twice = 2.0 * static_cast<double>(row.ratio.size() - 1) + static_cast<double>(d);
            const WideReal step = WideReal{twice + 2.0} / WideReal{twice + 1.0};
            row.ratio.push_back(row.ratio.back() * step);
            row.inverse.push_back(row.inverse.back() / step);
        }
        return row;
    }
    std::deque<Row> rows_;
};

struct PartitionHash {
    auto operator()(const Partition& kappa) const -> std::size_t {
        return std::ranges::fold_left(kappa, kappa.size(), [](std::size_t h, int k) { return h * 1'000'003 + static_cast<std::size_t>(k); });
    }
};
using PartitionTable = std::unordered_map<Partition, WideReal, PartitionHash>;

// Jack's polynomials P_kappa for the parameter 2, with the leading coefficient 1, of the first 1, 2, .., m variables
// (I. G. Macdonald 1995, VI (6.24) and (7.13'), (10.10)): P_kappa(x_1 .. x_i) is the sum over the partitions mu that
// interlace with kappa of P_mu(x_1 .. x_(i-1)) x_i^|kappa / mu| times the product over i <= j of
//     g(mu_i - mu_j) g(kappa_i - kappa_(j+1)) / (g(kappa_i - mu_j) g(mu_i - kappa_(j+1))),
// where g(n) = Gamma(n + (j - i) / 2 + 1) / Gamma(n + (j - i + 1) / 2). Only the factors g(mu_i - mu_j) depend on
// two parts of mu; they are kept together with P_mu.
class Jack {
public:
    explicit Jack(Reals x) : x_(std::move(x)), values_(x_.size()), coupled_(x_.size()) {
        WideReal product{1.0};
        for (const WideReal& v : x_) {
            product *= v;
            determinants_.push_back({WideReal{1.0}, product});
            powers_.push_back({WideReal{1.0}, v});
        }
    }

    [[nodiscard]] auto pairs() const -> std::size_t { return pairs_; }

    // P_kappa of all variables. The partitions of smaller degree are computed on demand.
    auto value(const Partition& kappa) -> WideReal { return of(kappa, x_.size()); }

private:
    // Deques: a reference to an element stays valid when they grow.
    static auto power(std::deque<WideReal>& table, int n) -> const WideReal& {
        while (std::cmp_less_equal(table.size(), n)) {
            table.push_back(table.back() * table.at(1));
        }
        return table.at(static_cast<std::size_t>(n));
    }
    static auto part(const Partition& kappa, std::size_t row) -> int { return row < kappa.size() ? kappa[row] : 0; }

    auto of(const Partition& kappa, std::size_t variables) -> WideReal {
        if (kappa.empty()) {
            return wide(1.0);
        }
        if (kappa.size() > variables) {
            return {};
        }
        const std::size_t last = variables - 1;
        if (kappa.size() == variables) {
            const int columns = kappa.back();
            return power(determinants_[last], columns) * of(without_columns(kappa, columns), variables);
        }
        auto& table = values_[last];
        if (const auto found = table.find(kappa); found != table.end()) {
            return found->second;
        }
        const auto factors = row_factors(kappa, last);
        WideReal constant{1.0};
        for (const std::size_t i : std::views::iota(0uz, kappa.size())) {
            for (const std::size_t j : std::views::iota(i, kappa.size())) {
                constant *= steps_.ratio(kappa[i] - part(kappa, j + 1), j - i);
            }
        }
        WideReal sum;
        Partition reduced(kappa.size());
        // From the last row up, so that the last part, which is taken from all rows, is known first.
        const auto visit = [&](this const auto& self, std::size_t row, int columns, const WideReal& product) -> void {
            const int least = part(kappa, row + 1);
            for (const auto& [n, factor] : factors[row] | std::views::enumerate) {
                const int here = least + static_cast<int>(n);
                const int taken = row + 1 == last ? here : columns;
                reduced[row] = here - taken;
                if (row == 0) {
                    ++pairs_;
                    sum += product * factor * coupled(reduced, last);
                } else {
                    self(row - 1, taken, product * factor);
                }
            }
        };
        visit(kappa.size() - 1, 0, constant);
        return table.emplace(kappa, sum).first->second;
    }
    // For every row i of kappa the factors that depend on mu_i, from its least value up.
    auto row_factors(const Partition& kappa, std::size_t last) -> std::vector<std::vector<WideReal>> {
        std::vector<std::vector<WideReal>> out;
        for (const std::size_t row : std::views::iota(0uz, kappa.size())) {
            auto& factors = out.emplace_back();
            for (const int here : std::views::iota(part(kappa, row + 1), kappa[row] + 1)) {
                WideReal v = power(powers_[last], kappa[row] - here);
                if (row + 1 == last) {
                    v *= power(determinants_[row], here);
                }
                for (const std::size_t j : std::views::iota(row, kappa.size())) {
                    v *= steps_.inverse(here - part(kappa, j + 1), j - row);
                }
                for (const std::size_t i : std::views::iota(0uz, row + 1)) {
                    v *= steps_.inverse(kappa[i] - here, row - i);
                }
                factors.push_back(std::move(v));
            }
        }
        return out;
    }
    // P_mu times the product of g(mu_i - mu_j) over i < j. mu keeps its zeros.
    auto coupled(const Partition& mu, std::size_t variables) -> const WideReal& {
        const std::size_t index = variables - 1;
        auto& table = coupled_[index];
        if (const auto found = table.find(mu); found != table.end()) {
            return found->second;
        }
        WideReal v = of(without_columns(mu, 0), variables);
        for (const auto& [i, upper] : mu | std::views::enumerate) {
            for (const auto& [d, lower] : mu | std::views::drop(i + 1) | std::views::enumerate) {
                v *= steps_.ratio(upper - lower, static_cast<std::size_t>(d) + 1);
            }
        }
        return table.emplace(mu, std::move(v)).first->second;
    }

    Reals x_;
    std::vector<PartitionTable> values_;
    std::vector<PartitionTable> coupled_;
    std::vector<std::deque<WideReal>> powers_;
    std::vector<std::deque<WideReal>> determinants_;
    HalfSteps steps_;
    std::size_t pairs_ = 0;
};

// Z_kappa / |kappa|! over P_kappa: 2^|kappa| over the product of the upper hook lengths leg + 2 arm + 2. The cells of
// row i with the leg d have the arms from kappa_i - kappa_(i+d) to kappa_i - kappa_(i+d+1) - 1.
class Normalization {
public:
    auto operator()(const Partition& kappa) -> WideReal {
        WideReal out{1.0};
        int size = 0;
        for (const auto& [i, k] : kappa | std::views::enumerate) {
            size += k;
            for (const auto& [d, part] : kappa | std::views::drop(i) | std::views::enumerate) {
                const auto rest = kappa | std::views::drop(i + d + 1);
                const int next = rest.empty() ? 0 : rest.front();
                const auto leg = static_cast<std::size_t>(d);
                if (part != next) {
                    out *= at(k - next, leg).second * at(k - part, leg).first;
                }
            }
        }
        return out.scaled(size);
    }

private:
    // The product of leg + 2 a + 2 for a < n, and its reciprocal.
    auto at(int n, std::size_t leg) -> const std::pair<WideReal, WideReal>& {
        if (rows_.size() <= leg) {
            rows_.resize(leg + 1, std::deque<std::pair<WideReal, WideReal>>(1, {WideReal{1.0}, WideReal{1.0}}));
        }
        auto& row = rows_[leg];
        while (std::cmp_less_equal(row.size(), n)) {
            const WideReal hook = wide(2.0 * static_cast<double>(row.size()) + static_cast<double>(leg));
            row.emplace_back(row.back().first * hook, row.back().second / hook);
        }
        return row.at(static_cast<std::size_t>(n));
    }
    // Deques: a reference to an element stays valid when they grow.
    std::deque<std::deque<std::pair<WideReal, WideReal>>> rows_;
};

constexpr std::size_t kMostPairs = 1'000'000;
constexpr int kMostDegreeOfTwo = 900;
constexpr int kMostDegreeOfTwoNearOne = 500;  // for p = q + 1, whose terms fall like max |t|^degree

// a (a + 1) .. (a + k - 1) for k = 0, 1, .., computed on demand.
class Rising {
public:
    explicit Rising(WideReal a) : a_(std::move(a)) {}
    auto operator()(int k) -> const WideReal& {
        while (std::cmp_less_equal(values_.size(), k)) {
            values_.push_back(values_.back() * (a_ + wide(static_cast<double>(values_.size() - 1))));
        }
        return values_.at(static_cast<std::size_t>(k));
    }

private:
    WideReal a_;
    std::vector<WideReal> values_{WideReal{1.0}};
};

// The product over the rows of kappa of the rising factorials of a - (j - 1) / 2, for several a.
class Factors {
public:
    Factors(const Reals& a, std::size_t rows) {
        for (const std::size_t j : std::views::iota(0uz, rows)) {
            rows_.push_back(a | std::views::transform([&](const WideReal& v) { return Rising{v - wide(0.5 * static_cast<double>(j))}; }) | std::ranges::to<std::vector>());
        }
    }
    auto operator()(const Partition& kappa) -> WideReal {
        WideReal out{1.0};
        for (const auto& [k, row] : std::views::zip(kappa, rows_)) {
            std::ranges::for_each(row, [&](Rising& f) { out *= f(k); });
        }
        return out;
    }

private:
    std::vector<std::vector<Rising>> rows_;
};

// P_kappa of two variables is (x y)^kappa_2 times a multiple of the Legendre polynomial of (x + y) / (2 sqrt(x y)).
class JackOfTwo {
public:
    explicit JackOfTwo(const Reals& x) : sum_(x.front() + x.back()), product_(x.front() * x.back()) {}
    [[nodiscard]] auto pairs() const -> std::size_t { return 0; }
    auto value(const Partition& kappa) -> WideReal {
        const int second = kappa.size() < 2 ? 0 : kappa.back();
        return at(powers_, second, [&](const std::vector<WideReal>& v, double) { return v.back() * product_; }) *
               at(legendre_, kappa.front() - second, [&](const std::vector<WideReal>& v, double n) {
                   // The leading coefficient is 1: h_n = (x + y) h_(n-1) - (n - 1)^2 / ((n - 1)^2 - 1 / 4) x y h_(n-2).
                   if (v.size() == 1) {
                       return sum_;
                   }
                   const double before = n - 1.0;
                   return sum_ * v.back() - product_ * *std::next(v.rbegin()) * wide(4.0 * before * before) / wide(4.0 * before * before - 1.0);
               });
    }

private:
    static auto at(std::vector<WideReal>& table, int n, const auto& next) -> const WideReal& {
        while (std::cmp_less_equal(table.size(), n)) {
            table.push_back(next(table, static_cast<double>(table.size())));
        }
        return table.at(static_cast<std::size_t>(n));
    }
    WideReal sum_;
    WideReal product_;
    std::vector<WideReal> powers_{WideReal{1.0}};
    std::vector<WideReal> legendre_{WideReal{1.0}};
};

// Calls f for the partitions of `degree` with at most `parts` parts.
template <class F>
auto for_partitions(int degree, std::size_t parts, F f) -> void {
    Partition now;
    const auto visit = [&](this const auto& self, int rest, int most) -> void {
        if (rest == 0) {
            f(now);
            return;
        }
        if (now.size() == parts) {
            return;
        }
        for (int k = std::min(rest, most); k >= 1; --k) {
            now.push_back(k);
            self(rest - k, k);
            now.pop_back();
        }
    };
    visit(degree, degree);
}

// 35.8.1.
template <class Polynomials>
auto summed(const Reals& a, const Reals& b, std::size_t parts, int most, Polynomials jack) -> WideBall {
    constexpr std::int64_t kBits = 76;
    double settled = 2.0;
    std::ranges::for_each(a, [&](const WideReal& v) { settled = std::max(settled, std::abs(v.to_double())); });
    std::ranges::for_each(b, [&](const WideReal& v) { settled = std::max(settled, std::abs(v.to_double())); });
    // The sum ends with four small degrees above `settled`, or where a parameter -n stops it.
    const bool stops = std::ranges::any_of(a, [](const WideReal& v) { const double x = v.to_double(); return x <= 0.0 && x == std::trunc(x); });
    if (!stops && std::floor(settled) + 4.0 > static_cast<double>(most)) {
        return WideBall{MathError::not_implemented};
    }
    Factors above{a, parts};
    Factors below{b, parts};
    Normalization normalization;
    WideReal sum{1.0};
    std::int64_t largest = 1;
    std::int64_t bound = 0;
    int small = 0;
    for (int degree = 1; small < 4; ++degree) {
        std::int64_t size = kNothing;
        for_partitions(degree, parts, [&](const Partition& kappa) {
            const WideReal top = above(kappa);
            if (jack.pairs() > kMostPairs || top.is_zero()) {
                return;
            }
            const WideReal term = top * normalization(kappa) * jack.value(kappa) / below(kappa);
            sum += term;
            size = term.is_zero() ? size : std::max(size, term.exponent());
        });
        if (jack.pairs() > kMostPairs || degree > most || !sum.defined()) {
            return WideBall{MathError::not_implemented};
        }
        size += size == kNothing ? 0 : static_cast<std::int64_t>(std::bit_width(static_cast<unsigned>(degree)));
        largest = std::max(largest, size);
        bound = std::max(sum.is_zero() ? kNothing : sum.exponent() - kBits, largest - 440);
        small = size == kNothing || (size < bound && degree > settled) ? small + 1 : 0;
    }
    return WideBall{WideComplex{sum}, bound + 12};
}

// Whether the terms still grow at the degree `last`, so that the sum cannot end before it.
auto grows_at(const Reals& a, const Reals& b, const Reals& t, double last) -> bool {
    const auto size = [](const WideReal& v) { return std::abs(v.to_double()); };
    double ratio = std::ranges::max(t | std::views::transform(size)) / last;
    std::ranges::for_each(a, [&](const WideReal& v) { ratio *= std::max(last - size(v), 0.0); });
    std::ranges::for_each(b, [&](const WideReal& v) { ratio /= last + size(v); });
    return ratio > 1.0;
}

// A zero among the eigenvalues does not change the sum.
auto series(const Reals& a, const Reals& b, Reals t) -> WideBall {
    std::erase_if(t, [](const WideReal& v) { return v.is_zero(); });
    const std::size_t parts = t.size();
    if (parts == 0) {
        return WideBall{1.0};
    }
    // Three variables and more have over a million pairs of partitions long before the degree 300.
    const int last = parts > 2 ? 300 : a.size() > b.size() ? kMostDegreeOfTwoNearOne : kMostDegreeOfTwo;
    if (parts > 1 && grows_at(a, b, t, last)) {
        return WideBall{MathError::not_implemented};
    }
    return parts == 2 ? summed(a, b, parts, last, JackOfTwo{t}) : summed(a, b, parts, 4000, Jack{std::move(t)});
}

auto trace(const Reals& t) -> WideReal {
    return std::ranges::fold_left(t, WideReal{}, [](const WideReal& s, const WideReal& v) { return s + v; });
}
auto greatest(const Reals& t) -> double {
    return std::ranges::max(t | std::views::transform([](const WideReal& v) { return std::abs(v.to_double()); }));
}

auto hypergeometric(const Reals& a, const Reals& b, const Reals& t) -> WideBall {
    if (a.size() == b.size() + 1 && a.size() != 2 && greatest(t) >= 1.0) {
        return WideBall{MathError::domain_error};
    }
    if (a.empty() && b.empty()) {
        return ball_exp(WideComplex{trace(t)});  // 35.8.2
    }
    if (a.size() == 1 && b.empty()) {
        const WideReal determinant = std::ranges::fold_left(t, WideReal{1.0}, [](const WideReal& p, const WideReal& v) { return p * (WideReal{1.0} - v); });
        return ball_pow(WideComplex{determinant}, WideComplex{-a.front()});  // 35.8.3
    }
    if (a.size() == 1 && b.size() == 1 && trace(t).negative()) {
        // 35.6.7
        Reals turned = t | std::views::transform([](const WideReal& v) { return -v; }) | std::ranges::to<std::vector>();
        return ball_exp(WideComplex{trace(t)}) * series({b.front() - a.front()}, b, std::move(turned));
    }
    if (a.size() == 2 && b.size() == 1) {
        const WideReal one{1.0};
        if (std::ranges::any_of(t, [&](const WideReal& v) { return !(v < one); })) {
            return WideBall{MathError::domain_error};
        }
        // 35.7.6
        Reals turned = t | std::views::transform([&](const WideReal& v) { return v / (v - one); }) | std::ranges::to<std::vector>();
        if (greatest(turned) < greatest(t)) {
            const WideReal determinant = std::ranges::fold_left(t, one, [&](const WideReal& p, const WideReal& v) { return p * (one - v); });
            return ball_pow(WideComplex{determinant}, WideComplex{-a.front()}).widened(-300) * series({a.front(), b.front() - a.back()}, b, std::move(turned));
        }
    }
    return series(a, b, t);
}

auto widened(std::span<const double> v) -> Reals { return v | std::views::transform([](double x) { return wide(x); }) | std::ranges::to<std::vector>(); }
// Whether c - (j - 1) / 2 is 0, -1, .. for some j <= m.
auto has_pole(double c, std::size_t m) -> bool {
    return std::ranges::any_of(std::views::iota(0uz, std::min(m, 2uz)), [&](std::size_t j) {
        // Larger j have poles further to the right: the last of each parity decides.
        const double v = c - 0.5 * static_cast<double>(m - 1 - j);
        return v <= 0.0 && v == std::round(v);
    });
}

// The integral of exp(f(x_1, x_2, theta)) over the positive definite matrices of size 2 with the eigenvalues
// x_1 > x_2 and the angle theta: dX = (x_1 - x_2) dx_1 dx_2 dtheta. f gets logarithms too, and the traces
// tr(T X) are formed here. Trapezoidal rules after substitutions with double exponential decay: all terms are
// positive, so that the sum has the accuracy of its terms.
template <class F>
auto cone_integral(double t1, double t2, double scale, F f) -> Result<double> {
    const auto rule = [&](double step) -> std::optional<double> {
        double total = 0.0;
        double edge = 0.0;
        constexpr double kFirst = -5.0;
        constexpr double kLast = 12.0;
        constexpr double kSide = 5.5;
        for (double y = kFirst; y <= kLast; y += step) {
            const double log_x = y - std::exp(-y) + std::log(scale);
            const double x1 = std::exp(log_x);
            const double rate_x = 1.0 + std::exp(-y);
            double row = 0.0;
            for (double s = -kSide; s <= kSide; s += step) {
                const double q = 0.5 * std::numbers::pi * std::sinh(s);
                // x_2 = v x_1 with v = 1 / (1 + e^(-2 q)).
                const double log_v = -std::log1p(std::exp(-2.0 * q));
                const double log_rest = -std::log1p(std::exp(2.0 * q));
                const double x2 = x1 * std::exp(log_v);
                const double weight = 3.0 * log_x + log_v + 2.0 * log_rest;
                const double outer = f(x1, x2, log_x, log_x + log_v) + weight;
                const double low = std::min(t1 * x1 + t2 * x2, t2 * x1 + t1 * x2);
                if (!(outer - low > -745.0)) {
                    continue;
                }
                const double swing = std::abs(t1 - t2) * (x1 - x2);
                const int points = 12 + static_cast<int>(std::min(6.0 * std::sqrt(swing), 600.0));
                double mean = 0.0;
                for (int k = 0; k < points; ++k) {
                    const double sine = std::sin(std::numbers::pi * k / points);
                    mean += std::exp(outer - low - swing * sine * sine);
                }
                row += mean / points * rate_x * std::numbers::pi * std::cosh(s);
                if (std::abs(s) > kSide - 1.5 * step) {
                    edge += mean / points * rate_x;
                }
            }
            total += row;
            if (y < kFirst + 0.5 * step || y > kLast - 1.5 * step) {
                edge += row;
            }
        }
        total *= std::numbers::pi * step * step;
        return edge <= 1e-15 * total && total > 1e-280 && total < 1e290 ? std::optional{total} : std::nullopt;
    };
    const auto coarse = rule(1.0 / 16.0);
    const auto fine = coarse ? rule(1.0 / 32.0) : std::nullopt;
    if (!fine || std::abs(*fine - *coarse) > 2e-13 * *fine) {
        return make_error<double>(MathError::not_implemented);
    }
    return *fine;
}

auto positive(std::span<const double> t) -> bool {
    return !t.empty() && finite(t) && std::ranges::all_of(t, [](double v) { return v > 0.0; });
}

}  // namespace

auto multivariate_gamma(int m, Complex a) -> Result<Complex> {
    if (m < 1 || !finite(a)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return m > kMostSize ? make_error<Complex>(MathError::not_implemented) : gamma_m(std::vector<WideComplex>(static_cast<std::size_t>(m), WideComplex{a})).rounded();
}
auto multivariate_gamma(std::span<const Complex> s) -> Result<Complex> {
    if (s.empty() || !std::ranges::all_of(s, [](Complex z) { return finite(z); })) {
        return make_error<Complex>(MathError::domain_error);
    }
    return std::cmp_greater(s.size(), kMostSize) ? make_error<Complex>(MathError::not_implemented)
                                                 : gamma_m(s | std::views::transform([](Complex z) { return WideComplex{z}; }) | std::ranges::to<std::vector>()).rounded();
}
auto multivariate_beta(int m, Complex a, Complex b) -> Result<Complex> {
    if (m < 1 || !finite(a) || !finite(b)) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (m > kMostSize) {
        return make_error<Complex>(MathError::not_implemented);
    }
    const auto size = static_cast<std::size_t>(m);
    const WideComplex p{a};
    const WideComplex q{b};
    WideBall out = gamma_m(std::vector<WideComplex>(size, p)) * gamma_m(std::vector<WideComplex>(size, q));
    out = out / ball_pow(ball_pi().value(), WideComplex{0.25 * m * (m - 1.0)}).widened(-400);
    for (const int j : std::views::iota(0, m)) {
        out = out * ball_reciprocal_gamma(p + q - WideComplex{0.5 * j});
    }
    return out.rounded();
}

auto partitional_shifted_factorial(Complex a, std::span<const int> kappa) -> Result<Complex> {
    if (!finite(a) || !std::ranges::is_sorted(kappa, std::ranges::greater{}) || (!kappa.empty() && kappa.back() < 0)) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (!kappa.empty() && static_cast<double>(kappa.front()) * static_cast<double>(kappa.size()) > 1e6) {
        return make_error<Complex>(MathError::not_implemented);
    }
    WideComplex out{1.0};
    for (const auto& [j, k] : kappa | std::views::enumerate) {
        const WideComplex start = WideComplex{a} - WideComplex{0.5 * static_cast<double>(j)};
        for (const int i : std::views::iota(0, k)) {
            out *= start + WideComplex{static_cast<double>(i)};
        }
    }
    return WideBall{out, out.is_zero() ? WideBall::kExact : out.exponent() - 450}.rounded();
}

auto zonal_polynomial(std::span<const int> kappa, std::span<const double> eigenvalues) -> Result<double> {
    if (eigenvalues.empty() || !finite(eigenvalues) || !std::ranges::is_sorted(kappa, std::ranges::greater{}) || (!kappa.empty() && kappa.back() < 0)) {
        return make_error<double>(MathError::domain_error);
    }
    Partition k{kappa.begin(), kappa.end()};
    std::erase(k, 0);
    Reals t = widened(eigenvalues);
    std::erase_if(t, [](const WideReal& v) { return v.is_zero(); });
    if (k.empty()) {
        return 1.0;
    }
    if (k.size() > t.size()) {
        return 0.0;
    }
    // The number of partitions below kappa bounds the work.
    double below = 1.0;
    double pairs = 1.0;
    double size = 0.0;
    for (const auto& [i, part] : k | std::views::enumerate) {
        below *= part + 1.0;
        const auto next = k | std::views::drop(i + 1);
        pairs *= part - (next.empty() ? 0 : next.front()) + 1.0;
        size += part;
    }
    if (below * std::min(pairs * 4.0, below) * static_cast<double>(t.size()) > 4e6 || size > 400.0) {
        return make_error<double>(MathError::not_implemented);
    }
    WideReal factorial{1.0};
    for (const int i : std::views::iota(1, static_cast<int>(size) + 1)) {
        factorial *= wide(i);
    }
    // The terms of the sum have the size of those for |t_j|.
    Reals sizes = t | std::views::transform([](const WideReal& v) { return v.abs(); }) | std::ranges::to<std::vector>();
    const WideReal factor = factorial * Normalization{}(k);
    const bool mixed = std::ranges::any_of(t, [](const WideReal& v) { return v.negative(); });
    const WideReal value = Jack{std::move(t)}.value(k);
    const WideReal bound = mixed ? Jack{std::move(sizes)}.value(k) : value;
    return (WideBall{WideComplex{value}, bound.exponent() - 440} * WideBall{WideComplex{factor}, factor.exponent() - 480}).rounded_real();
}

auto matrix_hypergeometric(std::span<const double> a, std::span<const double> b, std::span<const double> eigenvalues) -> Result<double> {
    if (eigenvalues.empty() || !finite(a) || !finite(b) || !finite(eigenvalues) || a.size() > b.size() + 1 || std::ranges::any_of(b, [&](double c) { return has_pole(c, eigenvalues.size()); })) {
        return make_error<double>(MathError::domain_error);
    }
    return hypergeometric(widened(a), widened(b), widened(eigenvalues)).rounded_real();
}

auto matrix_bessel_a(double nu, std::span<const double> eigenvalues) -> Result<double> {
    const double b = nu + 0.5 * (static_cast<double>(eigenvalues.size()) + 1.0);
    if (eigenvalues.empty() || !std::isfinite(nu) || !finite(eigenvalues) || has_pole(b, eigenvalues.size())) {
        return make_error<double>(MathError::domain_error);
    }
    const WideReal lower = wide(nu) + wide(0.5 * (static_cast<double>(eigenvalues.size()) + 1.0));
    Reals turned = eigenvalues | std::views::transform([](double v) { return wide(-v); }) | std::ranges::to<std::vector>();
    return (series({}, {lower}, std::move(turned)) / gamma_m(eigenvalues.size(), lower)).rounded_real();
}

auto matrix_bessel_b(double nu, std::span<const double> eigenvalues) -> Result<double> {
    if (!std::isfinite(nu) || !positive(eigenvalues)) {
        return make_error<double>(MathError::domain_error);
    }
    const double t = eigenvalues.front();
    if (eigenvalues.size() == 1) {
        const WideReal root = wide_sqrt(wide(t)).scaled(1);
        return (ball_bessel_k(WideComplex{nu}, WideComplex{root}) * ball_pow(WideComplex{t}, WideComplex{-0.5 * nu})).scaled(1).rounded_real();
    }
    if (eigenvalues.size() > 2 || std::abs(nu) > 100.0) {
        return make_error<double>(MathError::not_implemented);
    }
    const double other = eigenvalues.back();
    return cone_integral(t, other, 1.0 / std::sqrt(std::min(t, other)), [nu](double x1, double x2, double log_1, double log_2) { return (nu - 1.5) * (log_1 + log_2) - 1.0 / x1 - 1.0 / x2; });
}

auto matrix_tricomi_psi(double a, double b, std::span<const double> eigenvalues) -> Result<double> {
    if (!std::isfinite(a) || !std::isfinite(b) || !positive(eigenvalues) || !(a > 0.5 * (static_cast<double>(eigenvalues.size()) - 1.0))) {
        return make_error<double>(MathError::domain_error);
    }
    const double t = eigenvalues.front();
    if (eigenvalues.size() == 1) {
        return ball_tricomi_u(WideComplex{a}, WideComplex{b}, WideComplex{t}).rounded_real();
    }
    if (eigenvalues.size() > 2 || a > 100.0 || std::abs(b) > 100.0) {
        return make_error<double>(MathError::not_implemented);
    }
    const double other = eigenvalues.back();
    const double power = b - a - 1.5;
    return cone_integral(t, other, 1.0 / std::min(t, other), [=](double x1, double x2, double log_1, double log_2) { return (a - 1.5) * (log_1 + log_2) + power * (std::log1p(x1) + std::log1p(x2)); })
        .and_then([&](double v) { return (WideBall{v} / gamma_m(2, wide(a))).rounded_real(); });
}

auto matrix_laguerre(double nu, double gamma, std::span<const double> eigenvalues) -> Result<double> {
    const WideReal half = wide(0.5 * (static_cast<double>(eigenvalues.size()) + 1.0));
    if (eigenvalues.empty() || !std::isfinite(nu) || !std::isfinite(gamma) || !finite(eigenvalues) || has_pole((wide(gamma) + half).to_double(), eigenvalues.size())) {
        return make_error<double>(MathError::domain_error);
    }
    const WideReal lower = wide(gamma) + half;
    return (gamma_m(eigenvalues.size(), lower + wide(nu)) / gamma_m(eigenvalues.size(), lower) * hypergeometric({wide(-nu)}, {lower}, widened(eigenvalues))).rounded_real();
}

auto matrix_jacobi(double nu, double gamma, double delta, std::span<const double> eigenvalues) -> Result<double> {
    const WideReal half = wide(0.5 * (static_cast<double>(eigenvalues.size()) + 1.0));
    if (eigenvalues.empty() || !std::isfinite(nu) || !std::isfinite(gamma) || !std::isfinite(delta) || !finite(eigenvalues) || has_pole((wide(gamma) + half).to_double(), eigenvalues.size())) {
        return make_error<double>(MathError::domain_error);
    }
    const WideReal lower = wide(gamma) + half;
    return (gamma_m(eigenvalues.size(), lower + wide(nu)) / gamma_m(eigenvalues.size(), lower) * hypergeometric({wide(-nu), lower + wide(delta) + wide(nu)}, {lower}, widened(eigenvalues))).rounded_real();
}

}  // namespace nimblecas
