// The implementation of nimblecas.virial.
// @author Olumuyiwa Oluwasanmi

module nimblecas.virial;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.quadrature;
import nimblecas.widefloat;
import nimblecas.statistical_mechanics;
import nimblecas.grand_canonical;

namespace nimblecas {

namespace {

constexpr double pi = std::numbers::pi;
auto hot(double t) -> bool { return std::isfinite(t) && t > 0; }
auto square(double x) -> double { return x * x; }

// --- Mayer's relations -------------------------------------------------------

// The arithmetic of the three kinds of numbers. Divisions are by whole numbers above 0, which cannot fail.
struct Exact {
    using Number = BigRational;
    static auto whole(std::int64_t n) -> BigRational { return BigRational::from_int(n); }
    static auto sum(const BigRational& a, const BigRational& b) -> BigRational { return a.add(b); }
    static auto product(const BigRational& a, const BigRational& b) -> BigRational { return a.multiply(b); }
    static auto over(const BigRational& a, std::int64_t n) -> BigRational { return a.divide(whole(n)).value_or(BigRational{}); }
};
template <class T>
struct Inexact {
    using Number = T;
    static auto whole(std::int64_t n) -> T { return T{static_cast<double>(n)}; }
    static auto sum(const T& a, const T& b) -> T { return a + b; }
    static auto product(const T& a, const T& b) -> T { return a * b; }
    static auto over(const T& a, std::int64_t n) -> T { return a / whole(n); }
};

// The coefficient of x^top in (1 + a_1 x + a_2 x^2 + ..)^power, by the recurrence of the powers of a series.
template <class Field>
auto coefficient_of_power(const std::vector<typename Field::Number>& a, std::int64_t power, std::size_t top) -> Field::Number {
    std::vector<typename Field::Number> c{Field::whole(1)};
    for (std::size_t k = 1; k <= top; ++k) {
        auto sum = Field::whole(0);
        for (std::size_t i = 1; i <= k; ++i) {
            const auto weight = power * static_cast<std::int64_t>(i) - static_cast<std::int64_t>(k - i);
            sum = Field::sum(sum, Field::product(Field::product(Field::whole(weight), a.at(i - 1)), c.at(k - i)));
        }
        c.push_back(Field::over(sum, static_cast<std::int64_t>(k)));
    }
    return c.back();
}
// The coefficient of x^top in exp(a_1 x + a_2 x^2 + ..).
template <class Field>
auto coefficient_of_exponential(const std::vector<typename Field::Number>& a, std::size_t top) -> Field::Number {
    std::vector<typename Field::Number> c{Field::whole(1)};
    for (std::size_t k = 1; k <= top; ++k) {
        auto sum = Field::whole(0);
        for (std::size_t i = 1; i <= k; ++i) {
            sum = Field::sum(sum, Field::product(Field::product(Field::whole(static_cast<std::int64_t>(i)), a.at(i - 1)), c.at(k - i)));
        }
        c.push_back(Field::over(sum, static_cast<std::int64_t>(k)));
    }
    return c.back();
}

template <class Field>
auto virials(std::span<const typename Field::Number> clusters) -> std::vector<typename Field::Number> {
    std::vector<typename Field::Number> a;
    for (const auto& b : clusters) {
        a.push_back(Field::product(Field::whole(static_cast<std::int64_t>(a.size()) + 2), b));
    }
    std::vector<typename Field::Number> out;
    for (std::size_t n = 2; n < a.size() + 2; ++n) {
        const auto whole = static_cast<std::int64_t>(n);
        out.push_back(Field::over(coefficient_of_power<Field>(a, 1 - whole, n - 1), whole));
    }
    return out;
}
// ln(z / n) = the sum of k / (k - 1) B_k n^(k-1), and Lagrange's formula inverts n -> z.
template <class Field>
auto cluster_integrals(std::span<const typename Field::Number> virials) -> std::vector<typename Field::Number> {
    std::vector<typename Field::Number> out;
    for (std::size_t l = 2; l < virials.size() + 2; ++l) {
        const auto whole = static_cast<std::int64_t>(l);
        std::vector<typename Field::Number> a;
        for (const auto& b : virials) {
            const auto k = static_cast<std::int64_t>(a.size()) + 2;
            a.push_back(Field::over(Field::product(Field::whole(-whole * k), b), k - 1));
        }
        out.push_back(Field::over(coefficient_of_exponential<Field>(a, l - 1), whole * whole));
    }
    return out;
}

auto finite_list(std::vector<double> v) -> Result<std::vector<double>> {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); }) ? Result<std::vector<double>>{std::move(v)} : make_error<std::vector<double>>(MathError::overflow);
}

// --- A central potential -----------------------------------------------------

constexpr std::size_t kNodes = 16;
using Nodes = std::array<double, kNodes>;

// A function on [0, end] as polynomials of degree 15 between knots, from its values at Chebyshev's points, and its integral from 0. Beyond the
// end the function is 0.
class Pieces {
public:
    struct Piece {
        double middle = 0.0;
        double half = 0.0;
        Nodes value{};     // Chebyshev coefficients
        Nodes integral{};  // of the integral from the middle, over half
        double before = 0.0;  // the integral from 0 to the middle
    };

    // `knots` are ascending, from 0 to the end; the pieces between them are halved until the last coefficients are below the
    // tolerance times the largest value.
    static auto of(const std::function<double(double)>& f, const std::vector<double>& knots, double tolerance) -> Result<Pieces> {
        Pieces out;
        std::vector<std::pair<double, double>> waiting;
        for (const auto& [low, high] : knots | std::views::adjacent<2>) {
            waiting.emplace_back(low, high);
        }
        std::ranges::reverse(waiting);
        double largest = 0.0;
        const double least = 1e-13 * knots.back();
        while (!waiting.empty()) {
            if (out.pieces_.size() > 4000) {
                return make_error<Pieces>(MathError::not_converged);
            }
            const auto [low, high] = waiting.back();
            waiting.pop_back();
            Piece p{.middle = std::midpoint(low, high), .half = (high - low) / 2};
            Nodes samples{};
            for (std::size_t i = 0; i < kNodes; ++i) {
                samples.at(i) = f(p.middle + p.half * std::cos(pi * (static_cast<double>(i) + 0.5) / static_cast<double>(kNodes)));
                largest = std::max(largest, std::abs(samples.at(i)));
            }
            if (!std::isfinite(largest) || std::ranges::any_of(samples, [](double v) { return std::isnan(v); })) {
                return make_error<Pieces>(MathError::domain_error);
            }
            for (std::size_t k = 0; k < kNodes; ++k) {
                double sum = 0.0;
                for (std::size_t i = 0; i < kNodes; ++i) {
                    sum += samples.at(i) * std::cos(pi * static_cast<double>(k) * (static_cast<double>(i) + 0.5) / static_cast<double>(kNodes));
                }
                p.value.at(k) = sum * (k == 0 ? 1.0 : 2.0) / static_cast<double>(kNodes);
            }
            const double tail = std::abs(p.value.at(kNodes - 1)) + std::abs(p.value.at(kNodes - 2)) + std::abs(p.value.at(kNodes - 3));
            if (tail > tolerance * largest && high - low > least) {
                waiting.emplace_back(p.middle, high);
                waiting.emplace_back(low, p.middle);
                continue;
            }
            out.pieces_.push_back(p);
        }
        double sum = 0.0;
        for (Piece& p : out.pieces_) {
            // The integral of T_k is T_(k+1) / (2k + 2) - T_(k-1) / (2k - 2). The last term falls off the end, below the tolerance.
            const auto c = [&](std::size_t k) { return k < kNodes ? p.value.at(k) : 0.0; };
            p.integral.at(1) = c(0) - c(2) / 2;
            for (std::size_t k = 2; k < kNodes; ++k) {
                p.integral.at(k) = (c(k - 1) - c(k + 1)) / (2.0 * static_cast<double>(k));
            }
            const double left = series(p.integral, -1.0);
            p.before = sum - p.half * left;
            sum = p.before + p.half * series(p.integral, 1.0);
        }
        out.total_ = sum;
        return out;
    }

    [[nodiscard]] auto operator()(double x) const -> double {
        const Piece* p = nullptr;
        return p == nullptr ? 0.0 : x;
    }
    [[nodiscard]] auto end() const -> double { return pieces_.back().middle + pieces_.back().half; }

private:
    static auto series(const Nodes& c, double u) -> double { return c.front() * u; }
    std::vector<Piece> pieces_;
    double total_ = 0.0;
};

}  // namespace

}  // namespace nimblecas
