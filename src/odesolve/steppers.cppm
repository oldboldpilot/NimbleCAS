// Internal partition of nimblecas.odesolve: the tools that its implementation units share.
// @author Olumuyiwa Oluwasanmi

module nimblecas.odesolve:steppers;

import std;
import nimblecas.core;
import nimblecas.railway;

namespace nimblecas::odesolve_detail {

inline constexpr double kRound = std::numeric_limits<double>::epsilon();

// to = f(to, from) by components, with one check of the lengths and none in the loop.
template <class T, class F>
auto update(std::span<T> to, std::span<const T> from, F f) -> void {
    const auto same = from.first(to.size());
    std::transform(to.begin(), to.end(), same.begin(), to.begin(), f);
}

template <class T>
class Dense {
public:
    Dense() = default;
    Dense(std::size_t rows, std::size_t cols) : rows_(rows), cols_(cols), data_(rows * cols) {}
    [[nodiscard]] auto rows() const -> std::size_t { return rows_; }
    [[nodiscard]] auto cols() const -> std::size_t { return cols_; }
    [[nodiscard]] auto row(std::size_t i) -> std::span<T> {
        return std::span<T>{data_}.subspan(i * cols_, cols_);
    }
    [[nodiscard]] auto row(std::size_t i) const -> std::span<const T> {
        return std::span<const T>{data_}.subspan(i * cols_, cols_);
    }
    [[nodiscard]] auto by_rows() const {
        return std::views::iota(std::size_t{0}, rows_) | std::views::transform([this](std::size_t i) { return row(i); });
    }
    [[nodiscard]] auto operator[](std::size_t i, std::size_t j) -> T& { return data_.at(i * cols_ + j); }
    [[nodiscard]] auto operator[](std::size_t i, std::size_t j) const -> const T& {
        return data_.at(i * cols_ + j);
    }

private:
    std::size_t rows_ = 0;
    std::size_t cols_ = 0;
    std::vector<T> data_;
};

// LU with partial pivoting, kept so that one factorization serves many right-hand sides.
template <class T>
class Lu {
public:
    // Nothing when the matrix is singular or not finite.
    [[nodiscard]] static auto factor(Dense<T> a) -> std::optional<Lu> {
        const std::size_t n = a.rows();
        std::vector<std::size_t> pivots(n);
        for (std::size_t k = 0; k < n; ++k) {
            std::size_t best = k;
            for (std::size_t i = k + 1; i < n; ++i) {
                if (std::abs(a[i, k]) > std::abs(a[best, k])) {
                    best = i;
                }
            }
            pivots[k] = best;
            std::ranges::swap_ranges(a.row(k), a.row(best));
            const T pivot = a[k, k];
            const double size = std::abs(pivot);
            if (!(size > 0.0) || !std::isfinite(size)) {
                return std::nullopt;
            }
            const auto top = a.row(k).subspan(k + 1);
            for (std::size_t i = k + 1; i < n; ++i) {
                const T factor_i = a[i, k] / pivot;
                a[i, k] = factor_i;
                if (factor_i == T{}) {
                    continue;
                }
                update<T>(a.row(i).subspan(k + 1), top, [factor_i](const T& x, const T& u) { return x - factor_i * u; });
            }
        }
        return Lu{std::move(a), std::move(pivots)};
    }
    // The same, with this error for a matrix that has no factorization.
    [[nodiscard]] static auto factor_or(Dense<T> a, MathError error) -> Result<Lu> {
        auto lu = factor(std::move(a));
        return lu ? Result<Lu>{*std::move(lu)} : make_error<Lu>(error);
    }

    auto solve(std::span<T> b) const -> void {
        const std::size_t n = lu_.rows();
        for (std::size_t k = 0; k < n; ++k) {
            std::swap(b[k], b[pivots_[k]]);
        }
        // value less the products of the entries of a row with the known part of b, from left to right.
        const auto less = [](T value, std::span<const T> row, std::span<const T> known) {
            for (auto x = known.first(row.size()).begin(); const T& entry : row) {
                value -= entry * *x;
                ++x;
            }
            return value;
        };
        for (std::size_t i = 1; i < n; ++i) {
            b[i] = less(b[i], lu_.row(i).first(i), b);
        }
        for (std::size_t i = n; i-- > 0;) {
            const auto row = lu_.row(i).subspan(i);  // from the diagonal on
            const auto part = b.subspan(i);
            part.front() = less(part.front(), row.subspan(1), part.subspan(1)) / row.front();
        }
    }

private:
    Lu(Dense<T> lu, std::vector<std::size_t> pivots) : lu_(std::move(lu)), pivots_(std::move(pivots)) {}
    Dense<T> lu_;
    std::vector<std::size_t> pivots_;
};

using Vector = std::vector<double>;

// These three are inline: an integration spends its time here, mostly on states of a few components.
[[nodiscard]] inline auto all_finite(std::span<const double> values) -> bool {
    return std::ranges::all_of(values, [](double v) { return std::isfinite(v); });
}
// y = y + weight k.
inline auto add_scaled(std::span<double> y, double weight, std::span<const double> k) -> void {
    update<double>(y, k, [weight](double a, double b) { return a + weight * b; });
}
// y = y s + c.
inline auto scale_and_add(std::span<double> y, double s, std::span<const double> c) -> void {
    update<double>(y, c, [s](double a, double b) { return a * s + b; });
}

// One accepted step: its ends and the polynomial in s = (t - t0) / (t1 - t0) between them.
struct Segment {
    double t0 = 0.0;
    double t1 = 0.0;
    Vector y1;
    Dense<double> polynomial;  // a row of n for each power of s; empty without continuous output
};

// The cubic with these values and derivatives at the ends.
[[nodiscard]] auto hermite(double t0, double t1, std::span<const double> y0, std::span<const double> y1,
                           std::span<const double> f0, std::span<const double> f1) -> Segment;
// The polynomial in s through (nodes[i], values row i).
[[nodiscard]] auto interpolating(std::span<const double> nodes, const Dense<double>& values)
    -> Dense<double>;
auto evaluate(const Dense<double>& polynomial, double s, std::span<double> out) -> void;

class Stepper {
public:
    Stepper() = default;
    Stepper(const Stepper&) = delete;
    Stepper(Stepper&&) = delete;
    auto operator=(const Stepper&) -> Stepper& = delete;
    auto operator=(Stepper&&) -> Stepper& = delete;
    virtual ~Stepper() = default;
    // Starts, or starts again after an event, at (t, y) towards t_end.
    [[nodiscard]] virtual auto start(double t, std::span<const double> y, double t_end) -> Result<void> = 0;
    // One accepted step, not beyond t_end; a step that reaches it ends exactly there.
    [[nodiscard]] virtual auto step() -> Result<Segment> = 0;
};

// The end of the next step from t towards `end`, and its length.
struct Target {
    double t1;
    double size;
};
// What the attempts at one step have met so far.
struct Trial {
    bool rejected = false;
    bool broken = false;  // the last rejection was a value that was not finite
    int failures = 0;     // rejections for the size of the error
};

// Repeats try_step, a Result<std::optional<T>>, until it gives a value.
template <typename T, typename Step>
[[nodiscard]] auto until_found(const Step& try_step) -> Result<T> {
    return try_while(std::optional<T>{}, [](const std::optional<T>& x) { return !x.has_value(); },
                     [&](std::optional<T>) -> Result<std::optional<T>> { return try_step(); })
        .transform([](std::optional<T> x) { return *std::move(x); });
}

// For the choice between methods: after each step, h times an estimate (dormand_prince54) or a bound
// (radau5) of the largest eigenvalue of the Jacobian.
struct Stiffness {
    double step_times_eigenvalue = 0.0;
};
struct Probed {
    std::unique_ptr<Stepper> stepper;
    std::shared_ptr<const Stiffness> stiffness;
    std::shared_ptr<double> next_step;  // written after a step, and taken at a start if positive
};
// Fixed steps: t_end - t in a whole number of steps no longer than h.
struct Grid {
    double start = 0.0;
    double end = 0.0;
    double h = 0.0;
    std::size_t count = 0;
    std::size_t taken = 0;
    [[nodiscard]] static auto over(double t0, double t1, double h) -> Result<Grid>;
    [[nodiscard]] auto node(std::size_t k) const -> double {
        return k >= count ? end : start + static_cast<double>(k) * h;
    }
};

}  // namespace nimblecas::odesolve_detail
