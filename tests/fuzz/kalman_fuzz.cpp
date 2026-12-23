// Fuzz tests for nimblecas.kalman (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.kalman;

using namespace nimblecas;
using namespace nimblecas::kalman;

namespace {

using Vector = std::vector<double>;

// A filtering step of n states and m measurements, sometimes with entries near the limits of a
// double, where products overflow.
struct Step {
    KalmanState state;
    Vector F, Q, z, H, R;
};

}  // namespace

template <>
struct std::formatter<Step> {
    constexpr auto parse(std::format_parse_context& context) { return context.begin(); }
    auto format(const Step& s, auto& context) const {
        return std::format_to(context.out(), "Step(n {}, x {}, P {}, F {}, Q {}, z {}, H {}, R {})", s.state.dim,
                              s.state.x, s.state.P, s.F, s.Q, s.z, s.H, s.R);
    }
};

namespace {

auto steps() -> fuzz::Domain<Step> {
    return {.draw = [](fuzz::Source& s) {
        const std::size_t n = 1 + s.below(3);
        const std::size_t m = 1 + s.below(2);
        const auto entry = [&] {
            if (s.chance(0.03)) {
                return fuzz::any_real().draw(s);
            }
            const double value = 4.0 * s.unit() - 2.0;
            return s.chance(0.08) ? value * 1e200 : value;
        };
        const auto block = [&](std::size_t size) {
            Vector out(size);
            std::ranges::generate(out, entry);
            return out;
        };
        const auto diagonal = [&](std::size_t size) {
            Vector out(size * size, 0.0);
            for (std::size_t i = 0; i < size; ++i) {
                const std::size_t at = i * (size + 1);
                out.at(at) = s.chance(0.05) ? entry() : 0.1 + 2.0 * s.unit();
            }
            return out;
        };
        Step out;
        out.state = {.x = block(n), .P = diagonal(n), .dim = n};
        out.F = block(n * n);
        out.Q = diagonal(n);
        out.z = block(m);
        out.H = block(m * n);
        out.R = diagonal(m);
        return out;
    }};
}

auto finite(const Vector& v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

auto flat(const KalmanState& s) -> Vector {
    Vector out = s.x;
    out.insert(out.end(), s.P.begin(), s.P.end());
    return out;
}
auto flat(const KalmanUpdateResult& u) -> Vector {
    Vector out = flat(u.state);
    out.insert(out.end(), u.innovation.begin(), u.innovation.end());
    out.insert(out.end(), u.S.begin(), u.S.end());
    out.push_back(u.log_likelihood);
    return out;
}
template <typename T>
auto flat_result(const Result<T>& r) -> Result<Vector> {
    return r.transform([](const T& value) { return flat(value); });
}

// y = A x for a row by row matrix A.
auto linear(const Vector& a) {
    return [&a](std::span<const double> x) {
        Vector out(a.size() / x.size(), 0.0);
        for (std::size_t i = 0; i < out.size(); ++i) {
            const auto row = std::span<const double>{a}.subspan(i * x.size(), x.size());
            out.at(i) = std::inner_product(row.begin(), row.end(), x.begin(), 0.0);
        }
        return out;
    };
}
auto constant(const Vector& a) {
    return [&a](std::span<const double>) { return a; };
}

auto predict(const Step& s) -> Result<KalmanState> { return kalman_predict(s.state, s.F, s.Q); }
auto update(const Step& s) -> Result<KalmanUpdateResult> { return kalman_update(s.state, s.z, s.H, s.R); }
auto extended_predict(const Step& s) -> Result<KalmanState> {
    return ekf_predict(s.state, linear(s.F), constant(s.F), s.Q);
}
auto extended_update(const Step& s) -> Result<KalmanUpdateResult> {
    return ekf_update(s.state, s.z, linear(s.H), constant(s.H), s.R);
}
auto unscented_predict(const Step& s) -> Result<KalmanState> {
    return ukf_predict(s.state, linear(s.F), s.Q, {.alpha = 1.0});
}
auto unscented_update(const Step& s) -> Result<KalmanUpdateResult> {
    return ukf_update(s.state, s.z, linear(s.H), s.R, {.alpha = 1.0});
}

// Whatever the sizes of the input, a value is finite in every part.
auto finite_or_error(const Step& s) -> fuzz::Verdict {
    const std::array results{flat_result(predict(s)),           flat_result(update(s)),
                             flat_result(extended_predict(s)),  flat_result(extended_update(s)),
                             flat_result(unscented_predict(s)), flat_result(unscented_update(s))};
    for (std::size_t i = 0; i < results.size(); ++i) {
        const auto& r = results.at(i);
        if (r && !finite(*r)) {
            return std::format("function {} returned a value that is not finite", i);
        }
    }
    return fuzz::pass();
}

auto extended_is_linear(const Step& s) -> fuzz::Verdict {
    const auto same = [](const Result<Vector>& a, const Result<Vector>& b) {
        if (!a || !b) {
            return a.has_value() == b.has_value();
        }
        double size = 1.0;
        for (const double v : *a) {
            size = std::max(size, std::abs(v));
        }
        return a->size() == b->size() &&
               std::ranges::equal(*a, *b, [size](double x, double y) { return std::abs(x - y) <= 1e-9 * size; });
    };
    if (!same(flat_result(predict(s)), flat_result(extended_predict(s)))) {
        return "predict";
    }
    return same(flat_result(update(s)), flat_result(extended_update(s))) ? fuzz::pass() : fuzz::Verdict{"update"};
}

}  // namespace

auto main() -> int {
    const auto step = steps();
    return fuzz::Suite("fuzz: nimblecas.kalman", 300)
        .function("kalman_predict", [](const Step& s) { return flat_result(predict(s)); }, step)
        .function("kalman_update", [](const Step& s) { return flat_result(update(s)); }, step)
        .function("ekf_predict", [](const Step& s) { return flat_result(extended_predict(s)); }, step)
        .function("ekf_update", [](const Step& s) { return flat_result(extended_update(s)); }, step)
        .function("ukf_predict", [](const Step& s) { return flat_result(unscented_predict(s)); }, step)
        .function("ukf_update", [](const Step& s) { return flat_result(unscented_update(s)); }, step)
        .law("finite or an error", finite_or_error, step)
        .law("the extended filter of a linear model is the linear filter", extended_is_linear, step)
        .run();
}
