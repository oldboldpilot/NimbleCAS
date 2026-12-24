// The implementation of nimblecas.ball_evaluation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.ball_evaluation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigfloat;
import nimblecas.big_ball;

namespace nimblecas {
namespace {

using balls::Arithmetic;
using balls::Ball;
using balls::whole;

auto unknown() -> Ball {
    Ball out;
    out.lost = true;
    return out;
}

// The largest whole exponent that is applied by repeated squaring.
constexpr std::int64_t kMaxSquared = 1 << 20;

class Evaluator {
public:
    Evaluator(const RationalPoint& at, std::int64_t bits, const std::map<std::string, Ball, std::less<>>& ranges = {}) : at_(at), a_(bits), ranges_(ranges) {}

    [[nodiscard]] auto value(const Expr& e) const -> Ball {
        return std::visit(
            [&]<typename T>(const T& n) -> Ball {
                if constexpr (std::is_same_v<T, ConstantNode>) {
                    return constant(n);
                } else if constexpr (std::is_same_v<T, SymbolNode>) {
                    return symbol(n.name);
                } else if constexpr (std::is_same_v<T, AddNode>) {
                    return std::ranges::fold_left(n.terms, Ball{}, [&](const Ball& sum, const Expr& term) { return a_.add(sum, value(term)); });
                } else if constexpr (std::is_same_v<T, MulNode>) {
                    return std::ranges::fold_left(n.factors, whole(1), [&](const Ball& product, const Expr& factor) { return times(product, value(factor)); });
                } else if constexpr (std::is_same_v<T, PowerNode>) {
                    return power(value(n.base), n.exponent);
                } else {
                    return call(n);
                }
            },
            e.node().value);
    }

private:
    // 0 times a number of unknown sign is 0; the arithmetic wants the sign of that 0.
    [[nodiscard]] auto times(const Ball& x, const Ball& y) const -> Ball {
        return x.usable() && y.usable() && (x.exact_zero() || y.exact_zero()) ? Ball{} : a_.multiply(x, y);
    }
    [[nodiscard]] auto ratio(const BigRational& q) const -> Ball { return a_.divide(whole(q.numerator()), whole(q.denominator())); }
    [[nodiscard]] auto inverse(const Ball& x) const -> Ball { return a_.divide(whole(1), x); }
    [[nodiscard]] auto half(const Ball& x) const -> Ball { return balls::scaled(x, -1); }

    [[nodiscard]] auto constant(const ConstantNode& c) const -> Ball {
        return std::visit(
            [&]<typename V>(const V& v) -> Ball {
                if constexpr (std::is_same_v<V, std::int64_t>) {
                    return whole(v);
                } else if constexpr (std::is_same_v<V, double>) {
                    return balls::from_double(v);
                } else {
                    return a_.divide(whole(v.first), whole(v.second));
                }
            },
            c.value);
    }
    [[nodiscard]] auto symbol(const std::string& name) const -> Ball {
        if (const auto range = ranges_.find(name); range != ranges_.end()) {
            return range->second;
        }
        if (const auto it = at_.get().find(name); it != at_.get().end()) {
            return ratio(it->second);
        }
        return name == "pi" ? a_.pi() : name == "e" ? a_.exp(whole(1)) : balls::fails(MathError::domain_error);
    }

    // f(x) for an x that has to be positive: a ball that may reach 0 needs more bits, and a negative one or 0 has no value.
    template <typename F>
    [[nodiscard]] auto positive(const Ball& x, F f) const -> Ball {
        if (!x.usable()) {
            return x;
        }
        if (!x.has_sign()) {
            return unknown();
        }
        return x.exact_zero() || x.negative() ? balls::fails(MathError::domain_error) : f(x);
    }
    [[nodiscard]] auto root(const Ball& x) const -> Ball {
        return x.exact_zero() ? Ball{} : positive(x, [&](const Ball& y) { return a_.sqrt(y); });
    }
    [[nodiscard]] auto logarithm(const Ball& x) const -> Ball {
        return positive(x, [&](const Ball& y) { return a_.log(y); });
    }

    [[nodiscard]] auto squared(Ball base, std::int64_t n) const -> Ball {
        Ball out = whole(1);
        for (; n > 0; n /= 2) {
            if (n % 2 == 1) {
                out = times(out, base);
            }
            if (n > 1) {
                base = times(base, base);
            }
        }
        return out;
    }
    [[nodiscard]] auto whole_power(const Ball& base, std::int64_t n) const -> Ball {
        if (n < 0) {
            return inverse(whole_power(base, -n));
        }
        if (!base.usable() || base.exact_zero()) {
            return base.exact_zero() && n == 0 ? balls::fails(MathError::undefined_value) : base;
        }
        if (n > kMaxSquared) {
            if (!base.has_sign()) {
                return unknown();
            }
            const Ball size = a_.exp(times(whole(n), a_.log(balls::magnitude(base))));
            return base.negative() && n % 2 == 1 ? -size : size;
        }
        return squared(base, n);
    }
    [[nodiscard]] auto power(const Ball& base, const Expr& exponent) const -> Ball {
        const auto number = get_ref<ConstantNode>(exponent.node().value);
        if (number) {
            const auto& c = number->get().value;
            if (const auto n = get_ref<std::int64_t>(c); n && n->get() != std::numeric_limits<std::int64_t>::min()) {
                return whole_power(base, n->get());
            }
            if (const auto q = get_ref<std::pair<std::int64_t, std::int64_t>>(c)) {
                const auto [n, d] = q->get();
                if (d == 1 && n != std::numeric_limits<std::int64_t>::min()) {
                    return whole_power(base, n);
                }
                if (d == 2 && n > -kMaxSquared && n < kMaxSquared) {
                    return whole_power(root(base), n);
                }
            }
        }
        const Ball y = value(exponent);
        if (base.exact_zero() && y.has_sign() && !y.exact_zero()) {
            return y.negative() ? balls::fails(MathError::division_by_zero) : Ball{};
        }
        if (y.exact_zero()) {
            return base.exact_zero() ? balls::fails(MathError::undefined_value) : base.usable() ? whole(1) : base;
        }
        return positive(base, [&](const Ball& x) { return a_.exp(times(y, a_.log(x))); });
    }

    [[nodiscard]] auto arcsine(const Ball& x) const -> Ball { return a_.atan2(x, cofactor(x)); }
    [[nodiscard]] auto arccosine(const Ball& x) const -> Ball { return a_.atan2(cofactor(x), x); }
    // sqrt(1 - x^2) = sqrt((1 - x) (1 + x))
    [[nodiscard]] auto cofactor(const Ball& x) const -> Ball { return root(times(a_.subtract(whole(1), x), a_.add(whole(1), x))); }
    [[nodiscard]] auto arctangent(const Ball& x) const -> Ball { return a_.atan2(x, whole(1)); }
    [[nodiscard]] auto area_sine(const Ball& x) const -> Ball {
        if (!x.has_sign() || x.exact_zero()) {
            return x.usable() && !x.exact_zero() ? unknown() : x;
        }
        const Ball size = balls::magnitude(x);
        return balls::with_sign(a_.log(a_.add(size, a_.sqrt(a_.add(a_.square(size), whole(1))))), x.negative());
    }
    [[nodiscard]] auto area_cosine(const Ball& x) const -> Ball {
        const Ball below = a_.subtract(x, whole(1));
        const Ball both = times(root(below), root(a_.add(x, whole(1))));
        return below.exact_zero() ? Ball{} : logarithm(a_.add(x, both));
    }
    [[nodiscard]] auto area_tangent(const Ball& x) const -> Ball { return half(logarithm(a_.divide(a_.add(whole(1), x), a_.subtract(whole(1), x)))); }

    [[nodiscard]] auto call(const FunctionNode& n) const -> Ball {
        if (n.name == "atan2" && n.args.size() == 2) {
            const Ball y = value(n.args.front());
            const Ball x = value(n.args.back());
            return y.exact_zero() && x.exact_zero() ? balls::fails(MathError::domain_error) : a_.atan2(y, x);
        }
        if (n.args.size() != 1) {
            return balls::fails(MathError::not_implemented);
        }
        using Function = std::function<Ball(const Evaluator&, const Ball&)>;
        static const std::map<std::string, Function, std::less<>> known{
            {"exp", [](const Evaluator& v, const Ball& x) { return v.a_.exp(x); }},
            {"ln", [](const Evaluator& v, const Ball& x) { return v.logarithm(x); }},
            {"log", [](const Evaluator& v, const Ball& x) { return v.logarithm(x); }},
            {"log2", [](const Evaluator& v, const Ball& x) { return v.a_.divide(v.logarithm(x), v.a_.ln2()); }},
            {"log10", [](const Evaluator& v, const Ball& x) { return v.a_.divide(v.logarithm(x), v.a_.log(whole(10))); }},
            {"sqrt", [](const Evaluator& v, const Ball& x) { return v.root(x); }},
            {"abs", [](const Evaluator&, const Ball& x) { return balls::magnitude(x); }},
            {"sign", [](const Evaluator&, const Ball& x) { return !x.usable() ? x : !x.has_sign() ? unknown() : whole(x.exact_zero() ? 0 : x.negative() ? -1 : 1); }},
            {"sin", [](const Evaluator& v, const Ball& x) { return v.a_.sincos(x).sin; }},
            {"cos", [](const Evaluator& v, const Ball& x) { return v.a_.sincos(x).cos; }},
            {"tan", [](const Evaluator& v, const Ball& x) { const auto t = v.a_.sincos(x); return v.a_.divide(t.sin, t.cos); }},
            {"cot", [](const Evaluator& v, const Ball& x) { const auto t = v.a_.sincos(x); return v.a_.divide(t.cos, t.sin); }},
            {"sec", [](const Evaluator& v, const Ball& x) { return v.inverse(v.a_.sincos(x).cos); }},
            {"csc", [](const Evaluator& v, const Ball& x) { return v.inverse(v.a_.sincos(x).sin); }},
            {"sinh", [](const Evaluator& v, const Ball& x) { return v.a_.sinh(x); }},
            {"cosh", [](const Evaluator& v, const Ball& x) { return v.a_.cosh(x); }},
            {"tanh", [](const Evaluator& v, const Ball& x) { return v.a_.divide(v.a_.sinh(x), v.a_.cosh(x)); }},
            {"coth", [](const Evaluator& v, const Ball& x) { return v.a_.divide(v.a_.cosh(x), v.a_.sinh(x)); }},
            {"sech", [](const Evaluator& v, const Ball& x) { return v.inverse(v.a_.cosh(x)); }},
            {"csch", [](const Evaluator& v, const Ball& x) { return v.inverse(v.a_.sinh(x)); }},
            {"asin", [](const Evaluator& v, const Ball& x) { return v.arcsine(x); }},
            {"acos", [](const Evaluator& v, const Ball& x) { return v.arccosine(x); }},
            {"atan", [](const Evaluator& v, const Ball& x) { return v.arctangent(x); }},
            {"acot", [](const Evaluator& v, const Ball& x) { return v.a_.subtract(v.half(v.a_.pi()), v.arctangent(x)); }},
            {"asec", [](const Evaluator& v, const Ball& x) { return v.arccosine(v.inverse(x)); }},
            {"acsc", [](const Evaluator& v, const Ball& x) { return v.arcsine(v.inverse(x)); }},
            {"asinh", [](const Evaluator& v, const Ball& x) { return v.area_sine(x); }},
            {"acosh", [](const Evaluator& v, const Ball& x) { return v.area_cosine(x); }},
            {"atanh", [](const Evaluator& v, const Ball& x) { return v.area_tangent(x); }},
            {"acoth", [](const Evaluator& v, const Ball& x) { return v.area_tangent(v.inverse(x)); }},
            {"asech", [](const Evaluator& v, const Ball& x) { return v.area_cosine(v.inverse(x)); }},
            {"acsch", [](const Evaluator& v, const Ball& x) { return v.area_sine(v.inverse(x)); }},
        };
        const auto f = known.find(n.name);
        if (f == known.end()) {
            return balls::fails(MathError::not_implemented);
        }
        const Ball x = value(n.args.front());
        return x.usable() ? f->second(*this, x) : x;
    }

    std::reference_wrapper<const RationalPoint> at_;
    Arithmetic a_;
    std::map<std::string, Ball, std::less<>> ranges_;
};

auto usable_or_error(Ball value) -> Result<Ball> {
    return value.usable() ? Result<Ball>{std::move(value)} : make_error<Ball>(value.failure.value_or(MathError::not_converged));
}

// An upper bound of q > 0.
auto radius_above(const BigRational& q) -> balls::Radius {
    const std::int64_t shift = 30 - (q.numerator().bit_length() - q.denominator().bit_length());
    const auto power = [](std::int64_t k) { return BigInt::from_i64(1).shifted_left(static_cast<std::uint64_t>(std::max<std::int64_t>(k, 0))); };
    const std::uint64_t m = q.numerator().multiply(power(shift)).divide(q.denominator().multiply(power(-shift))).transform([](const BigInt& v) { return v.to_u64().value_or(0); }).value_or(0);
    return {.m = m + 1, .e = -shift};
}

}  // namespace

auto evaluate_ball(const Expr& e, const RationalPoint& at, std::int64_t bits) -> Result<balls::Ball> {
    if (bits > kMaxBallBits || e.size() > kMaxBallNodes) {
        return make_error<Ball>(MathError::not_implemented);
    }
    return usable_or_error(Evaluator(at, bits).value(e));
}

auto evaluate_over(const Expr& e, const std::string& symbol, const BigRational& lower, const BigRational& upper, std::int64_t bits) -> Result<balls::Ball> {
    if (upper < lower) {
        return make_error<Ball>(MathError::domain_error);
    }
    if (bits > kMaxBallBits || e.size() > kMaxBallNodes) {
        return make_error<Ball>(MathError::not_implemented);
    }
    const BigRational half = BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(BigRational{});
    const BigRational middle = lower.add(upper).multiply(half);
    const BigRational reach = upper.subtract(lower).multiply(half);
    const Ball centre = Arithmetic(bits).divide(whole(middle.numerator()), whole(middle.denominator()));
    const Ball range = reach.is_zero() ? centre : balls::widened(centre, radius_above(reach));
    return usable_or_error(Evaluator({}, bits, {{symbol, range}}).value(e));
}

auto separate_from_zero(const Expr& e, const RationalPoint& at, std::int64_t max_bits) -> Result<Separation> {
    auto last = make_error<Separation>(MathError::not_converged);
    for (std::int64_t bits = 64; bits <= std::min(max_bits, kMaxBallBits); bits *= 2) {
        const auto step = evaluate_ball(e, at, bits).and_then([&](const Ball& x) {
            return balls::to_bigfloat(x).transform([&](const balls::Bounded& b) {
                // 2^top bounds the middle and the radius.
                const std::int64_t top = std::max(x.top(), x.r.top()) + 1;
                const double middle = b.middle.to_double();
                return Separation{.sign = x.exact_zero() || !x.has_sign() ? 0 : x.negative() ? -1 : 1,
                                  .exact = x.exact_zero(),
                                  .zero_bits = x.exact_zero() ? max_bits : std::max<std::int64_t>(-top, 0),
                                  .bits = bits,
                                  .value = middle,
                                  .radius = b.radius.is_zero() && b.middle == BigFloat::from_double(middle, 53) ? 0.0 : (b.radius.to_double() + std::abs(middle) * 0x1p-52 + std::numeric_limits<double>::denorm_min()) * (1 + 0x1p-50)};
            });
        });
        if (step == std::unexpected(MathError::not_converged)) {
            continue;  // nothing is known yet
        }
        if (step.transform([](const Separation& s) { return s.sign != 0 || s.exact; }).value_or(true)) {
            return step;
        }
        last = step;
    }
    return last;
}

}  // namespace nimblecas
