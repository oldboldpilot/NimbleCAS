// Fuzz tests for nimblecas.doubledouble.
// @author Olumuyiwa Oluwasanmi
//
// The error-free transforms are checked exactly and the double-double operations to their
// ~106 bits, both against binary floating point wide enough to hold any double. The batched
// kernels must agree bit for bit with their scalar twins.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigfloat;
import nimblecas.doubledouble;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

// Wide enough that the sum of any two doubles is exact.
constexpr std::int64_t kWide = 2400;

[[nodiscard]] auto big(double d) -> Result<BigFloat> { return BigFloat::from_double(d, kWide); }
[[nodiscard]] auto big(const DoubleDouble& x) -> Result<BigFloat> {
    return zip_results(big(x.hi), big(x.lo)).and_then(unpacked([](const BigFloat& high, const BigFloat& low) { return high.add(low, kWide); }));
}
// (got - want) / want as a double; |got| when want is zero.
[[nodiscard]] auto off(const BigFloat& got, const BigFloat& want) -> double {
    return got.subtract(want, kWide).transform([&](const auto& gap) -> double {
        if (want.sign() == 0) {
            return std::abs(gap.to_double());
        }
        return gap.divide(want, 100).transform([&](const auto& value) -> double { return std::abs(value.to_double()); }).value_or(std::numeric_limits<double>::infinity());
    }).value_or(std::numeric_limits<double>::infinity());
}

auto transforms(double a, double b) -> fuzz::Verdict {
    const auto big_result = big(a);
    const auto big_result_2 = big(b);
    if (!big_result || !big_result_2) { return "big gives an error"; }
    const auto add_result = big_result->add(*big_result_2, kWide);
    if (!add_result) { return "add gives an error"; }
    const auto big_result_3 = big(two_sum(a, b));
    if (!big_result_3) { return "big gives an error"; }
    if (!(off(*big_result_3, *add_result) == 0.0)) {
        return "two_sum is not exact";
    }
    const bool ordered = std::abs(a) >= std::abs(b);
    if (ordered && !(quick_two_sum(a, b) == two_sum(a, b))) {
        return "quick_two_sum differs from two_sum";
    }
    const auto big_result_4 = big(a);
    const auto big_result_5 = big(b);
    if (!big_result_4 || !big_result_5) { return "big gives an error"; }
    const auto multiply_result = big_result_4->multiply(*big_result_5, kWide);
    if (!multiply_result) { return "multiply gives an error"; }
    const auto big_result_6 = big(two_prod(a, b));
    if (!big_result_6) { return "big gives an error"; }
    if (!(off(*big_result_6, *multiply_result) == 0.0)) {
        return "two_prod is not exact";
    }
    return fuzz::pass();
}

auto field(double a, double a2, double b, double b2) -> fuzz::Verdict {
    const DoubleDouble x = two_sum(a, a * 1e-17 * a2);
    const DoubleDouble y = two_sum(b, b * 1e-17 * b2);
    const auto u = big(x);
    const auto v = big(y);
    if (!u || !v) { return "big gives an error"; }
    constexpr double eps = 1e-30;
    const auto add_result = u->add(*v, kWide);
    if (!add_result) { return "add gives an error"; }
    const auto big_result = big(x.add(y));
    if (!big_result) { return "big gives an error"; }
    if (off(*big_result, *add_result) > eps) {
        return "sum, difference or product";
    }
    const auto subtract_result = u->subtract(*v, kWide);
    if (!subtract_result) { return "subtract gives an error"; }
    const auto big_result_2 = big(x.subtract(y));
    if (!big_result_2) { return "big gives an error"; }
    if (off(*big_result_2, *subtract_result) > eps) {
        return "sum, difference or product";
    }
    const auto multiply_result = u->multiply(*v, kWide);
    if (!multiply_result) { return "multiply gives an error"; }
    const auto big_result_3 = big(x.multiply(y));
    if (!big_result_3) { return "big gives an error"; }
    if (off(*big_result_3, *multiply_result) > eps) {
        return "sum, difference or product";
    }
    const auto q = x.divide(y);
    if (!q) {
        return "quotient";
    }
    const auto big_result_4 = big(*q);
    if (!big_result_4) { return "big gives an error"; }
    const auto multiply_result_2 = big_result_4->multiply(*v, kWide);
    if (!multiply_result_2) { return "multiply gives an error"; }
    if (off(*multiply_result_2, *u) > eps) {
        return "quotient";
    }
    const DoubleDouble positive = a < 0 ? x.negate() : x;
    const auto root = positive.sqrt();
    if (!root) {
        return "square root";
    }
    const auto big_result_5 = big(*root);
    if (!big_result_5) { return "big gives an error"; }
    const auto multiply_result_3 = big_result_5->multiply(*big_result_5, kWide);
    if (!multiply_result_3) { return "multiply gives an error"; }
    const auto big_result_6 = big(positive);
    if (!big_result_6) { return "big gives an error"; }
    if (off(*multiply_result_3, *big_result_6) > eps) {
        return "square root";
    }
    return fuzz::pass();
}

// The digits read back are the number, also at the ends of the range of a double.
auto printed(double a, double a2) -> fuzz::Verdict {
    const DoubleDouble x = two_sum(a, a * 1e-17 * a2);
    const std::string text = x.to_string(31);
    const auto back = BigFloat::from_string(text, 400);
    // Below 1e-290 the low part is subnormal and holds fewer digits.
    const double allowed = std::abs(a) > 1e-290 ? 1e-28 : std::abs(a) > 1e-305 ? 1e-14 : 0.3;
    if (!back) {
        return std::format("{} for {:.17g}", text, a);
    }
    const auto big_result = big(x);
    if (!big_result) { return "big gives an error"; }
    if (off(*back, *big_result) > allowed) {
        return std::format("{} for {:.17g}", text, a);
    }
    return fuzz::pass();
}

[[nodiscard]] auto bits(const DoubleDouble& x) -> std::pair<std::uint64_t, std::uint64_t> {
    return {std::bit_cast<std::uint64_t>(x.hi), std::bit_cast<std::uint64_t>(x.lo)};
}

auto kernels(const std::vector<double>& a, const std::vector<double>& b, double x)
    -> fuzz::Verdict {
    if (bits(dd_sum(a)) != bits(dd_sum_scalar(a)) ||
        bits(dd_dot(a, b)) != bits(dd_dot_scalar(a, b)) ||
        bits(dd_poly_eval(a, x)) != bits(dd_poly_eval_scalar(a, x))) {
        return "the batched kernel differs from the scalar one";
    }
    auto sum = big(0.0);
    auto dot = big(0.0);
    auto poly = big(0.0);
    auto power = big(1.0);
    if (!sum || !dot || !poly || !power) { return "big gives an error"; }
    for (std::size_t i = 0; i < a.size(); ++i) {
        const auto big_result = big(a.at(i));
        if (!big_result) { return "big gives an error"; }
        const auto add_result = sum->add(*big_result, kWide);
        if (!add_result) { return "add gives an error"; }
        *sum = *add_result;
        if (i < b.size()) {
            const auto big_result_2 = big(a.at(i));
            const auto big_result_3 = big(b.at(i));
            if (!big_result_2 || !big_result_3) { return "big gives an error"; }
            const auto multiply_result = big_result_2->multiply(*big_result_3, kWide).and_then([&](const auto& value) { return dot->add(value, kWide); });
            if (!multiply_result) { return "multiply gives an error"; }
            *dot = *multiply_result;
        }
        const auto big_result_4 = big(a.at(i));
        if (!big_result_4) { return "big gives an error"; }
        const auto multiply_result_2 = big_result_4->multiply(*power, kWide).and_then([&](const auto& value) { return poly->add(value, kWide); });
        if (!multiply_result_2) { return "multiply gives an error"; }
        *poly = *multiply_result_2;
        const auto big_result_5 = big(x);
        if (!big_result_5) { return "big gives an error"; }
        const auto multiply_result_3 = power->multiply(*big_result_5, kWide);
        if (!multiply_result_3) { return "multiply gives an error"; }
        *power = *multiply_result_3;
    }
    // Small integers and halves: every partial sum fits in 106 bits.
    const auto big_result_6 = big(dd_sum(a));
    if (!big_result_6) { return "big gives an error"; }
    if (off(*big_result_6, *sum) > 1e-30) {
        return "sum or dot product";
    }
    const auto big_result_7 = big(dd_dot(a, b));
    if (!big_result_7) { return "big gives an error"; }
    if (off(*big_result_7, *dot) > 1e-30) {
        return "sum or dot product";
    }
    if (a.size() <= 8) {
        const auto big_result_8 = big(dd_poly_eval(a, x));
        if (!big_result_8) { return "big gives an error"; }
        if (off(*big_result_8, *poly) > 1e-27) {
            return "polynomial value";
        }
    }
    return fuzz::pass();
}

[[nodiscard]] auto pair_of(double hi) -> DoubleDouble { return DoubleDouble::from_double(hi); }

}  // namespace

auto main() -> int {
    const auto moderate = fuzz::magnitudes(-100.0, 100.0, true);
    const auto ends = fuzz::mixed(fuzz::magnitudes(-323.0, 308.0, true),
                                  fuzz::one_of(std::vector<double>{
                                      5e-324, 2.5e-310, 1e308, std::numeric_limits<double>::max(),
                                      -std::numeric_limits<double>::max(), 1.0, 10.0, 9.999}),
                                  0.3);
    const auto parts = fuzz::reals(-4.0, 4.0);
    const auto small = fuzz::mapped(fuzz::integers(-40, 40), [](std::int64_t v) {
        return static_cast<double>(v) / 2.0;
    });
    const auto lists = fuzz::vectors_of(small, 0, 23);
    const auto wild = fuzz::mapped(fuzz::any_real(), pair_of);
    const auto digits = fuzz::one_of(std::vector<std::int64_t>{
        std::numeric_limits<int>::min(), -1, 0, 1, 2, 31, 101,
        std::numeric_limits<int>::max()});
    const auto coefficients = fuzz::vectors_of(fuzz::any_real(), 0, 9);

    return fuzz::Suite("fuzz: nimblecas.doubledouble", 1000)
        .function("two_sum", [](double a, double b) { std::ignore = two_sum(a, b); return true; },
                  fuzz::any_real(), fuzz::any_real())
        .function("quick_two_sum", [](double a, double b) { std::ignore = quick_two_sum(a, b); return true; },
                  fuzz::any_real(), fuzz::any_real())
        .function("two_prod", [](double a, double b) { std::ignore = two_prod(a, b); return true; },
                  fuzz::any_real(), fuzz::any_real())
        .function("dd_sum", [](const std::vector<double>& a) { std::ignore = dd_sum(a); return true; },
                  coefficients)
        .function("dd_sum_scalar",
                  [](const std::vector<double>& a) { std::ignore = dd_sum_scalar(a); return true; },
                  coefficients)
        .function("dd_dot",
                  [](const std::vector<double>& a, const std::vector<double>& b) {
                      std::ignore = dd_dot(a, b); return true;
                  },
                  coefficients, coefficients)
        .function("dd_dot_scalar",
                  [](const std::vector<double>& a, const std::vector<double>& b) {
                      std::ignore = dd_dot_scalar(a, b); return true;
                  },
                  coefficients, coefficients)
        .function("dd_poly_eval",
                  [](const std::vector<double>& a, double x) { std::ignore = dd_poly_eval(a, x); return true; },
                  coefficients, fuzz::any_real())
        .function("dd_poly_eval_scalar",
                  [](const std::vector<double>& a, double x) {
                      std::ignore = dd_poly_eval_scalar(a, x); return true;
                  },
                  coefficients, fuzz::any_real())
        .function("batched_backend", [](std::int64_t) { std::ignore = batched_backend(); return true; },
                  fuzz::integers(0, 1))
        .function("DoubleDouble::from_double",
                  [](double d) { std::ignore = DoubleDouble::from_double(d); return true; },
                  fuzz::any_real())
        .function("DoubleDouble::to_double",
                  [](const DoubleDouble& x) { std::ignore = x.to_double(); return true; }, wild)
        .function("DoubleDouble::is_zero",
                  [](const DoubleDouble& x) { std::ignore = x.is_zero(); return true; }, wild)
        .function("DoubleDouble::negate",
                  [](const DoubleDouble& x) { std::ignore = x.negate(); return true; }, wild)
        .function("DoubleDouble::add",
                  [](const DoubleDouble& x, const DoubleDouble& y) { std::ignore = x.add(y); return true; },
                  wild, wild)
        .function("DoubleDouble::subtract",
                  [](const DoubleDouble& x, const DoubleDouble& y) { std::ignore = x.subtract(y); return true; },
                  wild, wild)
        .function("DoubleDouble::multiply",
                  [](const DoubleDouble& x, const DoubleDouble& y) { std::ignore = x.multiply(y); return true; },
                  wild, wild)
        .function("DoubleDouble::divide",
                  [](const DoubleDouble& x, const DoubleDouble& y) -> Result<double> {
                      return x.divide(y).transform(
                          [](const DoubleDouble& q) { return q.hi + q.lo; });
                  },
                  wild, wild)
        .function("DoubleDouble::sqrt",
                  [](const DoubleDouble& x) -> Result<double> {
                      return x.sqrt().transform([](const DoubleDouble& q) { return q.hi + q.lo; });
                  },
                  wild)
        .function("DoubleDouble::to_string",
                  [](const DoubleDouble& x, std::int64_t n) {
                      std::ignore = x.to_string(static_cast<int>(n)); return true;
                  },
                  wild, digits)
        .law("transforms", transforms, moderate, moderate)
        .law("field", field, moderate, parts, moderate, parts)
        .law("printed", printed, ends, parts)
        .law("kernels", kernels, lists, lists, small)
        .run();
}
