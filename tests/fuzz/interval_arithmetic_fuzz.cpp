// Fuzz tests for nimblecas.interval_arithmetic (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Inclusion: for numbers drawn from the arguments, the result computed with 300 bits lies in the interval.
// The elementary functions are summed from their series in this file, so the reference is independent.

import std;
import nimblecas.bigfloat;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.doubledouble;
import nimblecas.fuzz;
import nimblecas.interval_arithmetic;

using namespace nimblecas;

namespace {

constexpr std::int64_t kBits = 300;
using Exact = Result<BigFloat>;

auto exact(double x) -> Exact { return BigFloat::from_double(x, kBits); }
auto add(const Exact& a, const Exact& b) -> Exact {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p), kBits); });
}
auto subtract(const Exact& a, const Exact& b) -> Exact {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).subtract(std::get<1>(p), kBits); });
}
auto multiply(const Exact& a, const Exact& b) -> Exact {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p), kBits); });
}
auto divide(const Exact& a, const Exact& b) -> Exact {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).divide(std::get<1>(p), kBits); });
}

auto within(const RealEnclosure& x, const Exact& value, std::string_view what) -> fuzz::Verdict {
    const auto low = exact(x.lower());
    const auto high = exact(x.upper());
    if (!value || (std::isfinite(x.lower()) && (!low || *value < *low)) ||
        (std::isfinite(x.upper()) && (!high || *value > *high))) {
        return std::format("{}: {} is outside [{}, {}]", what, value ? value->to_double() : 0.0, x.lower(), x.upper());
    }
    return fuzz::pass();
}
// A number of the interval, at the fraction t.
auto member(const RealEnclosure& x, double t) -> double {
    return std::clamp(x.lower() + t * (x.upper() - x.lower()), x.lower(), x.upper());
}

auto four_operations(double a, double wa, double b, double wb, double t) -> fuzz::Verdict {
    const RealEnclosure x{a, a + wa * std::abs(a)};
    const RealEnclosure y{b, b + wb * std::abs(b)};
    const double u = member(x, t);
    const double v = member(y, 1.0 - t);
    for (const auto& bad : {within(x + y, add(exact(u), exact(v)), "sum"), within(x - y, subtract(exact(u), exact(v)), "difference"),
                            within(x * y, multiply(exact(u), exact(v)), "product"),
                            v == 0.0 ? fuzz::pass() : within(x / y, divide(exact(u), exact(v)), "quotient"),
                            within(enclose_square(x), multiply(exact(u), exact(u)), "square"),
                            u < 0.0 ? fuzz::pass()
                                    : within(enclose_sqrt(x), exact(u).and_then([](const BigFloat& z) { return z.sqrt(kBits); }), "sqrt")}) {
        if (bad) {
            return bad;
        }
    }
    // Rounding costs one unit in the last place at each end.
    const RealEnclosure point = RealEnclosure{u} * v;
    return point.is_finite() && point.width() > 0.0 && std::nextafter(point.lower(), point.upper()) != point.upper()
               ? fuzz::Verdict{"the product of two numbers is wider than it has to be"}
               : fuzz::pass();
}
auto power(double a, double wa, std::int64_t exponent, double t) -> fuzz::Verdict {
    const RealEnclosure x{a, a + wa};
    const double u = member(x, t);
    if (u == 0.0 && exponent < 0) {
        return fuzz::skip();
    }
    Exact expected = exact(1.0);
    for (std::int64_t i = 0; i < std::abs(exponent); ++i) {
        expected = multiply(expected, exact(u));
    }
    return within(enclose_power(x, static_cast<int>(exponent)), exponent < 0 ? divide(exact(1.0), expected) : expected, "power");
}

// The sums of x^k / k! over all k, the odd and the even ones, the last two with alternating signs, to 30 digits
// of the largest term.
struct Series {
    DoubleDouble exponential = DoubleDouble::from_double(0.0);
    DoubleDouble sine = DoubleDouble::from_double(0.0);
    DoubleDouble cosine = DoubleDouble::from_double(0.0);
};
auto series(double x) -> Result<Series> {
    Series total;
    DoubleDouble term = DoubleDouble::from_double(1.0);
    for (int k = 0; k < 160; ++k) {
        total.exponential = total.exponential.add(term);
        DoubleDouble& part = k % 2 == 1 ? total.sine : total.cosine;
        part = k % 4 < 2 ? part.add(term) : part.subtract(term);
        const auto next = term.multiply(DoubleDouble::from_double(x)).divide(DoubleDouble::from_double(k + 1.0));
        if (!next) {
            return next.transform([&](const auto&) { return total; });
        }
        term = *next;
    }
    return total;
}
auto exponential(double x) -> Result<DoubleDouble> {
    return series(std::abs(x)).and_then([x](const Series& s) {
        return x < 0.0 ? DoubleDouble::from_double(1.0).divide(s.exponential) : Result<DoubleDouble>{s.exponential};
    });
}
auto tangent(double x) -> Result<DoubleDouble> {
    return series(x).and_then([](const Series& s) { return s.sine.divide(s.cosine); });
}
auto surrounds(const Result<DoubleDouble>& low, double value, const Result<DoubleDouble>& high) -> bool {
    const auto v = DoubleDouble::from_double(value);
    return low && high && *low <= v && v <= *high;
}
auto elementary(double a, double width, double t) -> fuzz::Verdict {
    const RealEnclosure x{a, a + width};
    const double u = member(x, t);
    const auto holds = [](const RealEnclosure& e, const Result<DoubleDouble>& value) {
        return value && DoubleDouble::from_double(e.lower()) <= *value && *value <= DoubleDouble::from_double(e.upper());
    };
    const auto s = series(u);
    if (!holds(enclose_exp(x), exponential(u)) || !s || !holds(enclose_sin(x), s->sine) || !holds(enclose_cos(x), s->cosine)) {
        return "exp, sin or cos";
    }
    // Of the inverse functions the ends are checked: exp(low) <= y <= exp(high), and the same with the tangent.
    const double y = std::exp(u);
    const auto log = enclose_log(y);
    const auto angle = enclose_atan(u);
    if (!surrounds(exponential(log.lower()), y, exponential(log.upper())) ||
        !surrounds(tangent(angle.lower()), u, tangent(angle.upper()))) {
        return "log or atan";
    }
    return enclose_log({y, y * (1.0 + width)}).contains(log.middle()) && enclose_atan(x).contains(angle.middle())
               ? fuzz::pass()
               : fuzz::Verdict{"an inverse function over an interval"};
}

// The gradient of an expression with every operation holds the difference quotient: by the mean value
// theorem f(b) - f(a) lies in gradient * (b - a).
auto mean_value(double a, double b, double wa, double wb) -> fuzz::Verdict {
    const auto f = [](const EnclosedJet& x, const EnclosedJet& y) {
        return enclose_sin(x * y) * enclose_exp(-enclose_square(x)) + enclose_atan(x - 2.0 * y) / (enclose_square(y) + 1.0) -
               enclose_log(enclose_square(x) + 1.0) * enclose_cos(y) + enclose_sqrt(enclose_power(y, 4) + 2.0) * enclose_power(x, 3);
    };
    const RealEnclosure x{a, a + wa};
    const RealEnclosure y{b, b + wb};
    const auto box = f(EnclosedJet::variable(x, 0, 2), EnclosedJet::variable(y, 1, 2));
    const auto from = f({x.lower()}, {y.lower()}).value;
    const auto to = f({x.upper()}, {y.upper()}).value;
    const auto change = box.gradient.at(0) * (RealEnclosure{x.upper()} - x.lower()) +
                        box.gradient.at(1) * (RealEnclosure{y.upper()} - y.lower());
    if (!box.value.contains(from.middle()) || !box.value.contains(to.middle())) {
        return "a value is outside";
    }
    return common_part(change, to - from) ? fuzz::pass() : fuzz::Verdict{"the gradient does not explain the change"};
}
auto sets(double a, double b, double c, double d, double point) -> fuzz::Verdict {
    const RealEnclosure x{a, b};
    const RealEnclosure y{c, d};
    const bool both = x.contains(point) && y.contains(point);
    const bool any = x.contains(point) || y.contains(point);
    const auto common = common_part(x, y);
    const auto united = disjoint_union({x, y});
    const bool sorted = united.size() == 1 || united.front().upper() < united.back().lower();
    // An interval lies strictly inside another when it reaches neither end; no member exceeds the magnitude.
    const bool inside = y.contains_inside(x) == (y.lower() < x.lower() && x.upper() < y.upper());
    if (!inside || (x.contains(point) && std::abs(point) > x.magnitude())) {
        return "inside or magnitude";
    }
    const bool right = both == (common && common->contains(point)) && (!any || joined(x, y).contains(point)) && sorted &&
                       any == std::ranges::any_of(united, [&](const auto& part) { return part.contains(point); });
    return right ? fuzz::pass() : fuzz::Verdict{"membership"};
}
// Any ends: nothing is NaN, and the ends are in order.
auto contract(double a, double b, double c, std::int64_t exponent) -> fuzz::Verdict {
    const RealEnclosure x{a, b};
    const RealEnclosure y{c};
    const int n = static_cast<int>(exponent);
    for (const auto& z : {x, y, x + y, x - y, x * y, x / y, y / x, enclose_square(x), enclose_power(x, n), enclose_sqrt(x),
                          enclose_exp(x), enclose_log(x), enclose_sin(x), enclose_cos(x), enclose_atan(x), joined(x, y),
                          RealEnclosure::around(a), RealEnclosure::whole()}) {
        if (!(z.lower() <= z.upper()) || !std::isfinite(z.middle()) || !z.contains(z.middle()) || !(z.width() >= 0.0)) {
            return std::format("[{}, {}]", z.lower(), z.upper());
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    using fuzz::any_real;
    using fuzz::integers;
    using fuzz::magnitudes;
    using fuzz::reals;
    return fuzz::Suite("fuzz: nimblecas.interval_arithmetic", 300)
        .law("four_operations", four_operations, magnitudes(-100.0, 100.0), reals(0.0, 2.0), magnitudes(-100.0, 100.0), reals(0.0, 2.0), reals(0.0, 1.0))
        .law("four_operations_near", four_operations, reals(-3.0, 3.0), reals(0.0, 1e-15), reals(-3.0, 3.0), reals(0.0, 1e-15), reals(0.0, 1.0))
        .law("enclose_power", power, reals(-5.0, 5.0), reals(0.0, 3.0), integers(-30, 30), reals(0.0, 1.0))
        .law("elementary", elementary, reals(-20.0, 20.0), reals(0.0, 3.0), reals(0.0, 1.0))
        .law("jets", mean_value, reals(-2.0, 2.0), reals(-2.0, 2.0), reals(0.0, 0.5), reals(0.0, 0.5))
        .law("sets", sets, reals(-3.0, 3.0), reals(-3.0, 3.0), reals(-3.0, 3.0), reals(-3.0, 3.0), reals(-3.0, 3.0))
        .law("contract", contract, any_real(), any_real(), any_real(), integers(std::numeric_limits<int>::min(), std::numeric_limits<int>::max()))
        .excluded("enclose_square", "laws jets and contract")
        .excluded("enclose_power", "law of this name")
        .excluded("enclose_sqrt", "laws jets and contract")
        .excluded("enclose_exp", "laws elementary and jets")
        .excluded("enclose_log", "laws elementary and jets")
        .excluded("enclose_sin", "laws elementary and jets")
        .excluded("enclose_cos", "laws elementary and jets")
        .excluded("enclose_atan", "laws elementary and jets")
        .excluded("common_part", "laws sets and jets")
        .excluded("joined", "laws sets and contract")
        .excluded("disjoint_union", "law sets")
        .run();
}
