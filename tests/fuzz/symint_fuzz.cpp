// Fuzz tests for nimblecas.symint (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are numerical: the antiderivative's difference quotient must be the integrand,
// and a definite integral must agree with tanh-sinh quadrature done here. A pole between the
// limits must be refused.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.rational;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.symint;

using namespace nimblecas;

namespace {

using Complex = std::complex<double>;

auto value(const Expr& e, double x) -> std::optional<Complex> {
    return std::visit(
        [&](const auto& n) -> std::optional<Complex> {
            using Node = std::remove_cvref_t<decltype(n)>;
            if constexpr (std::same_as<Node, ConstantNode>) {
                return std::visit(
                    [](const auto& v) -> Complex {
                        if constexpr (requires { v.first; }) {
                            return static_cast<double>(v.first) / static_cast<double>(v.second);
                        } else {
                            return static_cast<double>(v);
                        }
                    },
                    n.value);
            } else if constexpr (requires { n.terms; }) {
                Complex sum{};
                for (const Expr& t : n.terms) {
                    const auto v = value(t, x);
                    if (!v) {
                        return std::nullopt;
                    }
                    sum += *v;
                }
                return sum;
            } else if constexpr (requires { n.factors; }) {
                Complex product{1.0};
                for (const Expr& t : n.factors) {
                    const auto v = value(t, x);
                    if (!v) {
                        return std::nullopt;
                    }
                    product *= *v;
                }
                return product;
            } else if constexpr (requires { n.base; n.exponent; }) {
                const auto base = value(n.base, x);
                const auto exponent = value(n.exponent, x);
                if (!base || !exponent) {
                    return std::nullopt;
                }
                if (std::abs(*base) == 0.0) {
                    return exponent->real() > 0 ? std::optional{Complex{}} : std::nullopt;
                }
                // Integer powers by the library's integer overload keep real values real.
                if (exponent->imag() == 0.0 && exponent->real() == std::floor(exponent->real()) &&
                    std::abs(exponent->real()) < 64) {
                    return std::pow(*base, static_cast<int>(exponent->real()));
                }
                return std::pow(*base, *exponent);
            } else if constexpr (requires { n.args; }) {
                if (n.args.size() != 1) {
                    return std::nullopt;
                }
                const auto a = value(n.args.front(), x);
                if (!a) {
                    return std::nullopt;
                }
                if (n.name == "exp") {
                    return std::exp(*a);
                }
                if (n.name == "ln") {
                    return std::log(*a);
                }
                if (n.name == "sin") {
                    return std::sin(*a);
                }
                if (n.name == "cos") {
                    return std::cos(*a);
                }
                if (n.name == "sinh") {
                    return std::sinh(*a);
                }
                if (n.name == "cosh") {
                    return std::cosh(*a);
                }
                if (n.name == "atan") {
                    return std::atan(*a);
                }
                if (n.name == "asin") {
                    return std::asin(*a);
                }
                return std::nullopt;
            } else {
                return Complex{x};  // the one symbol
            }
        },
        e.node().value);
}

auto finite(const std::optional<Complex>& v) -> bool {
    return v && std::isfinite(v->real()) && std::isfinite(v->imag()) && std::abs(*v) < 1e9;
}

struct Integrand {
    Expr f;
    std::vector<double> poles;  // points it must not be integrated across
};

auto number(std::int64_t v) -> Expr { return Expr::integer(v); }

// One term of the supported class, chosen and filled in by the codes.
auto term(std::int64_t kind, std::int64_t a, std::int64_t b, std::int64_t n) -> Integrand {
    const Expr x = Expr::symbol("x");
    if (a == 0) {
        a = 1;
    }
    const Expr line = Expr::sum({Expr::product({number(a), x}), number(b)});
    const double zero = -static_cast<double>(b) / static_cast<double>(a);
    switch (kind) {
        case 0:
            return {Expr::power(x, number(std::abs(n))), {}};
        case 1:
            return {Expr::power(line, number(n)),
                    n < 0 ? std::vector<double>{zero} : std::vector<double>{}};
        case 2:
            return {Expr::power(line, *Expr::rational(2 * n + 1, 2)), {}};
        case 3:
            return {Expr::power(Expr::sum({Expr::power(x, number(2)), number(a * a)}), number(-1)),
                    {}};
        case 4:
            return {Expr::power(Expr::sum({number(a * a),
                                           Expr::product({number(-1), Expr::power(x, number(2))})}),
                                *Expr::rational(-1, 2)),
                    {}};
        case 5: {
            const std::array<std::string, 5> names{"exp", "sin", "cos", "sinh", "cosh"};
            return {Expr::apply(names.at(static_cast<std::size_t>(std::abs(n)) % names.size()),
                                {line}),
                    {}};
        }
        case 6:  // (x + n) / ((x - b) (x - a - b))
            return {Expr::product(
                        {Expr::sum({x, number(n)}),
                         Expr::power(Expr::sum({x, number(-b)}), number(-1)),
                         Expr::power(Expr::sum({x, number(-a - b)}), number(-1))}),
                    {static_cast<double>(b), static_cast<double>(a + b)}};
        default:
            return {number(n), {}};
    }
}

auto integrand(const std::vector<std::int64_t>& codes, std::int64_t scale) -> Integrand {
    std::vector<Expr> parts;
    std::vector<double> poles;
    for (std::span<const std::int64_t> rest{codes}; rest.size() >= 4; rest = rest.subspan(4)) {
        auto it = rest.begin();
        const std::int64_t kind = *it++ % 8;
        const std::int64_t a = *it++ % 7 - 3;
        const std::int64_t b = *it++ % 7 - 3;
        const std::int64_t n = *it % 7 - 3;
        Integrand one = term(kind, a, b, n);
        parts.push_back(one.f);
        poles.append_range(one.poles);
    }
    if (parts.empty()) {
        return {number(scale), {}};
    }
    Expr sum = parts.size() == 1 ? parts.front() : Expr::sum(std::move(parts));
    return {scale == 1 ? sum : Expr::product({number(scale), sum}), poles};
}

auto derivative(const std::vector<std::int64_t>& codes, std::int64_t scale, double at)
    -> fuzz::Verdict {
    const Integrand in = integrand(codes, scale);
    const auto primitive = integrate(in.f, "x");
    if (!primitive) {
        return primitive == std::unexpected(MathError::not_implemented) ||
                       primitive == std::unexpected(MathError::overflow)
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("{} for {}", to_string_view(primitive.error()),
                                               in.f.to_string())};
    }
    constexpr double h = 1e-5;
    if (std::ranges::any_of(in.poles, [&](double p) { return std::abs(p - at) < 0.05; })) {
        return fuzz::skip();
    }
    const auto f = value(in.f, at);
    const auto above = value(*primitive, at + h);
    const auto below = value(*primitive, at - h);
    if (!finite(f) || !finite(above) || !finite(below) || std::abs(f->imag()) > 1e-9) {
        return fuzz::skip();
    }
    // Across a branch cut of the logarithm only the real part is meaningful.
    const double slope = (above->real() - below->real()) / (2 * h);
    return std::abs(slope - f->real()) <= 1e-4 * (1 + std::abs(f->real()))
               ? fuzz::pass()
               : fuzz::Verdict{std::format("d/dx {} is not {} at {}", primitive->to_string(),
                                           in.f.to_string(), at)};
}

auto quadrature(const Expr& f, double lo, double hi) -> std::optional<double> {
    constexpr double step = 1.0 / 64;
    const double mid = (lo + hi) / 2;
    const double half = (hi - lo) / 2;
    double sum = 0;
    for (int k = -256; k <= 256; ++k) {
        const double t = step * k;
        const double u = std::numbers::pi / 2 * std::sinh(t);
        const double x = mid + half * std::tanh(u);
        if (x <= lo || x >= hi) {
            continue;
        }
        const auto v = value(f, x);
        if (!v || !std::isfinite(v->real()) || std::abs(v->imag()) > 1e-9) {
            return std::nullopt;
        }
        const double c = std::cosh(u);
        sum += v->real() * half * std::numbers::pi / 2 * std::cosh(t) / (c * c) * step;
    }
    return sum;
}

auto definite(const std::vector<std::int64_t>& codes, std::int64_t scale, const Rational& a,
              const Rational& b) -> fuzz::Verdict {
    const Integrand in = integrand(codes, scale);
    const auto limit = [](const Rational& r) {
        return r.is_integer() ? Expr::integer(r.numerator())
                              : *Expr::rational(r.numerator(), r.denominator());
    };
    const auto real = [](const Rational& r) {
        return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
    };
    const double lo = std::min(real(a), real(b));
    const double hi = std::max(real(a), real(b));
    const bool across = std::ranges::any_of(
        in.poles, [&](double p) { return p >= lo - 1e-12 && p <= hi + 1e-12; });
    const auto got = integrate_definite(in.f, "x", limit(a), limit(b));
    if (!got) {
        return fuzz::skip();
    }
    if (across) {
        return std::format("a value for {} across a pole in [{}, {}]: {}", in.f.to_string(), lo,
                           hi, got->to_string());
    }
    const auto q = quadrature(in.f, lo, hi);
    const auto v = value(*got, 0);
    if (!q || !finite(v) || std::abs(*q) > 1e6) {
        return fuzz::skip();
    }
    const double want = a == b ? 0 : (real(a) < real(b) ? *q : -*q);
    return std::abs(v->real() - want) <= 1e-5 * (1 + std::abs(want))
               ? fuzz::pass()
               : fuzz::Verdict{std::format("int of {} from {} to {} is {}, not {} = {}",
                                           in.f.to_string(), real(a), real(b), want,
                                           got->to_string(), v->real())};
}

auto indefinite(const Expr& f, const std::string& var) -> Result<std::string> {
    return integrate(f, var).transform(&Expr::to_string);
}

auto bounded(const Expr& f, const Expr& a, const Expr& b) -> Result<std::string> {
    return integrate_definite(f, "x", a, b).transform(&Expr::to_string);
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 55), 0, 8);
    const auto terms = fuzz::mapped(codes, [](const std::vector<std::int64_t>& c) {
        return integrand(c, 1).f;
    });
    const auto expression = fuzz::mixed(fuzz::expressions(3), terms, 0.6);
    const auto limits = fuzz::mixed(
        fuzz::mapped(fuzz::integers(-3, 3), [](std::int64_t v) { return Expr::integer(v); }),
        fuzz::one_of(std::vector<Expr>{Expr::apply("inf", {}), Expr::symbol("y"),
                                       *Expr::rational(1, 2), Expr::real(0.5)}),
        0.25);
    const auto names = fuzz::one_of(std::vector<std::string>{"x", "y"});
    const auto points = fuzz::mapped(fuzz::integers(-300, 300),
                                     [](std::int64_t v) { return static_cast<double>(v) / 97; });
    const auto scale = fuzz::integers(-3, 3);
    const auto ends = fuzz::small_rationals(4);
    return fuzz::Suite("fuzz: nimblecas.symint", 250)
        .function("integrate", indefinite, expression, names)
        .function("integrate_definite", bounded, expression, limits, limits)
        .law("derivative", derivative, codes, scale, points)
        .law("definite", definite, codes, scale, ends, ends)
        .run();
}
