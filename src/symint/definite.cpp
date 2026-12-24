// Definite integration for nimblecas.symint. F(b) - F(a) is the integral only when the
// integrand stays finite between the limits, so that is established first, exactly.
// @author Olumuyiwa Oluwasanmi

module nimblecas.symint;

import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.roots.real_roots;
import nimblecas.simplify;

namespace nimblecas {
namespace {

[[nodiscard]] auto rational_of(const Expr& e) -> std::optional<BigRational> {
    const auto constant = get_ref<ConstantNode>(e.node().value);
    if (!constant) {
        return std::nullopt;
    }
    const auto& value = constant->get().value;
    if (const auto n = get_ref<std::int64_t>(value)) {
        return BigRational::from_int(n->get());
    }
    if (const auto q = get_ref<std::pair<std::int64_t, std::int64_t>>(value)) {
        const auto made = BigRational::make(BigInt::from_i64(q->get().first),
                                            BigInt::from_i64(q->get().second));
        return made ? std::optional{*made} : std::nullopt;
    }
    return std::nullopt;
}

// e as a polynomial in var over the rationals, or nothing when it is not evidently one.
[[nodiscard]] auto polynomial_of(const Expr& e, std::string_view var)
    -> std::optional<BigRationalPoly> {
    constexpr std::int64_t kMaxDegree = 64;
    if (auto value = rational_of(e)) {
        return BigRationalPoly::constant(*std::move(value));
    }
    if (const auto symbol = get_ref<SymbolNode>(e.node().value)) {
        if (symbol->get().name != var) {
            return std::nullopt;
        }
        return BigRationalPoly::from_coeffs(
            {BigRational::from_int(0), BigRational::from_int(1)});
    }
    const auto fold = [&](const std::vector<Expr>& parts, BigRationalPoly acc,
                          bool product) -> std::optional<BigRationalPoly> {
        for (const Expr& part : parts) {
            const auto p = polynomial_of(part, var);
            if (!p || (product && acc.degree() + p->degree() > kMaxDegree)) {
                return std::nullopt;
            }
            acc = product ? acc.multiply(*p) : acc.add(*p);
        }
        return acc;
    };
    if (const auto add = get_ref<AddNode>(e.node().value)) {
        return fold(add->get().terms, BigRationalPoly::constant(BigRational::from_int(0)), false);
    }
    if (const auto mul = get_ref<MulNode>(e.node().value)) {
        return fold(mul->get().factors, BigRationalPoly::constant(BigRational::from_int(1)),
                    true);
    }
    if (const auto power = get_ref<PowerNode>(e.node().value)) {
        const auto exponent = rational_of(power->get().exponent);
        if (!exponent) {
            return std::nullopt;
        }
        for (std::int64_t n = 0; n <= kMaxDegree; ++n) {
            if (*exponent == BigRational::from_int(n)) {
                return fold(std::vector<Expr>(static_cast<std::size_t>(n), power->get().base),
                            BigRationalPoly::constant(BigRational::from_int(1)), true);
            }
        }
    }
    return std::nullopt;
}

// What a power of g needs of g on the closed interval of integration.
enum class Need : std::uint8_t {
    nonzero,       // 1 / g^n
    positive,      // g^(-p/q) with p/q >= 1, or an unknown exponent
    nonnegative,   // a root, or an integrable singularity at an end
};

[[nodiscard]] auto holds(const BigRationalPoly& g, const BigRational& lo, const BigRational& hi,
                         Need need) -> bool {
    const auto at_lo = g.evaluate(lo);
    const auto at_hi = g.evaluate(hi);
    const auto middle = lo.add(hi).divide(BigRational::from_int(2));
    if (!at_lo || !at_hi || !middle) {
        return false;
    }
    const auto at_middle = g.evaluate(*middle);
    if (!at_middle) {
        return false;
    }
    std::size_t inside = 0;  // distinct roots strictly between the limits
    if (g.degree() >= 1 && lo < hi) {
        const auto count = count_real_roots(g, lo, hi);
        if (!count) {
            return false;
        }
        inside = *count - (at_hi->is_zero() ? 1 : 0);
    }
    if (inside != 0) {
        return false;
    }
    switch (need) {
        case Need::nonzero:
            return !at_lo->is_zero() && !at_hi->is_zero() && !at_middle->is_zero();
        case Need::positive:
            return at_lo->sign() > 0 && at_hi->sign() > 0 && at_middle->sign() > 0;
        case Need::nonnegative:
            return lo == hi ? at_lo->sign() >= 0 : at_middle->sign() > 0;
    }
    return false;
}

using Limits = std::optional<std::pair<BigRational, BigRational>>;

// Whether e is finite and integrable over [lo, hi]. Without rational limits only an integrand
// that is finite everywhere passes.
[[nodiscard]] auto finite_over(const Expr& e, std::string_view var, const Limits& limits)
    -> bool {
    const Expr x = Expr::symbol(std::string(var));
    if (free_of(e, x)) {
        return true;
    }
    const auto all = [&](const std::vector<Expr>& parts) {
        return std::ranges::all_of(
            parts, [&](const Expr& part) { return finite_over(part, var, limits); });
    };
    if (const auto add = get_ref<AddNode>(e.node().value)) {
        return all(add->get().terms);
    }
    if (const auto mul = get_ref<MulNode>(e.node().value)) {
        return all(mul->get().factors);
    }
    if (const auto function = get_ref<FunctionNode>(e.node().value)) {
        // The integrator takes only entire functions: exp, sin, cos, sinh, cosh.
        return all(function->get().args);
    }
    const auto power = get_ref<PowerNode>(e.node().value);
    if (!power) {
        return true;  // the variable itself
    }
    const Expr& base = power->get().base;
    const Expr& exponent = power->get().exponent;
    if (!free_of(exponent, x) || !finite_over(base, var, limits)) {
        return false;
    }
    const auto value = rational_of(exponent);
    const bool integer = value && value->denominator() == BigInt::from_u64(1);
    if (integer && value->sign() >= 0) {
        return true;
    }
    if (!limits) {
        return false;
    }
    const auto g = polynomial_of(base, var);
    if (!g) {
        return false;
    }
    const Need need = integer                                              ? Need::nonzero
                      : value && *value > BigRational::from_int(-1) ? Need::nonnegative
                                                                           : Need::positive;
    return holds(*g, limits->first, limits->second, need);
}

[[nodiscard]] auto is_infinite(const Expr& e) -> bool {
    const auto function = get_ref<FunctionNode>(e.node().value);
    return function && function->get().args.empty() &&
           (function->get().name == "inf" || function->get().name == "neg_inf");
}

}  // namespace

auto integrate_definite(const Expr& f, std::string_view var, const Expr& a, const Expr& b)
    -> Result<Expr> {
    // Substituting an infinity into the antiderivative is not a limit.
    if (is_infinite(a) || is_infinite(b)) {
        return make_error<Expr>(MathError::not_implemented);
    }
    auto antideriv = integrate(f, var);
    if (!antideriv) {
        return antideriv;
    }
    Limits limits;
    const auto lower_limit = rational_of(a);
    const auto upper_limit = rational_of(b);
    if (lower_limit && upper_limit) {
        limits = std::pair{std::min(*lower_limit, *upper_limit),
                           std::max(*lower_limit, *upper_limit)};
    }
    if (!finite_over(f, var, limits)) {
        return make_error<Expr>(MathError::not_implemented);
    }
    const Expr x = Expr::symbol(std::string(var));
    const Expr upper = substitute(*antideriv, x, b);  // F(b)
    const Expr lower = substitute(*antideriv, x, a);  // F(a)
    return simplify(Expr::sum({upper, Expr::product({Expr::integer(-1), lower})}));
}

}  // namespace nimblecas
