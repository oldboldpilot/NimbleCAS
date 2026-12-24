// The order, type, genus and exponent of convergence of an entire function: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.entire_growth;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expr_operators;

namespace nimblecas {
namespace {

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// The exact s-th root of a non-negative integer, when there is one.
auto exact_root(const BigInt& a, std::int64_t s) -> std::optional<BigInt> {
    if (a.is_zero()) {
        return BigInt::from_i64(0);
    }
    if (s == 1) {
        return a;
    }
    BigInt low = BigInt::from_i64(1);
    BigInt high = a;
    while (low <= high) {
        const BigInt mid = low.add(high).divide(BigInt::from_i64(2)).value_or(BigInt{});
        const BigInt power = mid.pow(static_cast<std::uint64_t>(s));
        const auto side = power <=> a;
        if (side == std::strong_ordering::equal) {
            return mid;
        }
        if (side == std::strong_ordering::less) {
            low = mid.add(BigInt::from_i64(1));
        } else {
            high = mid.subtract(BigInt::from_i64(1));
        }
    }
    return std::nullopt;
}

// |q|^(1/s) as a rational, when it is one.
auto exact_rational_root(const BigRational& q, std::int64_t s) -> std::optional<BigRational> {
    const BigInt num = q.numerator().abs();
    const BigInt den = q.denominator();
    const auto rn = exact_root(num, s);
    const auto rd = exact_root(den, s);
    if (!rn || !rd) {
        return std::nullopt;
    }
    return BigRational::make(*rn, *rd).value_or(BigRational{});
}

auto bigger(const GrowthValue& a, const GrowthValue& b) -> GrowthValue {
    if (a.infinite || b.infinite) {
        return infinite_growth();
    }
    return a.value < b.value ? b : a;
}
auto growth_equal(const GrowthValue& a, const GrowthValue& b) -> bool { return a == b; }

// A constant rational, or nothing.
auto rational_of(const Expr& e) -> std::optional<BigRational> {
    const auto constant = get_ref<ConstantNode>(e.node().value);
    if (!constant) {
        return std::nullopt;
    }
    const auto& value = constant->get().value;
    if (std::holds_alternative<std::int64_t>(value)) {
        return whole(std::get<std::int64_t>(value));
    }
    if (std::holds_alternative<std::pair<std::int64_t, std::int64_t>>(value)) {
        const auto& [numerator, denominator] = std::get<std::pair<std::int64_t, std::int64_t>>(value);
        return BigRational::make(BigInt::from_i64(numerator), BigInt::from_i64(denominator)).value_or(BigRational{});
    }
    return std::nullopt;  // a double is not exact
}

// The argument of a one-argument function.
auto single_argument(const FunctionNode& call) -> std::optional<Expr> {
    return call.args.size() == 1 ? std::optional{call.args.front()} : std::nullopt;
}

// e as a polynomial in var with rational coefficients, lowest degree first; nothing when e is not such a polynomial.
auto rational_polynomial(const Expr& e, std::string_view var) -> std::optional<BigRationalPoly> {
    const std::array names{std::string{var}};
    const auto terms = polynomial_terms(e, names);
    if (!terms) {
        return std::nullopt;
    }
    std::size_t degree = 0;
    for (const auto& [exponents, coefficient] : *terms) {
        degree = std::max(degree, exponents.front());
    }
    std::vector<BigRational> coefficients(degree + 1);
    for (const auto& [exponents, coefficient] : *terms) {
        const auto q = rational_of(coefficient);
        if (!q) {
            return std::nullopt;
        }
        coefficients[exponents.front()] = *q;
    }
    return BigRationalPoly::from_coeffs(std::move(coefficients));
}

// Whether e does not contain var.
auto free_of_var(const Expr& e, std::string_view var) -> bool { return free_of(e, Expr::symbol(std::string{var})); }

// --- Classification of one factor -----------------------------------------------------

auto trig_growth(const BigRationalPoly& argument) -> Result<EntireGrowth> {
    const std::int64_t n = argument.degree();
    if (n <= 0) {
        return EntireGrowth{finite_growth(whole(0)), finite_growth(whole(0)), std::optional<std::int64_t>{0}, std::optional{finite_growth(whole(0))}};
    }
    const BigRational lead = argument.leading_coefficient();
    const BigRational type = lead.sign() < 0 ? lead.negate() : lead;
    return EntireGrowth{finite_growth(whole(n)), finite_growth(type), std::optional{n}, std::optional{finite_growth(whole(n))}};
}

auto named_growth(std::string_view name) -> Result<EntireGrowth> {
    if (name == "reciprocal_gamma") {
        return EntireGrowth{finite_growth(whole(1)), infinite_growth(), std::optional<std::int64_t>{1}, std::optional{finite_growth(whole(1))}};
    }
    if (name == "airy_ai" || name == "airy_bi") {
        const BigRational three_halves = BigRational::make(BigInt::from_i64(3), BigInt::from_i64(2)).value_or(BigRational{});
        const BigRational two_thirds = BigRational::make(BigInt::from_i64(2), BigInt::from_i64(3)).value_or(BigRational{});
        return EntireGrowth{finite_growth(three_halves), finite_growth(two_thirds), std::optional<std::int64_t>{1}, std::optional{finite_growth(three_halves)}};
    }
    if (name == "bessel_j") {
        return EntireGrowth{finite_growth(whole(1)), finite_growth(whole(1)), std::optional<std::int64_t>{1}, std::optional{finite_growth(whole(1))}};
    }
    return make_error<EntireGrowth>(MathError::domain_error);
}

auto polynomial_growth() -> EntireGrowth {
    return {finite_growth(whole(0)), finite_growth(whole(0)), std::optional<std::int64_t>{0}, std::optional{finite_growth(whole(0))}};
}

auto classify(const Expr& factor, std::string_view var) -> Result<EntireGrowth>;

// g^k for a positive whole k: the order and genus of g, its type and zero exponent scaled, the convergence exponent unchanged.
auto power_growth(const EntireGrowth& base, std::int64_t k) -> EntireGrowth {
    EntireGrowth out = base;
    if (!out.type.infinite) {
        out.type.value = out.type.value.multiply(whole(k));
    }
    return out;
}

auto classify(const Expr& factor, std::string_view var) -> Result<EntireGrowth> {
    if (free_of_var(factor, var)) {
        return polynomial_growth();  // a nonzero constant
    }
    if (const auto call = get_ref<FunctionNode>(factor.node().value)) {
        const std::string& name = call->get().name;
        if (name == "exp") {
            const auto argument = single_argument(call->get());
            if (!argument) {
                return make_error<EntireGrowth>(MathError::domain_error);
            }
            const auto poly = rational_polynomial(*argument, var);
            if (!poly) {
                return make_error<EntireGrowth>(MathError::not_implemented);
            }
            const std::int64_t n = poly->degree();
            if (n <= 0) {
                return polynomial_growth();
            }
            const BigRational lead = poly->leading_coefficient();
            const BigRational type = lead.sign() < 0 ? lead.negate() : lead;
            return EntireGrowth{finite_growth(whole(n)), finite_growth(type), std::optional{n}, std::optional{finite_growth(whole(0))}};
        }
        if (name == "sin" || name == "cos" || name == "sinh" || name == "cosh") {
            const auto argument = single_argument(call->get());
            if (!argument) {
                return make_error<EntireGrowth>(MathError::domain_error);
            }
            const auto poly = rational_polynomial(*argument, var);
            return poly ? trig_growth(*poly) : make_error<EntireGrowth>(MathError::not_implemented);
        }
        return named_growth(name);
    }
    if (const auto power = get_ref<PowerNode>(factor.node().value)) {
        const auto exponent = rational_of(power->get().exponent);
        if (exponent && exponent->is_integer() && exponent->sign() > 0) {
            const auto whole_exponent = exponent->numerator().to_i64();
            if (power->get().base == Expr::symbol(std::string{var})) {
                return polynomial_growth();  // var^k
            }
            if (whole_exponent) {
                return classify(power->get().base, var).transform([&](const EntireGrowth& base) { return power_growth(base, *whole_exponent); });
            }
        }
        return make_error<EntireGrowth>(MathError::not_implemented);
    }
    // A polynomial in var (a sum or a bare symbol): finitely many zeros.
    if (rational_polynomial(factor, var)) {
        return polynomial_growth();
    }
    return make_error<EntireGrowth>(MathError::not_implemented);
}

auto factors_of(const Expr& e) -> std::vector<Expr> {
    if (const auto product = get_ref<MulNode>(e.node().value)) {
        return product->get().factors;
    }
    return {e};
}

}  // namespace

auto finite_growth(const BigRational& v) -> GrowthValue { return {false, v}; }
auto infinite_growth() -> GrowthValue { return {true, BigRational{}}; }

auto growth_from_coefficient_ratio(const BigRationalPoly& numerator, const BigRationalPoly& denominator) -> Result<EntireGrowth> {
    if (denominator.is_zero() || numerator.is_zero()) {
        return make_error<EntireGrowth>(MathError::domain_error);
    }
    const std::int64_t s = denominator.degree() - numerator.degree();
    if (s <= 0) {
        return make_error<EntireGrowth>(MathError::domain_error);  // not entire
    }
    const BigRational order = BigRational::make(BigInt::from_i64(1), BigInt::from_i64(s)).value_or(BigRational{});
    // type = |K|^(1/s) s, K the ratio of leading coefficients.
    const BigRational ratio = numerator.leading_coefficient().divide(denominator.leading_coefficient()).value_or(BigRational{});
    const BigRational magnitude = ratio.sign() < 0 ? ratio.negate() : ratio;
    const auto root = exact_rational_root(magnitude, s);
    if (!root) {
        return make_error<EntireGrowth>(MathError::not_implemented);  // an irrational type
    }
    const BigRational type = root->multiply(whole(s));
    return EntireGrowth{finite_growth(order), finite_growth(type), std::nullopt, std::nullopt};
}

auto growth_from_zero_power(const BigRational& coefficient, const BigRational& power) -> Result<EntireGrowth> {
    if (coefficient.sign() <= 0 || power.sign() <= 0) {
        return make_error<EntireGrowth>(MathError::domain_error);
    }
    // lambda = 1 / power; genus is the least p with power (p + 1) > 1, i.e. p + 1 > 1 / power.
    const BigRational lambda = power.reciprocal().value_or(BigRational{});
    std::int64_t genus = 0;
    while (power.multiply(whole(genus + 1)) <= whole(1)) {
        ++genus;
    }
    return EntireGrowth{finite_growth(lambda), finite_growth(whole(0)), std::optional{genus}, std::optional{finite_growth(lambda)}};
}

auto growth_of_expr(const Expr& f, std::string_view var) -> Result<EntireGrowth> {
    return simplify(f).and_then([&](const Expr& g) -> Result<EntireGrowth> {
        if (rational_of(g).transform([](const BigRational& q) { return q.is_zero(); }).value_or(false)) {
            return make_error<EntireGrowth>(MathError::domain_error);  // the zero function has no order
        }
        const std::vector<Expr> factors = factors_of(g);
        std::vector<EntireGrowth> parts;
        for (const Expr& factor : factors) {
            const auto part = classify(factor, var);
            if (!part) {
                return part;
            }
            parts.push_back(*part);
        }
        GrowthValue order = finite_growth(whole(0));
        for (const EntireGrowth& part : parts) {
            order = bigger(order, part.order);
        }
        // The factors of the greatest order.
        std::vector<std::reference_wrapper<const EntireGrowth>> leading;
        for (const EntireGrowth& part : parts) {
            if (growth_equal(part.order, order)) {
                leading.emplace_back(part);
            }
        }
        EntireGrowth out;
        out.order = order;
        // Several factors of a positive, finite greatest order leave the type open.
        const bool positive_order = order.infinite || order.value.sign() > 0;
        if (leading.size() > 1 && positive_order && !order.infinite) {
            return make_error<EntireGrowth>(MathError::not_implemented);
        }
        const EntireGrowth& top = leading.front().get();
        out.type = top.type;
        // The genus and the exponent of convergence are the greatest over all factors.
        std::optional<std::int64_t> genus = 0;
        std::optional<GrowthValue> convergence = finite_growth(whole(0));
        for (const EntireGrowth& part : parts) {
            if (!part.genus) {
                genus = std::nullopt;
            } else if (genus) {
                genus = std::max(*genus, *part.genus);
            }
            if (!part.convergence_exponent) {
                convergence = std::nullopt;
            } else if (convergence) {
                convergence = bigger(*convergence, *part.convergence_exponent);
            }
        }
        out.genus = genus;
        out.convergence_exponent = convergence;
        return out;
    });
}

}  // namespace nimblecas
