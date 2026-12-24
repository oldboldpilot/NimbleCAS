// Implementation of nimblecas.limits.
// @author Olumuyiwa Oluwasanmi

module nimblecas.limits;

import nimblecas.railway;
import nimblecas.simplify;
import nimblecas.diff;

namespace nimblecas {
namespace {

// Hard iteration cap on repeated L'Hopital differentiation: past this we admit
// defeat with not_implemented rather than risk a non-terminating reduction.
inline constexpr std::int64_t kLHopitalCap = 16;

// The highest degree a polynomial may have on the at-infinity path: a small input such as
// (x^256+1)^256 must not turn into a huge computation.
inline constexpr std::int64_t kPolyDegreeCap = 4096;

// The highest degree that is expanded coefficient by coefficient, which is needed only when
// the leading terms of a sum cancel.
inline constexpr std::int64_t kExpandDegreeCap = 64;

// --- infinity markers ------------------------------------------------------
[[nodiscard]] auto pos_inf() -> Expr { return Expr::apply("inf", {}); }
[[nodiscard]] auto neg_inf() -> Expr { return Expr::apply("neg_inf", {}); }

// nullopt if e is not an infinity marker; true for +inf, false for -inf.
[[nodiscard]] auto is_inf_marker(const Expr& e) -> std::optional<bool> {
    auto fn = as<FunctionNode>(e.node().value);
    if (!fn || !(*fn)->args.empty()) {
        return std::nullopt;
    }
    if ((*fn)->name == "inf") {
        return true;
    }
    if ((*fn)->name == "neg_inf") {
        return false;
    }
    return std::nullopt;
}

// --- constant inspection ---------------------------------------------------
[[nodiscard]] auto is_zero_const(const Expr& e) -> bool {
    auto c = as<ConstantNode>(e.node().value);
    if (!c) {
        return false;
    }
    return std::visit(
        []<typename V>(const V& v) -> bool {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return v == 0;
            } else if constexpr (std::is_same_v<V, double>) {
                return v == 0.0;
            } else {  // std::pair<int64,int64>
                return v.first == 0;
            }
        },
        (*c)->value);
}

// A finite constant is a ConstantNode that is not a non-finite double. Integers and
// exact rationals are always finite; the infinity markers are FunctionNodes and are
// therefore (correctly) excluded here.
[[nodiscard]] auto is_finite_const(const Expr& e) -> bool {
    auto c = as<ConstantNode>(e.node().value);
    if (!c) {
        return false;
    }
    return std::visit(
        []<typename V>(const V& v) -> bool {
            if constexpr (std::is_same_v<V, double>) {
                return std::isfinite(v);
            } else {
                return true;  // int64 or exact rational
            }
        },
        (*c)->value);
}

// Sign of a constant (-1/0/+1), or nullopt if e is not a finite constant.
[[nodiscard]] auto const_sign(const Expr& e) -> std::optional<int> {
    auto c = as<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    return std::visit(
        []<typename V>(const V& v) -> std::optional<int> {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return static_cast<int>((v > 0) - (v < 0));
            } else if constexpr (std::is_same_v<V, double>) {
                if (!std::isfinite(v)) {
                    return std::nullopt;
                }
                return static_cast<int>((v > 0.0) - (v < 0.0));
            } else {  // pair, denominator > 0 by construction
                return static_cast<int>((v.first > 0) - (v.first < 0));
            }
        },
        (*c)->value);
}

// Extract e as a non-negative integer constant (integer, or exact rational with
// denominator 1), else nullopt.
[[nodiscard]] auto nonneg_int(const Expr& e) -> std::optional<std::int64_t> {
    auto c = as<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    return std::visit(
        []<typename V>(const V& v) -> std::optional<std::int64_t> {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return v >= 0 ? std::optional<std::int64_t>(v) : std::nullopt;
            } else if constexpr (std::is_same_v<V, double>) {
                return std::nullopt;
            } else {  // pair
                return (v.second == 1 && v.first >= 0)
                           ? std::optional<std::int64_t>(v.first)
                           : std::nullopt;
            }
        },
        (*c)->value);
}

// --- evaluation & quotient split -------------------------------------------

// f with var := point, automatically simplified. A division-by-zero / undefined form
// surfaces as the corresponding MathError (used to detect indeterminacy upstream).
[[nodiscard]] auto value_at(const Expr& f, std::string_view var, const Expr& point)
    -> Result<Expr> {
    return simplify(substitute(f, Expr::symbol(std::string(var)), point));
}

// Negate a finite constant exponent (used when moving a negatively-powered factor
// into the denominator). Overflow-guarded (Rule 32).
[[nodiscard]] auto negate_const(const Expr& e) -> Result<Expr> {
    auto c = as<ConstantNode>(e.node().value);
    if (!c) {
        return make_error<Expr>(MathError::not_implemented);
    }
    constexpr std::int64_t int64_min = std::numeric_limits<std::int64_t>::min();
    return std::visit(
        [&]<typename V>(const V& v) -> Result<Expr> {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                if (v == int64_min) {
                    return make_error<Expr>(MathError::overflow);
                }
                return Expr::integer(-v);
            } else if constexpr (std::is_same_v<V, double>) {
                return Expr::real(-v);
            } else {  // pair
                if (v.first == int64_min) {
                    return make_error<Expr>(MathError::overflow);
                }
                return Expr::rational(-v.first, v.second);
            }
        },
        (*c)->value);
}

// Split f into (numerator, denominator): every top-level factor carrying a negative
// constant exponent contributes base^(-exp) to the denominator; all other factors go
// to the numerator. A non-product f is treated as a single factor.
[[nodiscard]] auto as_fraction(const Expr& f) -> Result<std::pair<Expr, Expr>> {
    std::vector<Expr> nums;
    std::vector<Expr> dens;

    const auto handle = [&](const Expr& g) -> std::optional<MathError> {
        if (auto p = as<PowerNode>(g.node().value)) {
            auto s = const_sign((*p)->exponent);
            if (s && *s < 0) {
                auto ne = negate_const((*p)->exponent);
                if (!ne) {
                    return ne.error();
                }
                dens.push_back(Expr::power((*p)->base, *ne));
                return std::nullopt;
            }
        }
        nums.push_back(g);
        return std::nullopt;
    };

    if (auto m = as<MulNode>(f.node().value)) {
        for (const Expr& factor : (*m)->factors) {
            if (auto err = handle(factor)) {
                return make_error<std::pair<Expr, Expr>>(*err);
            }
        }
    } else if (auto err = handle(f)) {
        return make_error<std::pair<Expr, Expr>>(*err);
    }

    Expr num = nums.empty() ? Expr::integer(1)
                            : (nums.size() == 1 ? nums.front() : Expr::product(std::move(nums)));
    Expr den = dens.empty() ? Expr::integer(1)
                            : (dens.size() == 1 ? dens.front() : Expr::product(std::move(dens)));
    return std::pair<Expr, Expr>{std::move(num), std::move(den)};
}

// --- L'Hopital at a finite point -------------------------------------------

// Compute lim num/den as var -> point, assuming a possible 0/0 indeterminacy.
// Recurses through L'Hopital, bounded by kLHopitalCap.
[[nodiscard]] auto lhopital(const Expr& num, const Expr& den, std::string_view var,
                            const Expr& point, std::int64_t depth) -> Result<Expr> {
    if (depth > kLHopitalCap) {
        return make_error<Expr>(MathError::not_implemented);
    }

    auto nv = value_at(num, var, point);
    if (!nv) {
        return make_error<Expr>(nv.error() == MathError::overflow ? MathError::overflow
                                                                  : MathError::not_implemented);
    }
    auto dv = value_at(den, var, point);
    if (!dv) {
        return make_error<Expr>(dv.error() == MathError::overflow ? MathError::overflow
                                                                  : MathError::not_implemented);
    }
    if (!is_finite_const(*nv) || !is_finite_const(*dv)) {
        return make_error<Expr>(MathError::not_implemented);
    }

    if (!is_zero_const(*dv)) {
        // Denominator tends to a finite non-zero constant: the limit is num/den,
        // whether or not the numerator vanishes.
        return simplify(Expr::product({*nv, Expr::power(*dv, Expr::integer(-1))}));
    }
    if (!is_zero_const(*nv)) {
        // finite non-zero / zero: a pole, no finite two-sided limit.
        return make_error<Expr>(MathError::domain_error);
    }

    // 0/0 -> differentiate numerator and denominator and retry.
    return differentiate(num, var).and_then([&](const auto& dnum) -> Result<Expr> {
        return differentiate(den, var).and_then([&](const auto& dden) -> Result<Expr> { return lhopital(dnum, dden, var, point, depth + 1); });
    });
}

// --- dense univariate polynomial extraction (for the at-infinity path) -----
// Coefficients are stored low-degree first, simplified as they are built (an unsimplified
// product tree grows exponentially with the degree), with the leading one nonzero; the zero
// polynomial is empty. The error not_implemented also covers "not a polynomial in var".

using Coefficients = std::vector<Expr>;

[[nodiscard]] auto trimmed(Coefficients c) -> Coefficients {
    while (!c.empty() && is_zero_const(c.back())) {
        c.pop_back();
    }
    return c;
}

// Each group of terms summed and simplified.
[[nodiscard]] auto collected(std::vector<std::vector<Expr>> groups) -> Result<Coefficients> {
    Coefficients out;
    return try_for_each(groups, [&](std::vector<Expr>& terms) -> Result<void> {
        return (terms.empty()       ? Result<Expr>{Expr::integer(0)}
                   : terms.size() == 1 ? simplify(terms.front())
                                       : simplify(Expr::sum(std::move(terms)))).transform([&](auto sum) { out.push_back(std::move(sum)); });
    }).and_then([&]() -> Result<Coefficients> { return trimmed(std::move(out)); });
}

[[nodiscard]] auto poly_add(const Coefficients& a, const Coefficients& b) -> Result<Coefficients> {
    std::vector<std::vector<Expr>> groups(std::max(a.size(), b.size()));
    const auto gather = [&](const Coefficients& side) {
        for (auto&& [group, c] : std::views::zip(groups, side)) {
            group.push_back(c);
        }
    };
    gather(a);
    gather(b);
    return collected(std::move(groups));
}

[[nodiscard]] auto poly_mul(const Coefficients& a, const Coefficients& b) -> Result<Coefficients> {
    if (a.empty() || b.empty()) {
        return Coefficients{};
    }
    if (std::cmp_greater(a.size() + b.size() - 2, kExpandDegreeCap)) {
        return make_error<Coefficients>(MathError::not_implemented);
    }
    std::vector<std::vector<Expr>> groups(a.size() + b.size() - 1);
    std::size_t shift = 0;
    for (const Expr& x : a) {
        for (auto&& [group, y] : std::views::zip(groups | std::views::drop(shift), b)) {
            if (!is_zero_const(x) && !is_zero_const(y)) {
                group.push_back(Expr::product({x, y}));
            }
        }
        ++shift;
    }
    return collected(std::move(groups));
}

[[nodiscard]] auto poly_in_var(const Expr& e, std::string_view var) -> Result<Coefficients> {
    const Expr vsym = Expr::symbol(std::string(var));
    if (free_of(e, vsym)) {
        return collected({{e}});  // degree-0: a var-free coefficient
    }
    if (as<SymbolNode>(e.node().value)) {
        // free_of was false, so this symbol IS var.
        return Coefficients{Expr::integer(0), Expr::integer(1)};
    }
    const auto fold = [&](const std::vector<Expr>& parts, Coefficients acc,
                          auto combine) -> Result<Coefficients> {
        return try_for_each(parts, [&](const Expr& part) -> Result<void> {
            return poly_in_var(part, var).and_then(
                [&](const Coefficients& c) { return combine(acc, c); }).transform(assign_to(acc));
        }).and_then([&]() -> Result<Coefficients> { return acc; });
    };
    if (auto a = as<AddNode>(e.node().value)) {
        return fold((*a)->terms, {}, poly_add);
    }
    if (auto m = as<MulNode>(e.node().value)) {
        return fold((*m)->factors, {Expr::integer(1)}, poly_mul);
    }
    if (auto p = as<PowerNode>(e.node().value)) {
        auto exp = nonneg_int((*p)->exponent);
        if (exp && *exp <= kExpandDegreeCap) {
            return fold(std::vector<Expr>(static_cast<std::size_t>(*exp), (*p)->base),
                        {Expr::integer(1)}, poly_mul);
        }
    }
    // FunctionNode (or anything else) containing var: not a polynomial here.
    return make_error<Coefficients>(MathError::not_implemented);
}

// --- leading terms ---------------------------------------------------------
// The degree and leading coefficient of a polynomial in var; nullopt for the zero polynomial.
// Read off the structure, so that (x+1)^1000 costs nothing and its lower coefficients, which
// may not fit, are never formed.
struct Lead {
    std::int64_t degree;
    Expr coefficient;
};
using MaybeLead = std::optional<Lead>;

[[nodiscard]] auto lead_of(std::int64_t degree, const Expr& coefficient) -> Result<MaybeLead> {
    return simplify(coefficient).and_then([&](const auto& s) -> Result<MaybeLead> {
        if (is_zero_const(s)) {
            return MaybeLead{};
        }
        return MaybeLead{Lead{.degree = degree, .coefficient = s}};
    });
}

[[nodiscard]] auto leading(const Expr& e, std::string_view var) -> Result<MaybeLead> {
    const Expr vsym = Expr::symbol(std::string(var));
    if (free_of(e, vsym)) {
        return lead_of(0, e);
    }
    if (as<SymbolNode>(e.node().value)) {
        return MaybeLead{Lead{.degree = 1, .coefficient = Expr::integer(1)}};
    }
    if (auto m = as<MulNode>(e.node().value)) {
        std::int64_t degree = 0;
        std::vector<Expr> coefficients;
        bool zero = false;
        return try_for_each((*m)->factors, [&](const Expr& factor) -> Result<void> {
            return leading(factor, var).and_then([&](const auto& part) -> Result<void> {
                if (!part) {
                    zero = true;
                    return {};
                }
                degree += part->degree;
                if (degree > kPolyDegreeCap) {
                    return make_error<void>(MathError::not_implemented);
                }
                coefficients.push_back(part->coefficient);
                return {};
            });
        }).and_then([&]() -> Result<MaybeLead> {
            return zero ? Result<MaybeLead>{MaybeLead{}}
                        : lead_of(degree, Expr::product(std::move(coefficients)));
        });
    }
    if (auto p = as<PowerNode>(e.node().value)) {
        auto exp = nonneg_int((*p)->exponent);
        if (!exp) {
            return make_error<MaybeLead>(MathError::not_implemented);
        }
        return leading((*p)->base, var).and_then([&](const auto& base) -> Result<MaybeLead> {
            if (*exp == 0) {
                return lead_of(0, Expr::integer(1));
            }
            if (!base) {
                return MaybeLead{};
            }
            if (base->degree > 0 && *exp > kPolyDegreeCap / base->degree) {
                return make_error<MaybeLead>(MathError::not_implemented);
            }
            return lead_of(base->degree * *exp,
                           Expr::power(base->coefficient, Expr::integer(*exp)));
        });
    }
    if (auto a = as<AddNode>(e.node().value)) {
        std::int64_t degree = -1;
        std::vector<Expr> highest;
        return try_for_each((*a)->terms, [&](const Expr& term) -> Result<void> {
            return leading(term, var).and_then([&](const auto& part) -> Result<void> {
                if (!part || part->degree < degree) {
                    return {};
                }
                if (part->degree > degree) {
                    degree = part->degree;
                    highest.clear();
                }
                highest.push_back(part->coefficient);
                return {};
            });
        }).and_then([&]() -> Result<MaybeLead> {
            if (highest.empty()) {
                return MaybeLead{};
            }
            auto top = lead_of(degree, Expr::sum(std::move(highest)));
            if (!top || *top) {
                return std::move(top);
            }
            // The leading terms cancel: only the full expansion says what is left.
            return poly_in_var(e, var).and_then([&](const auto& all) -> Result<MaybeLead> {
                if (all.empty()) {
                    return MaybeLead{};
                }
                return MaybeLead{Lead{.degree = static_cast<std::int64_t>(all.size()) - 1,
                                      .coefficient = all.back()}};
            });
        });
    }
    // FunctionNode (or anything else) containing var: not a polynomial.
    return make_error<MaybeLead>(MathError::not_implemented);
}

// --- continuity domain safety ----------------------------------------------

// Is `exp` a provable integer exponent (any sign)? Integer powers are continuous
// wherever the base is defined; only NON-integer powers (roots) carry a restricted
// real domain (base >= 0), so only those need a boundary check.
[[nodiscard]] auto is_integer_exponent(const Expr& exp) -> bool {
    auto c = as<ConstantNode>(exp.node().value);
    if (!c) {
        return false;  // symbolic exponent: treat conservatively as non-integer
    }
    return std::visit(
        []<typename V>(const V& v) -> bool {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return true;
            } else if constexpr (std::is_same_v<V, double>) {
                return std::isfinite(v) && std::floor(v) == v;
            } else {  // pair num/den
                return v.second == 1;
            }
        },
        (*c)->value);
}

// Elementary functions whose real domain is arg > 0 (interior). Substitution is a valid
// limit only strictly inside the domain.
[[nodiscard]] auto is_positive_domain_fn(std::string_view name) -> bool {
    return name == "log" || name == "ln" || name == "log2" || name == "log10" ||
           name == "sqrt";
}
// Functions whose domain is a bounded interval (asin/acos: |arg|<1; acosh: arg>1;
// atanh: |arg|<1) — we do not cheaply verify their interior, so a var-dependent
// argument is treated conservatively as unsafe.
[[nodiscard]] auto is_bounded_domain_fn(std::string_view name) -> bool {
    return name == "asin" || name == "acos" || name == "acosh" || name == "atanh";
}

// Conservative continuity-safety check for direct substitution. A finite substituted
// value is the limit ONLY at an INTERIOR point of the real domain: at a boundary a root
// or logarithm is one-sided-only or undefined, so substitution must not be trusted
// there. Returns false whenever `e` contains such a feature at `point` that we cannot
// rule out — a non-integer power base^(p/q) or a domain-restricted function whose
// var-dependent argument is not provably strictly interior. Overflow while probing the
// argument propagates on the railway.
[[nodiscard]] auto continuity_safe(const Expr& e, std::string_view var, const Expr& point)
    -> Result<bool> {
    const Expr vsym = Expr::symbol(std::string(var));
    const ExprNode& n = e.node();

    if (auto p = as<PowerNode>(n.value)) {
        if (!is_integer_exponent((*p)->exponent) && !free_of((*p)->base, vsym)) {
            auto bval = value_at((*p)->base, var, point);
            if (!bval) {
                if (bval.error() == MathError::overflow) {
                    return make_error<bool>(MathError::overflow);
                }
                return false;  // base undefined at point -> not an interior point
            }
            auto sgn = const_sign(*bval);
            if (!sgn || *sgn <= 0) {
                return false;  // boundary (0), outside (<0), or non-constant -> unsafe
            }
        }
        return try_find_first(std::array{(*p)->base, (*p)->exponent}, [&](const Expr& child) -> Result<std::optional<bool>> {
            return continuity_safe(child, var, point).and_then([&](const auto& r) -> Result<std::optional<bool>> {
                if (!r) {
                    return false;
                }
                return {};
            });
        }).and_then([&](auto decided) -> Result<bool> {
            if (decided) {
                return *std::move(decided);
            }
            return true;
        });
    }

    if (auto fn = as<FunctionNode>(n.value)) {
        const std::string& name = (*fn)->name;
        return try_find_first((*fn)->args, [&](const Expr& arg) -> Result<std::optional<bool>> {
            if (free_of(arg, vsym)) {
                return {};
            }
            if (is_positive_domain_fn(name)) {
                auto av = value_at(arg, var, point);
                if (!av) {
                    if (av.error() == MathError::overflow) {
                        return make_error<std::optional<bool>>(MathError::overflow);
                    }
                    return false;
                }
                auto sgn = const_sign(*av);
                if (!sgn || *sgn <= 0) {
                    return false;
                }
            } else if (is_bounded_domain_fn(name)) {
                return false;  // bounded-interval domain we cannot cheaply verify
            }
            return {};
        }).and_then([&](auto settled) -> Result<bool> {
            if (settled) {
                return *std::move(settled);
            }
            return try_find_first((*fn)->args, [&](const Expr& arg) -> Result<std::optional<bool>> {
                return continuity_safe(arg, var, point).and_then([&](const auto& r) -> Result<std::optional<bool>> {
                    if (!r) {
                        return false;
                    }
                    return {};
                });
            }).and_then([&](auto concluded) -> Result<bool> {
                if (concluded) {
                    return *std::move(concluded);
                }
                return true;
            });
        });
    }

    if (auto a = as<AddNode>(n.value)) {
        return try_find_first((*a)->terms, [&](const Expr& t) -> Result<std::optional<bool>> {
            return continuity_safe(t, var, point).and_then([&](const auto& r) -> Result<std::optional<bool>> {
                if (!r) {
                    return false;
                }
                return {};
            });
        }).and_then([&](auto resolved) -> Result<bool> {
            if (resolved) {
                return *std::move(resolved);
            }
            return true;
        });
    }

    if (auto m = as<MulNode>(n.value)) {
        return try_find_first((*m)->factors, [&](const Expr& factor) -> Result<std::optional<bool>> {
            return continuity_safe(factor, var, point).and_then([&](const auto& r) -> Result<std::optional<bool>> {
                if (!r) {
                    return false;
                }
                return {};
            });
        }).and_then([&](auto resolved) -> Result<bool> {
            if (resolved) {
                return *std::move(resolved);
            }
            return true;
        });
    }

    // SymbolNode / ConstantNode: always continuity-safe.
    return true;
}

}  // namespace

// ---------------------------------------------------------------------------
// Public entry points.
// ---------------------------------------------------------------------------

auto limit(const Expr& f, std::string_view var, const Expr& point,
           [[maybe_unused]] LimitDirection dir) -> Result<Expr> {
    // A limit "at" an infinity marker forwards to the dedicated routine.
    if (auto marker = is_inf_marker(point)) {
        return limit_at_infinity(f, var, *marker);
    }
    if (!is_finite_const(point)) {
        // Symbolic / non-constant limit points are out of scope.
        return make_error<Expr>(MathError::not_implemented);
    }

    return simplify(f).and_then([&](const auto& sf) -> Result<Expr> {

        // 1. Continuity: direct substitution to a finite constant is the answer — but only
        //    at an INTERIOR point of the real domain. A root or logarithm evaluated at its
        //    domain boundary folds to a finite value that is one-sided-only or undefined, so
        //    we must not trust it (nor fall through to L'Hopital, which would recompute the
        //    same num/den value); we admit not_implemented instead.
        auto direct = value_at(sf, var, point);
        if (direct && is_finite_const(*direct)) {
            return continuity_safe(sf, var, point).and_then([&](const auto& safe) -> Result<Expr> {
                if (safe) {
                    return *direct;
                }
                return make_error<Expr>(MathError::not_implemented);
            });
        }
        if (!direct && direct.error() == MathError::overflow) {
            return make_error<Expr>(MathError::overflow);
        }

        // 2. Indeterminate / non-constant: split into a quotient and apply L'Hopital.
        return as_fraction(sf).and_then([&](const auto& frac) -> Result<Expr> { return lhopital(frac.first, frac.second, var, point, 0); });
    });
}

auto limit_at_infinity(const Expr& f, std::string_view var, bool positive) -> Result<Expr> {
    return simplify(f).and_then([&](const auto& sf) { return as_fraction(sf); }).and_then([&](const auto& frac) -> Result<Expr> {
        const auto& [num, den] = frac;

        return leading(num, var).and_then([&](const auto& top) -> Result<Expr> {
            return leading(den, var).and_then([&](const auto& bottom) -> Result<Expr> {
                if (!bottom) {
                    return make_error<Expr>(MathError::domain_error);  // denominator identically zero
                }
                if (!top) {
                    return Expr::integer(0);  // numerator identically zero
                }

                const auto [degP, leadP] = *top;
                const auto [degQ, leadQ] = *bottom;

                // Soundness guard: the degree comparison is valid only when the denominator's
                // leading coefficient is a DEFINITE nonzero constant. A symbolic leadQ (e.g. `a` in
                // a*x^2 + x) could vanish, dropping the denominator's true degree and flipping the
                // comparison, so emitting a value on that locus would be wrong (x/(a*x^2+x) is 0 for
                // a!=0 but 1 at a=0). Return an honest not_implemented instead. (a leading coefficient is never
                // provably zero, so a constant leadQ is necessarily
                // nonzero.) A symbolic leadP is safe: degP can only drop, and the degP==degQ result
                // leadP/leadQ still equals the true limit 0 on the leadP==0 locus; the degP>degQ
                // branch is separately guarded by const_sign below.
                if (!is_finite_const(leadQ)) {
                    return make_error<Expr>(MathError::not_implemented);
                }

                if (degP < degQ) {
                    return Expr::integer(0);
                }

                // ratio of leading coefficients (exact over Q).
                return simplify(Expr::product({leadP, Expr::power(leadQ, Expr::integer(-1))})).and_then([&](auto ratio) -> Result<Expr> {
                    if (degP == degQ) {
                        return ratio;  // finite: leadP / leadQ
                    }

                    // degP > degQ: diverges to a signed infinity. Sign at +inf is sign(leadP/leadQ);
                    // at -inf it additionally flips when the degree gap is odd.
                    auto s = const_sign(ratio);
                    if (!s) {
                        return make_error<Expr>(MathError::not_implemented);  // indeterminate sign
                    }
                    int sign = *s;
                    if (!positive && ((degP - degQ) % 2 == 1)) {
                        sign = -sign;
                    }
                    return sign >= 0 ? pos_inf() : neg_inf();
                });
            });
        });
    });
}

}  // namespace nimblecas
