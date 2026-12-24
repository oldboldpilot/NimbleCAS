// Partial fractions and square-free factorization -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pfd;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

namespace nimblecas {
namespace {

struct BigTower {
    BigRationalPoly base;
    std::int64_t exponent;
    BigRationalPoly numerator;
};
struct BigTowers {
    BigRationalPoly polynomial_part;
    std::vector<BigTower> towers;
};
struct BigTerm {
    BigRationalPoly factor;
    std::int64_t power;
    BigRationalPoly numerator;
};
struct BigPartial {
    BigRationalPoly polynomial_part;
    std::vector<BigTerm> terms;
};

[[nodiscard]] auto one_poly() -> BigRationalPoly {
    return BigRationalPoly::constant(BigRational::from_int(1));
}

// Exact quotient a / b, discarding the remainder. Every caller divides where the
// division is mathematically exact (Yun's cofactors, prime-power cofactors), so the
// remainder is provably zero; only overflow or a zero divisor can fail.
[[nodiscard]] auto exact_quotient(const BigRationalPoly& a, const BigRationalPoly& b)
    -> Result<BigRationalPoly> {
    return a.divide(b).and_then([&](auto dm) -> Result<BigRationalPoly> { return std::move(dm.quotient); });
}

// b raised to a non-negative integer power via repeated multiplication.
[[nodiscard]] auto pow_poly(const BigRationalPoly& b, std::int64_t n) -> Result<BigRationalPoly> {
    BigRationalPoly acc = one_poly();
    for (std::int64_t k = 0; k < n; ++k) {
        const auto next = acc.multiply(b);
        acc = std::move(next);
    }
    return acc;
}

// --- Yun's square-free factorization ---------------------------------------

auto square_free_impl(const BigRationalPoly& f)
    -> Result<std::vector<std::pair<BigRationalPoly, std::int64_t>>> {
    using Factors = std::vector<std::pair<BigRationalPoly, std::int64_t>>;
    Factors out;
    if (f.is_zero() || f.degree() == 0) {
        return out;  // no factors of positive degree
    }
    // work monic; the leading constant is recorded by the caller
    return f.monic().and_then([&](const auto& fm) -> Result<Factors> {
        const auto d = fm.derivative();
        // monic gcd of f and f'
        return fm.gcd(d).and_then([&](const auto& a0) -> Result<Factors> {
            // b = f / a0 (the square-free part scaffold); c = f' / a0.
            auto b = exact_quotient(fm, a0);
            if (!b) {
                return make_error<Factors>(b.error());
            }
            return exact_quotient(d, a0).and_then([&](const auto& c) -> Result<Factors> {
                // dd = c - b'.
                const auto bprime = b->derivative();
                auto dd = c.subtract(bprime);
                std::int64_t i = 1;
                return try_repeat([&] { return b->degree() > 0; }, [&]() -> Result<void> {
                    // monic; the multiplicity-i square-free factor
                    return b->gcd(dd).and_then([&](const auto& ai) -> Result<void> {
                        if (ai.degree() >= 1) {
                            out.emplace_back(ai, i);
                        }
                        return exact_quotient(*b, ai).and_then([&](auto b_next) -> Result<void> {
                            return exact_quotient(dd, ai).transform([&](const auto& c_next) {
                                const auto bn_prime = b_next.derivative();
                                const auto dd_next = c_next.subtract(bn_prime);
                                b = std::move(b_next);
                                dd = std::move(dd_next);
                                ++i;
                            });
                        });
                    });
                }).and_then([&]() -> Result<Factors> { return std::move(out); });
            });
        });
    });
}

// --- Extended Euclid / Bezout over Q[x] ------------------------------------

struct ExtGcd {
    BigRationalPoly g;  // gcd(a, b) (not necessarily monic)
    BigRationalPoly s;  // s*a + t*b == g
    BigRationalPoly t;
};

auto ext_gcd(const BigRationalPoly& a, const BigRationalPoly& b) -> Result<ExtGcd> {
    BigRationalPoly old_r = a;
    BigRationalPoly r = b;
    BigRationalPoly old_s = one_poly();
    BigRationalPoly s;  // zero
    BigRationalPoly old_t;  // zero
    BigRationalPoly t = one_poly();
    return try_repeat([&] { return !r.is_zero(); }, [&]() -> Result<void> {
        return old_r.divide(r).transform([&](auto dm) {
            const BigRationalPoly& q = dm.quotient;
            // (old_r, r) = (r, old_r - q*r) — the remainder is exactly old_r - q*r.
            old_r = std::move(r);
            r = std::move(dm.remainder);
            // (old_s, s) = (s, old_s - q*s); likewise for t.
            const auto qs = q.multiply(s);
            const auto ns = old_s.subtract(qs);
            old_s = std::move(s);
            s = std::move(ns);
            const auto qt = q.multiply(t);
            const auto nt = old_t.subtract(qt);
            old_t = std::move(t);
            t = std::move(nt);
        });
    }).and_then([&]() -> Result<ExtGcd> { return ExtGcd{.g = std::move(old_r), .s = std::move(old_s), .t = std::move(old_t)}; });
}

// Solve s*p + t*q = 1 for a coprime pair (p, q). Returns (s, t) reduced so the identity
// equals exactly 1; a non-constant gcd means the inputs were not coprime (domain_error).
struct Bezout {
    BigRationalPoly s;
    BigRationalPoly t;
};

auto bezout_one(const BigRationalPoly& p, const BigRationalPoly& q) -> Result<Bezout> {
    return ext_gcd(p, q).and_then([&](const auto& eg) -> Result<Bezout> {
        if (eg.g.degree() != 0) {
            return make_error<Bezout>(MathError::domain_error);  // not coprime
        }
        // g is a non-zero constant; scale s, t by 1/g so that s*p + t*q == 1.
        return BigRational::from_int(1).divide(eg.g.coefficient(0)).and_then([&](const auto& inv) -> Result<Bezout> {
            const auto s = eg.s.scale(inv);
            const auto t = eg.t.scale(inv);
            return Bezout{.s = std::move(s), .t = std::move(t)};
        });
    });
}

// --- Distinct-factor split --------------------------------------------------

// Given a proper R (deg R < deg prod pk) and pairwise-coprime prime powers pk, return
// numerators N with deg N[i] < deg pk[i] and R / prod pk == sum_i N[i] / pk[i].
auto split_distinct(const BigRationalPoly& r, std::span<const BigRationalPoly> pk)
    -> Result<std::vector<BigRationalPoly>> {
    using Nums = std::vector<BigRationalPoly>;
    Nums out;
    const std::size_t m = pk.size();
    if (m == 0) {
        return out;  // R is the zero polynomial here
    }
    // suffix[i] = product of pk[i+1 ..].
    std::vector<BigRationalPoly> suffix{one_poly()};
    for (const BigRationalPoly& p : pk.subspan(1) | std::views::reverse) {
        suffix.push_back(p.multiply(suffix.back()));
    }
    std::ranges::reverse(suffix);
    BigRationalPoly cur = r;
    auto rest = suffix.begin();
    return try_for_each(pk.first(m - 1), [&](const BigRationalPoly& p) -> Result<void> {
        const BigRationalPoly& qrest = *rest++;  // product of the remaining factors
        // s*p + t*qrest == 1
        return bezout_one(p, qrest).and_then([&](const auto& bz) -> Result<void> {
            // R/(p*qrest) = (R*t)/p + (R*s)/qrest, reduced to proper numerators:
            //   N_i = (cur * t) mod p,  cur' = (cur * s) mod qrest.
            const auto rt = cur.multiply(bz.t);
            return rt.divide(p).and_then([&](auto ni) -> Result<void> {
                const auto rs = cur.multiply(bz.s);
                return rs.divide(qrest).transform([&](auto next) {
                    out.push_back(std::move(ni.remainder));
                    cur = std::move(next.remainder);
                });
            });
        });
    }).and_then([&]() -> Result<Nums> {
        out.push_back(std::move(cur));  // last factor: deg cur < deg pk[m-1] already
        return std::move(out);
    });
}

// --- Base-b power expansion -------------------------------------------------

// Expand N / b^e = sum_{j=1}^{e} C_j / b^j with deg C_j < deg b. Returns C indexed by
// j-1: repeatedly divide by b to read off the base-b "digits" D_t (low order first),
// where C_{e-t} = D_t. deg N < e*deg b guarantees exactly e digits (the final quotient
// is zero).
auto power_expand(const BigRationalPoly& n, const BigRationalPoly& b, std::int64_t e)
    -> Result<std::vector<BigRationalPoly>> {
    using Digits = std::vector<BigRationalPoly>;
    Digits c;
    BigRationalPoly r = n;
    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, e)), [&](std::int64_t t) -> Result<void> {
        return r.divide(b).transform([&](auto dm) {
            // D_t = remainder is the numerator over b^{e-t}, i.e. C_{e-t}.
            c.push_back(std::move(dm.remainder));
            r = std::move(dm.quotient);
        });
    }).and_then([&]() -> Result<Digits> {
        std::ranges::reverse(c);
        return std::move(c);
    });
}

auto big_square_free(const BigRationalPoly& numerator,
                                   const BigRationalPoly& denominator)
    -> Result<BigTowers> {
    if (denominator.is_zero()) {
        return make_error<BigTowers>(MathError::division_by_zero);
    }
    // Normalise the denominator to monic, folding the leading constant into the
    // numerator so the rational function's value is unchanged: A/B == (A/lc)/(B/lc).
    const BigRational lc = denominator.leading_coefficient();
    return denominator.monic().and_then([&](const auto& bm) -> Result<BigTowers> {
        // lc != 0 (B is non-zero)
        return BigRational::from_int(1).divide(lc).and_then([&](const auto& inv_lc) -> Result<BigTowers> {
            const auto am = numerator.scale(inv_lc);
            // Split off the polynomial part: Am = P*Bm + R, deg R < deg Bm.
            return am.divide(bm).and_then([&](auto dm) -> Result<BigTowers> {
                BigTowers result;
                result.polynomial_part = std::move(dm.quotient);
                const BigRationalPoly remainder = std::move(dm.remainder);

                // Square-free factorization of the monic denominator: Bm = prod bases[k]^exps[k].
                return square_free_impl(bm).and_then([&](const auto& sqf) -> Result<BigTowers> {
                    // Assemble the pairwise-coprime prime powers pk[k] = bases[k]^exps[k].
                    std::vector<BigRationalPoly> bases;
                    std::vector<std::int64_t> exps;
                    std::vector<BigRationalPoly> prime_powers;
                    bases.reserve(sqf.size());
                    exps.reserve(sqf.size());
                    prime_powers.reserve(sqf.size());
                    return try_for_each(sqf, [&](const auto& entry) -> Result<void> {
                        const auto& [base, e] = entry;
                        return pow_poly(base, e).transform([&](auto pk) {
                            bases.push_back(base);
                            exps.push_back(e);
                            prime_powers.push_back(std::move(pk));
                        });
                    }).and_then([&] {
                        // Distinct-factor split of the proper part: R/Bm = sum_k N[k]/prime_powers[k].
                        return split_distinct(remainder, prime_powers);
                    }).and_then([&](auto numerators) -> Result<BigTowers> {
                        result.towers.reserve(bases.size());
                        for (std::size_t k = 0; k < bases.size(); ++k) {
                            result.towers.push_back({.base = std::move(bases[k]),
                                                     .exponent = exps[k],
                                                     .numerator = std::move(numerators[k])});
                        }
                        return std::move(result);
                    });
                });
            });
        });
    });
}

auto big_partial(const BigRationalPoly& numerator, const BigRationalPoly& denominator)
    -> Result<BigPartial> {
    return big_square_free(numerator, denominator).and_then([&](auto sf) -> Result<BigPartial> {
        BigPartial result;
        result.polynomial_part = std::move(sf.polynomial_part);
        // Expand each tower N / base^e across the ascending powers base^1 .. base^e.
        return try_for_each(sf.towers, [&](const auto& tower) -> Result<void> {
            return power_expand(tower.numerator, tower.base, tower.exponent).transform([&](auto digits) {
                std::int64_t j = 0;
                for (BigRationalPoly& cj : digits) {
                    ++j;
                    if (cj.is_zero()) {
                        continue;  // omit vanishing numerators
                    }
                    result.terms.push_back(
                        {.factor = tower.base, .power = j, .numerator = std::move(cj)});
                }
            });
        }).and_then([&]() -> Result<BigPartial> { return std::move(result); });
    });
}

}  // namespace

auto square_free_factorization(const RationalPoly& f)
    -> Result<std::vector<std::pair<RationalPoly, std::int64_t>>> {
    using Out = std::vector<std::pair<RationalPoly, std::int64_t>>;
    if (f.degree() > kMaxPartialFractionDegree) {
        return make_error<Out>(MathError::not_implemented);
    }
    return square_free_impl(BigRationalPoly::from_ratpoly(f)).and_then([&](const auto& wide) -> Result<Out> {
        Out out;
        return try_for_each(wide, [&](const auto& entry) -> Result<void> {
            const auto& [factor, multiplicity] = entry;
            return factor.to_ratpoly().transform([&](auto a) { out.emplace_back(std::move(a), multiplicity); });
        }).and_then([&]() -> Result<Out> { return std::move(out); });
    });
}

auto square_free_partial_fractions(const RationalPoly& numerator,
                                   const RationalPoly& denominator)
    -> Result<SquareFreePartialFraction> {
    using Out = SquareFreePartialFraction;
    if (denominator.is_zero()) {
        return make_error<Out>(MathError::division_by_zero);
    }
    if (std::max(numerator.degree(), denominator.degree()) > kMaxPartialFractionDegree) {
        return make_error<Out>(MathError::not_implemented);
    }
    return big_square_free(BigRationalPoly::from_ratpoly(numerator),
                                BigRationalPoly::from_ratpoly(denominator)).and_then([&](const auto& wide) -> Result<Out> {
        Out out;
        return wide.polynomial_part.to_ratpoly().and_then([&](auto polynomial) -> Result<Out> {
            out.polynomial_part = std::move(polynomial);
            for (const BigTower& tower : wide.towers) {
                auto base = tower.base.to_ratpoly();
                auto top = tower.numerator.to_ratpoly();
                if (!base || !top) {
                    return make_error<Out>(MathError::overflow);
                }
                out.towers.push_back({.base = *std::move(base),
                                      .exponent = tower.exponent,
                                      .numerator = *std::move(top)});
            }
            return std::move(out);
        });
    });
}

auto partial_fractions(const RationalPoly& numerator, const RationalPoly& denominator)
    -> Result<PartialFraction> {
    if (denominator.is_zero()) {
        return make_error<PartialFraction>(MathError::division_by_zero);
    }
    if (std::max(numerator.degree(), denominator.degree()) > kMaxPartialFractionDegree) {
        return make_error<PartialFraction>(MathError::not_implemented);
    }
    return big_partial(BigRationalPoly::from_ratpoly(numerator),
                            BigRationalPoly::from_ratpoly(denominator)).and_then([&](const auto& wide) -> Result<PartialFraction> {
        PartialFraction out;
        return wide.polynomial_part.to_ratpoly().and_then([&](auto polynomial) -> Result<PartialFraction> {
            out.polynomial_part = std::move(polynomial);
            for (const BigTerm& term : wide.terms) {
                auto factor = term.factor.to_ratpoly();
                auto top = term.numerator.to_ratpoly();
                if (!factor || !top) {
                    return make_error<PartialFraction>(MathError::overflow);
                }
                out.terms.push_back({.factor = *std::move(factor),
                                     .power = term.power,
                                     .numerator = *std::move(top)});
            }
            return std::move(out);
        });
    });
}

auto to_string(const PartialFraction& pf, std::string_view var) -> std::string {
    std::string out;
    bool first = true;
    if (!pf.polynomial_part.is_zero()) {
        out += pf.polynomial_part.to_string(var);
        first = false;
    }
    for (const auto& term : pf.terms) {
        if (!first) {
            out += " + ";
        }
        first = false;
        if (term.power == 1) {
            out += std::format("({})/({})", term.numerator.to_string(var),
                               term.factor.to_string(var));
        } else {
            out += std::format("({})/({})^{}", term.numerator.to_string(var),
                               term.factor.to_string(var), term.power);
        }
    }
    return out.empty() ? "0" : out;
}

}  // namespace nimblecas
