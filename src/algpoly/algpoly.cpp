// The implementation of nimblecas.algpoly.
// @author Olumuyiwa Oluwasanmi

module nimblecas.algpoly;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.algnum;

namespace nimblecas {
namespace {

// Drop trailing zero coefficients so the representation is canonical.
auto trim_alg(std::vector<AlgebraicNumber>& c) -> void {
    while (!c.empty() && c.back().is_zero()) {
        c.pop_back();
    }
}

}  // namespace

// --- factories --------------------------------------------------------------

auto AlgebraicPoly::zero(const NumberField& field) -> AlgebraicPoly {
    return AlgebraicPoly{field, {}};
}

auto AlgebraicPoly::from_coeffs(const NumberField& field, std::vector<AlgebraicNumber> coeffs)
    -> Result<AlgebraicPoly> {
    for (const AlgebraicNumber& c : coeffs) {
        if (!c.field().is_same(field)) {
            return make_error<AlgebraicPoly>(MathError::domain_error);
        }
    }
    trim_alg(coeffs);
    return AlgebraicPoly{field, std::move(coeffs)};
}

auto AlgebraicPoly::embed(const NumberField& field, const RationalPoly& p) -> AlgebraicPoly {
    std::vector<AlgebraicNumber> coeffs;
    const std::span<const Rational> rc = p.coefficients();
    coeffs.reserve(rc.size());
    for (const Rational& r : rc) {
        coeffs.push_back(field.from_rational(r));  // constant, always reduced; cannot fail
    }
    trim_alg(coeffs);
    return AlgebraicPoly{field, std::move(coeffs)};
}

// --- element access ---------------------------------------------------------

auto AlgebraicPoly::coefficient(std::size_t i) const -> AlgebraicNumber {
    return i < coeffs_.size() ? coeffs_[i] : field_.zero();
}

auto AlgebraicPoly::leading_coefficient() const -> AlgebraicNumber {
    return coeffs_.empty() ? field_.zero() : coeffs_.back();
}

auto AlgebraicPoly::is_equal(const AlgebraicPoly& o) const -> bool {
    if (!field_.is_same(o.field_) || coeffs_.size() != o.coeffs_.size()) {
        return false;
    }
    for (std::size_t i = 0; i < coeffs_.size(); ++i) {
        if (!coeffs_[i].is_equal(o.coeffs_[i])) {
            return false;
        }
    }
    return true;
}

// --- ring operations --------------------------------------------------------

auto AlgebraicPoly::add(const AlgebraicPoly& o) const -> Result<AlgebraicPoly> {
    if (!field_.is_same(o.field_)) {
        return make_error<AlgebraicPoly>(MathError::domain_error);
    }
    const std::size_t n = std::max(coeffs_.size(), o.coeffs_.size());
    std::vector<AlgebraicNumber> out;
    out.reserve(n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
        return coefficient(i).add(o.coefficient(i)).transform([&](auto s) { out.push_back(std::move(s)); });
    }).and_then([&]() -> Result<AlgebraicPoly> {
        trim_alg(out);
        return AlgebraicPoly{field_, std::move(out)};
    });
}

auto AlgebraicPoly::subtract(const AlgebraicPoly& o) const -> Result<AlgebraicPoly> {
    if (!field_.is_same(o.field_)) {
        return make_error<AlgebraicPoly>(MathError::domain_error);
    }
    const std::size_t n = std::max(coeffs_.size(), o.coeffs_.size());
    std::vector<AlgebraicNumber> out;
    out.reserve(n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
        return coefficient(i).subtract(o.coefficient(i)).transform([&](auto d) { out.push_back(std::move(d)); });
    }).and_then([&]() -> Result<AlgebraicPoly> {
        trim_alg(out);
        return AlgebraicPoly{field_, std::move(out)};
    });
}

auto AlgebraicPoly::multiply(const AlgebraicPoly& o) const -> Result<AlgebraicPoly> {
    if (!field_.is_same(o.field_)) {
        return make_error<AlgebraicPoly>(MathError::domain_error);
    }
    if (coeffs_.empty() || o.coeffs_.empty()) {
        return AlgebraicPoly{field_, {}};
    }
    std::vector<AlgebraicNumber> acc(coeffs_.size() + o.coeffs_.size() - 1, field_.zero());
    return try_for_each(std::views::iota(0UZ, coeffs_.size()), [&](std::size_t i) -> Result<void> {
        return try_for_each(std::views::iota(0UZ, o.coeffs_.size()), [&](std::size_t j) -> Result<void> {
            return coeffs_[i].multiply(o.coeffs_[j]).and_then([&](const auto& prod) { return acc[i + j].add(prod); }).transform([&](auto sum) { acc[i + j] = std::move(sum); });
        });
    }).and_then([&]() -> Result<AlgebraicPoly> {
        trim_alg(acc);
        return AlgebraicPoly{field_, std::move(acc)};
    });
}

auto AlgebraicPoly::scale(const AlgebraicNumber& c) const -> Result<AlgebraicPoly> {
    if (!c.field().is_same(field_)) {
        return make_error<AlgebraicPoly>(MathError::domain_error);
    }
    std::vector<AlgebraicNumber> out;
    out.reserve(coeffs_.size());
    return try_for_each(coeffs_, [&](const AlgebraicNumber& a) -> Result<void> {
        return a.multiply(c).transform([&](auto p) { out.push_back(std::move(p)); });
    }).and_then([&]() -> Result<AlgebraicPoly> {
        trim_alg(out);  // c may be zero
        return AlgebraicPoly{field_, std::move(out)};
    });
}

auto AlgebraicPoly::derivative() const -> Result<AlgebraicPoly> {
    if (coeffs_.size() < 2) {
        return AlgebraicPoly{field_, {}};  // constant or zero -> 0
    }
    std::vector<AlgebraicNumber> out;
    out.reserve(coeffs_.size() - 1);
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, coeffs_.size())), [&](std::size_t i) -> Result<void> {
        const AlgebraicNumber k = field_.from_rational(Rational::from_int(static_cast<std::int64_t>(i)));
        return coeffs_[i].multiply(k).transform([&](auto term) { out.push_back(std::move(term)); });
    }).and_then([&]() -> Result<AlgebraicPoly> {
        trim_alg(out);
        return AlgebraicPoly{field_, std::move(out)};
    });
}

auto AlgebraicPoly::evaluate(const AlgebraicNumber& x) const -> Result<AlgebraicNumber> {
    if (!x.field().is_same(field_)) {
        return make_error<AlgebraicNumber>(MathError::domain_error);
    }
    AlgebraicNumber acc = field_.zero();
    std::size_t i = coeffs_.size();
    return try_repeat([&] { return i-- > 0; }, [&]() -> Result<void> {
        return acc.multiply(x).and_then([&](const auto& mul) { return mul.add(coeffs_[i]); }).transform(assign_to(acc));
    }).and_then([&]() -> Result<AlgebraicNumber> { return std::move(acc); });
}

auto AlgebraicPoly::divide(const AlgebraicPoly& o) const -> Result<AlgPolyDivMod> {
    if (!field_.is_same(o.field_)) {
        return make_error<AlgPolyDivMod>(MathError::domain_error);
    }
    if (o.coeffs_.empty()) {
        return make_error<AlgPolyDivMod>(MathError::division_by_zero);
    }
    // o nonzero => leading nonzero
    return o.leading_coefficient().inverse().and_then([&](const auto& lead_inv) -> Result<AlgPolyDivMod> {
        const std::size_t d_o = o.coeffs_.size() - 1;
        std::vector<AlgebraicNumber> rem = coeffs_;  // working remainder
        std::vector<AlgebraicNumber> quo;
        if (coeffs_.size() > d_o) {
            quo.assign(coeffs_.size() - d_o, field_.zero());
        }
        return try_repeat([&] { return !rem.empty() && rem.size() - 1 >= d_o; }, [&]() -> Result<void> {
            const std::size_t shift = (rem.size() - 1) - d_o;
            return rem.back().multiply(lead_inv).and_then([&](const auto& factor) -> Result<void> {
                quo[shift] = factor;
                return try_for_each(std::views::iota(0UZ, d_o + 1), [&](std::size_t j) -> Result<void> {
                    return factor.multiply(o.coeffs_[j]).and_then([&](const auto& term) { return rem[shift + j].subtract(term); }).transform([&](auto diff) { rem[shift + j] = std::move(diff); });
                }).transform([&] {
                    trim_alg(rem);  // the top coefficient just cancelled
                });
            });
        }).and_then([&]() -> Result<AlgPolyDivMod> {
            trim_alg(quo);
            return AlgPolyDivMod{AlgebraicPoly{field_, std::move(quo)},
                                 AlgebraicPoly{field_, std::move(rem)}};
        });
    });
}

auto AlgebraicPoly::monic() const -> Result<AlgebraicPoly> {
    if (coeffs_.empty()) {
        return make_error<AlgebraicPoly>(MathError::division_by_zero);
    }
    return leading_coefficient().inverse().and_then([&](const auto& inv) -> Result<AlgebraicPoly> { return scale(inv); });
}

auto AlgebraicPoly::gcd(const AlgebraicPoly& o) const -> Result<AlgebraicPoly> {
    if (!field_.is_same(o.field_)) {
        return make_error<AlgebraicPoly>(MathError::domain_error);
    }
    AlgebraicPoly a = *this;
    AlgebraicPoly b = o;
    return try_repeat([&] { return !b.is_zero(); }, [&]() -> Result<void> {
        return a.divide(b).and_then([&](auto dm) -> Result<void> {
            a = std::move(b);
            const auto branch = [&]() -> Result<void> {
                if (dm.remainder.is_zero()) {
                    b = std::move(dm.remainder);
                } else {
                    // Re-normalise the remainder to monic each step to bound coefficient growth.
                    return dm.remainder.monic().transform(assign_to(b));
                }
                return {};
            };
            return branch();
        });
    }).and_then([&]() -> Result<AlgebraicPoly> {
        if (a.is_zero()) {
            return std::move(a);  // gcd(0, 0) == 0
        }
        return a.monic();
    });
}

auto AlgebraicPoly::to_string(std::string_view var, std::string_view alpha_var) const
    -> std::string {
    if (coeffs_.empty()) {
        return "0";
    }
    std::string out;
    bool first = true;
    for (std::size_t i = coeffs_.size(); i-- > 0;) {
        if (coeffs_[i].is_zero()) {
            continue;
        }
        if (!first) {
            out += " + ";
        }
        first = false;
        out += '(';
        out += coeffs_[i].to_string(alpha_var);
        out += ')';
        if (i == 1) {
            out += '*';
            out += var;
        } else if (i >= 2) {
            out += '*';
            out += var;
            out += '^';
            out += std::to_string(i);
        }
    }
    return first ? "0" : out;
}

}  // namespace nimblecas
