// The implementation of nimblecas.bigalgpoly.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bigalgpoly;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigalgnum;

namespace nimblecas {
namespace {

// Drop trailing zero coefficients so the representation is canonical.
auto trim_bigalg(std::vector<BigAlgebraicNumber>& c) -> void {
    while (!c.empty() && c.back().is_zero()) {
        c.pop_back();
    }
}

}  // namespace

// --- factories --------------------------------------------------------------

auto BigAlgebraicPoly::zero(const BigNumberField& field) -> BigAlgebraicPoly {
    return BigAlgebraicPoly{field, {}};
}

auto BigAlgebraicPoly::from_coeffs(const BigNumberField& field,
                                   std::vector<BigAlgebraicNumber> coeffs)
    -> Result<BigAlgebraicPoly> {
    for (const BigAlgebraicNumber& c : coeffs) {
        if (!c.field().is_same(field)) {
            return make_error<BigAlgebraicPoly>(MathError::domain_error);
        }
    }
    trim_bigalg(coeffs);
    return BigAlgebraicPoly{field, std::move(coeffs)};
}

auto BigAlgebraicPoly::embed(const BigNumberField& field, const BigRationalPoly& p)
    -> BigAlgebraicPoly {
    std::vector<BigAlgebraicNumber> coeffs;
    const std::span<const BigRational> rc = p.coefficients();
    coeffs.reserve(rc.size());
    for (const BigRational& r : rc) {
        coeffs.push_back(field.from_bigrational(r));  // constant, always reduced; cannot fail
    }
    trim_bigalg(coeffs);
    return BigAlgebraicPoly{field, std::move(coeffs)};
}

// --- element access ---------------------------------------------------------

auto BigAlgebraicPoly::coefficient(std::size_t i) const -> BigAlgebraicNumber {
    return i < coeffs_.size() ? coeffs_[i] : field_.zero();
}

auto BigAlgebraicPoly::leading_coefficient() const -> BigAlgebraicNumber {
    return coeffs_.empty() ? field_.zero() : coeffs_.back();
}

auto BigAlgebraicPoly::is_equal(const BigAlgebraicPoly& o) const -> bool {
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

auto BigAlgebraicPoly::add(const BigAlgebraicPoly& o) const -> Result<BigAlgebraicPoly> {
    if (!field_.is_same(o.field_)) {
        return make_error<BigAlgebraicPoly>(MathError::domain_error);
    }
    const std::size_t n = std::max(coeffs_.size(), o.coeffs_.size());
    std::vector<BigAlgebraicNumber> out;
    out.reserve(n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
        return coefficient(i).add(o.coefficient(i)).transform([&](auto s) { out.push_back(std::move(s)); });
    }).and_then([&]() -> Result<BigAlgebraicPoly> {
        trim_bigalg(out);
        return BigAlgebraicPoly{field_, std::move(out)};
    });
}

auto BigAlgebraicPoly::subtract(const BigAlgebraicPoly& o) const -> Result<BigAlgebraicPoly> {
    if (!field_.is_same(o.field_)) {
        return make_error<BigAlgebraicPoly>(MathError::domain_error);
    }
    const std::size_t n = std::max(coeffs_.size(), o.coeffs_.size());
    std::vector<BigAlgebraicNumber> out;
    out.reserve(n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
        return coefficient(i).subtract(o.coefficient(i)).transform([&](auto d) { out.push_back(std::move(d)); });
    }).and_then([&]() -> Result<BigAlgebraicPoly> {
        trim_bigalg(out);
        return BigAlgebraicPoly{field_, std::move(out)};
    });
}

auto BigAlgebraicPoly::multiply(const BigAlgebraicPoly& o) const -> Result<BigAlgebraicPoly> {
    if (!field_.is_same(o.field_)) {
        return make_error<BigAlgebraicPoly>(MathError::domain_error);
    }
    if (coeffs_.empty() || o.coeffs_.empty()) {
        return BigAlgebraicPoly{field_, {}};
    }
    std::vector<BigAlgebraicNumber> acc(coeffs_.size() + o.coeffs_.size() - 1, field_.zero());
    return try_for_each(std::views::iota(0UZ, coeffs_.size()), [&](std::size_t i) -> Result<void> {
        return try_for_each(std::views::iota(0UZ, o.coeffs_.size()), [&](std::size_t j) -> Result<void> {
            return coeffs_[i].multiply(o.coeffs_[j]).and_then([&](const auto& prod) { return acc[i + j].add(prod); }).transform([&](auto sum) { acc[i + j] = std::move(sum); });
        });
    }).and_then([&]() -> Result<BigAlgebraicPoly> {
        trim_bigalg(acc);
        return BigAlgebraicPoly{field_, std::move(acc)};
    });
}

auto BigAlgebraicPoly::scale(const BigAlgebraicNumber& c) const -> Result<BigAlgebraicPoly> {
    if (!c.field().is_same(field_)) {
        return make_error<BigAlgebraicPoly>(MathError::domain_error);
    }
    std::vector<BigAlgebraicNumber> out;
    out.reserve(coeffs_.size());
    return try_for_each(coeffs_, [&](const BigAlgebraicNumber& a) -> Result<void> {
        return a.multiply(c).transform([&](auto p) { out.push_back(std::move(p)); });
    }).and_then([&]() -> Result<BigAlgebraicPoly> {
        trim_bigalg(out);  // c may be zero
        return BigAlgebraicPoly{field_, std::move(out)};
    });
}

auto BigAlgebraicPoly::derivative() const -> Result<BigAlgebraicPoly> {
    if (coeffs_.size() < 2) {
        return BigAlgebraicPoly{field_, {}};  // constant or zero -> 0
    }
    std::vector<BigAlgebraicNumber> out;
    out.reserve(coeffs_.size() - 1);
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, coeffs_.size())), [&](std::size_t i) -> Result<void> {
        const BigAlgebraicNumber k =
            field_.from_bigrational(BigRational::from_int(static_cast<std::int64_t>(i)));
        return coeffs_[i].multiply(k).transform([&](auto term) { out.push_back(std::move(term)); });
    }).and_then([&]() -> Result<BigAlgebraicPoly> {
        trim_bigalg(out);
        return BigAlgebraicPoly{field_, std::move(out)};
    });
}

auto BigAlgebraicPoly::evaluate(const BigAlgebraicNumber& x) const -> Result<BigAlgebraicNumber> {
    if (!x.field().is_same(field_)) {
        return make_error<BigAlgebraicNumber>(MathError::domain_error);
    }
    BigAlgebraicNumber acc = field_.zero();
    std::size_t i = coeffs_.size();
    return try_repeat([&] { return i-- > 0; }, [&]() -> Result<void> {
        return acc.multiply(x).and_then([&](const auto& mul) { return mul.add(coeffs_[i]); }).transform(assign_to(acc));
    }).and_then([&]() -> Result<BigAlgebraicNumber> { return std::move(acc); });
}

auto BigAlgebraicPoly::divide(const BigAlgebraicPoly& o) const -> Result<BigAlgPolyDivMod> {
    if (!field_.is_same(o.field_)) {
        return make_error<BigAlgPolyDivMod>(MathError::domain_error);
    }
    if (o.coeffs_.empty()) {
        return make_error<BigAlgPolyDivMod>(MathError::division_by_zero);
    }
    // o nonzero => leading nonzero
    return o.leading_coefficient().inverse().and_then([&](const auto& lead_inv) -> Result<BigAlgPolyDivMod> {
        const std::size_t d_o = o.coeffs_.size() - 1;
        std::vector<BigAlgebraicNumber> rem = coeffs_;  // working remainder
        std::vector<BigAlgebraicNumber> quo;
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
                    trim_bigalg(rem);  // the top coefficient just cancelled
                });
            });
        }).and_then([&]() -> Result<BigAlgPolyDivMod> {
            trim_bigalg(quo);
            return BigAlgPolyDivMod{BigAlgebraicPoly{field_, std::move(quo)},
                                    BigAlgebraicPoly{field_, std::move(rem)}};
        });
    });
}

auto BigAlgebraicPoly::monic() const -> Result<BigAlgebraicPoly> {
    if (coeffs_.empty()) {
        return make_error<BigAlgebraicPoly>(MathError::division_by_zero);
    }
    return leading_coefficient().inverse().and_then([&](const auto& inv) -> Result<BigAlgebraicPoly> { return scale(inv); });
}

auto BigAlgebraicPoly::gcd(const BigAlgebraicPoly& o) const -> Result<BigAlgebraicPoly> {
    if (!field_.is_same(o.field_)) {
        return make_error<BigAlgebraicPoly>(MathError::domain_error);
    }
    BigAlgebraicPoly a = *this;
    BigAlgebraicPoly b = o;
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
    }).and_then([&]() -> Result<BigAlgebraicPoly> {
        if (a.is_zero()) {
            return std::move(a);  // gcd(0, 0) == 0
        }
        return a.monic();
    });
}

auto BigAlgebraicPoly::to_string(std::string_view var, std::string_view alpha_var) const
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
