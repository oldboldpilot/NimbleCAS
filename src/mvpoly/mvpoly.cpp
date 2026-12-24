// Implementation of nimblecas.mvpoly: polynomials, exact division and the gcd.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mvpoly;

import nimblecas.railway;

namespace nimblecas {
namespace {

// Variables in order, each once, with a positive exponent.
auto canonicalise(Monomial& m) -> void {
    const bool done = std::ranges::is_sorted(m.powers, std::ranges::less_equal{}, [](const auto& power) -> const std::string& { return power.first; }) &&
                      std::ranges::none_of(m.powers, [](const auto& power) { return power.second == 0; });
    if (done) {
        return;
    }
    std::ranges::sort(m.powers, {}, [](const auto& power) -> const std::string& { return power.first; });
    std::vector<std::pair<std::string, std::size_t>> out;
    for (auto& [name, e] : m.powers) {
        if (e == 0) continue;
        if (!out.empty() && out.back().first == name) {
            out.back().second = add_saturating(out.back().second, e);
        } else {
            out.emplace_back(std::move(name), e);
        }
    }
    m.powers = std::move(out);
}

// Terms made from others by a product or a derivative are in order already: there only a
// degree that saturates can disturb it.
auto sort_terms(std::vector<MvTerm>& terms) -> void {
    const auto before = [](const MvTerm& a, const MvTerm& b) { return Monomial::grevlex(a.mon, b.mon) > 0; };
    if (!std::ranges::is_sorted(terms, before)) {
        std::ranges::sort(terms, before);
    }
}

// Terms in order, with those of one monomial added.
auto collected(std::vector<MvTerm> terms) -> std::vector<MvTerm> {
    std::vector<MvTerm> merged;
    merged.reserve(terms.size());
    for (MvTerm& t : terms) {
        if (t.coeff.is_zero()) {
            continue;
        }
        if (!merged.empty() && merged.back().mon == t.mon) {
            merged.back().coeff = merged.back().coeff.add(t.coeff);
            if (merged.back().coeff.is_zero()) {
                merged.pop_back();
            }
        } else {
            merged.push_back(std::move(t));
        }
    }
    return merged;
}

// The sum of two lists of terms in canonical form.
auto combined(std::vector<MvTerm> a, std::vector<MvTerm> b) -> std::vector<MvTerm> {
    if (a.empty() || b.empty()) {
        return a.empty() ? std::move(b) : std::move(a);
    }
    std::vector<MvTerm> out;
    out.reserve(a.size() + b.size());
    auto i = a.begin();
    auto j = b.begin();
    while (i != a.end() && j != b.end()) {
        const auto order = Monomial::grevlex(i->mon, j->mon);
        if (order == 0) {
            i->coeff = i->coeff.add(j->coeff);
            ++j;
            if (i->coeff.is_zero()) {
                ++i;
                continue;
            }
        }
        out.push_back(std::move(order >= 0 ? *i++ : *j++));
    }
    std::ranges::move(i, a.end(), std::back_inserter(out));
    std::ranges::move(j, b.end(), std::back_inserter(out));
    return out;
}

// The product of two lists of terms in canonical form, the first not empty: half and half.
auto product(std::span<const MvTerm> a, std::span<const MvTerm> b) -> std::vector<MvTerm> {
    if (a.size() > 1) {
        const std::size_t half = a.size() / 2;
        return combined(product(a.first(half), b), product(a.subspan(half), b));
    }
    std::vector<MvTerm> row;
    row.reserve(b.size());
    for (const MvTerm& t : b) {
        row.push_back({a.front().mon.multiply(t.mon), a.front().coeff.multiply(t.coeff)});
    }
    sort_terms(row);
    return collected(std::move(row));
}

}  // namespace

auto Monomial::grevlex(const Monomial& a, const Monomial& b) -> std::strong_ordering {
    if (const auto degrees = a.total_degree() <=> b.total_degree(); degrees != 0) {
        return degrees;
    }
    // From the last variable back. One that only one of them has decides against that one.
    auto i = a.powers.rbegin();
    auto j = b.powers.rbegin();
    for (; i != a.powers.rend() && j != b.powers.rend(); ++i, ++j) {
        if (const auto names = i->first <=> j->first; names != 0) {
            return names > 0 ? std::strong_ordering::less : std::strong_ordering::greater;
        }
        if (i->second != j->second) {
            return j->second <=> i->second;
        }
    }
    if (i != a.powers.rend()) {
        return std::strong_ordering::less;
    }
    return j != b.powers.rend() ? std::strong_ordering::greater : std::strong_ordering::equal;
}

auto MvPoly::in_order(std::vector<MvTerm> terms) -> MvPoly {
    MvPoly p;
    p.terms_ = std::move(terms);
    return p;
}

// --- Monomial and MvPoly ------------------------------------------------------

auto Monomial::total_degree() const noexcept -> std::size_t {
    std::size_t d = 0;
    for (const auto& [_, e] : powers) d = add_saturating(d, e);
    return d;
}

auto Monomial::degree_in(std::string_view var) const noexcept -> std::size_t {
    for (const auto& [v, e] : powers) {
        if (v == var) return e;
    }
    return 0;
}

auto Monomial::multiply(const Monomial& other) const -> Monomial {
    Monomial res;
    res.powers.reserve(powers.size() + other.powers.size());
    auto a = powers.begin();
    auto b = other.powers.begin();
    while (a != powers.end() && b != other.powers.end()) {
        if (const auto order = a->first <=> b->first; order != 0) {
            res.powers.push_back(order < 0 ? *a++ : *b++);
        } else {
            res.powers.emplace_back(a->first, add_saturating(a->second, b->second));
            ++a;
            ++b;
        }
    }
    res.powers.insert(res.powers.end(), a, powers.end());
    res.powers.insert(res.powers.end(), b, other.powers.end());
    return res;
}

auto Monomial::divisible_by(const Monomial& other) const noexcept -> bool {
    for (const auto& [v, e] : other.powers) {
        if (degree_in(v) < e) return false;
    }
    return true;
}

auto Monomial::divide_exact(const Monomial& other) const -> std::optional<Monomial> {
    if (!divisible_by(other)) return std::nullopt;
    Monomial res;
    for (const auto& [v, e] : powers) {
        const std::size_t oe = other.degree_in(v);
        if (e > oe) {
            res.powers.emplace_back(v, e - oe);
        }
    }
    return res;
}

auto Monomial::without_var(std::string_view var) const -> Monomial {
    Monomial res;
    for (const auto& [v, e] : powers) {
        if (v != var) res.powers.emplace_back(v, e);
    }
    return res;
}

auto Monomial::grevlex_greater(const Monomial& a, const Monomial& b) -> bool {
    return grevlex(a, b) > 0;
}

auto MvPoly::constant(BigRational c) -> MvPoly {
    MvPoly p;
    if (!c.is_zero()) {
        p.terms_.push_back(MvTerm{Monomial{}, std::move(c)});
    }
    return p;
}

auto MvPoly::variable(std::string name, std::size_t exp) -> MvPoly {
    if (exp == 0) return one();
    MvPoly p;
    Monomial m;
    m.powers.emplace_back(std::move(name), exp);
    p.terms_.push_back(MvTerm{std::move(m), BigRational::from_int(1)});
    return p;
}

auto MvPoly::from_terms(std::vector<MvTerm> terms) -> MvPoly {
    for (MvTerm& t : terms) {
        canonicalise(t.mon);
    }
    sort_terms(terms);
    return in_order(collected(std::move(terms)));
}

auto MvPoly::constant_value() const -> BigRational {
    if (terms_.empty()) return BigRational{};
    for (const auto& t : terms_) {
        if (t.mon.is_one()) return t.coeff;
    }
    return BigRational{};
}

auto MvPoly::variables() const -> std::vector<std::string> {
    std::vector<std::string> vars;
    for (const auto& t : terms_) {
        for (const auto& [v, _] : t.mon.powers) {
            vars.push_back(v);
        }
    }
    std::ranges::sort(vars);
    const auto [f, l] = std::ranges::unique(vars);
    vars.erase(f, l);
    return vars;
}

auto MvPoly::total_degree() const noexcept -> std::size_t {
    std::size_t d = 0;
    for (const auto& t : terms_) {
        d = std::max(d, t.mon.total_degree());
    }
    return d;
}

auto MvPoly::degree_in(std::string_view var) const noexcept -> std::size_t {
    std::size_t d = 0;
    for (const auto& t : terms_) {
        d = std::max(d, t.mon.degree_in(var));
    }
    return d;
}

auto MvPoly::operator-() const -> MvPoly {
    MvPoly out = *this;
    for (auto& t : out.terms_) t.coeff = t.coeff.negate();
    return out;
}

auto MvPoly::operator+(const MvPoly& rhs) const -> MvPoly {
    return in_order(combined(terms_, rhs.terms_));
}

auto MvPoly::operator-(const MvPoly& rhs) const -> MvPoly {
    return *this + (-rhs);
}

auto MvPoly::operator*(const MvPoly& rhs) const -> MvPoly {
    return is_zero() || rhs.is_zero() ? zero() : in_order(product(terms_, rhs.terms_));
}

auto MvPoly::scalar_mul(const BigRational& s) const -> MvPoly {
    if (s.is_zero() || is_zero()) return zero();
    MvPoly out = *this;
    for (auto& t : out.terms_) t.coeff = t.coeff.multiply(s);
    return out;
}

auto MvPoly::pow(std::size_t n) const -> MvPoly {
    MvPoly res = one();
    MvPoly base = *this;
    while (n > 0) {
        if (n & 1U) res = res * base;
        n >>= 1U;
        if (n > 0) base = base * base;
    }
    return res;
}

auto MvPoly::monic() const -> MvPoly {
    if (is_zero()) return zero();
    auto lc = terms_.front().coeff;
    auto inv = lc.reciprocal();
    if (!inv) return *this;
    return scalar_mul(*inv);
}

auto MvPoly::evaluate(const std::unordered_map<std::string, BigRational>& env) const -> Result<BigRational> {
    BigRational sum;
    return try_for_each(terms_, [&](const auto& t) -> Result<void> {
        BigRational term_val = t.coeff;
        return try_for_each(t.mon.powers, [&](const auto& entry) -> Result<void> {
            const auto& [v, e] = entry;
            auto it = env.find(v);
            if (it == env.end()) {
                return make_error<void>(MathError::domain_error);
            }
            if (e > kMaxMvExponent) {
                return make_error<void>(MathError::not_implemented);
            }
            return it->second.pow(static_cast<std::int64_t>(e)).transform([&](const auto& p) { term_val = term_val.multiply(p); });
        }).transform([&] { sum = sum.add(term_val); });
    }).and_then([&]() -> Result<BigRational> { return std::move(sum); });
}

auto MvPoly::partial_derivative(std::string_view var) const -> MvPoly {
    std::vector<MvTerm> out;
    for (const auto& t : terms_) {
        const std::size_t e = t.mon.degree_in(var);
        if (e == 0) continue;
        MvTerm d{t.mon, t.coeff.multiply(BigRational::from_bigint(BigInt::from_u64(e)))};
        const auto place = std::ranges::find(d.mon.powers, var, [](const auto& power) { return std::string_view{power.first}; });
        if (--place->second == 0) {
            d.mon.powers.erase(place);
        }
        out.push_back(std::move(d));
    }
    sort_terms(out);
    return in_order(std::move(out));
}

auto MvPoly::operator==(const MvPoly& other) const -> bool {
    return std::ranges::equal(terms_, other.terms_, [](const MvTerm& a, const MvTerm& b) {
        return a.coeff == b.coeff && a.mon == b.mon;
    });
}

// --- With limits --------------------------------------------------------------

auto exact_divide(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
    if (b.is_zero()) {
        return make_error<MvPoly>(MathError::division_by_zero);
    }
    if (a.is_zero()) {
        return MvPoly::zero();
    }

    MvPoly rem = a;
    std::vector<MvTerm> quot_terms;
    const Monomial& lt_b = b.leading_monomial();
    const BigRational& lc_b = b.leading_coeff();
    return lc_b.reciprocal().and_then([&](const auto& inv_lc_b) -> Result<MvPoly> {

        // Every step removes the leading term, but the steps and the remainder can both be huge.
        std::size_t work = 0;
        while (!rem.is_zero()) {
            work += rem.terms().size() + b.terms().size() + 16;
            if (work > kMaxMvDivisionWork) {
                return make_error<MvPoly>(MathError::not_implemented);
            }
            const Monomial& lt_r = rem.leading_monomial();
            auto qm = lt_r.divide_exact(lt_b);
            if (!qm) {
                return make_error<MvPoly>(MathError::domain_error);
            }
            const BigRational qc = rem.leading_coeff().multiply(inv_lc_b);
            MvPoly sub_poly = MvPoly::from_terms({MvTerm{*qm, qc}});
            quot_terms.push_back(MvTerm{std::move(*qm), qc});
            rem = rem - (sub_poly * b);
        }

        return MvPoly::from_terms(std::move(quot_terms));
    });
}

namespace {

// At least the bits of the largest numerator plus denominator, from the decimal length.
[[nodiscard]] auto coefficient_bits(const MvPoly& p) -> std::size_t {
    std::size_t most = 0;
    for (const MvTerm& t : p.terms()) {
        const std::size_t digits = t.coeff.numerator().to_string().size() +
                                   t.coeff.denominator().to_string().size();
        most = std::max(most, digits * 10 / 3);
    }
    return most;
}

// One product, taking its pairs of terms out of `left`.
[[nodiscard]] auto product_within(const MvPoly& a, const MvPoly& b, std::size_t& left)
    -> Result<MvPoly> {
    const std::size_t terms = a.terms().size();
    if (terms != 0 && b.terms().size() > left / terms) {
        return make_error<MvPoly>(MathError::not_implemented);
    }
    if (coefficient_bits(a) > kMaxMvCoefficientBits ||
        coefficient_bits(b) > kMaxMvCoefficientBits) {
        return make_error<MvPoly>(MathError::not_implemented);
    }
    left -= terms * b.terms().size();
    return a * b;
}

}  // namespace

auto checked_multiply(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
    std::size_t left = kMaxMvProductWork;
    return product_within(a, b, left);
}

auto checked_pow(const MvPoly& base, std::size_t n) -> Result<MvPoly> {
    std::size_t left = kMaxMvProductWork;
    MvPoly result = MvPoly::one();
    MvPoly square = base;
    while (n > 0) {
        if ((n & 1U) != 0U) {
            auto next = product_within(result, square, left);
            if (!next) {
                return next;
            }
            result = *std::move(next);
        }
        n >>= 1U;
        if (n > 0) {
            auto next = product_within(square, square, left);
            if (!next) {
                return next;
            }
            square = *std::move(next);
        }
    }
    return result;
}

auto divides(const MvPoly& a, const MvPoly& b) -> bool {
    return exact_divide(a, b).has_value();
}

namespace {

[[nodiscard]] auto make_int_primitive(const MvPoly& p) -> MvPoly {
    if (p.is_zero()) return MvPoly::zero();
    BigInt lcm_den = BigInt::from_u64(1);
    for (const auto& t : p.terms()) {
        const BigInt& d = t.coeff.denominator();
        const BigInt g_den = BigInt::gcd(lcm_den, d);
        if (auto q = lcm_den.divide(g_den)) {
            lcm_den = q->multiply(d);
        }
    }
    std::vector<BigInt> int_coeffs;
    int_coeffs.reserve(p.terms().size());
    BigInt g = BigInt::from_u64(0);
    for (const auto& t : p.terms()) {
        auto q = t.coeff.multiply(BigRational::from_bigint(lcm_den)).numerator();
        g = BigInt::gcd(g, q.abs());
        int_coeffs.push_back(std::move(q));
    }
    if (g.is_zero()) return MvPoly::zero();
    std::vector<MvTerm> out;
    out.reserve(p.terms().size());
    for (std::size_t i = 0; i < p.terms().size(); ++i) {
        auto div = int_coeffs[i].divmod(g);
        if (!div) return p;
        out.push_back(MvTerm{p.terms()[i].mon, BigRational::from_bigint(div->first)});
    }
    auto res = MvPoly::from_terms(std::move(out));
    if (!res.is_zero() && res.leading_coeff().sign() < 0) {
        res = -res;
    }
    return res;
}

// Split polynomial as univariate in `var`: coeffs[d] is in Z[vars \ {var}].
[[nodiscard]] auto coeffs_in_var(const MvPoly& p, std::string_view var) -> std::vector<MvPoly> {
    const std::size_t deg = p.degree_in(var);
    std::vector<std::vector<MvTerm>> buckets(deg + 1);
    for (const auto& t : p.terms()) {
        const std::size_t d = t.mon.degree_in(var);
        buckets[d].push_back(MvTerm{t.mon.without_var(var), t.coeff});
    }
    std::vector<MvPoly> out(deg + 1);
    for (std::size_t i = 0; i <= deg; ++i) {
        out[i] = MvPoly::from_terms(std::move(buckets[i]));
    }
    return out;
}

[[nodiscard]] auto mvgcd_impl(const MvPoly& a_in, const MvPoly& b_in, std::size_t& work) -> Result<MvPoly>;

[[nodiscard]] auto content_in_var(const MvPoly& p, std::string_view var, std::size_t& work)
    -> Result<MvPoly> {
    auto cs = coeffs_in_var(p, var);
    MvPoly c = MvPoly::zero();
    return try_find_first(cs, [&](const auto& ci) -> Result<std::optional<MvPoly>> {
        if (ci.is_zero()) return {};
        const auto branch = [&]() -> Result<void> {
            if (c.is_zero()) {
                c = make_int_primitive(ci);
            } else {
                return mvgcd_impl(c, ci, work).transform(assign_to(c));
            }
            return {};
        };
        return branch().and_then([&]() -> Result<std::optional<MvPoly>> {
            if (c.is_constant()) {
                return MvPoly::one();
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<MvPoly> {
        if (decided) {
            return *std::move(decided);
        }
        return c.is_zero() ? MvPoly::one() : c;
    });
}

[[nodiscard]] auto pseudo_rem_var(const MvPoly& a, const MvPoly& b, std::string_view var,
                                  std::size_t& work) -> Result<MvPoly> {
    if (a.is_zero() || b.is_zero()) return MvPoly::zero();
    const std::size_t db = b.degree_in(var);
    auto b_cs = coeffs_in_var(b, var);
    const MvPoly& lcb = b_cs[db];

    MvPoly r = a;
    while (!r.is_zero() && r.degree_in(var) >= db) {
        const std::size_t dr = r.degree_in(var);
        auto r_cs = coeffs_in_var(r, var);
        const MvPoly& lcr = r_cs[dr];
        const std::size_t shift = dr - db;
        MvPoly term = lcr * MvPoly::variable(std::string(var), shift);
        work += r.terms().size() * lcb.terms().size() + term.terms().size() * b.terms().size() + 16;
        if (work > kMaxMvGcdWork) {
            return make_error<MvPoly>(MathError::not_implemented);
        }
        r = (r * lcb) - (term * b);
    }
    return r;
}

[[nodiscard]] auto mvgcd_impl(const MvPoly& a_in, const MvPoly& b_in, std::size_t& work)
    -> Result<MvPoly> {
    if (a_in.is_zero() && b_in.is_zero()) return MvPoly::zero();
    if (a_in.is_zero()) return make_int_primitive(b_in);
    if (b_in.is_zero()) return make_int_primitive(a_in);

    MvPoly a = make_int_primitive(a_in);
    MvPoly b = make_int_primitive(b_in);

    auto vars_a = a.variables();
    auto vars_b = b.variables();
    if (vars_a.empty() || vars_b.empty()) {
        return MvPoly::one();
    }

    // Pick a shared variable if one exists; otherwise GCD of coprime variable sets is 1.
    std::string pivot;
    for (const auto& va : vars_a) {
        if (std::ranges::binary_search(vars_b, va)) {
            pivot = va;
            break;
        }
    }
    if (pivot.empty()) {
        return MvPoly::one();
    }

    return zip_results(content_in_var(a, pivot, work), content_in_var(b, pivot, work)).and_then(unpacked([&](const auto& ca, const auto& cb) -> Result<MvPoly> {

        return mvgcd_impl(ca, cb, work).and_then([&](const auto& common_c) -> Result<MvPoly> {

            return zip_results(exact_divide(a, ca), exact_divide(b, cb)).and_then(unpacked([&](const auto& ppa, const auto& ppb) -> Result<MvPoly> {

                MvPoly u = make_int_primitive(ppa);
                MvPoly v = make_int_primitive(ppb);
                if (u.degree_in(pivot) < v.degree_in(pivot)) {
                    std::swap(u, v);
                }

                // Primitive remainders of u and v until v has nothing left to say.
                return try_repeat([&] { return !v.is_zero(); }, [&]() -> Result<void> {
                    if (v.degree_in(pivot) == 0) {
                        u = MvPoly::one();
                        v = MvPoly::zero();
                        return {};
                    }
                    return pseudo_rem_var(u, v, pivot, work).and_then([&](const MvPoly& r) -> Result<void> {
                        if (r.is_zero()) {
                            u = std::exchange(v, MvPoly::zero());
                            return {};
                        }
                        return content_in_var(r, pivot, work).and_then([&](const MvPoly& cr) { return exact_divide(r, cr); }).transform([&](const MvPoly& ppr) {
                            u = std::exchange(v, make_int_primitive(ppr));
                        });
                    });
                }).transform([&] { return make_int_primitive(common_c * u); });
            }));
        });
    }));
}

// --- the heuristic gcd (B. Char, K. Geddes, G. Gonnet, J. Symbolic Comput. 7 (1989) 31) -----------------------
// The variables are replaced by great numbers one after the other, the gcd of the numbers is taken, and its digits in the base
// of these numbers are the coefficients. A result that divides both is the gcd, because the base is above twice the
// smaller one of the two greatest coefficients.

// Numbers of more bits than this are left to the modular gcd.
constexpr std::int64_t kMaxHeuristicBits = 20'000;
constexpr int kHeuristicTrials = 4;

// For polynomials with whole coefficients.
[[nodiscard]] auto content_of(const MvPoly& p) -> BigInt {
    return std::ranges::fold_left(p.terms(), BigInt{}, [](const BigInt& g, const MvTerm& t) { return BigInt::gcd(g, t.coeff.numerator()); });
}
[[nodiscard]] auto greatest_coefficient(const MvPoly& p) -> BigInt {
    return std::ranges::fold_left(p.terms(), BigInt{}, [](const BigInt& m, const MvTerm& t) { return std::max(m, t.coeff.numerator().abs()); });
}
[[nodiscard]] auto divided_by(const MvPoly& p, const BigInt& c) -> Result<MvPoly> {
    return BigRational::from_bigint(c).reciprocal().transform([&](const BigRational& q) { return p.scalar_mul(q); });
}
// The digits of p in the base xi, from -xi/2 to xi/2, as the coefficients of a polynomial in var.
[[nodiscard]] auto from_digits(MvPoly p, const std::string& var, const BigInt& xi) -> Result<MvPoly> {
    struct State {
        MvPoly rest;
        std::size_t power = 0;
        std::vector<MvTerm> terms;
    };
    return try_while(State{std::move(p), 0, {}}, [](const State& s) { return !s.rest.is_zero(); }, [&](State s) {
        std::vector<MvTerm> rest;
        return try_for_each(s.rest.terms(), [&](const MvTerm& t) {
            return t.coeff.numerator().divmod(xi).transform([&](const auto& qr) {
                auto [quotient, digit] = qr;
                if (const BigInt twice = digit.add(digit); twice.abs() > xi) {
                    const BigInt one = BigInt::from_i64(twice.is_negative() ? -1 : 1);
                    digit = digit.subtract(one.multiply(xi));
                    quotient = quotient.add(one);
                }
                if (!digit.is_zero()) {
                    s.terms.push_back({t.mon.multiply(MvPoly::variable(var, s.power).leading_monomial()), BigRational::from_bigint(digit)});
                }
                if (!quotient.is_zero()) {
                    rest.push_back({t.mon, BigRational::from_bigint(quotient)});
                }
            });
        }).transform([&] { return State{MvPoly::from_terms(std::move(rest)), s.power + 1, std::move(s.terms)}; });
    }).transform([](State s) { return MvPoly::from_terms(std::move(s.terms)); });
}
// The gcd of two polynomials with whole coefficients that are not 0, overflow when the numbers get too long, or not_converged.
[[nodiscard]] auto heuristic_gcd(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
    const BigInt in_a = content_of(a);
    const BigInt in_b = content_of(b);
    const MvPoly number = MvPoly::constant(BigRational::from_bigint(BigInt::gcd(in_a, in_b)));
    std::vector<std::string> names = a.variables();
    if (names.empty() || b.is_constant()) {
        return number;
    }
    const std::string var = names.front();
    return zip_results(divided_by(a, in_a), divided_by(b, in_b)).and_then(unpacked([&](const MvPoly& f, const MvPoly& g) -> Result<MvPoly> {
        const std::vector<MvPoly> in_f = coeffs_in_var(f, var);
        const std::vector<MvPoly> in_g = coeffs_in_var(g, var);
        BigInt xi = std::min(greatest_coefficient(f), greatest_coefficient(g)).multiply(BigInt::from_i64(2)).add(BigInt::from_i64(29));
        for (int trial = 0; trial < kHeuristicTrials; ++trial) {
            if (static_cast<double>(xi.bit_length()) * static_cast<double>(std::max(in_f.size(), in_g.size())) > static_cast<double>(kMaxHeuristicBits)) {
                return make_error<MvPoly>(MathError::overflow);
            }
            const auto at = [&](const std::vector<MvPoly>& c) {
                const BigRational x = BigRational::from_bigint(xi);
                return std::ranges::fold_left(c | std::views::reverse, MvPoly::zero(), [&](const MvPoly& sum, const MvPoly& next) { return sum.scalar_mul(x) + next; });
            };
            const MvPoly f_at = at(in_f);
            const MvPoly g_at = at(in_g);
            if (!f_at.is_zero() && !g_at.is_zero()) {
                const auto found = heuristic_gcd(f_at, g_at).and_then([&](const MvPoly& h) { return from_digits(h, var, xi); }).transform(make_int_primitive);
                if (found == std::unexpected(MathError::overflow)) {
                    return found;  // greater numbers do not help
                }
                if (found.transform([&](const MvPoly& h) { return divides(f, h) && divides(g, h); }).value_or(false)) {
                    return found.transform([&](const MvPoly& h) { return h * number; });
                }
            }
            // Another number without a pattern.
            xi = xi.multiply(BigInt::from_i64(73794)).divide(BigInt::from_i64(27011)).value_or(xi);
        }
        return make_error<MvPoly>(MathError::not_converged);
    }));
}

// The exponents of a variable in a polynomial: the least one and the greatest common divisor of the distances from it.
struct Exponents {
    std::size_t least = 0;
    std::size_t step = 0;
};
[[nodiscard]] auto exponents_of(const MvPoly& p) -> std::map<std::string, Exponents> {
    std::map<std::string, Exponents> out;
    for (const std::string& name : p.variables()) {
        const auto all = p.terms() | std::views::transform([&](const MvTerm& t) { return t.mon.degree_in(name); });
        const std::size_t least = std::ranges::min(all);
        out[name] = {least, std::ranges::fold_left(all, 0UZ, [&](std::size_t g, std::size_t k) { return std::gcd(g, k - least); })};
    }
    return out;
}
[[nodiscard]] auto homogeneous(const MvPoly& p) -> bool {
    return std::ranges::all_of(p.terms(), [d = p.total_degree()](const MvTerm& t) { return t.mon.total_degree() == d; });
}
// p with each exponent k of a variable replaced by to(name, k).
[[nodiscard]] auto with_exponents(const MvPoly& p, const auto& to) -> MvPoly {
    std::vector<MvTerm> terms = p.terms();
    for (MvTerm& t : terms) {
        std::map<std::string, std::size_t> powers;
        for (const std::string& name : p.variables()) {
            powers[name] = to(name, t.mon.degree_in(name));
        }
        t.mon.powers.assign_range(powers | std::views::filter([](const auto& power) { return power.second != 0; }));
    }
    return MvPoly::from_terms(std::move(terms));
}

}  // namespace

auto mvgcd(const MvPoly& a, const MvPoly& b) -> Result<MvPoly> {
    if (a.is_zero() && b.is_zero()) return MvPoly::zero();
    if (a.is_zero()) return b.monic();
    if (b.is_zero()) return a.monic();

    // A monomial is taken out of each, and x^s replaced by x where only powers of x^s are left in both.
    const auto in_a = exponents_of(a);
    const auto in_b = exponents_of(b);
    std::map<std::string, std::size_t> steps;
    const auto note = [&](const std::map<std::string, Exponents>& all) {
        std::ranges::for_each(all, [&](const auto& entry) { steps[entry.first] = std::gcd(steps[entry.first], entry.second.step); });
    };
    note(in_a);
    note(in_b);
    MvPoly shared = MvPoly::one();
    for (const auto& [name, e] : in_a) {
        if (in_b.contains(name)) {
            shared = shared * MvPoly::variable(name, std::min(e.least, in_b.at(name).least));
        }
    }
    const auto small = [&](const MvPoly& p, const std::map<std::string, Exponents>& e) {
        return with_exponents(p, [&](const std::string& name, std::size_t k) { return steps.at(name) == 0 ? 0 : (k - e.at(name).least) / steps.at(name); });
    };
    const MvPoly f = small(a, in_a);
    const MvPoly g = small(b, in_b);
    if (f.is_constant() || g.is_constant()) {
        return shared;
    }
    if (f.variables().size() > 1 && homogeneous(f) && homogeneous(g)) {
        // One variable is set to 1 and put back in by the degree.
        const std::string last = f.variables().back();
        const auto without = [&](const MvPoly& p) { return with_exponents(p, [&](const std::string& name, std::size_t k) { return name == last ? 0 : k; }); };
        return mvgcd(without(f), without(g)).transform([&](const MvPoly& part) {
            const std::size_t degree = part.total_degree();
            std::vector<MvTerm> terms = part.terms();
            for (MvTerm& t : terms) {
                t.mon = t.mon.multiply(MvPoly::variable(last, degree - t.mon.total_degree()).leading_monomial());
            }
            return (shared * with_exponents(MvPoly::from_terms(std::move(terms)), [&](const std::string& name, std::size_t k) { return k * steps.at(name); })).monic();
        });
    }
    // Powers of one polynomial are the usual denominators.
    if (divides(f, g) || divides(g, f)) {
        return (shared * with_exponents(f.total_degree() < g.total_degree() ? f : g, [&](const std::string& name, std::size_t k) { return k * steps.at(name); })).monic();
    }
    return heuristic_gcd(make_int_primitive(f), make_int_primitive(g)).or_else([&](MathError) { return sparse_modular_gcd(f, g); }).or_else([&](MathError) -> Result<MvPoly> {
        if (f.total_degree() > kMaxMvGcdDegree || g.total_degree() > kMaxMvGcdDegree) {
            return make_error<MvPoly>(MathError::not_implemented);
        }
        std::size_t work = 0;
        return mvgcd_impl(f, g, work);
    }).and_then([&](const MvPoly& common) -> Result<MvPoly> {
        if (!divides(f, common) || !divides(g, common)) {
            return make_error<MvPoly>(MathError::domain_error);
        }
        return (shared * with_exponents(common, [&](const std::string& name, std::size_t k) { return k * steps.at(name); })).monic();
    });
}

}  // namespace nimblecas
