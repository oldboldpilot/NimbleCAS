// Fuzz tests for nimblecas.numberfield (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.finite_field;
import nimblecas.numberfield;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::nf;

namespace {

using i64 = std::int64_t;
using Picks = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(i64 v) -> BigInt { return BigInt::from_i64(v); }
auto rat(const BigInt& v) -> BigRational { return BigRational::from_bigint(v); }

auto field_of(Picks c) -> Result<Field> {
    c.push_back(1);
    return Field::make(std::ranges::to<std::vector<BigInt>>(
        c | std::views::transform([](i64 v) { return big(v); })));
}

// The element with the given coefficients, cut or padded to the degree.
auto element_of(const Field& k, const Picks& c) -> Element {
    Element out;
    for (std::size_t i = 0; i < k.degree(); ++i) {
        out.push_back(BigRational::from_int(i < c.size() ? c.at(i) : 0));
    }
    return out;
}

auto is_zero(const Element& a) -> bool { return std::ranges::all_of(a, &BigRational::is_zero); }

auto rings(const Picks& c, i64 shift) -> fuzz::Verdict {
    const auto k = field_of(c);
    if (!k) {
        return k == std::unexpected(MathError::domain_error) ? fuzz::skip()
                                                    : fuzz::Verdict{"refused a small field"};
    }
    // disc(O) [O : Z[t]]^2 = disc f, computed here from the norm of f'(t).
    Element slope = element_of(*k, {});
    for (std::size_t i = 0; i < k->degree(); ++i) {
        const std::size_t above = i + 1;
        slope.at(i) = rat(k->polynomial().at(above).multiply(big(static_cast<i64>(above))));
    }
    const std::size_t n = k->degree();
    const auto norm = k->norm(slope);
    if (!norm) { return "norm gives an error"; }
    const BigRational poly_disc = (n * (n - 1) / 2) % 2 == 0 ? *norm : norm->negate();
    if (rat(k->discriminant().multiply(k->index()).multiply(k->index())) != poly_disc) {
        return "disc times index squared";
    }
    // Stickelberger, and Brill's sign.
    const BigInt four = big(4);
    const auto residue = k->discriminant().mod(four).and_then([&](const auto& value) { return value.add(four).mod(four); });
    if (!residue) { return "mod gives an error"; }
    if ((*residue != big(0) && *residue != big(1)) ||
        (k->discriminant().sign() < 0) != (k->signature().complex_pairs % 2 == 1)) {
        return "Stickelberger or Brill";
    }
    for (const Element& w : k->integral_basis()) {
        const auto p = k->characteristic_polynomial(w);
        if (!p || !std::ranges::all_of(*p, &BigRational::is_integer)) {
            return "a basis element is not an algebraic integer";
        }
    }
    // f(x + shift) defines the same field and the same ring Z[t].
    std::vector<BigInt> moved = k->polynomial();
    for (std::size_t i = 0; i + 1 < moved.size(); ++i) {
        for (std::size_t j = moved.size() - 1; j-- > i;) {
            const std::size_t above = j + 1;
            moved[j] = moved[j].add(moved[above].multiply(big(shift)));
        }
    }
    const auto other = Field::make(moved);
    return holds(other && other->discriminant() == k->discriminant() &&
                     other->index() == k->index() && other->signature() == k->signature(),
                 "changed by a shift");
}

auto primes(const Picks& c, i64 which) -> fuzz::Verdict {
    const auto k = field_of(c);
    if (!k) {
        return fuzz::skip();
    }
    const std::array<i64, 8> list{2, 3, 5, 7, 11, 13, 101, 65537};
    const i64 p = list.at(static_cast<std::size_t>(which));
    const auto above = k->factor_prime(big(p));
    if (!above) {
        return "no factorization";
    }
    Ideal product = k->unit_ideal();
    std::size_t total = 0;
    std::map<std::size_t, std::size_t> degrees;
    for (const auto& q : *above) {
        for (std::size_t i = 0; i < q.ramification; ++i) {
            const auto product_result = k->product(product, q.ideal);
            if (!product_result) { return "product gives an error"; }
            product = *product_result;
        }
        total += q.ramification * q.residue_degree;
        degrees[q.residue_degree] += q.ramification;
        if (k->norm(q.ideal) != rat(big(p).pow(q.residue_degree))) {
            return "norm of a prime";
        }
    }
    Element scalar = element_of(*k, {p});
    if (total != k->degree() || k->ideal({scalar}) != product) {
        return "the primes do not multiply to p";
    }
    // p divides the discriminant exactly when it ramifies.
    const bool ramified = std::ranges::any_of(
        *above, [](const PrimeIdeal& q) { return q.ramification > 1; });
    const auto mod_result = k->discriminant().mod(big(p));
    if (!mod_result) { return "mod gives an error"; }
    if (ramified != mod_result->is_zero()) {
        return "ramification and discriminant";
    }
    // Dedekind: away from the index the primes follow the factors of f modulo p.
    const auto mod_result_2 = k->index().mod(big(p));
    if (!mod_result_2) { return "mod gives an error"; }
    if (mod_result_2->is_zero()) {
        return fuzz::pass();
    }
    const auto extension_result = gf::Field::extension(static_cast<std::uint64_t>(p), 1);
    if (!extension_result) { return "extension gives an error"; }
    const gf::PolynomialRing ring(*extension_result);
    gf::FieldPoly f;
    for (const BigInt& a : k->polynomial()) {
        const auto r = a.mod(big(p)).and_then([&](const auto& value) { return value.add(big(p)).mod(big(p)); });
        if (!r) { return "mod gives an error"; }
        f.push_back({std::stoull(r->to_string())});
    }
    std::map<std::size_t, std::size_t> expected;
    const auto factors = ring.factor(f);
    if (!factors) { return "factor gives an error"; }
    for (const auto& [g, multiplicity] : factors->factors) {
        const std::size_t degree = g.size() - 1;
        expected[degree] += multiplicity;
    }
    return holds(degrees == expected, "Dedekind's theorem");
}

auto ideals(const Picks& c, const Picks& x, const Picks& y, const Picks& z) -> fuzz::Verdict {
    const auto k = field_of(c);
    if (!k) {
        return fuzz::skip();
    }
    const Element a = element_of(*k, x);
    const Element b = element_of(*k, y);
    const Element d = element_of(*k, z);
    if (is_zero(a) || is_zero(b) || is_zero(d)) {
        return fuzz::skip();
    }
    const auto i = k->ideal({a, b});
    const auto j = k->ideal({d});
    if (!i || !j) { return "ideal gives an error"; }
    const auto ij = k->product(*i, *j);
    const auto norm_d = k->norm(d);
    if (!ij || !norm_d) { return "product or norm gives an error"; }
    if (k->norm(*j) != (norm_d->sign() < 0 ? norm_d->negate() : *norm_d)) {
        return "norm of a principal ideal";
    }
    const auto norm_result = k->norm(*i);
    const auto norm_result_2 = k->norm(*j);
    if (!norm_result || !norm_result_2) { return "norm gives an error"; }
    if (k->norm(*ij) != norm_result->multiply(*norm_result_2)) {
        return "the norm is not multiplicative";
    }
    const auto inverse = k->inverse(*i);
    if (!inverse || k->product(*i, *inverse) != k->unit_ideal()) {
        return "inverse";
    }
    const auto sum = k->sum(*i, *j);
    if (!sum) { return "sum gives an error"; }
    const auto contains_result = k->contains(*sum, a);
    if (!contains_result) { return "contains gives an error"; }
    if (!*contains_result) {
        return "sum, membership or commutativity";
    }
    const auto contains_result_2 = k->contains(*sum, d);
    if (!contains_result_2) { return "contains gives an error"; }
    if (!*contains_result_2) {
        return "sum, membership or commutativity";
    }
    const auto contains_result_3 = k->contains(*i, b);
    if (!contains_result_3) { return "contains gives an error"; }
    if (!*contains_result_3 || k->sum(*i, *i) != *i || k->product(*j, *i) != *ij) {
        return "sum, membership or commutativity";
    }
    const auto factors = k->factor(*inverse);
    if (!factors) {
        return factors == std::unexpected(MathError::not_implemented) ? fuzz::skip()
                                                             : fuzz::Verdict{"factor"};
    }
    Ideal rebuilt = k->unit_ideal();
    for (const auto& [prime, exponent] : *factors) {
        const auto step = exponent > 0 ? Result<Ideal>{prime.ideal} : k->inverse(prime.ideal);
        if (!step) { return "inverse gives an error"; }
        for (i64 t = 0; t < std::abs(exponent); ++t) {
            const auto product_result = k->product(rebuilt, *step);
            if (!product_result) { return "product gives an error"; }
            rebuilt = *product_result;
        }
    }
    return holds(rebuilt == *inverse, "the factors do not multiply back");
}

auto elements(const Picks& c, const Picks& x, const Picks& y) -> fuzz::Verdict {
    const auto k = field_of(c);
    if (!k) {
        return fuzz::skip();
    }
    const Element a = element_of(*k, x);
    const Element b = element_of(*k, y);
    const auto product = k->multiply(a, b);
    if (!product) { return "multiply gives an error"; }
    const auto norm_result = k->norm(a);
    const auto norm_result_2 = k->norm(b);
    if (!norm_result || !norm_result_2) { return "norm gives an error"; }
    if (k->norm(*product) != norm_result->multiply(*norm_result_2)) {
        return "norm";
    }
    // Cayley and Hamilton.
    const auto p = k->characteristic_polynomial(a);
    if (!p) { return "characteristic_polynomial gives an error"; }
    Element value = element_of(*k, {});
    for (const BigRational& coefficient : *p | std::views::reverse) {
        const auto multiply_result = k->multiply(value, a);
        if (!multiply_result) { return "multiply gives an error"; }
        value = *multiply_result;
        value.front() = value.front().add(coefficient);
    }
    if (!is_zero(value)) {
        return "characteristic polynomial";
    }
    const auto trace_result = k->trace(a);
    if (!trace_result) { return "trace gives an error"; }
    if (*std::next(p->rbegin()) != trace_result->negate()) {
        return "characteristic polynomial";
    }
    if (is_zero(a)) {
        return holds(!k->inverse(a), "inverse of 0");
    }
    return k->inverse(a).transform([&](const auto& value) -> fuzz::Verdict { return holds(k->multiply(a, value) == element_of(*k, {1}), "inverse"); }).value_or(fuzz::Verdict{"inverse gives an error"});
}

// ---- Quadratic fields against the analytic class number formula ---------------------------------

// The Kronecker symbol (D / n) for a fundamental discriminant D and n > 0.
auto character(i64 d, i64 n) -> int {
    int out = 1;
    for (i64 p = 2; n > 1; ++p) {
        while (n % p == 0) {
            n /= p;
            if (p == 2) {
                const i64 r = ((d % 8) + 8) % 8;
                out *= d % 2 == 0 ? 0 : (r == 1 || r == 5 ? (r == 1 ? 1 : -1) : 0);
            } else {
                const i64 r = ((d % p) + p) % p;
                i64 power = 1;
                for (i64 e = 0; e < (p - 1) / 2; ++e) {
                    power = power * r % p;
                }
                out *= r == 0 ? 0 : (power == 1 ? 1 : -1);
            }
        }
    }
    return out;
}

auto quadratic(i64 m) -> fuzz::Verdict {
    const auto k = Field::quadratic(big(m));
    if (!k) {
        return k == std::unexpected(MathError::domain_error) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const i64 d = std::stoll(k->discriminant().to_string());
    // The discriminant is fundamental: m is a square times d or d / 4.
    const i64 core = d % 4 == 0 ? d / 4 : d;
    const i64 cofactor = m / core;
    const auto root = static_cast<i64>(std::llround(std::sqrt(static_cast<double>(cofactor))));
    if (m % core != 0 || root * root != cofactor) {
        return "discriminant";
    }
    const auto group = k->class_group();
    if (!group) {
        return "no class group";
    }
    BigInt order = big(1);
    BigInt previous = big(1);
    for (const BigInt& v : group->invariant_factors) {
        if (v == big(1)) {
            return "not invariant factors";
        }
        const auto mod_result = v.mod(previous);
        if (!mod_result) { return "mod gives an error"; }
        if (!mod_result->is_zero()) {
            return "not invariant factors";
        }
        previous = v;
        order = order.multiply(v);
    }
    if (order != group->order) {
        return "the invariant factors do not give the order";
    }
    double h = 0.0;
    if (d < 0) {
        double sum = 0.0;
        for (i64 a = 1; a < -d; ++a) {
            sum += character(d, a) * static_cast<double>(a);
        }
        const double w = d == -3 ? 6.0 : (d == -4 ? 4.0 : 2.0);
        h = -w * sum / (2.0 * static_cast<double>(-d));
    } else {
        const auto unit = k->fundamental_unit();
        if (!unit) {
            return "no unit";
        }
        double sum = 0.0;
        for (i64 a = 1; a < d; ++a) {
            sum -= character(d, a) *
                   std::log(std::sin(std::numbers::pi * static_cast<double>(a) /
                                     static_cast<double>(d)));
        }
        h = sum / (2.0 * unit->regulator);
        const auto n = k->norm(unit->unit);
        if (k->is_integral(unit->unit) != true || n != BigRational::from_int(unit->norm)) {
            return "not a unit";
        }
    }
    return holds(std::abs(h - std::stod(group->order.to_string())) < 1e-6,
                 std::format("class number of D = {}: the formula gives {}", d, h));
}

// The different, the Minkowski bound, the units and the class group of one field.
auto invariants(const Picks& c, const Picks& x) -> fuzz::Verdict {
    const auto k = field_of(c);
    if (!k) {
        return fuzz::skip();
    }
    const auto size = k->different().and_then([&](const auto& value) { return k->norm(value); });
    if (!size) { return "different gives an error"; }
    if (*size != rat(k->discriminant().abs())) {
        return "the norm of the different is |disc|";
    }
    const Element a = element_of(*k, x);
    const auto coordinates = k->coordinates(a);
    if (!coordinates) { return "coordinates gives an error"; }
    Element rebuilt = element_of(*k, {});
    for (auto&& [value, w] : std::views::zip(*coordinates, k->integral_basis())) {
        for (auto&& [out, v] : std::views::zip(rebuilt, w)) {
            out = out.add(value.multiply(v));
        }
    }
    if (rebuilt != a) {
        return "coordinates";
    }
    const std::size_t n = k->degree();
    const std::size_t pairs = k->signature().complex_pairs;
    if (k->signature().real + 2 * pairs != n || k->unit_rank() != n - pairs - 1) {
        return "signature or unit rank";
    }
    double estimate = std::sqrt(std::abs(std::stod(k->discriminant().to_string()))) *
                      std::pow(4.0 / std::numbers::pi, static_cast<double>(pairs));
    for (std::size_t i = 1; i <= n; ++i) {
        estimate *= static_cast<double>(i) / static_cast<double>(n);
    }
    const auto bound = k->minkowski_bound();
    if (!bound || std::abs(std::stod(bound->to_string()) - std::floor(estimate)) > 1e-9 * estimate) {
        return "Minkowski bound";
    }
    const auto torsion = k->torsion_order();
    if (k->signature().real > 0 ? torsion != std::size_t{2} : (n == 2 && !torsion)) {
        return "torsion";
    }
    const auto group = k->class_group();
    if (group && (group->order.sign() <= 0 || (*bound == big(1) && group->order != big(1)))) {
        return "class group";
    }
    return fuzz::pass();
}

// Q(zeta_m): degree phi(m), only primes of m ramify, and the splitting of p is the order of p.
auto cyclotomic(i64 m, i64 which) -> fuzz::Verdict {
    const auto k = Field::cyclotomic(static_cast<std::uint64_t>(m));
    i64 phi = 0;
    for (i64 a = 1; a <= m; ++a) {
        phi += std::gcd(a, m) == 1 ? 1 : 0;
    }
    if (phi > 8) {
        return holds(!k, "degree above 8");
    }
    if (!k || static_cast<i64>(k->degree()) != phi || k->index() != big(1) ||
        k->torsion_order() != static_cast<std::size_t>(phi == 1 || m % 2 == 0
                                                            ? std::max<i64>(m, 2)
                                                            : 2 * m)) {
        return "degree, index or torsion";
    }
    const std::array<i64, 6> list{2, 3, 5, 7, 11, 31};
    const i64 p = list.at(static_cast<std::size_t>(which));
    if (std::gcd(p, m) != 1) {
        return fuzz::pass();
    }
    std::size_t order = 1;
    for (i64 power = p % m; power != 1 % m; power = power * p % m) {
        ++order;
    }
    const auto above = k->factor_prime(big(p));
    return holds(above && above->size() * order == k->degree() &&
                     std::ranges::all_of(*above,
                                         [order](const PrimeIdeal& q) {
                                             return q.ramification == 1 &&
                                                    q.residue_degree == order;
                                         }),
                 "splitting of a prime");
}

}  // namespace

auto main() -> int {
    const auto coefficient = fuzz::integers(-12, 12);
    const auto f = fuzz::vectors_of(coefficient, 2, 4);
    const auto x = fuzz::vectors_of(fuzz::integers(-6, 6), 1, 4);
    return fuzz::Suite("fuzz: nimblecas.numberfield", 30)
        .law("rings", rings, f, fuzz::integers(-3, 3))
        .law("primes", primes, f, fuzz::integers(0, 7))
        .law("ideals", ideals, f, x, x, x)
        .law("elements", elements, f, x, x)
        .law("invariants", invariants, f, x)
        .law("cyclotomic", cyclotomic, fuzz::integers(1, 30), fuzz::integers(0, 5))
        .function("element",
                  [](const std::vector<BigInt>& c) {
                      return Field::quadratic(big(2)).and_then(
                          [&](const Field& k) { return k.element(c); });
                  },
                  fuzz::mapped(x,
                               [](const Picks& c) {
                                   return std::ranges::to<std::vector<BigInt>>(
                                       c | std::views::transform(big));
                               }))
        .law("quadratic", quadratic, fuzz::integers(-600, 600))
        .run();
}
