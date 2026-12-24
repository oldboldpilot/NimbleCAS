// Fuzz tests for nimblecas.forms (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are those of the exterior algebra: d d = 0, graded commutativity, the product rules,
// the double Hodge star and i_V i_V = 0. Coefficients are compared by their exact values at a
// point, computed here.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.forms;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

using Codes = std::vector<std::int64_t>;
using Terms = std::vector<std::pair<std::vector<std::size_t>, Expr>>;

const std::vector<std::string> kCoords{"x", "y", "z"};

// A polynomial coefficient in x and y.
auto coefficient(std::int64_t code) -> Expr {
    const Expr x = Expr::symbol("x");
    const Expr y = Expr::symbol("y");
    const std::int64_t c = code % 5 - 2;
    const Expr power_x = Expr::power(x, Expr::integer(code / 5 % 3));
    const Expr power_y = Expr::power(y, Expr::integer(code / 15 % 3));
    return Expr::product({Expr::integer(c == 0 ? 3 : c), power_x, power_y});
}

// A form of the given degree from a list of codes: indices, then the coefficient.
auto form(const Codes& codes, std::size_t degree) -> Result<DifferentialForm> {
    Terms terms;
    for (std::span<const std::int64_t> rest{codes}; rest.size() > degree;
         rest = rest.subspan(degree + 1)) {
        std::vector<std::size_t> indices;
        for (const std::int64_t code : rest.first(degree)) {
            indices.push_back(static_cast<std::size_t>(code) % kCoords.size());
        }
        terms.emplace_back(std::move(indices), coefficient(rest.subspan(degree).front()));
    }
    return DifferentialForm::from_components(kCoords, degree, terms);
}

auto value(const Expr& e) -> std::optional<BigRational> {
    return fuzz::exact_value(e, BigRational::from_int(3), BigRational::from_int(-7));
}

// a + sign b is zero, component by component.
auto same(const DifferentialForm& a, const DifferentialForm& b, int sign = 1) -> bool {
    std::set<std::vector<std::size_t>> keys;
    for (const auto& [key, c] : a.components()) {
        keys.insert(key);
    }
    for (const auto& [key, c] : b.components()) {
        keys.insert(key);
    }
    return std::ranges::all_of(keys, [&](const std::vector<std::size_t>& key) {
        const auto at = [&](const DifferentialForm& f) {
            const auto found = f.components().find(key);
            return found == f.components().end() ? std::optional{BigRational{}}
                                                 : value(found->second);
        };
        const auto left = at(a);
        const auto right = at(b);
        return left && right && *left == (sign == 1 ? *right : right->negate());
    });
}

auto algebra(const Codes& first, const Codes& second, std::size_t p, std::size_t r)
    -> fuzz::Verdict {
    const auto a = form(first, p);
    const auto b = form(second, r);
    if (!a || !b) {
        return "not built";
    }
    const auto ab = wedge(*a, *b);
    const auto ba = wedge(*b, *a);
    const auto da = exterior_derivative(*a);
    const auto db = exterior_derivative(*b);
    if (!ab || !ba || !da || !db) {
        return "refused";
    }
    if (ab->degree() != p + r || !same(*ab, *ba, p * r % 2 == 0 ? 1 : -1)) {
        return "graded commutativity";
    }
    const auto dda = exterior_derivative(*da);
    if (!dda || !dda->is_zero()) {
        return std::format("d d of {} is not 0", a->to_string());
    }
    const auto closed = is_closed(*da);
    if (!closed || !*closed) {
        return "an exact form is not closed";
    }
    // d(a ^ b) = da ^ b + (-1)^p a ^ db
    const auto d_ab = exterior_derivative(*ab);
    const auto left = wedge(*da, *b);
    const auto right = wedge(*a, *db);
    if (!d_ab || !left || !right) {
        return "refused";
    }
    Terms sum;
    for (const auto& [key, c] : left->components()) {
        sum.emplace_back(key, c);
    }
    for (const auto& [key, c] : right->components()) {
        sum.emplace_back(key, p % 2 == 0 ? c : Expr::product({Expr::integer(-1), c}));
    }
    const auto total = DifferentialForm::from_components(kCoords, p + r + 1, sum);
    return total && same(*d_ab, *total) ? fuzz::pass() : fuzz::Verdict{"Leibniz rule"};
}

auto duality(const Codes& codes, std::size_t p, const Codes& direction) -> fuzz::Verdict {
    const auto a = form(codes, p);
    if (!a) {
        return "not built";
    }
    const auto once = hodge_star_euclidean(*a);
    if (!once) {
        return "no star";
    }
    const auto twice = hodge_star_euclidean(*once);
    // In three dimensions ** is the identity.
    if (!twice || (p <= 3 && !same(*twice, *a))) {
        return std::format("** of {}", a->to_string());
    }
    const std::vector<std::vector<Expr>> identity{
        {Expr::integer(1), Expr::integer(0), Expr::integer(0)},
        {Expr::integer(0), Expr::integer(1), Expr::integer(0)},
        {Expr::integer(0), Expr::integer(0), Expr::integer(1)}};
    const auto general = hodge_star(*a, identity);
    if (!general || !(*general == *once)) {
        return "the identity metric differs";
    }
    std::vector<Expr> field;
    for (const std::int64_t code : direction) {
        field.push_back(coefficient(code));
    }
    field.resize(3, Expr::integer(1));
    const auto in = interior_product(*a, field);
    if (!in) {
        return "no interior product";
    }
    const auto again = interior_product(*in, field);
    if (!again || !again->is_zero()) {
        return std::format("i_V i_V of {} is not 0", a->to_string());
    }
    // A component read in another order changes sign with the permutation.
    if (p == 2) {
        const auto ordered = a->component({0, 1});
        const auto swapped = a->component({1, 0});
        if (!ordered || !swapped || !value(*ordered) || !value(*swapped) ||
            !(*value(*ordered) == value(*swapped)->negate())) {
            return "component";
        }
    }
    return fuzz::pass();
}

auto names_of(const std::vector<std::int64_t>& picks) -> std::vector<std::string> {
    std::vector<std::string> out;
    for (const std::int64_t i : picks) {
        out.push_back(std::array<std::string, 4>{"x", "y", "z", "w"}.at(
            static_cast<std::size_t>(i)));
    }
    return out;
}

auto built(const Codes& names, const std::vector<std::size_t>& indices, const Expr& c,
           std::size_t degree) -> Result<std::string> {
    const auto coords = names_of(names);
    const auto basis = DifferentialForm::basis(coords, indices, c);
    const auto scalar = DifferentialForm::scalar(coords, c);
    const auto listed = DifferentialForm::from_components(coords, degree, {{indices, c}});
    const DifferentialForm none = DifferentialForm::zero(coords, degree);
    const auto& form = basis ? *basis : none;
    const auto part = form.component(indices);
    const std::size_t counts = form.dimension() + form.degree() + form.coordinates().size() +
                               form.components().size() + (form.is_zero() ? 1 : 0) +
                               (form == none ? 1 : 0);
    return scalar.transform([&](const DifferentialForm& constant) {
        return std::format("{} {} {} {} {}", form.to_string(), constant.to_string(), listed ? listed->to_string() : "-",
                           part ? part->to_string() : "-", counts);
    });
}

// Zero forms of any degree keep it.
auto degrees(std::size_t p, std::size_t r) -> fuzz::Verdict {
    const auto a = DifferentialForm::zero(kCoords, p);
    const auto b = DifferentialForm::zero(kCoords, r);
    constexpr std::size_t top = std::numeric_limits<std::size_t>::max();
    const auto ab = wedge(a, b);
    const auto da = exterior_derivative(a);
    const auto exact = is_exact(a);
    return ab && ab->is_zero() && ab->degree() == (r > top - p ? top : p + r) && da &&
                   da->degree() == (p == top ? top : p + 1) && exact && *exact
               ? fuzz::pass()
               : fuzz::Verdict{"degree"};
}

template <typename Make>
auto text(const Make& make) -> Result<std::string> {
    return make.transform(&DifferentialForm::to_string);
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 44), 0, 12);
    const auto size = fuzz::mapped(fuzz::integers(0, 3),
                                   [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto any_size = fuzz::mixed(size, fuzz::Arbitrary<std::size_t>::make(), 0.4);
    const auto names = fuzz::vectors_of(fuzz::integers(0, 3), 0, 4);
    const auto indices = fuzz::vectors_of(any_size, 0, 3);
    const auto expression = fuzz::expressions(2);
    return fuzz::Suite("fuzz: nimblecas.forms", 150)
        .function("operator==",
                  [](const Codes& a, const Codes& b, std::size_t p) {
                      const auto x = form(a, p);
                      const auto y = form(b, p);
                      return x && y && *x == *y;
                  },
                  codes, codes, size)
        .function("wedge",
                  [](const Codes& a, const Codes& b, std::size_t p) {
                      return text(wedge(*form(a, p), *form(b, p)));
                  },
                  codes, codes, size)
        .function("exterior_derivative",
                  [](const Codes& a, std::size_t p) {
                      return text(exterior_derivative(*form(a, p)));
                  },
                  codes, size)
        .function("hodge_star_euclidean",
                  [](const Codes& a, std::size_t p) {
                      return text(hodge_star_euclidean(*form(a, p)));
                  },
                  codes, size)
        .function("hodge_star",
                  [](const Codes& a, std::size_t p, const Expr& g, std::size_t n) {
                      // Half the time the identity, otherwise n rows of g.
                      std::vector<std::vector<Expr>> metric(n % 5, std::vector<Expr>(3, g));
                      if (n % 2 == 0) {
                          metric.assign(3, std::vector<Expr>(3, Expr::integer(0)));
                          std::size_t i = 0;
                          for (std::vector<Expr>& row : metric) {
                              *std::next(row.begin(), static_cast<std::ptrdiff_t>(i++)) =
                                  Expr::integer(1);
                          }
                      }
                      return text(hodge_star(*form(a, p), metric));
                  },
                  codes, size, expression, size)
        .function("interior_product",
                  [](const Codes& a, std::size_t p, const Expr& v, std::size_t n) {
                      return text(interior_product(*form(a, p),
                                                   std::vector<Expr>(n % 5, v)));
                  },
                  codes, size, expression, size)
        .function("is_closed",
                  [](const Codes& a, std::size_t p) { return is_closed(*form(a, p)); }, codes,
                  size)
        .function("is_exact",
                  [](const Codes& a, std::size_t p) { return is_exact(*form(a, p)); }, codes,
                  size)
        .function("built", built, names, indices, expression, any_size)
        .law("algebra", algebra, codes, codes, size, size)
        .law("duality", duality, codes, size, codes)
        .law("degrees", degrees, any_size, any_size)
        .run();
}
