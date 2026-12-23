// Fuzz tests for nimblecas.interpolation.
// @author Olumuyiwa Oluwasanmi
//
// Data taken from a known integer polynomial of degree below the number of nodes: every method
// has to give that polynomial back.

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.interpolation;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;
using Rats = std::vector<Rational>;

[[nodiscard]] auto rats(const Ints& v) -> Rats {
    Rats out;
    for (const std::int64_t x : v) {
        out.push_back(Rational::from_int(x));
    }
    return out;
}

[[nodiscard]] auto at(const Ints& c, std::int64_t x) -> std::int64_t {
    std::int64_t acc = 0;
    for (const std::int64_t k : std::views::reverse(c)) {
        acc = acc * x + k;
    }
    return acc;
}

[[nodiscard]] auto slope(const Ints& c, std::int64_t x) -> std::int64_t {
    std::int64_t acc = 0;
    for (std::size_t k = c.size(); k-- > 1;) {
        acc = acc * x + static_cast<std::int64_t>(k) * c.at(k);
    }
    return acc;
}

[[nodiscard]] auto distinct(const Ints& v) -> Ints {
    Ints out;
    for (const std::int64_t x : v) {
        if (!std::ranges::contains(out, x)) {
            out.push_back(x);
        }
    }
    return out;
}

[[nodiscard]] auto is(const Result<Rational>& got, std::int64_t want) -> bool {
    return got && *got == Rational::from_int(want);
}

auto recovers(const Ints& raw, const Ints& coefficients, std::int64_t x) -> fuzz::Verdict {
    const Ints nodes = distinct(raw);
    if (nodes.empty() || coefficients.empty()) {
        return fuzz::skip();
    }
    Ints c = coefficients;
    c.resize(std::min(c.size(), nodes.size()));
    Ints values;
    Ints slopes;
    for (const std::int64_t node : nodes) {
        values.push_back(at(c, node));
        slopes.push_back(slope(c, node));
    }
    const Rats n = rats(nodes);
    const Rats y = rats(values);
    const auto point = Rational::from_int(x);
    const std::int64_t want = at(c, x);
    const auto truth = RationalPoly::from_coeffs(rats(c));

    const auto lagrange = lagrange_polynomial(n, y);
    const auto newton = newton_polynomial(n, y);
    if (!lagrange || !newton || !lagrange->is_equal(truth) || !newton->is_equal(truth)) {
        return "lagrange or newton polynomial";
    }
    if (!is(poly_evaluate(*lagrange, point), want) || !is(neville_evaluate(n, y, point), want)) {
        return "evaluation or neville";
    }
    const auto basis = lagrange_basis_polynomials(n);
    if (!basis || basis->size() != n.size()) {
        return "basis";
    }
    for (std::size_t i = 0; i < n.size(); ++i) {
        const auto single = lagrange_basis(n, i);
        if (!single || !single->is_equal(basis->at(i))) {
            return "one basis polynomial differs";
        }
        for (std::size_t j = 0; j < n.size(); ++j) {
            if (!is(poly_evaluate(basis->at(i), n.at(j)), i == j ? 1 : 0)) {
                return "basis is not a delta at the nodes";
            }
        }
    }
    // Built one point at a time and all at once.
    NewtonInterpolant grown;
    for (std::size_t i = 0; i < n.size(); ++i) {
        const auto next = grown.with_point(n.at(i), y.at(i));
        if (!next) {
            return "with_point";
        }
        grown = *next;
    }
    const auto built = NewtonInterpolant::from_points(n, y);
    const auto differences = divided_differences(n, y);
    if (!built || !differences || built->size() != n.size() || built->is_empty() ||
        !std::ranges::equal(built->coefficients(), grown.coefficients()) ||
        !std::ranges::equal(built->coefficients(), *differences) ||
        !std::ranges::equal(built->nodes(), n)) {
        return "newton interpolant";
    }
    const auto from_form = built->polynomial();
    if (!from_form || !from_form->is_equal(truth) || !is(built->evaluate(point), want)) {
        return "newton form";
    }
    const auto weights = barycentric_weights(n);
    const auto bary = BarycentricInterpolant::make(n, y);
    if (!weights || !bary || !std::ranges::equal(*weights, bary->weights()) ||
        !std::ranges::equal(bary->nodes(), n) || !std::ranges::equal(bary->values(), y) ||
        !is(bary->evaluate(point), want)) {
        return "barycentric";
    }
    const auto hermite = hermite_polynomial(n, y, rats(slopes));
    return hermite && hermite->is_equal(truth) ? fuzz::pass() : fuzz::Verdict{"hermite"};
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    const auto entry = fuzz::mixed(fuzz::integers(-6, 6),
                                   fuzz::one_of(Ints{least, -most, most, 3'037'000'500}), 0.2);
    const auto data = fuzz::mapped(fuzz::vectors_of(entry, 0, 6), rats);
    const auto indices = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 5, std::numeric_limits<std::size_t>::max()});
    const auto text = [](const Result<Rational>& r) {
        return r.transform([](const Rational& v) { return v.numerator(); });
    };
    const auto degree = [](const Result<RationalPoly>& p) {
        return p.transform([](const RationalPoly& q) { return q.degree(); });
    };
    const auto length = [](const auto& r) {
        return r.transform([](const auto& v) { return v.size(); });
    };
    const auto built = [](const Rats& n, const Rats& y) {
        return NewtonInterpolant::from_points(n, y).value_or(NewtonInterpolant{});
    };

    return fuzz::Suite("fuzz: nimblecas.interpolation", 400)
        .function("poly_evaluate",
                  [text](const Rats& c, std::int64_t x) {
                      return text(poly_evaluate(RationalPoly::from_coeffs(c),
                                                Rational::from_int(x)));
                  },
                  data, entry)
        .function("lagrange_basis",
                  [degree](const Rats& n, std::size_t i) { return degree(lagrange_basis(n, i)); },
                  data, indices)
        .function("lagrange_basis_polynomials",
                  [length](const Rats& n) { return length(lagrange_basis_polynomials(n)); }, data)
        .function("lagrange_polynomial",
                  [degree](const Rats& n, const Rats& y) {
                      return degree(lagrange_polynomial(n, y));
                  },
                  data, data)
        .function("divided_differences",
                  [length](const Rats& n, const Rats& y) {
                      return length(divided_differences(n, y));
                  },
                  data, data)
        .function("newton_polynomial",
                  [degree](const Rats& n, const Rats& y) {
                      return degree(newton_polynomial(n, y));
                  },
                  data, data)
        .function("NewtonInterpolant::from_points",
                  [](const Rats& n, const Rats& y) {
                      return NewtonInterpolant::from_points(n, y).transform(
                          [](const NewtonInterpolant& p) { return p.size(); });
                  },
                  data, data)
        .function("NewtonInterpolant::with_point",
                  [built](const Rats& n, const Rats& y, std::int64_t a, std::int64_t b) {
                      return built(n, y)
                          .with_point(Rational::from_int(a), Rational::from_int(b))
                          .transform([](const NewtonInterpolant& p) { return p.size(); });
                  },
                  data, data, entry, entry)
        .function("NewtonInterpolant::is_empty",
                  [built](const Rats& n, const Rats& y) { return built(n, y).is_empty(); }, data,
                  data)
        .function("NewtonInterpolant::size",
                  [built](const Rats& n, const Rats& y) { return built(n, y).size(); }, data, data)
        .function("NewtonInterpolant::nodes",
                  [built](const Rats& n, const Rats& y) { return built(n, y).nodes().size(); },
                  data, data)
        .function("NewtonInterpolant::coefficients",
                  [built](const Rats& n, const Rats& y) {
                      return built(n, y).coefficients().size();
                  },
                  data, data)
        .function("NewtonInterpolant::polynomial",
                  [built, degree](const Rats& n, const Rats& y) {
                      return degree(built(n, y).polynomial());
                  },
                  data, data)
        .function("NewtonInterpolant::evaluate",
                  [built, text](const Rats& n, const Rats& y, std::int64_t x) {
                      return text(built(n, y).evaluate(Rational::from_int(x)));
                  },
                  data, data, entry)
        .function("barycentric_weights",
                  [length](const Rats& n) { return length(barycentric_weights(n)); }, data)
        .function("BarycentricInterpolant::make",
                  [](const Rats& n, const Rats& y) {
                      return BarycentricInterpolant::make(n, y).transform(
                          [](const BarycentricInterpolant& p) { return p.nodes().size(); });
                  },
                  data, data)
        .function("BarycentricInterpolant::evaluate",
                  [text](const Rats& n, const Rats& y, std::int64_t x) {
                      return text(BarycentricInterpolant::make(n, y).and_then(
                          [x](const BarycentricInterpolant& p) {
                              return p.evaluate(Rational::from_int(x));
                          }));
                  },
                  data, data, entry)
        .function("BarycentricInterpolant::nodes",
                  [](const Rats& n, const Rats& y) {
                      const auto p = BarycentricInterpolant::make(n, y);
                      return p ? p->nodes().size() : 0U;
                  },
                  data, data)
        .function("BarycentricInterpolant::values",
                  [](const Rats& n, const Rats& y) {
                      const auto p = BarycentricInterpolant::make(n, y);
                      return p ? p->values().size() : 0U;
                  },
                  data, data)
        .function("BarycentricInterpolant::weights",
                  [](const Rats& n, const Rats& y) {
                      const auto p = BarycentricInterpolant::make(n, y);
                      return p ? p->weights().size() : 0U;
                  },
                  data, data)
        .function("neville_evaluate",
                  [text](const Rats& n, const Rats& y, std::int64_t x) {
                      return text(neville_evaluate(n, y, Rational::from_int(x)));
                  },
                  data, data, entry)
        .function("hermite_polynomial",
                  [degree](const Rats& n, const Rats& y, const Rats& d) {
                      return degree(hermite_polynomial(n, y, d));
                  },
                  data, data, data)
        .law("recovers", recovers, fuzz::vectors_of(fuzz::integers(-5, 5), 1, 4),
             fuzz::vectors_of(fuzz::integers(-4, 4), 1, 4), fuzz::integers(-6, 6))
        .run();
}
