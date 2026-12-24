// Fuzz tests for nimblecas.rough_paths (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.rough_paths;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

using Points = std::vector<std::vector<BigRational>>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(std::int64_t p, std::int64_t d = 1) -> BigRational { return BigRational::from_int(p).divide(BigRational::from_int(d)).value_or(BigRational::from_int(-987654321)); }
auto draw(fuzz::Source& source, std::int64_t lo, std::int64_t hi) -> std::int64_t { return fuzz::integers(lo, hi).draw(source); }
auto size(fuzz::Source& source, std::int64_t lo, std::int64_t hi) -> std::size_t { return static_cast<std::size_t>(draw(source, lo, hi)); }

struct Shape {
    std::size_t dimension;
    std::size_t depth;
};
auto shape(fuzz::Source& source) -> Shape {
    const std::size_t dimension = size(source, 1, 3);
    return {.dimension = dimension, .depth = size(source, 1, dimension == 3 ? 4 : 5)};
}
auto points(fuzz::Source& source, std::size_t dimension, std::int64_t most = 5) -> Points {
    Points out(size(source, 1, most), std::vector<BigRational>(dimension));
    for (auto& p : out) {
        std::ranges::generate(p, [&] { return q(draw(source, -4, 4), 2); });
    }
    return out;
}
auto word(fuzz::Source& source, std::size_t dimension, std::size_t most) -> LetterWord {
    LetterWord out(size(source, 0, static_cast<std::int64_t>(most)));
    std::ranges::generate(out, [&] { return size(source, 0, static_cast<std::int64_t>(dimension) - 1); });
    return out;
}
auto series(fuzz::Source& source, Shape s, const BigRational& constant) -> Result<TensorSeries> {
    WordSum terms;
    const auto count = draw(source, 0, 5);
    for (std::int64_t i = 0; i < count; ++i) {
        const auto w = word(source, s.dimension, s.depth);
        terms.insert_or_assign(w, q(draw(source, -3, 3), 2));
    }
    terms.insert_or_assign(LetterWord{}, constant);
    return TensorSeries::make(s.dimension, s.depth, terms);
}

auto algebra(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto a = series(source, s, q(draw(source, -2, 2)));
    const auto b = series(source, s, q(draw(source, -2, 2)));
    const auto c = series(source, s, q(1));
    const auto one = TensorSeries::unit(s.dimension, s.depth);
    if (!a || !b || !c || !one) { return "series or unit gives an error"; }
    const auto times = [](const TensorSeries& x, const TensorSeries& y) { return x.multiply(y); };
    const auto times_result_2 = times(*a, *b).and_then([&](const auto& value) { return times(value, *c); });
    const auto times_result_3 = times(*b, *c).and_then([&](const auto& value) { return times(*a, value); });
    if (!times_result_2 || !times_result_3) { return "times gives an error"; }
    if (*times_result_2 != *times_result_3) {
        return "the product";
    }
    const auto add_result = b->add(*c).and_then([&](const auto& value) { return times(*a, value); });
    const auto product_result = times(*a, *b) + times(*a, *c);
    if (!add_result || !product_result) { return "add or the product gives an error"; }
    if (*add_result != *product_result) {
        return "the product";
    }
    if (times(*one, *a) != *a) {
        return "the product";
    }
    // Every coefficient of the product is the sum over the cuts of the word.
    const auto w = word(source, s.dimension, s.depth);
    BigRational sum;
    for (std::size_t cut = 0; cut <= w.size(); ++cut) {
        const auto left = w | std::views::take(cut) | std::ranges::to<LetterWord>();
        const auto right = w | std::views::drop(cut) | std::ranges::to<LetterWord>();
        sum = sum.add(a->coefficient(left).multiply(b->coefficient(right)));
    }
    const auto times_result = times(*a, *b);
    if (!times_result) { return "times gives an error"; }
    if (times_result->coefficient(w) != sum) {
        return "a coefficient of the product";
    }
    if (c->inverse().and_then([&](const auto& value) { return times(*c, value); }) != *one || c->inverse().and_then([&](const auto& value) { return times(value, *c); }) != *one || c->logarithm().and_then([&](const auto& value) { return value.exponential(); }) != *c) {
        return "the inverse or the logarithm";
    }
    const auto x = c->subtract(*one);
    if (!x) { return "subtract gives an error"; }
    const auto ex = x->exponential();
    if (!ex) { return "exponential gives an error"; }
    return zip_results(times(*ex, *ex), x->scale(q(2)).exponential(), a->subtract(*a), TensorSeries::unit(s.dimension, s.depth + 1)).transform(unpacked([&](const auto& first, const auto& second, const auto& third, const auto& fourth) -> fuzz::Verdict { return holds(ex->logarithm() == *x && first == second && third.terms().empty() &&
                     a->dimension() == s.dimension && a->depth() == s.depth && !a->add(fourth),
                 "the exponential"); })).value_or(fuzz::Verdict{"times or exponential or subtract or unit gives an error"});
}
auto chen(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto whole = points(source, s.dimension);
    const auto cut = size(source, 0, static_cast<std::int64_t>(whole.size()) - 1);
    const std::span<const std::vector<BigRational>> all(whole);
    const auto sx = path_signature(all, s.depth);
    if (!sx) { return "path_signature gives an error"; }
    if (*sx != (path_signature(all.first(cut + 1), s.depth) * path_signature(all.subspan(cut), s.depth))) {
        return "the identity of Chen";
    }
    auto reversed = whole;
    std::ranges::reverse(reversed);
    const auto path_signature_result = path_signature(reversed, s.depth);
    const auto inverse_result = sx->inverse();
    if (!path_signature_result || !inverse_result) { return "path_signature or inverse gives an error"; }
    if (*path_signature_result != *inverse_result) {
        return "the path run backwards";
    }
    // The integral over the last letter: d S(w i) = S(w) dX_i, so on a line S is a polynomial of the time. A point
    // put on a segment changes nothing.
    auto finer = whole;
    if (whole.size() > 1) {
        std::vector<BigRational> middle;
        std::ranges::transform(whole.at(0), whole.at(1), std::back_inserter(middle), [](const auto& a, const auto& b) { return a.multiply(q(1, 3)).add(b.multiply(q(2, 3))); });
        finer.insert(std::next(finer.begin()), middle);
    }
    return holds(path_signature(finer, s.depth) == *sx, "a point added on a segment");
}
auto shuffles(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto sx = path_signature(points(source, s.dimension), s.depth);
    if (!sx) { return "path_signature gives an error"; }
    const auto u = word(source, s.dimension, s.depth);
    const auto v = word(source, s.dimension, s.depth - u.size());
    BigRational sum;
    BigRational count;
    const auto shuffle_product_result = shuffle_product(u, v);
    if (!shuffle_product_result) { return "shuffle_product gives an error"; }
    for (const auto& [w, c] : *shuffle_product_result) {
        sum = sum.add(c.multiply(sx->coefficient(w)));
        count = count.add(c);
    }
    BigRational ways = q(1);
    for (std::size_t i = 1; i <= v.size(); ++i) {
        ways = ways.multiply(q(static_cast<std::int64_t>(u.size() + i), static_cast<std::int64_t>(i)));
    }
    return holds(sum == sx->coefficient(u).multiply(sx->coefficient(v)) && count == ways && shuffle_product(u, v) == shuffle_product(v, u), "the shuffle identity");
}
// A change of one coefficient breaks some shuffle identity exactly when the test says so.
auto group_like(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto sx = path_signature(points(source, s.dimension, 3), s.depth);
    if (!sx) { return "path_signature gives an error"; }
    auto terms = sx->terms();
    const auto changed = word(source, s.dimension, s.depth);
    terms.insert_or_assign(changed, q(draw(source, -2, 2)));
    const auto other = TensorSeries::make(s.dimension, s.depth, terms);
    if (!other) { return "make gives an error"; }
    bool identities = other->coefficient({}) == q(1);
    std::vector<LetterWord> words{{}};
    for (std::size_t from = 0; from < words.size(); ++from) {
        if (words.at(from).size() < s.depth) {
            for (std::size_t letter = 0; letter < s.dimension; ++letter) {
                auto longer = words.at(from);
                longer.push_back(letter);
                words.push_back(longer);
            }
        }
    }
    for (const auto& u : words) {
        for (const auto& v : words | std::views::take_while([&](const auto& w) { return w.size() + u.size() <= s.depth; })) {
            if (!identities || v.size() > u.size()) {
                break;
            }
            BigRational sum;
            const auto shuffled = shuffle_product(u, v);
            if (!shuffled) { return "shuffle_product gives an error"; }
            std::ranges::for_each(*shuffled, [&](const auto& term) { sum = sum.add(term.second.multiply(other->coefficient(term.first))); });
            identities = sum == other->coefficient(u).multiply(other->coefficient(v));
        }
    }
    return holds(is_group_like(*sx) && is_group_like(*other) == identities, "group-like");
}
auto lie(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto basis = lyndon_basis(s.dimension, s.depth);
    if (!basis) { return "lyndon_basis gives an error"; }
    // Witt: the number of words of length n is 1/n sum over d | n of mu(d) k^(n/d); summed as sum_(d | n) d l_d = k^n.
    std::size_t power = 1;
    for (std::size_t n = 1; n <= s.depth; ++n) {
        power *= s.dimension;
        std::size_t sum = 0;
        for (const auto& w : *basis) {
            sum += n % w.size() == 0 ? w.size() : 0;
        }
        if (sum != power) {
            return "the number of words";
        }
    }
    WordSum coordinates;
    for (const auto& w : *basis) {
        if (const auto c = draw(source, -2, 2); c != 0) {
            coordinates.emplace(w, q(c, 3));
        }
    }
    const auto element = from_lyndon_coordinates(s.dimension, s.depth, coordinates);
    if (!element) { return "from_lyndon_coordinates gives an error"; }
    if (lyndon_coordinates(*element) != coordinates) {
        return "the coordinates";
    }
    // [x, y] of Lie elements is one, and b(w) = w + greater words.
    const auto& w = basis->at(size(source, 0, static_cast<std::int64_t>(basis->size()) - 1));
    const auto b = lyndon_bracket(s.dimension, s.depth, w);
    if (!b) { return "lyndon_bracket gives an error"; }
    const auto bracket = b->multiply(*element).and_then([&](const auto& value) { return element->multiply(*b)->subtract(value); });
    if (!bracket) { return "multiply gives an error"; }
    const auto x = points(source, s.dimension);
    const auto log = log_signature(x, s.depth).and_then([&](const auto& value) { return from_lyndon_coordinates(s.dimension, s.depth, value); });
    if (!log) { return "log_signature gives an error"; }
    return zip_results(log->exponential(), path_signature(x, s.depth)).transform(unpacked([&](const auto& first_value, const auto& second) -> fuzz::Verdict { return holds(b->terms().begin()->first == w && b->coefficient(w) == q(1) && lyndon_coordinates(*bracket).has_value() &&
                     first_value == second,
                 "brackets or the log-signature"); })).value_or(fuzz::Verdict{"exponential or path_signature gives an error"});
}
auto expected(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto t = q(draw(source, 0, 5), 3);
    const auto u = q(draw(source, 0, 5), 2);
    const auto mean = [&](const BigRational& time) { return expected_brownian_signature(s.dimension, s.depth, time); };
    // Independent increments; and E S(1 .. 1) = E W^n / n!.
    const auto fourth = s.depth >= 4 ? mean(t).transform([](const auto& series) { return series.coefficient({0, 0, 0, 0}); }).value_or(q(-987654321)) : t.multiply(t).multiply(q(1, 8));
    return zip_results(mean(t) * mean(u), mean(t.add(u))).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(first == second && fourth == t.multiply(t).multiply(q(1, 8)) &&
                     !expected_brownian_signature(s.dimension, s.depth, q(-1)),
                 "the mean signature"); })).value_or(fuzz::Verdict{"the product or mean gives an error"});
}

auto matrix_product(std::span<const std::vector<BigRational>> x, std::span<const BigMatrix> a) -> BigMatrix {
    BigMatrix flow = BigMatrix::identity(3);
    for (const auto& [from, to] : std::views::zip(x, x | std::views::drop(1))) {
        BigMatrix step = BigMatrix::zero(3, 3);
        for (const auto& [m, p, r] : std::views::zip(a, from, to)) {
            step = (step + m.scale(r.subtract(p))).value_or(BigMatrix{});
        }
        // Strictly triangular of size 3, so the exponential ends with the square.
        const auto half_square = step.multiply(step).and_then([](const auto& square) { return square.scale(q(1, 2)); });
        flow = ((BigMatrix::identity(3).add(step) + half_square) * flow).value_or(BigMatrix{});
    }
    return flow;
}
// Nilpotent linear equations, where depth 2 is exact: by the product of exponentials, by the signature, and by the
// log-ODE over the whole path in one step.
auto linear(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const std::size_t d = size(source, 1, 3);
    std::vector<BigMatrix> a;
    RoughEquation equation{.variables = {"x", "y", "z"}, .fields = {}};
    for (std::size_t i = 0; i < d; ++i) {
        const auto p = draw(source, -2, 2);
        const auto r = draw(source, -2, 2);
        const auto s = draw(source, -2, 2);
        const auto from_rows_result = BigMatrix::from_rows({{q(0), q(p), q(r)}, {q(0), q(0), q(s)}, {q(0), q(0), q(0)}});
        if (!from_rows_result) { return "from_rows gives an error"; }
        a.push_back(*from_rows_result);
        const auto term = [](std::int64_t c, std::string_view name) { return Expr::product({Expr::integer(c), Expr::symbol(std::string(name))}); };
        equation.fields.push_back({Expr::sum({term(p, "y"), term(r, "z")}), term(s, "z"), Expr::integer(0)});
    }
    const auto x = points(source, d);
    const auto flow = matrix_product(x, a);
    if (path_signature(x, 2).and_then([&](const auto& value) { return linear_rde_flow(a, value); }) != flow || path_signature(x, 3).and_then([&](const auto& value) { return linear_rde_flow(a, value); }) != flow) {
        return "the flow from the signature";
    }
    const std::vector<double> start{1.0, -2.0, 0.5};
    const auto y = solve_rough_equation(equation, start, x, {.depth = 2, .window = size(source, 1, 5)});
    if (!y) { return "solve_rough_equation gives an error"; }
    for (const auto& [i, value] : std::views::enumerate(y->value)) {
        double want = 0.0;
        for (const auto& [j, s] : std::views::enumerate(start)) {
            want += flow.at(static_cast<std::size_t>(i), static_cast<std::size_t>(j)).to_double() * s;
        }
        if (std::abs(value - want) > 1e-7 * (1.0 + std::abs(want))) {
            return std::format("component {}: {} for {}", i, value, want);
        }
    }
    // Coordinates of level 1 only: the field is the combination of the fields.
    const auto field = log_ode_field(equation, {{{0}, q(1)}});
    if (!field) { return "log_ode_field gives an error"; }
    return holds(field->size() == 3 && !log_ode_field(equation, {{{1, 0}, q(1)}}), "the field");
}
auto refused(std::int64_t dimension, std::int64_t depth, std::int64_t letter) -> fuzz::Verdict {
    const auto d = static_cast<std::size_t>(dimension);
    const auto n = static_cast<std::size_t>(depth);
    const bool good = dimension > 0 && dimension <= 16 && depth <= 12 && std::pow(static_cast<double>(dimension), static_cast<double>(depth)) <= 100000.0;
    const auto unit = TensorSeries::unit(d, n);
    const auto made = TensorSeries::make(d, n, {{{static_cast<std::size_t>(letter)}, q(1)}});
    return holds(unit.has_value() == good && made.has_value() == (good && letter < dimension && depth > 0) && (dimension > 0 || unit == std::unexpected(MathError::domain_error)) &&
                     (!unit || unit->terms() == WordSum{{{}, q(1)}}),
                 "which shapes are accepted");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.rough_paths", 60)
        .function("make", refused, fuzz::integers(0, 18), fuzz::integers(0, 14), fuzz::integers(0, 3))
        .function("unit", refused, fuzz::integers(0, 18), fuzz::integers(0, 14), fuzz::integers(0, 3))
        .function("terms", refused, fuzz::integers(0, 18), fuzz::integers(0, 14), fuzz::integers(0, 3))
        .function("dimension", algebra, seeds)
        .function("depth", algebra, seeds)
        .function("coefficient", algebra, seeds)
        .function("add", algebra, seeds)
        .function("subtract", algebra, seeds)
        .function("multiply", algebra, seeds)
        .function("scale", algebra, seeds)
        .function("exponential", algebra, seeds)
        .function("logarithm", algebra, seeds)
        .function("inverse", algebra, seeds)
        .function("path_signature", chen, seeds)
        .function("expected_brownian_signature", expected, seeds)
        .function("shuffle_product", shuffles, seeds)
        .function("is_group_like", group_like, seeds)
        .function("lyndon_basis", lie, seeds)
        .function("lyndon_bracket", lie, seeds)
        .function("lyndon_coordinates", lie, seeds)
        .function("from_lyndon_coordinates", lie, seeds)
        .function("log_signature", lie, seeds)
        .function("linear_rde_flow", linear, seeds)
        .function("log_ode_field", linear, seeds)
        .function("solve_rough_equation", linear, seeds)
        .run();
}
