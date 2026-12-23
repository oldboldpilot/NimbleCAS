// Fuzz tests for nimblecas.rough_paths (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.rough_paths;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

using Points = std::vector<std::vector<BigRational>>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(std::int64_t p, std::int64_t d = 1) -> BigRational { return BigRational::from_int(p).divide(BigRational::from_int(d)).value(); }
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
auto series(fuzz::Source& source, Shape s, const BigRational& constant) -> TensorSeries {
    WordSum terms;
    const auto count = draw(source, 0, 5);
    for (std::int64_t i = 0; i < count; ++i) {
        const auto w = word(source, s.dimension, s.depth);
        terms.insert_or_assign(w, q(draw(source, -3, 3), 2));
    }
    terms.insert_or_assign(LetterWord{}, constant);
    return TensorSeries::make(s.dimension, s.depth, terms).value();
}

auto algebra(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto a = series(source, s, q(draw(source, -2, 2)));
    const auto b = series(source, s, q(draw(source, -2, 2)));
    const auto c = series(source, s, q(1));
    const auto one = TensorSeries::unit(s.dimension, s.depth).value();
    const auto times = [](const TensorSeries& x, const TensorSeries& y) { return x.multiply(y).value(); };
    if (times(times(a, b), c) != times(a, times(b, c)) || times(a, b.add(c).value()) != times(a, b).add(times(a, c)).value() || times(one, a) != a) {
        return "the product";
    }
    // Every coefficient of the product is the sum over the cuts of the word.
    const auto w = word(source, s.dimension, s.depth);
    BigRational sum;
    for (std::size_t cut = 0; cut <= w.size(); ++cut) {
        const auto left = w | std::views::take(cut) | std::ranges::to<LetterWord>();
        const auto right = w | std::views::drop(cut) | std::ranges::to<LetterWord>();
        sum = sum.add(a.coefficient(left).multiply(b.coefficient(right)));
    }
    if (times(a, b).coefficient(w) != sum) {
        return "a coefficient of the product";
    }
    if (times(c, c.inverse().value()) != one || times(c.inverse().value(), c) != one || c.logarithm().value().exponential().value() != c) {
        return "the inverse or the logarithm";
    }
    const auto x = c.subtract(one).value();
    const auto ex = x.exponential().value();
    return holds(ex.logarithm().value() == x && times(ex, ex) == x.scale(q(2)).exponential().value() && a.subtract(a).value().terms().empty() &&
                     a.dimension() == s.dimension && a.depth() == s.depth && !a.add(TensorSeries::unit(s.dimension, s.depth + 1).value()),
                 "the exponential");
}
auto chen(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto whole = points(source, s.dimension);
    const auto cut = size(source, 0, static_cast<std::int64_t>(whole.size()) - 1);
    const std::span<const std::vector<BigRational>> all(whole);
    const auto sx = path_signature(all, s.depth).value();
    if (sx != path_signature(all.first(cut + 1), s.depth)->multiply(path_signature(all.subspan(cut), s.depth).value()).value()) {
        return "the identity of Chen";
    }
    auto reversed = whole;
    std::ranges::reverse(reversed);
    if (path_signature(reversed, s.depth).value() != sx.inverse().value()) {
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
    return holds(path_signature(finer, s.depth).value() == sx, "a point added on a segment");
}
auto shuffles(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto sx = path_signature(points(source, s.dimension), s.depth).value();
    const auto u = word(source, s.dimension, s.depth);
    const auto v = word(source, s.dimension, s.depth - u.size());
    BigRational sum;
    BigRational count;
    for (const auto& [w, c] : shuffle_product(u, v).value()) {
        sum = sum.add(c.multiply(sx.coefficient(w)));
        count = count.add(c);
    }
    BigRational ways = q(1);
    for (std::size_t i = 1; i <= v.size(); ++i) {
        ways = ways.multiply(q(static_cast<std::int64_t>(u.size() + i), static_cast<std::int64_t>(i)));
    }
    return holds(sum == sx.coefficient(u).multiply(sx.coefficient(v)) && count == ways && shuffle_product(u, v) == shuffle_product(v, u), "the shuffle identity");
}
// A change of one coefficient breaks some shuffle identity exactly when the test says so.
auto group_like(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto sx = path_signature(points(source, s.dimension, 3), s.depth).value();
    auto terms = sx.terms();
    const auto changed = word(source, s.dimension, s.depth);
    terms.insert_or_assign(changed, q(draw(source, -2, 2)));
    const auto other = TensorSeries::make(s.dimension, s.depth, terms).value();
    bool identities = other.coefficient({}) == q(1);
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
            const auto shuffled = shuffle_product(u, v).value();
            std::ranges::for_each(shuffled, [&](const auto& term) { sum = sum.add(term.second.multiply(other.coefficient(term.first))); });
            identities = sum == other.coefficient(u).multiply(other.coefficient(v));
        }
    }
    return holds(is_group_like(sx) && is_group_like(other) == identities, "group-like");
}
auto lie(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto basis = lyndon_basis(s.dimension, s.depth).value();
    // Witt: the number of words of length n is 1/n sum over d | n of mu(d) k^(n/d); summed as sum_(d | n) d l_d = k^n.
    std::size_t power = 1;
    for (std::size_t n = 1; n <= s.depth; ++n) {
        power *= s.dimension;
        std::size_t sum = 0;
        for (const auto& w : basis) {
            sum += n % w.size() == 0 ? w.size() : 0;
        }
        if (sum != power) {
            return "the number of words";
        }
    }
    WordSum coordinates;
    for (const auto& w : basis) {
        if (const auto c = draw(source, -2, 2); c != 0) {
            coordinates.emplace(w, q(c, 3));
        }
    }
    const auto element = from_lyndon_coordinates(s.dimension, s.depth, coordinates).value();
    if (lyndon_coordinates(element) != coordinates) {
        return "the coordinates";
    }
    // [x, y] of Lie elements is one, and b(w) = w + greater words.
    const auto& w = basis.at(size(source, 0, static_cast<std::int64_t>(basis.size()) - 1));
    const auto b = lyndon_bracket(s.dimension, s.depth, w).value();
    const auto bracket = element.multiply(b)->subtract(b.multiply(element).value()).value();
    const auto x = points(source, s.dimension);
    const auto log = from_lyndon_coordinates(s.dimension, s.depth, log_signature(x, s.depth).value()).value();
    return holds(b.terms().begin()->first == w && b.coefficient(w) == q(1) && lyndon_coordinates(bracket).has_value() &&
                     log.exponential().value() == path_signature(x, s.depth).value(),
                 "brackets or the log-signature");
}
auto expected(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto s = shape(source);
    const auto t = q(draw(source, 0, 5), 3);
    const auto u = q(draw(source, 0, 5), 2);
    const auto mean = [&](const BigRational& time) { return expected_brownian_signature(s.dimension, s.depth, time).value(); };
    // Independent increments; and E S(1 .. 1) = E W^n / n!.
    const auto fourth = s.depth >= 4 ? mean(t).coefficient({0, 0, 0, 0}) : t.multiply(t).multiply(q(1, 8));
    return holds(mean(t).multiply(mean(u)).value() == mean(t.add(u)) && fourth == t.multiply(t).multiply(q(1, 8)) &&
                     !expected_brownian_signature(s.dimension, s.depth, q(-1)),
                 "the mean signature");
}

auto matrix_product(std::span<const std::vector<BigRational>> x, std::span<const BigMatrix> a) -> BigMatrix {
    BigMatrix flow = BigMatrix::identity(3);
    for (const auto& [from, to] : std::views::zip(x, x | std::views::drop(1))) {
        BigMatrix step = BigMatrix::zero(3, 3);
        for (const auto& [m, p, r] : std::views::zip(a, from, to)) {
            step = step.add(m.scale(r.subtract(p)).value()).value();
        }
        // Strictly triangular of size 3, so the exponential ends with the square.
        const auto e = BigMatrix::identity(3).add(step)->add(step.multiply(step)->scale(q(1, 2)).value()).value();
        flow = e.multiply(flow).value();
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
        a.push_back(BigMatrix::from_rows({{q(0), q(p), q(r)}, {q(0), q(0), q(s)}, {q(0), q(0), q(0)}}).value());
        const auto term = [](std::int64_t c, std::string_view name) { return Expr::product({Expr::integer(c), Expr::symbol(std::string(name))}); };
        equation.fields.push_back({Expr::sum({term(p, "y"), term(r, "z")}), term(s, "z"), Expr::integer(0)});
    }
    const auto x = points(source, d);
    const auto flow = matrix_product(x, a);
    if (linear_rde_flow(a, path_signature(x, 2).value()).value() != flow || linear_rde_flow(a, path_signature(x, 3).value()).value() != flow) {
        return "the flow from the signature";
    }
    const std::vector<double> start{1.0, -2.0, 0.5};
    const auto y = solve_rough_equation(equation, start, x, {.depth = 2, .window = size(source, 1, 5)}).value();
    for (const auto& [i, value] : std::views::enumerate(y.value)) {
        double want = 0.0;
        for (const auto& [j, s] : std::views::enumerate(start)) {
            want += flow.at(static_cast<std::size_t>(i), static_cast<std::size_t>(j)).to_double() * s;
        }
        if (std::abs(value - want) > 1e-7 * (1.0 + std::abs(want))) {
            return std::format("component {}: {} for {}", i, value, want);
        }
    }
    // Coordinates of level 1 only: the field is the combination of the fields.
    const auto field = log_ode_field(equation, {{{0}, q(1)}}).value();
    return holds(field.size() == 3 && !log_ode_field(equation, {{{1, 0}, q(1)}}), "the field");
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
