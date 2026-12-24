// The implementation of nimblecas.rough_paths.
// @author Olumuyiwa Oluwasanmi

module nimblecas.rough_paths;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.combinatorial_generation;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.odesolve;
import nimblecas.symbolic;

namespace nimblecas {

namespace {

constexpr std::size_t kMaxDimension = 16;
constexpr std::size_t kMaxDepth = 12;
constexpr std::size_t kMaxWords = 100000;
constexpr std::size_t kMaxShuffle = 16;

auto number(std::int64_t n) -> BigRational { return BigRational::from_int(n); }
auto one_over(std::size_t n) -> BigRational { return number(static_cast<std::int64_t>(n)).reciprocal().value_or(BigRational{}); }  // n > 0

auto accumulate(WordSum& terms, const LetterWord& word, const BigRational& c) -> void {
    if (c.is_zero()) {
        return;
    }
    const auto [place, fresh] = terms.try_emplace(word, c);
    if (!fresh) {
        place->second = place->second.add(c);
        if (place->second.is_zero()) {
            terms.erase(place);
        }
    }
}

auto check(std::size_t dimension, std::size_t depth) -> Result<void> {
    if (dimension == 0) {
        return make_error<void>(MathError::domain_error);
    }
    if (dimension > kMaxDimension || depth > kMaxDepth) {
        return make_error<void>(MathError::not_implemented);
    }
    std::size_t words = 1;
    for (std::size_t i = 0; i < depth && words <= kMaxWords; ++i) {
        words *= dimension;
    }
    return words > kMaxWords ? make_error<void>(MathError::not_implemented) : Result<void>{};
}
auto same_shape(const TensorSeries& a, const TensorSeries& b) -> Result<void> {
    return a.dimension() == b.dimension() && a.depth() == b.depth() ? Result<void>{} : make_error<void>(MathError::domain_error);
}

auto is_lyndon(std::span<const std::size_t> word) -> bool {
    for (std::size_t i = 1; i < word.size(); ++i) {
        if (!std::ranges::lexicographical_compare(word, word.subspan(i))) {
            return false;
        }
    }
    return !word.empty();
}
// Where the longest proper suffix that is a word of Lyndon starts; the word has two letters or more.
auto factorization(std::span<const std::size_t> word) -> std::size_t {
    std::size_t i = 1;
    while (!is_lyndon(word.subspan(i))) {
        ++i;
    }
    return i;
}

// Horner's rule for c_0 + c_1 x + .. + c_N x^N, for an x without a constant term.
template <class F>
auto power_series(const TensorSeries& x, F coefficient) -> Result<TensorSeries> {
    return TensorSeries::unit(x.dimension(), x.depth()).and_then([&](const TensorSeries& one) {
        Result<TensorSeries> sum = one.scale(coefficient(x.depth()));
        for (std::size_t n = x.depth(); n-- > 0;) {
            sum = sum.and_then([&](const TensorSeries& s) { return s.multiply(x); }).and_then([&](const TensorSeries& s) {
                return s.add(one.scale(coefficient(n)));
            });
        }
        return sum;
    });
}

// The basis elements, each computed once.
class Brackets {
public:
    Brackets(std::size_t dimension, std::size_t depth) : dimension_(dimension), depth_(depth) {}
    auto of(const LetterWord& word) -> Result<TensorSeries> {
        if (const auto found = known_.find(word); found != known_.end()) {
            return found->second;
        }
        return computed(word).transform([&](const TensorSeries& b) {
            known_.emplace(word, b);
            return b;
        });
    }

private:
    auto computed(const LetterWord& word) -> Result<TensorSeries> {
        if (word.size() == 1) {
            return TensorSeries::make(dimension_, depth_, {{word, number(1)}});
        }
        const auto cut = static_cast<std::ptrdiff_t>(factorization(word));
        return of(LetterWord(word.begin(), std::next(word.begin(), cut))).and_then([&](const TensorSeries& u) {
            return of(LetterWord(std::next(word.begin(), cut), word.end())).and_then([&](const TensorSeries& v) {
                return u.multiply(v).and_then([&](const TensorSeries& uv) {
                    return v.multiply(u).and_then([&](const TensorSeries& vu) { return uv.subtract(vu); });
                });
            });
        });
    }
    std::size_t dimension_;
    std::size_t depth_;
    std::map<LetterWord, TensorSeries> known_;
};

}  // namespace

// --- The algebra -----------------------------------------------------------------------------

auto TensorSeries::make(std::size_t dimension, std::size_t depth, const WordSum& terms) -> Result<TensorSeries> {
    return check(dimension, depth).and_then([&]() -> Result<TensorSeries> {
        WordSum kept;
        for (const auto& [word, c] : terms) {
            if (word.size() > depth || std::ranges::any_of(word, [&](std::size_t letter) { return letter >= dimension; })) {
                return make_error<TensorSeries>(MathError::domain_error);
            }
            accumulate(kept, word, c);
        }
        return TensorSeries(dimension, depth, std::move(kept));
    });
}
auto TensorSeries::unit(std::size_t dimension, std::size_t depth) -> Result<TensorSeries> {
    return make(dimension, depth, {{{}, number(1)}});
}
auto TensorSeries::coefficient(const LetterWord& word) const -> BigRational {
    const auto found = terms_.find(word);
    return found == terms_.end() ? BigRational{} : found->second;
}
auto TensorSeries::add(const TensorSeries& other) const -> Result<TensorSeries> {
    return same_shape(*this, other).transform([&] {
        TensorSeries out = *this;
        std::ranges::for_each(other.terms_, [&](const auto& term) { accumulate(out.terms_, term.first, term.second); });
        return out;
    });
}
auto TensorSeries::subtract(const TensorSeries& other) const -> Result<TensorSeries> { return add(other.scale(number(-1))); }
auto TensorSeries::scale(const BigRational& factor) const -> TensorSeries {
    TensorSeries out(dimension_, depth_, {});
    std::ranges::for_each(terms_, [&](const auto& term) { accumulate(out.terms_, term.first, term.second.multiply(factor)); });
    return out;
}
auto TensorSeries::multiply(const TensorSeries& other) const -> Result<TensorSeries> {
    return same_shape(*this, other).transform([&] {
        // By length, so that products beyond the depth are not formed.
        std::vector<std::vector<std::pair<LetterWord, BigRational>>> right(depth_ + 1);
        std::ranges::for_each(other.terms_, [&](const auto& term) { right.at(term.first.size()).push_back(term); });
        TensorSeries out(dimension_, depth_, {});
        for (const auto& [u, c] : terms_) {
            for (const auto& level : right | std::views::take(depth_ + 1 - u.size())) {
                for (const auto& [v, d] : level) {
                    LetterWord word = u;
                    word.insert(word.end(), v.begin(), v.end());
                    accumulate(out.terms_, word, c.multiply(d));
                }
            }
        }
        return out;
    });
}
auto TensorSeries::exponential() const -> Result<TensorSeries> {
    if (!coefficient({}).is_zero()) {
        return make_error<TensorSeries>(MathError::domain_error);
    }
    std::vector<BigRational> c{number(1)};
    for (std::size_t n = 1; n <= depth_; ++n) {
        c.push_back(c.back().multiply(one_over(n)));
    }
    return power_series(*this, [&](std::size_t n) { return c.at(n); });
}
auto TensorSeries::logarithm() const -> Result<TensorSeries> {
    if (coefficient({}) != number(1)) {
        return make_error<TensorSeries>(MathError::domain_error);
    }
    return unit(dimension_, depth_).and_then([&](const TensorSeries& one) { return subtract(one); }).and_then([](const TensorSeries& x) {
        return power_series(x, [](std::size_t n) { return n == 0 ? BigRational{} : n % 2 == 1 ? one_over(n) : one_over(n).negate(); });
    });
}
auto TensorSeries::inverse() const -> Result<TensorSeries> {
    return coefficient({}).reciprocal().transform_error([](MathError) { return MathError::domain_error; }).and_then([&](const BigRational& r) {
        // 1 / (c (1 - x)) with x = 1 - this / c.
        return unit(dimension_, depth_).and_then([&](const TensorSeries& one) { return one.subtract(scale(r)); }).and_then([&](const TensorSeries& x) {
            return power_series(x, [&](std::size_t) { return r; });
        });
    });
}

// --- Signatures ------------------------------------------------------------------------------

auto path_signature(std::span<const std::vector<BigRational>> points, std::size_t depth) -> Result<TensorSeries> {
    if (points.empty() || std::ranges::any_of(points, [&](const auto& p) { return p.size() != points.front().size(); })) {
        return make_error<TensorSeries>(MathError::domain_error);
    }
    const std::size_t dimension = points.front().size();
    Result<TensorSeries> out = TensorSeries::unit(dimension, depth);
    if (depth == 0) {
        return out;
    }
    for (const auto& [from, to] : std::views::zip(points, points | std::views::drop(1))) {
        out = out.and_then([&](const TensorSeries& s) {
            WordSum step;
            for (std::size_t i = 0; i < dimension; ++i) {
                accumulate(step, {i}, to.at(i).subtract(from.at(i)));
            }
            return TensorSeries::make(dimension, depth, step)
                .and_then([](const TensorSeries& x) { return x.exponential(); })
                .and_then([&](const TensorSeries& e) { return s.multiply(e); });
        });
    }
    return out;
}

auto expected_brownian_signature(std::size_t dimension, std::size_t depth, const BigRational& t) -> Result<TensorSeries> {
    if (t.sign() < 0) {
        return make_error<TensorSeries>(MathError::domain_error);
    }
    return check(dimension, depth).and_then([&] {
        WordSum squares;
        for (std::size_t i = 0; i < dimension && depth >= 2; ++i) {
            accumulate(squares, {i, i}, t.multiply(one_over(2)));
        }
        return TensorSeries::make(dimension, depth, squares);
    }).and_then([](const TensorSeries& x) { return x.exponential(); });
}

auto shuffle_product(const LetterWord& u, const LetterWord& v) -> Result<WordSum> {
    if (u.size() > kMaxShuffle || v.size() > kMaxShuffle || u.size() + v.size() > kMaxShuffle) {
        return make_error<WordSum>(MathError::not_implemented);
    }
    // The shuffles of the prefixes of lengths i and j end in a letter of u or of v.
    std::vector<WordSum> row(v.size() + 1);
    for (std::size_t i = 0; i <= u.size(); ++i) {
        for (std::size_t j = 0; j <= v.size(); ++j) {
            WordSum here;
            const auto extend = [&](const WordSum& shorter, std::size_t letter) {
                for (const auto& [word, c] : shorter) {
                    LetterWord longer = word;
                    longer.push_back(letter);
                    accumulate(here, longer, c);
                }
            };
            if (i == 0 && j == 0) {
                here.emplace(LetterWord{}, number(1));
            }
            if (i > 0) {
                extend(row.at(j), u.at(i - 1));  // still that of i - 1
            }
            if (j > 0) {
                extend(row.at(j - 1), v.at(j - 1));
            }
            row.at(j) = std::move(here);
        }
    }
    return row.back();
}

auto is_group_like(const TensorSeries& s) -> bool {
    if (s.coefficient({}) != number(1)) {
        return false;
    }
    // Equivalent to the identities, and much cheaper: the logarithm is a Lie series.
    return s.logarithm().and_then(lyndon_coordinates).has_value();
}

// --- The free Lie algebra --------------------------------------------------------------------

auto lyndon_basis(std::size_t dimension, std::size_t depth) -> Result<std::vector<LetterWord>> {
    return check(dimension, depth).and_then([&]() -> Result<std::vector<LetterWord>> {
        if (depth == 0) {
            return std::vector<LetterWord>{};
        }
        const Result<generation::Sequence<generation::LyndonCursor>> words = generation::lyndon_words(dimension, depth);
        return words.transform([](const auto& sequence) {
            std::vector<LetterWord> out;
            for (const auto& word : sequence) {
                out.push_back(word);
            }
            return out;
        });
    });
}
auto lyndon_bracket(std::size_t dimension, std::size_t depth, const LetterWord& word) -> Result<TensorSeries> {
    if (!is_lyndon(word) || word.size() > depth) {
        return make_error<TensorSeries>(MathError::domain_error);
    }
    return check(dimension, depth).and_then([&] { return Brackets(dimension, depth).of(word); });
}

auto lyndon_coordinates(const TensorSeries& element) -> Result<WordSum> {
    return lyndon_basis(element.dimension(), element.depth()).and_then([&](const std::vector<LetterWord>& basis) -> Result<WordSum> {
        // b(w) is w plus greater words of the same length, so in lexicographic order the coefficient of w is
        // the coordinate once the smaller words are taken out.
        Brackets brackets(element.dimension(), element.depth());
        WordSum rest = element.terms();
        WordSum out;
        return try_for_each(basis, [&](const LetterWord& word) -> Result<void> {
            const auto found = rest.find(word);
            if (found == rest.end()) {
                return {};
            }
            const BigRational c = found->second;
            return brackets.of(word).transform([&](auto b) {
                out.emplace(word, c);
                std::ranges::for_each(b.terms(), [&](const auto& term) { accumulate(rest, term.first, term.second.multiply(c).negate()); });
            });
        }).and_then([&]() -> Result<WordSum> { return rest.empty() ? Result<WordSum>{out} : make_error<WordSum>(MathError::domain_error); });
    });
}
auto from_lyndon_coordinates(std::size_t dimension, std::size_t depth, const WordSum& coordinates) -> Result<TensorSeries> {
    Result<TensorSeries> sum = TensorSeries::make(dimension, depth, {});
    Brackets brackets(dimension, depth);
    for (const auto& [word, c] : coordinates) {
        if (!is_lyndon(word) || word.size() > depth) {
            return make_error<TensorSeries>(MathError::domain_error);
        }
        sum = sum.and_then([&](const TensorSeries& s) { return brackets.of(word).and_then([&](const TensorSeries& b) { return s.add(b.scale(c)); }); });
    }
    return sum;
}
auto log_signature(std::span<const std::vector<BigRational>> points, std::size_t depth) -> Result<WordSum> {
    return path_signature(points, depth).and_then([](const TensorSeries& s) { return s.logarithm(); }).and_then(lyndon_coordinates);
}

// --- Rough differential equations ------------------------------------------------------------

auto linear_rde_flow(std::span<const BigMatrix> matrices, const TensorSeries& signature) -> Result<BigMatrix> {
    if (matrices.size() != signature.dimension() ||
        std::ranges::any_of(matrices, [&](const BigMatrix& a) { return !a.is_square() || a.rows() != matrices.front().rows(); })) {
        return make_error<BigMatrix>(MathError::domain_error);
    }
    // The product for a word from that of the word without its last letter, which comes before it in the map or is
    // computed here when its own coefficient is 0.
    std::map<LetterWord, BigMatrix> products{{{}, BigMatrix::identity(matrices.front().rows())}};
    const auto product = [&](this const auto& self, const LetterWord& word) -> Result<BigMatrix> {
        if (const auto found = products.find(word); found != products.end()) {
            return found->second;
        }
        return self(LetterWord(word.begin(), std::prev(word.end())))
            .and_then([&](const BigMatrix& before) { return matrices[word.back()].multiply(before); })
            .transform([&](const BigMatrix& m) {
                products.emplace(word, m);
                return m;
            });
    };
    Result<BigMatrix> sum = BigMatrix::zero(matrices.front().rows(), matrices.front().rows());
    for (const auto& [word, c] : signature.terms()) {
        sum = sum.and_then([&](const BigMatrix& s) {
            return product(word).and_then([&](const BigMatrix& m) { return m.scale(c); }).and_then([&](const BigMatrix& m) { return s.add(m); });
        });
    }
    return sum;
}

namespace {

using Field = std::vector<Expr>;

auto check(const RoughEquation& e) -> bool {
    const std::set<std::string> names(e.variables.begin(), e.variables.end());
    return !e.variables.empty() && names.size() == e.variables.size() && !e.fields.empty() &&
           std::ranges::all_of(e.fields, [&](const Field& v) { return v.size() == e.variables.size(); });
}

// The derivative of the components of w along v.
auto along(const Field& v, const Field& w, std::span<const std::string> names) -> Result<Field> {
    Field out;
    return try_for_each(w, [&](const Expr& component) -> Result<void> {
        Expr sum = Expr::integer(0);
        return try_for_each(std::views::zip(names, v), [&](const auto& entry) -> Result<void> {
            const auto& [name, speed] = entry;
            return differentiate(component, name).transform([&](const auto& slope) { sum = sum + slope * speed; });
        }).transform([&] { out.push_back(sum); });
    }).and_then([&]() -> Result<Field> { return std::move(out); });
}

class FieldBrackets {
public:
    explicit FieldBrackets(const RoughEquation& equation) : equation_(equation) {}
    auto of(const LetterWord& word) -> Result<Field> {
        if (word.size() == 1) {
            return equation_.fields.at(word.front());
        }
        if (const auto found = known_.find(word); found != known_.end()) {
            return found->second;
        }
        const auto cut = static_cast<std::ptrdiff_t>(factorization(word));
        return of(LetterWord(word.begin(), std::next(word.begin(), cut))).and_then([&](const Field& v) {
            return of(LetterWord(std::next(word.begin(), cut), word.end())).and_then([&](const Field& w) { return bracket(v, w); });
        }).transform([&](const Field& b) {
            known_.emplace(word, b);
            return b;
        });
    }

private:
    auto bracket(const Field& v, const Field& w) const -> Result<Field> {
        return along(v, w, equation_.variables).and_then([&](const Field& a) {
            return along(w, v, equation_.variables).and_then([&](const Field& b) -> Result<Field> {
                Field out;
                return try_for_each(std::views::zip(a, b), [&](const auto& entry) -> Result<void> {
                    const auto& [x, y] = entry;
                    return elementary_form(x - y).transform([&](const auto& simple) { out.push_back(simple); });
                }).and_then([&]() -> Result<Field> { return std::move(out); });
            });
        });
    }
    RoughEquation equation_;
    std::map<LetterWord, Field> known_;
};

auto valid_words(const RoughEquation& equation, const WordSum& coordinates) -> bool {
    return std::ranges::all_of(coordinates, [&](const auto& term) {
        return is_lyndon(term.first) && term.first.size() <= kMaxDepth &&
               std::ranges::all_of(term.first, [&](std::size_t letter) { return letter < equation.fields.size(); });
    });
}

// The state after the flow for the time 1 of the sum of c_w V_w, evaluated from the fields as they are.
auto flow(FieldBrackets& brackets, const std::vector<std::string>& names, const WordSum& coordinates, std::span<const double> start)
    -> Result<std::vector<double>> {
    std::vector<std::pair<Field, double>> parts;
    return try_for_each(coordinates, [&](const auto& entry) -> Result<void> {
        const auto& [word, c] = entry;
        return brackets.of(word).transform([&](auto field) { parts.emplace_back(std::move(field), c.to_double()); });
    }).and_then([&]() -> Result<std::vector<double>> {
        const auto rhs = [&](double, std::span<const double> y, std::span<double> dydt) -> Result<void> {
            std::unordered_map<std::string, double> at;
            for (const auto& [name, value] : std::views::zip(names, y)) {
                at.emplace(name, value);
            }
            std::ranges::fill(dydt, 0.0);
            return try_for_each(parts, [&](const auto& entry) -> Result<void> {
                const auto& [field, c] = entry;
                return try_for_each(std::views::zip(dydt, field), [&](auto&& entry) -> Result<void> {
                    auto&& [out, component] = entry;
                    return eval_double(component, at).transform([&](const auto& value) { out += c * value; });
                });
            });
        };
        return solve_ivp(rhs, 0.0, start, 1.0, {.method = OdeMethod::dop853, .relative = 1e-11, .absolute = 1e-12}).transform([](const OdeSolution& s) {
            return s.final_state();
        });
    });
}

}  // namespace

auto log_ode_field(const RoughEquation& equation, const WordSum& log_signature) -> Result<std::vector<Expr>> {
    if (!check(equation) || !valid_words(equation, log_signature)) {
        return make_error<Field>(MathError::domain_error);
    }
    FieldBrackets brackets(equation);
    Field sum(equation.variables.size(), Expr::integer(0));
    return try_for_each(log_signature, [&](const auto& entry) -> Result<void> {
        const auto& [word, c] = entry;
        return zip_results(brackets.of(word), exact_expr(c)).and_then(unpacked([&](auto field, const auto& factor) -> Result<void> {
            for (auto&& [out, component] : std::views::zip(sum, field)) {
                out = out + factor * component;
            }
            return {};
        }));
    }).and_then([&]() -> Result<std::vector<Expr>> {
        return try_for_each(sum, [&](Expr& component) -> Result<void> {
            return elementary_form(component).transform(assign_to(component));
        }).and_then([&]() -> Result<std::vector<Expr>> { return std::move(sum); });
    });
}

auto solve_rough_equation(const RoughEquation& equation, std::span<const double> start, std::span<const std::vector<BigRational>> points,
                          const LogOdeOptions& options) -> Result<RoughSolution> {
    const auto finite = [](double v) { return std::isfinite(v); };
    if (!check(equation) || start.size() != equation.variables.size() || !std::ranges::all_of(start, finite) || points.empty() ||
        points.front().size() != equation.fields.size() || options.window == 0 || options.depth < 2 ||
        std::ranges::any_of(points, [&](const auto& p) { return p.size() != points.front().size(); })) {
        return make_error<RoughSolution>(MathError::domain_error);
    }
    return check(equation.fields.size(), options.depth).and_then([&]() -> Result<RoughSolution> {
        FieldBrackets brackets(equation);
        std::vector<double> state(start.begin(), start.end());
        std::vector<double> lower = state;
        std::size_t from = 0;
        return try_repeat([&] { return from + 1 < points.size(); }, [&]() -> Result<void> {
            const std::size_t steps = std::min(options.window, points.size() - 1 - from);
            return log_signature(points.subspan(from, steps + 1), options.depth).and_then([&](const auto& coordinates) -> Result<void> {
                WordSum shorter = coordinates;
                std::erase_if(shorter, [&](const auto& term) { return term.first.size() == options.depth; });
                return zip_results(flow(brackets, equation.variables, coordinates, state), flow(brackets, equation.variables, shorter, lower)).and_then(unpacked([&](auto next, auto rough) -> Result<void> {
                    state = std::move(next);
                    lower = std::move(rough);
                    from += steps;
                    return {};
                }));
            });
        }).and_then([&]() -> Result<RoughSolution> {
            RoughSolution out{.value = state, .difference = {}};
            std::ranges::transform(state, lower, std::back_inserter(out.difference), [](double a, double b) { return std::abs(a - b); });
            return std::move(out);
        });
    });
}

}  // namespace nimblecas
