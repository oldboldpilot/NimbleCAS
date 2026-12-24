// Fuzz tests for nimblecas.hmm.
// @author Olumuyiwa Oluwasanmi
//
// Every quantity of a small model is a sum or a maximum over all its state paths, which are
// listed here one by one.

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.hmm;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;
using Rats = std::vector<Rational>;
using Symbols = std::vector<std::size_t>;

[[nodiscard]] auto rat(std::int64_t p, std::int64_t q) -> Rational {
    return Rational::make(p, q).value_or(Rational{});
}

// A distribution over `count` outcomes with weights from v, starting at `from`.
[[nodiscard]] auto distribution(const Ints& v, std::size_t from, std::size_t count) -> Rats {
    Ints w;
    std::int64_t total = 0;
    for (std::size_t i = 0; i < count; ++i) {
        w.push_back(v.empty() ? 1 : v.at((from + i) % v.size()));
        total += w.back();
    }
    Rats out;
    for (const std::int64_t x : w) {
        out.push_back(total == 0 ? rat(1, static_cast<std::int64_t>(count)) : rat(x, total));
    }
    return out;
}

[[nodiscard]] auto model_of(const Ints& w, std::size_t states, std::size_t symbols)
    -> Result<HiddenMarkovModel> {
    std::vector<Rats> a;
    std::vector<Rats> b;
    for (std::size_t i = 0; i < states; ++i) {
        a.push_back(distribution(w, states * (i + 1), states));
        b.push_back(distribution(w, states * (states + 1) + symbols * i, symbols));
    }
    const auto am = Matrix::from_rows(a);
    const auto bm = Matrix::from_rows(b);
    if (!am || !bm) {
        return std::unexpected(MathError::domain_error);
    }
    return HiddenMarkovModel::make(distribution(w, 0, states), *am, *bm);
}

[[nodiscard]] auto plus(const Rational& a, const Rational& b) -> Rational {
    return a.add(b).value_or(Rational{});
}
[[nodiscard]] auto times(const Rational& a, const Rational& b) -> Rational {
    return a.multiply(b).value_or(Rational{});
}

// The joint probability of one path and the observations.
[[nodiscard]] auto joint(const HiddenMarkovModel& m, const Symbols& path, const Symbols& obs)
    -> Rational {
    Rational p = times(m.initial()[path.front()], m.emission().at(path.front(), obs.front()));
    for (std::size_t t = 1; t < path.size(); ++t) {
        p = times(p, times(m.transition().at(path.at(t - 1), path.at(t)),
                           m.emission().at(path.at(t), obs.at(t))));
    }
    return p;
}

[[nodiscard]] auto paths(std::size_t states, std::size_t length) -> std::vector<Symbols> {
    std::vector<Symbols> out{{}};
    for (std::size_t t = 0; t < length; ++t) {
        std::vector<Symbols> next;
        for (const Symbols& p : out) {
            for (std::size_t s = 0; s < states; ++s) {
                next.push_back(p);
                next.back().push_back(s);
            }
        }
        out = next;
    }
    return out;
}

auto enumeration(const Ints& w, std::int64_t states, std::int64_t symbols, const Ints& seen)
    -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(states);
    const auto made = model_of(w, n, static_cast<std::size_t>(symbols));
    if (!made) {
        return "no model";
    }
    const HiddenMarkovModel& m = *made;
    Symbols obs;
    for (const std::int64_t o : seen) {
        obs.push_back(static_cast<std::size_t>(o % symbols));
    }
    const std::size_t length = obs.size();
    Rational total;
    Rational best;
    std::vector<Rats> at(length, Rats(n));
    for (const Symbols& p : paths(n, length)) {
        const Rational q = joint(m, p, obs);
        total = plus(total, q);
        if (rat(0, 1) != q && best.subtract(q).value_or(Rational{}).numerator() < 0) {
            best = q;
        }
        for (std::size_t t = 0; t < length; ++t) {
            at.at(t).at(p.at(t)) = plus(at.at(t).at(p.at(t)), q);
        }
        if (path_probability(m, p, obs) != Result<Rational>{q}) {
            return "path_probability";
        }
    }
    const auto fwd = forward(m, obs);
    const auto bwd = backward(m, obs);
    const auto like = observation_likelihood(m, obs);
    if (!fwd || !bwd || like != Result<Rational>{total} || fwd->likelihood != total) {
        return "likelihood";
    }
    for (std::size_t t = 0; t < length; ++t) {
        for (std::size_t i = 0; i < n; ++i) {
            if (times(fwd->alpha.at(t).at(i), bwd->at(t).at(i)) != at.at(t).at(i)) {
                return "alpha times beta";
            }
        }
    }
    const auto path = viterbi(m, obs);
    if (total == Rational{}) {
        return fuzz::pass();
    }
    if (!path || path->probability != best || joint(m, path->states, obs) != best) {
        return "viterbi";
    }
    const auto post = posteriors(m, obs);
    const auto scaled = forward_scaled(m, obs);
    const auto log = log_likelihood(m, obs);
    if (!post || !scaled || !log) {
        return "refused";
    }
    for (std::size_t t = 0; t < length; ++t) {
        for (std::size_t i = 0; i < n; ++i) {
            if (post->gamma.at(t).at(i) != at.at(t).at(i).divide(total).value_or(Rational{})) {
                return "gamma";
            }
            if (t + 1 < length) {
                Rational row;
                for (const Rational& x : post->xi.at(t).at(i)) {
                    row = plus(row, x);
                }
                if (row != post->gamma.at(t).at(i)) {
                    return "xi does not sum to gamma";
                }
            }
        }
    }
    const double want = std::log(static_cast<double>(total.numerator()) /
                                 static_cast<double>(total.denominator()));
    if (std::abs(*log - want) > 1e-9 || std::abs(scaled->log_likelihood - want) > 1e-9) {
        return "log likelihood";
    }
    const std::vector<Symbols> data{obs};
    const auto learned = baum_welch(m, data, 1);
    if (learned && (learned->likelihoods.size() != 2 || learned->likelihoods.front() != total ||
                    learned->likelihoods.back()
                            .subtract(total)
                            .value_or(Rational{})
                            .numerator() < 0 ||
                    observation_likelihood(learned->model, obs) !=
                        Result<Rational>{learned->likelihoods.back()})) {
        return "baum_welch";
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto weights = fuzz::vectors_of(fuzz::integers(0, 3), 1, 12);
    const auto symbol = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 2, std::numeric_limits<std::size_t>::max()});
    const auto seen = fuzz::vectors_of(symbol, 0, 40);
    const auto iterations = fuzz::one_of(std::vector<std::size_t>{
        0, 1, 2, 10001, std::numeric_limits<std::size_t>::max()});
    // A fixed two-state model; the observations are what varies.
    const auto fixed = [] { return model_of({1, 2, 3, 1, 1}, 2, 2); };
    const auto on = [fixed](auto f) {
        return [fixed, f](const Symbols& obs) {
            const auto m = fixed();
            return m ? f(*m, obs).has_value() : false;
        };
    };
    const auto model = [](const Ints& w) { return model_of(w, 2, 3); };

    return fuzz::Suite("fuzz: nimblecas.hmm", 300)
        .function("HiddenMarkovModel::make",
                  [](const Ints& v, std::uint64_t n) {
                      Rats pi;
                      for (const std::int64_t x : v) {
                          pi.push_back(rat(x, 3));
                      }
                      const std::size_t size = n % 4;
                      const auto id = Matrix::identity(size);
                      return HiddenMarkovModel::make(pi, id, id).has_value();
                  },
                  fuzz::vectors_of(fuzz::integers(-3, 3), 0, 3),
                  fuzz::one_of(std::vector<std::uint64_t>{0, 1, 2, 3}))
        .function("HiddenMarkovModel::num_states",
                  [model](const Ints& w) {
                      const auto m = model(w);
                      return m ? m->num_states() : 0U;
                  },
                  weights)
        .function("HiddenMarkovModel::num_symbols",
                  [model](const Ints& w) {
                      const auto m = model(w);
                      return m ? m->num_symbols() : 0U;
                  },
                  weights)
        .function("HiddenMarkovModel::initial",
                  [model](const Ints& w) {
                      const auto m = model(w);
                      return m ? m->initial().size() : 0U;
                  },
                  weights)
        .function("HiddenMarkovModel::transition",
                  [model](const Ints& w) {
                      const auto m = model(w);
                      return m ? m->transition().rows() : 0U;
                  },
                  weights)
        .function("HiddenMarkovModel::emission",
                  [model](const Ints& w) {
                      const auto m = model(w);
                      return m ? m->emission().cols() : 0U;
                  },
                  weights)
        .function("forward", on([](const auto& m, const Symbols& o) { return forward(m, o); }),
                  seen)
        .function("observation_likelihood",
                  on([](const auto& m, const Symbols& o) { return observation_likelihood(m, o); }),
                  seen)
        .function("backward", on([](const auto& m, const Symbols& o) { return backward(m, o); }),
                  seen)
        .function("posteriors",
                  on([](const auto& m, const Symbols& o) { return posteriors(m, o); }), seen)
        .function("viterbi", on([](const auto& m, const Symbols& o) { return viterbi(m, o); }),
                  seen)
        .function("path_probability",
                  [fixed](const Symbols& s, const Symbols& o) {
                      const auto m = fixed();
                      return m && path_probability(*m, s, o).has_value();
                  },
                  seen, seen)
        .function("baum_welch",
                  [fixed](const Symbols& o, std::size_t n) {
                      const auto m = fixed();
                      const std::vector<Symbols> data{o};
                      return m && baum_welch(*m, data, n).has_value();
                  },
                  seen, iterations)
        .function("forward_scaled",
                  on([](const auto& m, const Symbols& o) { return forward_scaled(m, o); }), seen)
        .function("log_likelihood",
                  on([](const auto& m, const Symbols& o) { return log_likelihood(m, o); }), seen)
        .law("enumeration", enumeration, weights, fuzz::integers(1, 3), fuzz::integers(1, 3),
             fuzz::vectors_of(fuzz::integers(0, 5), 1, 4))
        .run();
}
