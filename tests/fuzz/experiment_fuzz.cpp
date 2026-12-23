// Fuzz tests for nimblecas.experiment (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.experiment;
import nimblecas.fuzz;
import nimblecas.statbase;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto near(double a, double b, double tolerance = 1e-8) -> bool {
    return std::abs(a - b) <= tolerance;
}

auto size(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }

// The column of an effect: the product of its factors in every run.
auto column_of(const RealMatrix& design, std::uint32_t effect) -> Values {
    Values out(design.rows(), 1.0);
    for (std::size_t i = 0; i < design.rows(); ++i) {
        std::uint32_t bit = 0;
        for (const double v : design.row(i)) {
            out[i] *= (effect >> bit++ & 1U) != 0 ? v : 1.0;
        }
    }
    return out;
}

// Exactly the listed effects give the same column up to the listed sign.
auto aliases_are_the_equal_columns(std::int64_t base, const std::vector<std::int64_t>& words,
                                   std::int64_t effect) -> fuzz::Verdict {
    std::vector<DesignWord> generators;
    for (const std::int64_t w : words) {
        generators.push_back({static_cast<std::uint32_t>(w % ((1 << base) - 1) + 1),
                              w % 2 == 0 ? 1 : -1});
    }
    const auto d = fractional_factorial(size(base), generators);
    if (!d) {
        return "refused";
    }
    const std::uint32_t all = 1U << d->design.cols();
    const auto mine = static_cast<std::uint32_t>(effect) % all;
    const auto aliases = effect_aliases(*d, mine);
    if (!aliases) {
        return "refused aliases";
    }
    std::map<std::uint32_t, int> listed;
    for (const auto& a : *aliases) {
        listed.emplace(a.factors, a.sign);
    }
    const Values column = column_of(d->design, mine);
    for (std::uint32_t other = 0; other < all; ++other) {
        if (other == mine) {
            continue;
        }
        const Values theirs = column_of(d->design, other);
        const double dot =
            std::inner_product(column.begin(), column.end(), theirs.begin(), 0.0);
        const auto found = listed.find(other);
        const double expected =
            found == listed.end() ? 0.0 : found->second * static_cast<double>(column.size());
        if (dot != expected) {
            return std::format("effect {} against {}: {}", mine, other, dot);
        }
    }
    return fuzz::pass();
}

auto blocks_are_balanced(std::int64_t v, std::int64_t k) -> fuzz::Verdict {
    if (k >= v) {
        return fuzz::skip();
    }
    const auto d = balanced_incomplete_blocks(size(v), size(k));
    if (!d) {
        return fuzz::skip();
    }
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> pairs;
    std::vector<std::size_t> used(size(v), 0);
    for (const auto& block : d->blocks) {
        if (block.size() != size(k) ||
            std::set<std::size_t>(block.begin(), block.end()).size() != block.size()) {
            return "bad block";
        }
        for (const std::size_t a : block) {
            ++used.at(a);
            for (const std::size_t b : block) {
                if (a < b) {
                    ++pairs[{a, b}];
                }
            }
        }
    }
    const bool even = std::ranges::all_of(used, [&](std::size_t u) {
        return u == d->replications;
    });
    const bool balanced =
        pairs.size() == size(v * (v - 1) / 2) &&
        std::ranges::all_of(pairs, [&](const auto& p) { return p.second == d->lambda; });
    return holds(even && balanced, "not balanced");
}

auto latin_is_latin(std::int64_t n, std::uint64_t seed) -> fuzz::Verdict {
    const auto s = latin_square(size(n), seed);
    if (!s || s->size() != size(n)) {
        return "refused";
    }
    for (std::size_t i = 0; i < s->size(); ++i) {
        std::set<std::size_t> row((*s)[i].begin(), (*s)[i].end());
        std::set<std::size_t> column;
        for (const auto& line : *s) {
            column.insert(line.at(i));
        }
        if (row.size() != size(n) || column.size() != size(n) || *row.rbegin() >= size(n)) {
            return "repeated symbol";
        }
    }
    return fuzz::pass();
}

// No single exchange improves the determinant beyond the rounding of the worst matrix that
// is accepted (condition 1e9, times the spread of the columns).
auto exchange_is_locally_optimal(const Values& v, std::int64_t runs, std::uint64_t seed)
    -> fuzz::Verdict {
    RealMatrix x(v.size() / 2, 3);
    for (std::size_t i = 0; i < x.rows(); ++i) {
        const std::size_t first = 2 * i;
        const std::size_t second = first + 1;
        x.set(i, 0, 1.0);
        x.set(i, 1, v[first]);
        x.set(i, 2, v[second]);
    }
    const auto d = d_optimal(x, size(runs), seed, 2);
    if (!d) {
        return fuzz::skip();
    }
    const auto value = [&](const std::vector<std::size_t>& chosen) {
        RealMatrix m(3, 3);
        for (const std::size_t i : chosen) {
            for (std::size_t a = 0; a < 3; ++a) {
                for (std::size_t b = 0; b < 3; ++b) {
                    m.set(a, b, m.at(a, b) + x.at(i, a) * x.at(i, b));
                }
            }
        }
        return spd_log_determinant(m);
    };
    const auto at = value(d->runs);
    if (!at || !near(*at, d->log_determinant, 1e-4)) {
        return "reported determinant";
    }
    for (std::size_t i = 0; i < d->runs.size(); ++i) {
        for (std::size_t c = 0; c < x.rows(); ++c) {
            auto other = d->runs;
            other[i] = c;
            const auto w = value(other);
            if (w && *w > *at + 1e-4) {
                return std::format("exchange {} for {} gains {}", i, c, *w - *at);
            }
        }
    }
    return fuzz::pass();
}

// Any real df: delta = 0 is Student's t in both tails, and T^2 is noncentral F.
auto noncentral_t_with_real_df(double t, double df, double delta) -> fuzz::Verdict {
    const auto central = noncentral_t_cdf(-std::abs(t), df, 0.0);
    const auto student = student_t_two_sided(t, df);
    if (!central || !student) {
        return std::string{"no value"};
    }
    if (std::abs(*central - 0.5 * *student) > 1e-10 * *central) {
        return std::format("{} against Student's {}", *central, 0.5 * *student);
    }
    const auto below = noncentral_t_cdf(-std::abs(t), df, delta);
    const auto through = noncentral_t_cdf(std::abs(t), df, delta);
    const auto f = noncentral_f_cdf(t * t, 1.0, df, delta * delta);
    if (!below || !through || !f) {
        return std::string{"no value"};
    }
    return fuzz::agree(*through - *below, *f, 1e-10, 1.0);
}

// -T is noncentral with the opposite parameter; T^2 is noncentral F; delta = 0 is Student.
auto noncentral_identities(double t, std::int64_t df, double delta) -> fuzz::Verdict {
    const double v = static_cast<double>(df);
    const auto a = noncentral_t_cdf(t, v, delta);
    const auto b = noncentral_t_cdf(-t, v, -delta);
    const auto high = noncentral_t_cdf(std::abs(t), v, delta);
    const auto low = noncentral_t_cdf(-std::abs(t), v, delta);
    const auto f = noncentral_f_cdf(t * t, 1.0, v, delta * delta);
    const auto central = noncentral_t_cdf(t, v, 0.0);
    const auto two = student_t_two_sided(t, v);
    if (!a || !b || !high || !low || !f || !central || !two) {
        return "refused";
    }
    const double tolerance = 1e-9;
    if (!near(*a + *b, 1.0, tolerance)) {
        return std::format("symmetry {}", *a + *b - 1.0);
    }
    if (!near(*high - *low, *f, tolerance)) {
        return std::format("square {} against {}", *high - *low, *f);
    }
    return holds(near(*central, t > 0 ? 1.0 - 0.5 * *two : 0.5 * *two, tolerance), "central");
}

auto sample_sizes_are_minimal(double effect, std::int64_t groups, double power)
    -> fuzz::Verdict {
    const auto t = sample_size_t_test(effect, 0.05, power, TDesign::two_sample);
    const auto f = sample_size_anova(effect, size(groups), 0.05, power);
    const auto p = sample_size_two_proportions(0.4, 0.4 + 0.3 * std::min(effect, 1.0), 0.05,
                                               power);
    if (!t || !f || !p) {
        return "refused";
    }
    const auto exact = [power](const Result<double>& at, const Result<double>& before,
                               std::size_t n) {
        return at && *at >= power && (n == 2 || (before && *before < power));
    };
    if (!exact(power_t_test(effect, *t, 0.05, TDesign::two_sample),
               power_t_test(effect, std::max<std::size_t>(*t - 1, 2), 0.05,
                            TDesign::two_sample),
               *t)) {
        return "t test";
    }
    if (!exact(power_anova(effect, size(groups), *f, 0.05),
               power_anova(effect, size(groups), std::max<std::size_t>(*f - 1, 2), 0.05), *f)) {
        return "ANOVA";
    }
    const double other = 0.4 + 0.3 * std::min(effect, 1.0);
    return holds(exact(power_two_proportions(0.4, other, *p, 0.05),
                       power_two_proportions(0.4, other, std::max<std::size_t>(*p - 1, 2), 0.05),
                       *p),
                 "proportions");
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(fuzz::reals(-3, 3), fuzz::any_real(), 0.1);
    const auto positive = fuzz::mixed(fuzz::reals(0, 1), fuzz::any_real(), 0.1);
    const auto whole = fuzz::mixed(fuzz::integers(0, 8), fuzz::integers(0, 40), 0.2);
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1000),
                                    [](std::int64_t v) { return std::uint64_t(v); });
    const auto flags =
        fuzz::mapped(fuzz::integers(0, 1), [](std::int64_t v) { return v == 1; });
    return fuzz::Suite("nimblecas.experiment")
        .function("full_factorial", [](const std::vector<std::int64_t>& l) {
            std::vector<std::size_t> levels;
            for (const std::int64_t v : l) {
                levels.push_back(size(v));
            }
            return full_factorial(levels).has_value();
        }, fuzz::vectors_of(whole, 0, 5))
        .function("fractional_factorial",
                  [](std::int64_t base, std::int64_t a, std::int64_t b, std::int64_t sign) {
                      const std::vector<DesignWord> g{
                          {static_cast<std::uint32_t>(a), static_cast<int>(sign)},
                          {static_cast<std::uint32_t>(b), 1}};
                      return fractional_factorial(size(base), g).has_value();
                  }, fuzz::integers(0, 7), whole, whole, fuzz::integers(-2, 2))
        .function("effect_aliases", [](std::int64_t base, std::int64_t effect) {
            const auto d = fractional_factorial(size(base), {});
            return d && effect_aliases(*d, static_cast<std::uint32_t>(effect)).has_value();
        }, fuzz::integers(1, 4), whole)
        .function("latin_square", [](std::int64_t n, std::uint64_t s) {
            return latin_square(size(n), s).has_value();
        }, whole, seeds)
        .function("balanced_incomplete_blocks", [](std::int64_t v, std::int64_t k) {
            return balanced_incomplete_blocks(size(v), size(k)).has_value();
        }, fuzz::integers(0, 9), fuzz::integers(0, 9))
        .function("central_composite", [](std::int64_t k, std::int64_t c, double a, bool own) {
            return central_composite(size(k), size(c),
                                     own ? std::optional<double>{a} : std::nullopt)
                .has_value();
        }, whole, whole, wild, flags)
        .function("box_behnken", [](std::int64_t k, std::int64_t c) {
            return box_behnken(size(k), size(c)).has_value();
        }, whole, whole)
        .function("d_optimal",
                  [](const Values& v, std::int64_t p, std::int64_t runs, std::uint64_t seed) {
                      RealMatrix x(v.size() / size(p + 1), size(p + 1));
                      auto next = v.begin();
                      for (std::size_t i = 0; i < x.rows(); ++i) {
                          for (double& value : x.row(i)) {
                              value = *next++;
                          }
                      }
                      return d_optimal(x, size(runs), seed, 2).has_value();
                  }, fuzz::vectors_of(wild, 0, 16), fuzz::integers(0, 2), whole, seeds)
        .function("noncentral_t_cdf", [](double t, double v, double d) {
            return noncentral_t_cdf(t, v, d).has_value();
        }, wild, fuzz::mixed(fuzz::reals(1, 40), fuzz::any_real(), 0.1), wild)
        .function("noncentral_f_cdf", [](double f, double a, double b, double d) {
            return noncentral_f_cdf(f, a, b, d).has_value();
        }, wild, wild, wild, wild)
        .function("power_t_test",
                  [](double e, std::int64_t n, double alpha, bool one, bool two) {
                      return power_t_test(e, size(n), alpha,
                                          one ? TDesign::one_sample : TDesign::two_sample, two)
                          .has_value();
                  }, wild, whole, positive, flags, flags)
        .function("power_anova", [](double e, std::int64_t k, std::int64_t n, double alpha) {
            return power_anova(e, size(k), size(n), alpha).has_value();
        }, wild, whole, whole, positive)
        .function("power_two_proportions",
                  [](double a, double b, std::int64_t n, double alpha) {
                      return power_two_proportions(a, b, size(n), alpha).has_value();
                  }, positive, positive, whole, positive)
        .function("sample_size_t_test", [](double e, double alpha, double power, bool two) {
            return sample_size_t_test(e, alpha, power, TDesign::two_sample, two).has_value();
        }, wild, positive, positive, flags)
        .function("sample_size_anova", [](double e, std::int64_t k, double alpha, double power) {
            return sample_size_anova(e, size(k), alpha, power).has_value();
        }, wild, whole, positive, positive)
        .function("sample_size_two_proportions",
                  [](double a, double b, double alpha, double power) {
                      return sample_size_two_proportions(a, b, alpha, power).has_value();
                  }, positive, positive, positive, positive)
        .law("aliases_are_the_equal_columns", aliases_are_the_equal_columns, fuzz::integers(2, 4),
             fuzz::vectors_of(fuzz::integers(0, 100), 0, 3), fuzz::integers(0, 200))
        .law("blocks_are_balanced", blocks_are_balanced, fuzz::integers(3, 9),
             fuzz::integers(2, 8))
        .law("latin_is_latin", latin_is_latin, fuzz::integers(1, 12), seeds)
        .law("exchange_is_locally_optimal", exchange_is_locally_optimal,
             fuzz::vectors_of(fuzz::reals(-2, 2), 6, 18), fuzz::integers(3, 7), seeds)
        .law("noncentral_t_with_real_df", noncentral_t_with_real_df, fuzz::reals(-30, 30),
             fuzz::magnitudes(0, 8), fuzz::reals(-12, 12))
        .law("noncentral_identities", noncentral_identities, fuzz::reals(-6, 6),
             fuzz::integers(1, 40), fuzz::reals(-4, 4))
        .law("sample_sizes_are_minimal", sample_sizes_are_minimal, fuzz::reals(0.2, 1.5),
             fuzz::integers(2, 5), fuzz::reals(0.5, 0.95))
        .run();
}
