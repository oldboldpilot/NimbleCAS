// Fuzz tests for nimblecas.dynamics.
// @author Olumuyiwa Oluwasanmi
//
// Matrices are built with a known spectrum, from diagonal entries, Jordan couplings and
// rotation blocks, and then hidden by integer changes of basis, which keep the spectrum.

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.dynamics;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.ratpoly;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;
using Grid = std::vector<std::vector<std::int64_t>>;

[[nodiscard]] auto matrix_of(const Grid& g) -> Result<Matrix> {
    std::vector<std::vector<Rational>> rows;
    for (const auto& row : g) {
        std::vector<Rational> out;
        for (const std::int64_t x : row) {
            out.push_back(Rational::from_int(x));
        }
        rows.push_back(std::move(out));
    }
    return Matrix::from_rows(std::move(rows));
}

// Adds f times row j to row i and takes f times column i from column j: a similarity.
auto shear(Grid& g, std::size_t i, std::size_t j, std::int64_t f) -> void {
    if (i == j) {
        return;
    }
    for (std::size_t k = 0; k < g.size(); ++k) {
        g.at(i).at(k) += f * g.at(j).at(k);
    }
    for (std::size_t k = 0; k < g.size(); ++k) {
        g.at(k).at(j) -= f * g.at(k).at(i);
    }
}

auto hide(Grid& g, const Ints& moves) -> void {
    const std::size_t n = g.size();
    for (std::size_t m = 0; m + 2 < moves.size(); m += 3) {
        shear(g, static_cast<std::size_t>(moves.at(m) + 8) % n,
              static_cast<std::size_t>(moves.at(m + 1) + 8) % n, moves.at(m + 2) % 2);
    }
}

// Real eigenvalues, equal neighbours joined into a Jordan block where asked.
auto real_spectrum(const Ints& values, const Ints& joins, const Ints& moves) -> fuzz::Verdict {
    const std::size_t n = values.size();
    Grid g(n, Ints(n, 0));
    bool defective_zero = false;
    for (std::size_t i = 0; i < n; ++i) {
        g.at(i).at(i) = values.at(i);
        if (i + 1 < n && values.at(i) == values.at(i + 1) && joins.at(i % joins.size()) != 0) {
            g.at(i).at(i + 1) = 1;
            defective_zero = defective_zero || values.at(i) == 0;
        }
    }
    const bool diagonal_2 = n == 2 && g.at(0).at(1) == 0 && values.at(0) == values.at(1);
    hide(g, moves);
    const auto a = matrix_of(g);
    if (!a) {
        return "no matrix";
    }
    const auto positive = std::ranges::count_if(values, [](std::int64_t v) { return v > 0; });
    const auto negative = std::ranges::count_if(values, [](std::int64_t v) { return v < 0; });
    const auto zero = static_cast<std::ptrdiff_t>(n) - positive - negative;

    const auto stable = is_asymptotically_stable(*a);
    if (stable && *stable != (negative == static_cast<std::ptrdiff_t>(n))) {
        return "is_asymptotically_stable";
    }
    const auto linear = classify_linear_stability(*a);
    if (linear && linear->verdict != LinearStability::borderline) {
        const auto want = positive == 0 ? LinearStability::sink
                          : positive == static_cast<std::ptrdiff_t>(n) ? LinearStability::source
                                                                       : LinearStability::saddle;
        if (zero != 0 || linear->verdict != want || linear->rhp_count != positive) {
            return "classify_linear_stability";
        }
    }
    const auto text = classify_equilibrium(*a);
    if (text) {
        std::string want;
        if (positive > 0 && negative > 0) {
            want = "saddle";
        } else if (positive > 0) {
            want = zero > 0 ? "unstable (with marginal direction)" : "unstable node";
        } else if (defective_zero) {
            want = "unstable (defective zero eigenvalue)";
        } else if (negative > 0) {
            want = zero > 0 ? "marginally stable" : "stable node";
        } else {
            want = "degenerate/marginal";
        }
        if (*text != want) {
            return std::format("'{}' and not '{}'", *text, want);
        }
    }
    if (n == 2) {
        const auto p = classify_phase_portrait(*a);
        if (!p) {
            return fuzz::skip();
        }
        const std::int64_t lo = std::min(values.at(0), values.at(1));
        const std::int64_t hi = std::max(values.at(0), values.at(1));
        const PhaseType type = zero > 0                ? PhaseType::non_isolated
                               : lo < 0 && hi > 0      ? PhaseType::saddle
                               : lo != hi              ? PhaseType::node
                               : diagonal_2            ? PhaseType::star
                                                       : PhaseType::degenerate_node;
        const Stability st = positive > 0 || defective_zero ? Stability::unstable
                             : zero > 0                     ? Stability::marginal
                                                            : Stability::stable;
        if (p->type != type || p->stability != st || !p->lambda1 || !p->lambda2 ||
            !(*p->lambda1 == Rational::from_int(lo)) || !(*p->lambda2 == Rational::from_int(hi))) {
            return std::format("portrait {} {}", to_string(p->type), to_string(p->stability));
        }
    }
    return fuzz::pass();
}

// The pair re +- im i.
auto complex_pair(std::int64_t re, std::int64_t im, const Ints& moves) -> fuzz::Verdict {
    Grid g{{re, -im}, {im, re}};
    hide(g, moves);
    const auto a = matrix_of(g);
    if (!a) {
        return "no matrix";
    }
    const auto p = classify_phase_portrait(*a);
    const auto stable = is_asymptotically_stable(*a);
    if (!p || !stable) {
        return fuzz::skip();
    }
    const PhaseType type = re == 0 ? PhaseType::center : PhaseType::spiral;
    const Stability st = re < 0   ? Stability::stable
                         : re > 0 ? Stability::unstable
                                  : Stability::neutrally_stable;
    if (p->type != type || p->stability != st || *stable != (re < 0) || !p->real_part ||
        !p->imag_part || !(*p->real_part == Rational::from_int(re)) ||
        !(*p->imag_part == Rational::from_int(std::abs(im)))) {
        return "a complex pair";
    }
    return fuzz::pass();
}

// Oscillators x'' = -w x: eigenvalues +- sqrt(-w), all on the axis when every w > 0.
auto oscillators(const Ints& w, const Ints& moves) -> fuzz::Verdict {
    const std::size_t n = 2 * w.size();
    Grid g(n, Ints(n, 0));
    for (std::size_t i = 0; i < w.size(); ++i) {
        g.at(2 * i).at(2 * i + 1) = 1;
        g.at(2 * i + 1).at(2 * i) = -w.at(i);
    }
    hide(g, moves);
    const auto a = matrix_of(g);
    if (!a) {
        return "no matrix";
    }
    const auto got = classify_hamiltonian_linearisation(*a);
    if (!got) {
        return fuzz::skip();
    }
    const std::set<std::int64_t> distinct(w.begin(), w.end());
    const bool unstable = std::ranges::any_of(w, [](std::int64_t x) { return x < 0; });
    const bool simple = distinct.size() == w.size() && !distinct.contains(0);
    const auto want = unstable ? SpectralStability::unstable
                      : simple ? SpectralStability::stable
                               : SpectralStability::degenerate;
    const auto negative = static_cast<std::size_t>(
        std::ranges::count_if(distinct, [](std::int64_t x) { return x > 0; }));
    if (got->verdict != want || got->negative_roots != negative ||
        got->square_free != (distinct.size() == w.size())) {
        return std::format("{} with {} negative roots", to_string(got->verdict),
                           got->negative_roots);
    }
    return fuzz::pass();
}

// What is returned as the fixed point is one.
auto fixed(const Matrix& a, const std::vector<Rational>& b) -> fuzz::Verdict {
    std::vector<std::vector<Rational>> column;
    for (const Rational& x : b) {
        column.push_back({x});
    }
    const auto rhs = Matrix::from_rows(column);
    if (!rhs) {
        return fuzz::skip();
    }
    const auto x = fixed_point_affine(a, *rhs);
    if (!x) {
        return fuzz::skip();
    }
    const auto image = a.multiply(*x).and_then([&](const Matrix& ax) { return ax.add(*rhs); });
    if (!image) {
        return fuzz::skip();
    }
    return *image == *x ? fuzz::pass() : fuzz::Verdict{"not fixed"};
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    const auto wild = fuzz::one_of(Ints{least, -most, -2, -1, 0, 0, 1, 2, 1000000007, most});
    const auto rationals =
        fuzz::mapped(wild, [](std::int64_t v) { return Rational::from_int(v); });
    const auto squares = fuzz::mapped(
        fuzz::vectors_of(wild, 0, 16), [](const Ints& v) {
            std::size_t n = 0;
            while ((n + 1) * (n + 1) <= v.size()) {
                ++n;
            }
            Grid g(n, Ints(n, 0));
            for (std::size_t i = 0; i < n * n; ++i) {
                g.at(i / n).at(i % n) = v.at(i);
            }
            return n == 0 ? Matrix::identity(0) : matrix_of(g).value_or(Matrix::zero(0, 0));
        });
    const auto ratios = fuzz::one_of(std::vector<Rational>{
        Rational::from_int(least), Rational::from_int(most), Rational::from_int(-1),
        Rational::from_int(0), Rational::from_int(4), Rational::make(9, 4).value_or(Rational::from_int(-987654321)),
        Rational::from_int(3037000499LL * 3037000499LL), Rational::make(1, most).value_or(Rational::from_int(-987654321))});
    const auto polynomials = fuzz::mapped(fuzz::vectors_of(wild, 0, 7), [](const Ints& v) {
        std::vector<Rational> c;
        for (const std::int64_t x : v) {
            c.push_back(Rational::from_int(x));
            c.push_back(Rational::from_int(0));
        }
        return RationalPoly::from_coeffs(std::move(c));
    });
    const auto phases = fuzz::mapped(fuzz::integers(0, 6), [](std::int64_t v) {
        return static_cast<PhaseType>(v);
    });
    const auto stabilities = fuzz::mapped(fuzz::integers(0, 3), [](std::int64_t v) {
        return static_cast<Stability>(v);
    });
    const auto linears = fuzz::mapped(fuzz::integers(0, 3), [](std::int64_t v) {
        return static_cast<LinearStability>(v);
    });
    const auto spectrals = fuzz::mapped(fuzz::integers(0, 2), [](std::int64_t v) {
        return static_cast<SpectralStability>(v);
    });
    const auto moves = fuzz::vectors_of(fuzz::integers(-8, 8), 0, 12);
    const auto values = fuzz::vectors_of(fuzz::integers(-2, 2), 1, 4);

    return fuzz::Suite("fuzz: nimblecas.dynamics", 400)
        .function("fixed_point_affine",
                  [](const Matrix& a, const Matrix& b) { return fixed_point_affine(a, b); },
                  squares, squares)
        .function("is_asymptotically_stable",
                  [](const Matrix& a) { return is_asymptotically_stable(a); }, squares)
        .function("classify_equilibrium",
                  [](const Matrix& a) { return classify_equilibrium(a); }, squares)
        .function("is_perfect_square", [](const Rational& r) { return is_perfect_square(r); },
                  ratios)
        .function("classify_phase_portrait",
                  [](const Matrix& a) {
                      return classify_phase_portrait(a).transform(
                          [](const PhasePortrait& p) { return p.description; });
                  },
                  squares)
        .function("classify_linear_stability",
                  [](const Matrix& a) {
                      return classify_linear_stability(a).transform(
                          [](const StabilityClassification& c) { return c.rhp_count; });
                  },
                  squares)
        .function("to_string",
                  [](PhaseType p, Stability s, LinearStability l, SpectralStability e) {
                      return std::string(to_string(p)) + std::string(to_string(s)) +
                             std::string(to_string(l)) + std::string(to_string(e));
                  },
                  phases, stabilities, linears, spectrals)
        .function("classify_even_spectrum",
                  [](const RationalPoly& p) {
                      return classify_even_spectrum(p).transform(
                          [](const EvenSpectrum& e) { return e.negative_roots; });
                  },
                  polynomials)
        .function("classify_hamiltonian_linearisation",
                  [](const Matrix& a) {
                      return classify_hamiltonian_linearisation(a).transform(
                          [](const EvenSpectrum& e) { return e.negative_roots; });
                  },
                  squares)
        .law("real_spectrum", real_spectrum, values,
             fuzz::vectors_of(fuzz::integers(0, 1), 3, 3), moves)
        .law("complex_pair", complex_pair, fuzz::integers(-3, 3), fuzz::integers(1, 4), moves)
        .law("oscillators", oscillators, fuzz::vectors_of(fuzz::integers(-3, 4), 1, 3), moves)
        .law("fixed", fixed, fuzz::square_matrices(3, fuzz::small_rationals(3)),
             fuzz::vectors_of(fuzz::small_rationals(3), 3, 3))
        .law("squares", [](std::int64_t p, std::int64_t q) -> fuzz::Verdict {
            const auto x = Rational::make(p * p, q * q);
            const auto next = Rational::make(p * p + 1, q * q);
            if (!x || !next) {
                return fuzz::skip();
            }
            const bool also = p == 0 && q == 1;  // 0 + 1 is a square
            return is_perfect_square(*x) && (also || !is_perfect_square(*next) || q != 1)
                       ? fuzz::pass()
                       : fuzz::Verdict{"squares of rationals"};
        }, fuzz::integers(0, 3037000499), fuzz::integers(1, 100000))
        .run();
}
