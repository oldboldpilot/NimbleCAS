// Bounds on the structured singular value.
// @author Olumuyiwa Oluwasanmi

module nimblecas.robust_control;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.dense_matrix;
import nimblecas.linear_systems;
import nimblecas.eigensolve;
import nimblecas.conic_programming;

namespace nimblecas::design {
namespace {

using Complex = std::complex<double>;
constexpr std::size_t kMaxRows = 20;

struct Block {
    Uncertainty kind;
    std::size_t at;
    std::size_t size;
};
[[nodiscard]] auto laid_out(std::span<const UncertaintyBlock> blocks, std::size_t rows) -> Result<std::vector<Block>> {
    std::vector<Block> out;
    std::size_t at = 0;
    for (const UncertaintyBlock& b : blocks) {
        if (b.size == 0 || b.size > rows - at) {
            return make_error<std::vector<Block>>(MathError::domain_error);
        }
        // One row alone is the same for every number.
        out.push_back({.kind = b.size == 1 && b.kind == Uncertainty::complex_repeated ? Uncertainty::full : b.kind, .at = at, .size = b.size});
        at += b.size;
    }
    return at == rows && rows > 0 ? Result<std::vector<Block>>{out} : make_error<std::vector<Block>>(MathError::domain_error);
}

// diag(d) m diag(d)^-1 with one power of 2 for each block, such that rows and columns outside the blocks
// are of like size. mu and the perturbations are the same for it.
[[nodiscard]] auto balanced(DenseMatrix m, std::span<const Block> blocks) -> DenseMatrix {
    const auto outside = [&](const Block& b, bool rows) {
        double sum = 0.0;
        for (std::size_t i = b.at; i < b.at + b.size; ++i) {
            for (std::size_t j = 0; j < m.cols(); ++j) {
                sum += j < b.at || j >= b.at + b.size ? std::norm(rows ? m.at(i, j) : m.at(j, i)) : 0.0;
            }
        }
        return std::sqrt(sum);
    };
    for (int pass = 0; pass < 20; ++pass) {
        bool settled = true;
        for (const Block& b : blocks) {
            const double r = outside(b, true);
            const double c = outside(b, false);
            if (!(r > 0.0) || !(c > 0.0)) {
                continue;
            }
            const double factor = std::exp2(std::nearbyint(0.5 * std::log2(c / r)));
            settled = settled && factor == 1.0;
            for (std::size_t i = b.at; i < b.at + b.size; ++i) {
                for (std::size_t j = 0; j < m.cols(); ++j) {
                    m(i, j) *= factor;
                    m(j, i) /= factor;
                }
            }
        }
        if (settled) {
            break;
        }
    }
    return m;
}

// --- The upper bound ---------------------------------------------------------------------------

// mu^2 <= s when m' D m + i (G m - m' G) <= s D, with D positive definite and G Hermitian, both
// commuting with the perturbations and G only where they are real.
struct Scaling {
    DenseMatrix d;
    DenseMatrix g;
};
[[nodiscard]] auto hermitian(const DenseMatrix& a) -> DenseMatrix { return a.plus(a.adjoint()).scaled(0.5); }
[[nodiscard]] auto left_side(const DenseMatrix& m, const Scaling& x) -> DenseMatrix {
    const DenseMatrix gm = x.g.times(m);
    return hermitian(m.adjoint().times(x.d).times(m).plus(gm.plus(gm.adjoint(), -1.0), Complex{0.0, 1.0}));
}
// The least s for this scaling: the largest eigenvalue of d^-1/2 (left side) d^-1/2.
[[nodiscard]] auto level_of(const DenseMatrix& m, const Scaling& x) -> Result<double> {
    return jacobi_eigen(x.d)
        .and_then([&](const EigenSpectrum& d) {
            const std::size_t n = m.rows();
            DenseMatrix root(n, n);
            for (const EigenPair& pair : d.pairs) {
                const double weight = pair.value.real() > 0.0 ? 1.0 / std::sqrt(pair.value.real()) : std::numeric_limits<double>::quiet_NaN();
                for (std::size_t i = 0; i < n; ++i) {
                    for (std::size_t j = 0; j < n; ++j) {
                        root(i, j) += weight * pair.vector.at(i) * std::conj(pair.vector.at(j));
                    }
                }
            }
            return jacobi_eigen(hermitian(root.times(left_side(m, x)).times(root)));
        })
        .transform([](const EigenSpectrum& s) {
            return std::ranges::max(s.pairs | std::views::transform([](const EigenPair& p) { return p.value.real(); }));
        });
}

// A Hermitian matrix as the real symmetric one of twice the size, exactly symmetric.
[[nodiscard]] auto embedded(const DenseMatrix& a) -> RealMatrix {
    const std::size_t n = a.rows();
    RealMatrix out(2 * n, 2 * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const Complex z = a.at(i, j);
            const double im = i == j ? 0.0 : z.imag();
            out(i, j) = out(j, i) = out(n + i, n + j) = out(n + j, n + i) = z.real();
            out(n + i, j) = out(j, n + i) = im;
            out(n + j, i) = out(i, n + j) = -im;
        }
    }
    return out;
}

// The scalings are sums of these with real factors.
struct Direction {
    DenseMatrix matrix;
    std::size_t block;
    bool of_g;
};
[[nodiscard]] auto directions(std::span<const Block> blocks, std::size_t n) -> std::vector<Direction> {
    std::vector<Direction> out;
    const auto add = [&](std::size_t k, bool of_g, std::initializer_list<std::tuple<std::size_t, std::size_t, Complex>> entries) {
        DenseMatrix e(n, n);
        for (const auto& [i, j, z] : entries) {
            e(blocks[k].at + i, blocks[k].at + j) = z;
        }
        out.push_back({.matrix = std::move(e), .block = k, .of_g = of_g});
    };
    for (std::size_t k = 0; k < blocks.size(); ++k) {
        if (blocks[k].kind == Uncertainty::full) {
            DenseMatrix e(n, n);
            for (std::size_t i = 0; i < blocks[k].size; ++i) {
                e(blocks[k].at + i, blocks[k].at + i) = 1.0;
            }
            out.push_back({.matrix = std::move(e), .block = k, .of_g = false});
            continue;
        }
        for (const bool of_g : {false, true}) {
            for (std::size_t i = 0; i < blocks[k].size && (!of_g || blocks[k].kind == Uncertainty::real_repeated); ++i) {
                add(k, of_g, {{i, i, 1.0}});
                for (std::size_t j = 0; j < i; ++j) {
                    add(k, of_g, {{i, j, 1.0}, {j, i, 1.0}});
                    add(k, of_g, {{i, j, Complex{0.0, 1.0}}, {j, i, Complex{0.0, -1.0}}});
                }
            }
        }
    }
    return out;
}

[[nodiscard]] auto block_of(const DenseMatrix& a, const Block& b) -> DenseMatrix {
    DenseMatrix out(b.size, b.size);
    for (std::size_t i = 0; i < b.size; ++i) {
        std::ranges::copy(a.row(b.at + i).subspan(b.at, b.size), out.row(i).begin());
    }
    return out;
}

// The scaling with s D - (left side) as far above 0 as it goes, for 1e-6 <= D <= 1 and |G| <= reach.
[[nodiscard]] auto best_scaling(const DenseMatrix& m, std::span<const Block> blocks, const std::vector<Direction>& e, double s, double reach) -> Result<Scaling> {
    const std::size_t n = m.rows();
    constexpr double least = 1e-6;
    ConicProgram program;
    program.objective.assign(e.size() + 1, 0.0);
    program.objective.back() = -1.0;
    MatrixInequality main{.constant = RealMatrix(2 * n, 2 * n), .coefficients = {}};
    const DenseMatrix none(n, n);
    for (const Direction& x : e) {
        const DenseMatrix side = left_side(m, x.of_g ? Scaling{none, x.matrix} : Scaling{x.matrix, none});
        main.coefficients.push_back(embedded(x.of_g ? side.scaled(-1.0) : x.matrix.scaled(s).plus(side, -1.0)));
    }
    main.coefficients.push_back(RealMatrix::identity(2 * n).scaled(-1.0));
    program.matrices.push_back(std::move(main));
    // low <= (the part of the block in D or G) <= high
    const auto between = [&](std::size_t k, bool of_g, double low, double high) {
        const std::size_t size = 2 * blocks[k].size;
        for (const double sign : {1.0, -1.0}) {
            MatrixInequality bound{.constant = RealMatrix::identity(size).scaled(sign > 0.0 ? -low : high), .coefficients = {}};
            for (const Direction& x : e) {
                bound.coefficients.push_back(x.block == k && x.of_g == of_g ? embedded(block_of(x.matrix, blocks[k]).scaled(sign)) : RealMatrix(size, size));
            }
            bound.coefficients.emplace_back(size, size);
            program.matrices.push_back(std::move(bound));
        }
    };
    for (std::size_t k = 0; k < blocks.size(); ++k) {
        between(k, false, least, 1.0);
        if (blocks[k].kind == Uncertainty::real_repeated) {
            between(k, true, -reach, reach);
        }
    }
    return solve_conic(program).and_then([&](const ConicSolution& found) -> Result<Scaling> {
        if (found.x.size() != e.size() + 1) {
            return make_error<Scaling>(MathError::not_converged);
        }
        Scaling out{none, none};
        for (std::size_t i = 0; i < e.size(); ++i) {
            DenseMatrix& into = e[i].of_g ? out.g : out.d;
            into = into.plus(e[i].matrix, found.x[i]);
        }
        return out;
    });
}

// The best upper bound for mu, or the first one that is at most `enough`. Every step lowers it, and a
// program that is not solved ends the search with a bound that is as valid as the last one.
[[nodiscard]] auto upper_bound(const DenseMatrix& m, std::span<const Block> blocks, double enough) -> Result<double> {
    const std::size_t n = m.rows();
    const Scaling plain{DenseMatrix::identity(n), DenseMatrix(n, n)};
    return level_of(m, plain).transform([&](double s) {
        const auto e = directions(blocks, n);
        const double reach = 100.0 * std::sqrt(std::max(s, 0.0));
        for (int step = 0; step < 30 && s > enough * enough && e.size() > 1 && s > 0.0; ++step) {
            const double next = best_scaling(m, blocks, e, s, reach).and_then([&](const Scaling& x) { return level_of(m, x); }).value_or(s);
            if (!(next < s)) {
                break;
            }
            const bool settled = s - next < 1e-8 * s;
            s = next;
            if (settled) {
                break;
            }
        }
        return std::sqrt(std::max(s, 0.0)) * (1.0 + 1e-12);
    });
}

// --- The lower bound -----------------------------------------------------------------------------

struct Eigentriple {
    Complex value;
    ComplexVector left;  // left' m delta = value left', left' right = 1
    ComplexVector right;
};
[[nodiscard]] auto product(std::span<const Complex> x, std::span<const Complex> y) -> Complex {  // x' y
    Complex sum = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        sum += std::conj(x[i]) * y[i];
    }
    return sum;
}
[[nodiscard]] auto length(std::span<const Complex> x) -> double { return std::sqrt(product(x, x).real()); }
[[nodiscard]] auto applied(const DenseMatrix& a, std::span<const Complex> x) -> ComplexVector {
    ComplexVector out(a.rows());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        out[i] = std::inner_product(x.begin(), x.end(), a.row(i).begin(), Complex{});
    }
    return out;
}

// The eigenvalue of a for which `cost` is least, with both vectors.
[[nodiscard]] auto eigentriple(const DenseMatrix& a, const std::function<double(Complex)>& cost) -> Result<Eigentriple> {
    return zip_results(general_eigen(a), general_eigen(a.adjoint())).and_then(unpacked([&](const EigenSpectrum& right, const EigenSpectrum& left) -> Result<Eigentriple> {
        const auto r = std::ranges::min_element(right.pairs, {}, [&](const EigenPair& p) { return cost(p.value); });
        if (r == right.pairs.end()) {
            return make_error<Eigentriple>(MathError::not_converged);
        }
        const auto l = std::ranges::min_element(left.pairs, {}, [&](const EigenPair& p) { return std::abs(std::conj(p.value) - r->value); });
        const Complex scale = product(l->vector, r->vector);
        if (!(std::abs(scale) > 1e-10)) {
            return make_error<Eigentriple>(MathError::not_converged);
        }
        Eigentriple out{.value = r->value, .left = l->vector, .right = r->vector};
        std::ranges::for_each(out.left, [&](Complex& z) { z /= std::conj(scale); });
        return out;
    }));
}

// The perturbation of size 1 for which left' m delta right is real and largest. By duality that is the
// least over phi of the sum of the largest Re((1 - i phi) a' delta_k b), a = m' left and b = right,
// which each block has in closed form. The slope of that sum grows with phi.
[[nodiscard]] auto steepest(const DenseMatrix& m, std::span<const Block> blocks, const Eigentriple& t) -> DenseMatrix {
    const ComplexVector a = applied(m.adjoint(), t.left);
    const auto cut = [](const ComplexVector& v, const Block& b) { return std::span<const Complex>{v}.subspan(b.at, b.size); };
    std::vector<Complex> p;  // a' b of the blocks that are numbers; the product of the lengths for full ones
    for (const Block& b : blocks) {
        p.push_back(b.kind == Uncertainty::full ? length(cut(a, b)) * length(cut(t.right, b)) : product(cut(a, b), cut(t.right, b)));
    }
    const auto slope = [&](double phi) {
        double sum = 0.0;
        for (std::size_t k = 0; k < blocks.size(); ++k) {
            const double turned = p[k].real() + phi * p[k].imag();
            sum += blocks[k].kind == Uncertainty::real_repeated ? (turned > 0.0 ? p[k].imag() : turned < 0.0 ? -p[k].imag() : 0.0) : std::abs(p[k]) * phi / std::hypot(1.0, phi);
        }
        return sum;
    };
    double low = -30.0;  // phi = sinh of these
    double high = 30.0;
    for (int i = 0; i < 200 && high - low > 1e-15 * std::max(1.0, std::abs(low)); ++i) {
        const double middle = std::midpoint(low, high);
        (slope(std::sinh(middle)) > 0.0 ? high : low) = middle;
    }
    const double phi = std::sinh(std::midpoint(low, high));
    const Complex turn = Complex{1.0, phi} / std::hypot(1.0, phi);  // the conjugate of 1 - i phi, of size 1
    std::vector<Complex> number(blocks.size());
    double rest = 0.0;  // the imaginary part without the block at its corner
    std::size_t corner = 0;
    double sharpest = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < blocks.size(); ++k) {
        const double turned = p[k].real() + phi * p[k].imag();
        if (blocks[k].kind == Uncertainty::real_repeated) {
            number[k] = turned < 0.0 ? -1.0 : 1.0;
            const double off = std::abs(p[k]) > 0.0 ? std::abs(turned) / (std::abs(p[k]) * std::hypot(1.0, phi)) : 1.0;
            if (off < sharpest) {
                sharpest = off;
                corner = k;
            }
            rest += number[k].real() * p[k].imag();
        } else {
            number[k] = std::abs(p[k]) > 0.0 ? turn * std::conj(p[k]) / std::abs(p[k]) : turn;
            rest += (number[k] * p[k]).imag();
        }
    }
    if (sharpest < 1e-6 && p[corner].imag() != 0.0) {
        rest -= number[corner].real() * p[corner].imag();
        number[corner] = std::clamp(-rest / p[corner].imag(), -1.0, 1.0);
    }
    DenseMatrix out(m.rows(), m.rows());
    for (std::size_t k = 0; k < blocks.size(); ++k) {
        const Block& b = blocks[k];
        const auto left = cut(a, b);
        const auto right = cut(t.right, b);
        const double size = length(left) * length(right);
        for (std::size_t i = 0; i < b.size; ++i) {
            for (std::size_t j = 0; j < b.size && b.kind == Uncertainty::full && size > 0.0; ++j) {
                out(b.at + i, b.at + j) = number[k] * left[i] * std::conj(right[j]) / size;
            }
            if (b.kind != Uncertainty::full) {
                out(b.at + i, b.at + i) = number[k];
            }
        }
    }
    return out;
}

struct Found {
    double value = 0.0;
    DenseMatrix delta;  // of size 1, with the eigenvalue `value` of m delta
};
// The eigenvalue nearest to `near` made real by a change of one real block, inwards or outwards within 1.
[[nodiscard]] auto made_real(const DenseMatrix& m, std::span<const Block> blocks, DenseMatrix delta, Complex near) -> Found {
    for (int step = 0; step < 12; ++step) {
        const auto t = eigentriple(m.times(delta), [near](Complex z) { return std::abs(z - near); });
        const Complex value = t.transform([](const Eigentriple& e) { return e.value; }).value_or(0.0);
        if (!(value.real() > 0.0)) {
            return {};
        }
        if (std::abs(value.imag()) <= 1e-13 * value.real()) {
            return {.value = value.real(), .delta = delta};
        }
        near = value;
        const bool moved = t.transform([&](const Eigentriple& e) {
            const ComplexVector a = applied(m.adjoint(), e.left);
            double best = 0.0;
            std::size_t which = blocks.size();
            double change = 0.0;
            for (std::size_t k = 0; k < blocks.size(); ++k) {
                if (blocks[k].kind != Uncertainty::real_repeated) {
                    continue;
                }
                const double effect = product(std::span<const Complex>{a}.subspan(blocks[k].at, blocks[k].size), std::span<const Complex>{e.right}.subspan(blocks[k].at, blocks[k].size)).imag();
                const double next = delta.at(blocks[k].at, blocks[k].at).real() - value.imag() / effect;
                if (std::abs(effect) > best && std::abs(next) <= 1.0) {
                    best = std::abs(effect);
                    which = k;
                    change = -value.imag() / effect;
                }
            }
            for (std::size_t i = 0; which < blocks.size() && i < blocks[which].size; ++i) {
                delta(blocks[which].at + i, blocks[which].at + i) += change;
            }
            return which < blocks.size();
        }).value_or(false);
        if (!moved) {
            return {};
        }
    }
    return {};
}

[[nodiscard]] auto lower_bound(const DenseMatrix& m, std::span<const Block> blocks, double upper) -> Found {
    const std::size_t n = m.rows();
    std::mt19937_64 engine(20261224);
    const auto draw = [&] { return static_cast<double>(engine() >> 11U) * 0x1p-52 - 1.0; };
    const auto reals = static_cast<std::size_t>(std::ranges::count(blocks, Uncertainty::real_repeated, &Block::kind));
    const std::size_t corners = std::size_t{1} << std::min<std::size_t>(reals, 5);
    Found best;
    for (std::size_t start = 0; start < corners + 12 && best.value < upper * (1.0 - 1e-6); ++start) {
        DenseMatrix delta(n, n);
        std::size_t real = 0;
        for (const Block& b : blocks) {
            const bool number = b.kind == Uncertainty::real_repeated;
            const double sign = start < corners && number && real < 5 && ((start >> real) & 1U) != 0 ? -1.0 : 1.0;
            real += number ? 1 : 0;
            const Complex z = number ? Complex{start < corners ? sign : draw()} : start < corners ? Complex{1.0} : std::polar(1.0, std::numbers::pi * draw());
            for (std::size_t i = 0; i < b.size; ++i) {
                delta(b.at + i, b.at + i) = z;
            }
        }
        double predicted = std::numeric_limits<double>::infinity();
        double last = 0.0;
        for (int step = 0; step < 40; ++step) {
            // First the eigenvalue that is largest along the real axis, then the one that was predicted.
            const auto cost = [&](Complex z) { return std::isfinite(predicted) ? std::abs(z - predicted) : std::abs(z.imag()) - z.real(); };
            const auto t = eigentriple(m.times(delta), cost);
            if (!t) {
                break;
            }
            const DenseMatrix next = t.transform([&](const Eigentriple& e) { return steepest(m, blocks, e); }).value_or(delta);
            const Complex value = t.transform([](const Eigentriple& e) { return e.value; }).value_or(0.0);
            Found real_one = made_real(m, blocks, delta, value);
            if (real_one.value > best.value) {
                best = std::move(real_one);
            }
            predicted = t.transform([&](const Eigentriple& e) { return product(e.left, applied(m.times(next), e.right)).real(); }).value_or(0.0);
            if (!(predicted > 0.0) || (std::abs(value.imag()) <= 1e-12 * std::abs(value) && std::abs(predicted - last) <= 1e-12 * predicted)) {
                break;
            }
            last = predicted;
            delta = step % 4 == 3 ? delta.plus(next).scaled(0.5) : next;  // a mean now and then ends a cycle
        }
    }
    // The perturbation is only given when 1 - m delta / value is singular to rounding.
    const bool singular = best.value > 0.0 && smallest_singular_value(DenseMatrix::identity(n).plus(m.times(best.delta), -1.0 / best.value), 0.0)
                                                  .transform([](double s) { return s < 1e-9; }).value_or(false);
    return singular ? best : Found{};
}

[[nodiscard]] auto bounds(const DenseMatrix& given, std::span<const Block> blocks) -> Result<MuResult> {
    const DenseMatrix m = balanced(given, blocks);
    return upper_bound(m, blocks, 0.0).transform([&](double upper) {
        const Found f = upper > 0.0 ? lower_bound(m, blocks, upper) : Found{};
        return MuResult{.lower = std::min(f.value, upper), .upper = upper, .perturbation = f.value > 0.0 ? f.delta.scaled(1.0 / f.value) : DenseMatrix{}};
    });
}

// --- A range of frequencies ------------------------------------------------------------------------

// The response at w as a system with a real number d repeated for every state: for |d| <= 1 it takes the
// values at every w = centre + half d, or at every 1/w = centre + half d when `inverted`.
struct Interval {
    double centre;
    double half;
    bool inverted;
};
[[nodiscard]] auto complex_of(const RealMatrix& a) -> DenseMatrix {
    return DenseMatrix(a.rows(), a.cols(), ComplexVector(a.entries().begin(), a.entries().end()));
}
struct Response {
    DenseMatrix a, b, c, d;
};
[[nodiscard]] auto solved(const DenseMatrix& a, const DenseMatrix& b) -> Result<DenseMatrix> {
    DenseMatrix out(b.rows(), b.cols());
    return try_for_each(std::views::iota(std::size_t{0}, b.cols()), [&](std::size_t j) {
        return solve_linear(a, b.column(j)).transform([&](const ComplexVector& x) {
            for (std::size_t i = 0; i < x.size(); ++i) {
                out(i, j) = x[i];
            }
        });
    }).transform([&] { return out; });
}
[[nodiscard]] auto over(const Response& s, const Interval& at) -> Result<DenseMatrix> {
    const std::size_t n = s.a.rows();
    const DenseMatrix unit = DenseMatrix::identity(n);
    const Complex i{0.0, 1.0};
    const auto joined = [&](const DenseMatrix& nn, const DenseMatrix& nw, const DenseMatrix& zn, const DenseMatrix& zw) {
        DenseMatrix out(n + zw.rows(), n + zw.cols());
        const auto put = [&](std::size_t row, std::size_t col, const DenseMatrix& x) {
            for (std::size_t r = 0; r < x.rows(); ++r) {
                std::ranges::copy(x.row(r), out.row(row + r).subspan(col).begin());
            }
        };
        put(0, 0, nn);
        put(0, n, nw);
        put(n, 0, zn);
        put(n, n, zw);
        return out;
    };
    if (at.inverted) {
        // With x = 1/w: D + x C (i - x A)^-1 B, and r = (i - centre A)^-1.
        return zip_results(solved(unit.scaled(i).plus(s.a, -at.centre), s.b), solved(unit.scaled(i).plus(s.a, -at.centre), s.a)).transform(unpacked([&](const DenseMatrix& rb, const DenseMatrix& ra) {
            return joined(ra.scaled(at.half), rb, s.c.times(unit.plus(ra, at.centre)).scaled(at.half), s.d.plus(s.c.times(rb), at.centre));
        }));
    }
    // C (i w - A)^-1 B + D, and r = (i centre - A)^-1.
    return zip_results(solved(unit.scaled(i * at.centre).plus(s.a, -1.0), s.b), solved(unit.scaled(i * at.centre).plus(s.a, -1.0), unit)).transform(unpacked([&](const DenseMatrix& rb, const DenseMatrix& r) {
        return joined(r.scaled(-i * at.half), rb, s.c.times(r).scaled(-i * at.half), s.d.plus(s.c.times(rb)));
    }));
}
// The response at one frequency, which may be infinite.
[[nodiscard]] auto response_at(const Response& s, double w) -> Result<DenseMatrix> {
    return std::isinf(w) ? Result<DenseMatrix>{s.d} : solved(DenseMatrix::identity(s.a.rows()).scaled(Complex{0.0, w}).plus(s.a, -1.0), s.b).transform([&](const DenseMatrix& x) {
        return s.d.plus(s.c.times(x));
    });
}

struct Search {
    Response system;
    std::vector<Block> blocks;
    double tolerance;
    MuPeak peak = {};
    double sampled = 0.0;  // the largest upper bound at a single frequency
    double largest = 0.0;  // the largest singular value there

    // Bounds at w, kept when they are the largest.
    auto sample(double w) -> Result<double> {
        const auto m = response_at(system, w);
        const auto size = m.and_then([](const DenseMatrix& x) { return jacobi_svd(x); }).transform([](const Svd& x) { return x.values.front(); });
        largest = std::max(largest, size.value_or(0.0));
        return m.and_then([&](const DenseMatrix& x) { return bounds(x, blocks); }).transform([&](MuResult r) {
            sampled = std::max(sampled, r.upper);
            if (r.lower > peak.lower || peak.perturbation.rows() == 0) {
                peak.lower = r.lower;
                peak.frequency = w;
                peak.perturbation = std::move(r.perturbation);
            }
            return r.upper;
        });
    }
    // Whether mu is at most `level` for every frequency of the interval.
    [[nodiscard]] auto below(const Interval& at, double level) const -> Result<bool> {
        return over(system, at).and_then([&](DenseMatrix m) {
            const std::size_t n = system.a.rows();
            for (std::size_t i = 0; i < m.rows(); ++i) {
                for (std::size_t j = n; j < m.cols(); ++j) {
                    m(i, j) /= level;
                }
            }
            std::vector<Block> all{{.kind = Uncertainty::real_repeated, .at = 0, .size = n}};
            std::ranges::transform(blocks, std::back_inserter(all), [n](Block b) {
                b.at += n;
                return b;
            });
            return upper_bound(balanced(m, all), all, 1.0).transform([](double u) { return u <= 1.0; });
        });
    }
};

// The frequencies of the first samples, both ends among them, from the sizes of the poles.
[[nodiscard]] auto first_samples(const std::vector<lti::Complex>& poles, double low, double high) -> std::vector<double> {
    const double least = std::ranges::min(poles | std::views::transform([](lti::Complex z) { return std::abs(z); }));
    const double most = std::ranges::max(poles | std::views::transform([](lti::Complex z) { return std::abs(z); }));
    std::vector<double> out{low, high};
    for (const lti::Complex& z : poles) {
        out.push_back(std::abs(z));
        out.push_back(std::abs(z.imag()));
    }
    constexpr int points = 40;
    for (int k = 0; k <= points; ++k) {
        out.push_back(0.01 * least * std::pow(1e4 * most / least, static_cast<double>(k) / points));
    }
    std::erase_if(out, [&](double w) { return !(w >= low && w <= high); });
    std::ranges::sort(out);
    const auto same = std::ranges::unique(out, [](double a, double b) { return a == b || b - a < 1e-6 * b; });
    out.erase(same.begin(), same.end());
    if (out.back() != high) {
        out.push_back(high);
    }
    return out;
}

[[nodiscard]] auto peak_of(Search search, const std::vector<double>& samples) -> Result<MuPeak> {
    std::vector<double> values;
    const auto sampled = try_for_each(samples, [&](double w) { return search.sample(w).transform([&](double u) { values.push_back(u); }); });
    if (!sampled) {
        return sampled.transform([] { return MuPeak{}; });
    }
    // Golden section around the largest value.
    const auto top = static_cast<std::size_t>(std::distance(values.begin(), std::ranges::max_element(values)));
    const std::size_t before = top == 0 ? 0 : top - 1;
    const std::size_t after = std::min(top + 1, samples.size() - 1);
    double a = samples[before];
    double b = samples[after];
    if (std::isinf(b)) {
        b = std::isinf(samples[top]) ? a * 1e3 : samples[top] * 1e3;
    }
    constexpr double golden = 0.6180339887498949;
    const auto at = [&](double w) { return search.sample(w).value_or(0.0); };
    double c = b - golden * (b - a);
    double d = a + golden * (b - a);
    double fc = at(c);
    double fd = at(d);
    for (int k = 0; k < 40 && b - a > 1e-9 * b; ++k) {
        if (fc > fd) {
            b = std::exchange(d, c);
            fd = fc;
            c = b - golden * (b - a);
            fc = at(c);
        } else {
            a = std::exchange(c, d);
            fc = fd;
            d = a + golden * (b - a);
            fd = at(d);
        }
    }
    // Intervals still to be shown to stay below the level, which grows where a sample says so.
    const double margin = 1.0 + search.tolerance;
    // Where mu is 0, as it is for a real block at most frequencies, it is shown to be small.
    double level = std::max({search.sampled * margin, search.tolerance * search.largest, std::numeric_limits<double>::min()});
    std::vector<std::pair<double, double>> open;
    for (const auto [from, to] : std::views::zip(samples, samples | std::views::drop(1))) {
        open.emplace_back(from, to);
    }
    Result<void> state;
    std::size_t divisions = 0;
    while (!open.empty() && state) {
        const auto [from, to] = open.back();
        const bool inverted = std::isinf(to);
        const double u = inverted ? 0.0 : from;  // in w, or in 1/w
        const double v = inverted ? 1.0 / from : to;
        const Interval at{.centre = std::midpoint(u, v), .half = 0.5 * (v - u), .inverted = inverted};
        state = search.below(at, level).and_then([&](bool holds) -> Result<void> {
            if (holds) {
                open.pop_back();
                ++search.peak.intervals;
                return {};
            }
            // With real blocks the bound of the scalings can jump above that at the single frequencies: then
            // dividing does not help, and a higher level is what can be shown.
            if (++divisions > 200 || !(at.half > 1e-6 * v)) {
                level *= 1.1;
                return std::isfinite(level) ? Result<void>{} : make_error<void>(MathError::not_converged);
            }
            const double middle = inverted ? 1.0 / at.centre : at.centre;
            return search.sample(middle).transform([&](double) {
                level = std::max(level, search.sampled * margin);
                open.back() = {from, middle};
                open.emplace_back(middle, to);
            });
        });
    }
    return state.transform([&] {
        search.peak.upper = level;
        return search.peak;
    });
}

}  // namespace

auto mu(const DenseMatrix& m, std::span<const UncertaintyBlock> blocks) -> Result<MuResult> {
    if (m.rows() != m.cols() || !m.finite()) {
        return make_error<MuResult>(MathError::domain_error);
    }
    if (m.rows() > kMaxRows) {
        return make_error<MuResult>(MathError::not_implemented);
    }
    return laid_out(blocks, m.rows()).and_then([&](const std::vector<Block>& layout) { return bounds(m, layout); });
}

auto mu_over_range(const lti::StateSpace& system, std::span<const UncertaintyBlock> blocks, double low, double high, double tolerance) -> Result<MuPeak> {
    const auto none = [](const std::vector<double>& delays) { return std::ranges::all_of(delays, [](double d) { return d == 0.0; }); };
    const std::size_t n = system.a.rows();
    if (!(low >= 0.0) || !std::isfinite(low) || !(high > low) || !(tolerance >= 1e-6 && tolerance <= 1.0) || !none(system.input_delay) || !none(system.output_delay) || n == 0 ||
        system.c.rows() != system.b.cols() || (system.dt > 0.0 && !(high <= std::numbers::pi / system.dt * (1.0 + 1e-12)))) {
        return make_error<MuPeak>(MathError::domain_error);
    }
    if (n + system.b.cols() > kMaxRows) {
        return make_error<MuPeak>(MathError::not_implemented);
    }
    // In discrete time the continuous system of Tustin's map, with its frequencies: 2/dt tan(w dt / 2).
    const double dt = system.dt;
    const auto mapped = [dt](double w) { return dt > 0.0 ? (w * dt >= std::numbers::pi * (1.0 - 1e-15) ? std::numeric_limits<double>::infinity() : 2.0 / dt * std::tan(0.5 * w * dt)) : w; };
    const auto back = [dt](double w) { return dt > 0.0 ? 2.0 / dt * std::atan(0.5 * w * dt) : w; };
    return lti::validate(system)
        .and_then([&] {
            // States without a part in the response would have to be scaled by 0 or infinity.
            const auto least = lti::minimal_realization(system).transform([](const lti::MinimalRealization& r) { return r.system; });
            return zip_results(laid_out(blocks, system.b.cols()), dt > 0.0 ? least.and_then([](const lti::StateSpace& s) { return lti::d2c(s); }) : least);
        })
        .and_then(unpacked([&](const std::vector<Block>& layout, const lti::StateSpace& s) {
            if (s.a.rows() == 0) {
                return bounds(complex_of(s.d), layout).transform([&](MuResult r) { return MuPeak{.lower = r.lower, .upper = r.upper, .frequency = mapped(low), .perturbation = std::move(r.perturbation), .intervals = 1}; });
            }
            return lti::eigenvalues(s.a).and_then([&](const std::vector<lti::Complex>& poles) -> Result<MuPeak> {
                if (!std::ranges::all_of(poles, [](lti::Complex z) { return z.real() < -1e-12 * std::abs(z); })) {
                    return make_error<MuPeak>(MathError::domain_error);
                }
                Search search{.system = {complex_of(s.a), complex_of(s.b), complex_of(s.c), complex_of(s.d)}, .blocks = layout, .tolerance = tolerance};
                return peak_of(std::move(search), first_samples(poles, mapped(low), mapped(high)));
            });
        }))
        .transform([&](MuPeak p) {
            p.frequency = back(p.frequency);
            return p;
        });
}

}  // namespace nimblecas::design
