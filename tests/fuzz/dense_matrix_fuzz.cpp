// Fuzz tests for nimblecas.dense_matrix.
// @author Olumuyiwa Oluwasanmi
//
// The entries are small whole numbers, so that every law of the ring of matrices holds exactly.

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Sides = std::vector<std::int64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

template <class T>
auto drawn(fuzz::Source& s, std::size_t rows, std::size_t cols) -> RowMatrix<T> {
    RowMatrix<T> out(rows, cols);
    const auto number = [&s] { return static_cast<double>(s.below(19)) - 9.0; };
    for (std::size_t i = 0; i < rows; ++i) {
        for (T& x : out.row(i)) {
            const double real = number();
            if constexpr (std::same_as<T, double>) {
                x = real;
            } else {
                const double imaginary = number();
                x = T{real, imaginary};
            }
        }
    }
    return out;
}

template <class T>
auto ring(const Sides& sides, std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto side = [&sides](std::size_t k) { return static_cast<std::size_t>(sides.at(k)); };
    const auto a = drawn<T>(source, side(0), side(1));
    const auto b = drawn<T>(source, side(1), side(2));
    const auto c = drawn<T>(source, side(2), side(3));
    if (a.times(b).times(c) != a.times(b.times(c))) {
        return "(a b) c is not a (b c)";
    }
    if (RowMatrix<T>::identity(a.rows()).times(a) != a || a.times(RowMatrix<T>::identity(a.cols())) != a) {
        return "the identity changes a matrix";
    }
    if (a.times(b).adjoint() != b.adjoint().times(a.adjoint()) || a.times(b).transposed() != b.transposed().times(a.transposed())) {
        return "(a b)* is not b* a*";
    }
    // The defining sum.
    const auto ab = a.times(b);
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < b.cols(); ++j) {
            T sum{};
            for (std::size_t k = 0; k < a.cols(); ++k) {
                sum += a.at(i, k) * b.at(k, j);
            }
            if (ab(i, j) != sum || std::real(ab.adjoint()(j, i)) != std::real(sum) || std::imag(ab.adjoint()(j, i)) != -std::imag(sum)) {
                return std::format("entry {} {} of the product, or its adjoint", i, j);
            }
        }
    }
    return holds(ab.finite() && (a.cols() == c.rows() || a.times(c) == RowMatrix<T>{}), "shapes that do not fit");
}

// The matrices of one shape are a vector space, on which the product is linear.
template <class T>
auto space(const Sides& sides, std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto side = [&sides](std::size_t k) { return static_cast<std::size_t>(sides.at(k)); };
    const auto a = drawn<T>(source, side(0), side(1));
    const auto b = drawn<T>(source, side(0), side(1));
    const auto c = drawn<T>(source, side(1), side(2));
    const auto factor = static_cast<double>(side(3));
    if (a.plus(b, factor) != b.scaled(factor).plus(a) || a.plus(a, -1.0) != RowMatrix<T>(a.rows(), a.cols())) {
        return "a sum, or a multiple";
    }
    if (a.plus(b, factor).times(c) != a.times(c).plus(b.times(c), factor)) {
        return "(a + f b) c is not a c + f b c";
    }
    if (a.minus(b) != a.plus(b, -1.0) || RowMatrix<T>::from_entries(a.rows(), a.cols(), {a.entries().begin(), a.entries().end()}) != Result<RowMatrix<T>>{a}) {
        return "a difference, or the matrix of its entries";
    }
    // Norms: the triangle, the product, and |a|_F^2 = tr a* a.
    if (a.plus(b).norm1() > (a.norm1() + b.norm1()) * (1 + 1e-14) || a.times(c).norm1() > a.norm1() * c.norm1() * (1 + 1e-14)) {
        return "norm1 is no matrix norm";
    }
    const auto gram = a.adjoint().times(a);
    double trace = 0.0;
    for (std::size_t i = 0; i < gram.rows(); ++i) {
        trace += std::real(gram.at(i, i));
    }
    if (std::abs(a.frobenius() * a.frobenius() - trace) > 1e-12 * trace) {
        return "frobenius";
    }
    if constexpr (!std::same_as<T, double>) {
        const auto real = drawn<double>(source, a.rows(), a.cols());
        const auto complex = RowMatrix<T>::from_real(a.rows(), a.cols(), real.entries());
        if (!complex.transform([&](const RowMatrix<T>& m) { return std::ranges::equal(m.entries(), real.entries(), [](T z, double x) { return z == T{x}; }); }).value_or(false)) {
            return "from_real";
        }
    }
    const auto line = a.reshaped(1, a.rows() * a.cols());
    const std::vector<T> all(a.entries().begin(), a.entries().end());
    return holds(line.reshaped(a.rows(), a.cols()) == a && std::ranges::equal(line.entries(), all) && RowMatrix<T>(a.rows(), a.cols(), all) == a &&
                     a.reshaped(a.rows() + 1, a.cols() + 1) == RowMatrix<T>{} && a.plus(RowMatrix<T>(a.rows() + 1, a.cols())) == RowMatrix<T>{},
                 "another shape");
}

template <class T>
auto entries(const Sides& sides, std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto a = drawn<T>(source, static_cast<std::size_t>(sides.at(0)) + 1, static_cast<std::size_t>(sides.at(1)));
    std::vector<std::vector<T>> rows;
    std::vector<T> all;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        rows.emplace_back(a.row(i).begin(), a.row(i).end());
        std::ranges::copy(a.row(i), std::back_inserter(all));
    }
    RowMatrix<T> copy(a.rows(), a.cols());
    for (std::size_t j = 0; j < a.cols(); ++j) {
        for (std::size_t i = 0; const T x : a.column(j)) {
            copy.set(i++, j, x);
        }
    }
    return holds(RowMatrix<T>::from_rows(rows) == Result<RowMatrix<T>>{a} && std::ranges::equal(a.entries(), all) && copy == a &&
                     a.transposed().transposed() == a && a.adjoint().adjoint() == a,
                 "the entries are not those that were set");
}

// Any shape is either there, with zeros, or the empty matrix. Sizes that would need much memory are left out.
auto any_shape(std::uint64_t rows, std::uint64_t cols) -> fuzz::Verdict {
    const auto height = static_cast<std::size_t>(rows);
    const auto width = static_cast<std::size_t>(cols);
    const bool fits = width == 0 || height <= kMaxMatrixEntries / width;
    if (fits && height * width > 1'000'000) {
        return fuzz::skip();
    }
    const RealMatrix a(height, width);
    return holds(fits ? a.rows() == height && a.cols() == width && a.entries().size() == height * width : a == RealMatrix{}, "neither there nor empty");
}

}  // namespace

auto main() -> int {
    const auto sides = fuzz::vectors_of(fuzz::integers(0, 6), 4, 4);
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto few = fuzz::mapped(fuzz::integers(0, 40), [](std::int64_t n) { return static_cast<std::uint64_t>(n); });
    const auto lengths = fuzz::mixed(seeds, few, 0.6);
    return fuzz::Suite("fuzz: nimblecas.dense_matrix", 400)
        .law("RowMatrix::operator() times identity transposed adjoint finite", ring<double>, sides, seeds)
        .law("RowMatrix times identity transposed adjoint finite, complex", ring<std::complex<double>>, sides, seeds)
        .law("RowMatrix plus minus scaled reshaped norm1 frobenius from_entries", space<double>, sides, seeds)
        .law("RowMatrix::from_real plus minus scaled reshaped, complex", space<std::complex<double>>, sides, seeds)
        .law("RowMatrix from_rows rows cols row column at set entries", entries<double>, sides, seeds)
        .law("RowMatrix from_rows rows cols row column at set entries, complex", entries<std::complex<double>>, sides, seeds)
        .law("RowMatrix of any shape", any_shape, lengths, lengths)
        .run();
}
