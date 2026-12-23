// Fuzz tests for nimblecas.fft.
// @author Olumuyiwa Oluwasanmi
//
// Every length is held to the defining sum, the inverse to giving the signal back, and the
// convolution to the direct one.

import std;
import nimblecas.core;
import nimblecas.fft;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Doubles = std::vector<double>;
using Complexes = std::vector<std::complex<double>>;

[[nodiscard]] auto signal(const Doubles& v) -> Complexes {
    Complexes out;
    for (std::size_t i = 0; i + 1 < v.size(); i += 2) {
        out.emplace_back(v.at(i), v.at(i + 1));
    }
    return out;
}

auto transform(const Doubles& v) -> fuzz::Verdict {
    const Complexes x = signal(v);
    const std::size_t n = x.size();
    const auto got = fft(x);
    if (!got || got->size() != n) {
        return "refused";
    }
    double size = 1.0;
    for (const auto& z : x) {
        size += std::abs(z);
    }
    for (std::size_t k = 0; k < n; ++k) {
        std::complex<double> sum{0.0, 0.0};
        for (std::size_t j = 0; j < n; ++j) {
            sum += x.at(j) * std::polar(1.0, -2.0 * std::numbers::pi *
                                                 static_cast<double>(k * j % n) /
                                                 static_cast<double>(n));
        }
        if (std::abs(sum - got->at(k)) > 1e-14 * size) {
            return std::format("term {} of {} differs from the sum", k, n);
        }
    }
    const auto back = ifft(*got);
    if (!back || back->size() != n) {
        return "no inverse";
    }
    for (std::size_t j = 0; j < n; ++j) {
        if (std::abs(back->at(j) - x.at(j)) > 1e-14 * size) {
            return "the inverse does not give the signal back";
        }
    }
    Doubles real;
    Complexes embedded;
    for (const auto& z : x) {
        real.push_back(z.real());
        embedded.emplace_back(z.real(), 0.0);
    }
    const auto of_real = fft_real(real);
    const auto of_embedded = fft(embedded);
    return of_real && of_embedded && *of_real == *of_embedded
               ? fuzz::pass()
               : fuzz::Verdict{"fft_real differs from fft"};
}

auto convolution(const Doubles& a, const Doubles& b) -> fuzz::Verdict {
    const auto got = convolve(a, b);
    if (!got) {
        return "refused";
    }
    if (a.empty() || b.empty()) {
        return got->empty() ? fuzz::pass() : fuzz::Verdict{"not empty"};
    }
    Doubles direct(a.size() + b.size() - 1, 0.0);
    double size = 1.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < b.size(); ++j) {
            direct.at(i + j) += a.at(i) * b.at(j);
            size += std::abs(a.at(i) * b.at(j));
        }
    }
    if (got->size() != direct.size()) {
        return "length";
    }
    for (std::size_t k = 0; k < direct.size(); ++k) {
        if (std::abs(direct.at(k) - got->at(k)) > 1e-14 * size) {
            return std::format("term {} differs", k);
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::reals(-100.0, 100.0);
    const auto wild = fuzz::mixed(small,
                                  fuzz::one_of(Doubles{
                                      std::numeric_limits<double>::infinity(),
                                      std::numeric_limits<double>::quiet_NaN(),
                                      std::numeric_limits<double>::max(),
                                      -std::numeric_limits<double>::max()}),
                                  0.15);
    const auto samples = fuzz::vectors_of(wild, 0, 24);
    const auto complexes = fuzz::mapped(samples, signal);
    return fuzz::Suite("fuzz: nimblecas.fft", 500)
        .function("fft", [](const Complexes& x) { return fft(x); }, complexes)
        .function("ifft", [](const Complexes& x) { return ifft(x); }, complexes)
        .function("fft_real", [](const Doubles& x) { return fft_real(x); }, samples)
        .function("convolve",
                  [](const Doubles& a, const Doubles& b) { return convolve(a, b); }, samples,
                  samples)
        .law("transform", transform, fuzz::vectors_of(small, 0, 300))
        .law("convolution", convolution, fuzz::vectors_of(small, 0, 30),
             fuzz::vectors_of(small, 0, 30))
        .run();
}
