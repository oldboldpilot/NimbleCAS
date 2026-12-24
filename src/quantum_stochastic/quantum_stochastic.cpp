// The implementation of nimblecas.quantum_stochastic.
// @author Olumuyiwa Oluwasanmi

module nimblecas.quantum_stochastic;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.complex;
import nimblecas.cmatrix;

namespace nimblecas {

namespace {

using M = ComplexMatrix;

auto constant(std::int64_t re, std::int64_t im, std::int64_t d = 1) -> Complex {
    return Complex::make(Rational::make(re, d).value_or(Rational{}), Rational::make(im, d).value_or(Rational{}));
}

auto plus(const Result<M>& a, const Result<M>& b) -> Result<M> {
    return a.and_then([&](const M& x) { return b.and_then([&](const M& y) { return x.add(y); }); });
}
auto times(const Result<M>& a, const Result<M>& b) -> Result<M> {
    return a.and_then([&](const M& x) { return b.and_then([&](const M& y) { return x.multiply(y); }); });
}
auto scaled(const Result<M>& a, const Complex& c) -> Result<M> {
    return a.and_then([&](const M& x) { return x.scale(c); });
}

// The number of rows of the operators of a block that is n by n with square operators of one size; 0 for another.
auto operator_size(const OperatorBlock& block) -> std::size_t {
    if (block.empty() || block.front().empty()) {
        return 0;
    }
    const std::size_t size = block.front().front().rows();
    const bool good = std::ranges::all_of(block, [&](const auto& row) {
        return row.size() == block.size() && std::ranges::all_of(row, [&](const M& m) { return m.rows() == size && m.cols() == size; });
    });
    return good ? size : 0;
}
auto same_shape(const QuantumDifferential& f, const QuantumDifferential& g) -> bool {
    return operator_size(f.coefficients) > 0 && f.coefficients.size() == g.coefficients.size() &&
           operator_size(f.coefficients) == operator_size(g.coefficients);
}

// The n by n block of f(a, b).
template <class F>
auto block_of(std::size_t n, F f) -> Result<OperatorBlock> {
    OperatorBlock out(n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t a) -> Result<void> {
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t b) -> Result<void> {
            return f(a, b).transform([&](auto entry) { out.at(a).push_back(std::move(entry)); });
        });
    }).and_then([&]() -> Result<OperatorBlock> { return std::move(out); });
}
auto differential(OperatorBlock block) -> QuantumDifferential { return {.coefficients = std::move(block)}; }

auto sum_of(const QuantumDifferential& f, const QuantumDifferential& g) -> Result<QuantumDifferential> {
    return block_of(f.coefficients.size(), [&](std::size_t a, std::size_t b) { return f.coefficients.at(a).at(b).add(g.coefficients.at(a).at(b)); })
        .transform(differential);
}
auto is_zero(const QuantumDifferential& f) -> bool {
    const std::size_t n = operator_size(f.coefficients);
    return std::ranges::all_of(f.coefficients | std::views::join, [&](const M& m) { return m == M::zero(n, n); });
}

// Checks the shapes; the size of the operators.
auto system_size(const OpenSystem& s) -> Result<std::size_t> {
    const std::size_t size = s.hamiltonian.rows();
    const bool good = size > 0 && s.hamiltonian.is_square() && s.scattering.size() == s.coupling.size() &&
                      (s.scattering.empty() || operator_size(s.scattering) == size) &&
                      std::ranges::all_of(s.coupling, [&](const M& l) { return l.rows() == size && l.cols() == size; });
    return good ? Result<std::size_t>{size} : make_error<std::size_t>(MathError::domain_error);
}
// Sum over the channels of f(i).
template <class F>
auto channel_sum(std::size_t channels, std::size_t size, F f) -> Result<M> {
    Result<M> sum = M::zero(size, size);
    for (std::size_t i = 0; i < channels; ++i) {
        sum = plus(sum, f(i));
    }
    return sum;
}
auto is_unitary(const OperatorBlock& s, std::size_t size) -> Result<bool> {
    return try_find_first(std::views::iota(0UZ, s.size()), [&](std::size_t a) -> Result<std::optional<bool>> {
        return try_find_first(std::views::iota(0UZ, s.size()), [&](std::size_t b) -> Result<std::optional<std::optional<bool>>> {
            // Finite matrices, so one side is enough.
            return channel_sum(s.size(), size, [&](std::size_t c) { return times(s.at(c).at(a).adjoint(), s.at(c).at(b)); }).and_then([&](const auto& product) -> Result<std::optional<std::optional<bool>>> {
                if (product != (a == b ? M::identity(size) : M::zero(size, size))) {
                    return false;
                }
                return {};
            });
        }).and_then([&](auto settled) -> Result<std::optional<bool>> {
            if (settled) {
                return *std::move(settled);
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<bool> {
        if (decided) {
            return *std::move(decided);
        }
        return true;
    });
}
// sum of L^+ L.
auto rate(const OpenSystem& s, std::size_t size) -> Result<M> {
    return channel_sum(s.coupling.size(), size, [&](std::size_t i) { return times(s.coupling.at(i).adjoint(), s.coupling.at(i)); });
}
auto commutator(const M& a, const M& b) -> Result<M> { return plus(a.multiply(b), scaled(b.multiply(a), constant(-1, 0))); }

}  // namespace

auto quantum_ito_product(const QuantumDifferential& f, const QuantumDifferential& g) -> Result<QuantumDifferential> {
    if (!same_shape(f, g)) {
        return make_error<QuantumDifferential>(MathError::domain_error);
    }
    const std::size_t n = f.coefficients.size();
    return block_of(n, [&](std::size_t a, std::size_t b) {
               return channel_sum(n - 1, operator_size(f.coefficients), [&](std::size_t c) {
                   return f.coefficients.at(a).at(c + 1).multiply(g.coefficients.at(c + 1).at(b));
               });
           })
        .transform(differential);
}
auto quantum_adjoint(const QuantumDifferential& f) -> Result<QuantumDifferential> {
    if (operator_size(f.coefficients) == 0) {
        return make_error<QuantumDifferential>(MathError::domain_error);
    }
    return block_of(f.coefficients.size(), [&](std::size_t a, std::size_t b) { return f.coefficients.at(b).at(a).adjoint(); }).transform(differential);
}

auto isometry_defect(const QuantumDifferential& f) -> Result<QuantumDifferential> {
    return quantum_adjoint(f).and_then([&](const QuantumDifferential& g) {
        return sum_of(f, g).and_then([&](const QuantumDifferential& s) {
            return quantum_ito_product(g, f).and_then([&](const QuantumDifferential& p) { return sum_of(s, p); });
        });
    });
}
auto coisometry_defect(const QuantumDifferential& f) -> Result<QuantumDifferential> {
    return quantum_adjoint(f).and_then([&](const QuantumDifferential& g) {
        return sum_of(f, g).and_then([&](const QuantumDifferential& s) {
            return quantum_ito_product(f, g).and_then([&](const QuantumDifferential& p) { return sum_of(s, p); });
        });
    });
}
auto is_unitary_equation(const QuantumDifferential& f) -> Result<bool> {
    return isometry_defect(f).and_then([&](const QuantumDifferential& a) {
        return coisometry_defect(f).transform([&](const QuantumDifferential& b) { return is_zero(a) && is_zero(b); });
    });
}

auto unitary_equation(const OpenSystem& system) -> Result<QuantumDifferential> {
    return system_size(system).and_then([&](std::size_t size) {
        return is_unitary(system.scattering, size).and_then([&](bool unitary) {
            return system.hamiltonian.is_hermitian().and_then([&](bool hermitian) -> Result<QuantumDifferential> {
                if (!unitary || !hermitian) {
                    return make_error<QuantumDifferential>(MathError::domain_error);
                }
                const std::size_t n = system.coupling.size();
                return block_of(n + 1, [&](std::size_t a, std::size_t b) -> Result<M> {
                           if (a == 0 && b == 0) {
                               return plus(system.hamiltonian.scale(constant(0, -1)), scaled(rate(system, size), constant(-1, 0, 2)));
                           }
                           if (b == 0) {
                               return system.coupling.at(a - 1);
                           }
                           if (a == 0) {
                               return scaled(channel_sum(n, size, [&](std::size_t i) {
                                                 return times(system.coupling.at(i).adjoint(), system.scattering.at(i).at(b - 1));
                                             }), constant(-1, 0));
                           }
                           const M& s = system.scattering.at(a - 1).at(b - 1);
                           return a == b ? s.subtract(M::identity(size)) : Result<M>{s};
                       })
                    .transform(differential);
            });
        });
    });
}

auto open_system(const QuantumDifferential& f) -> Result<OpenSystem> {
    return is_unitary_equation(f).and_then([&](bool unitary) -> Result<OpenSystem> {
        if (!unitary) {
            return make_error<OpenSystem>(MathError::domain_error);
        }
        const std::size_t size = operator_size(f.coefficients);
        const std::size_t n = f.coefficients.size() - 1;
        OpenSystem out{.scattering = {}, .coupling = {}, .hamiltonian = M::zero(size, size)};
        for (const auto& row : f.coefficients | std::views::drop(1)) {
            out.coupling.push_back(row.front());
        }
        return block_of(n, [&](std::size_t a, std::size_t b) {
                   const M& c = f.coefficients.at(a + 1).at(b + 1);
                   return a == b ? c.add(M::identity(size)) : Result<M>{c};
               })
            .and_then([&](OperatorBlock s) {
                out.scattering = std::move(s);
                // F_00 = -i H - 1/2 sum of L^+ L.
                return scaled(plus(f.coefficients.front().front(), scaled(rate(out, size), constant(1, 0, 2))), constant(0, 1));
            })
            .transform([&](M h) {
                out.hamiltonian = std::move(h);
                return out;
            });
    });
}

auto series_connection(const OpenSystem& first, const OpenSystem& second) -> Result<OpenSystem> {
    return unitary_equation(first).and_then([&](const QuantumDifferential& f) {
        return unitary_equation(second).and_then([&](const QuantumDifferential& g) -> Result<OpenSystem> {
            // In an interval dt the first acts before the second: (1 + G)(1 + F) - 1 = F + G + G F.
            if (!same_shape(f, g)) {
                return make_error<OpenSystem>(MathError::domain_error);
            }
            return sum_of(f, g).and_then([&](const QuantumDifferential& s) {
                return quantum_ito_product(g, f).and_then([&](const QuantumDifferential& p) { return sum_of(s, p); });
            }).and_then(open_system);
        });
    });
}

auto quantum_flow(const QuantumDifferential& f, const ComplexMatrix& x) -> Result<QuantumDifferential> {
    const std::size_t size = operator_size(f.coefficients);
    if (size == 0 || x.rows() != size || x.cols() != size) {
        return make_error<QuantumDifferential>(MathError::domain_error);
    }
    return quantum_adjoint(f).and_then([&](const QuantumDifferential& g) {
        return block_of(f.coefficients.size(), [&](std::size_t a, std::size_t b) {
            const auto linear = plus(x.multiply(f.coefficients.at(a).at(b)), g.coefficients.at(a).at(b).multiply(x));
            return plus(linear, channel_sum(f.coefficients.size() - 1, size, [&](std::size_t c) {
                            return times(g.coefficients.at(a).at(c + 1).multiply(x), f.coefficients.at(c + 1).at(b));
                        }));
        });
    }).transform(differential);
}

namespace {

// sign i [H, x] + sum of (jump(L)) - 1/2 {L^+ L, x}.
template <class F>
auto generator_of(const OpenSystem& s, const M& x, std::int64_t sign, F jump) -> Result<M> {
    return system_size(s).and_then([&](std::size_t size) -> Result<M> {
        return s.hamiltonian.is_hermitian().and_then([&](const auto& hermitian) -> Result<M> {
            if (!hermitian || x.rows() != size || x.cols() != size) {
                return make_error<M>(MathError::domain_error);
            }
            const auto k = rate(s, size);
            const auto turn = scaled(commutator(s.hamiltonian, x), constant(0, sign));
            const auto loss = scaled(plus(times(k, x), times(x, k)), constant(-1, 0, 2));
            return plus(plus(turn, loss), channel_sum(s.coupling.size(), size, [&](std::size_t i) { return jump(s.coupling.at(i)); }));
        });
    });
}

}  // namespace

auto heisenberg_generator(const OpenSystem& system, const ComplexMatrix& x) -> Result<ComplexMatrix> {
    return generator_of(system, x, 1, [&](const M& l) { return times(times(l.adjoint(), x), l); });
}
auto master_equation(const OpenSystem& system, const ComplexMatrix& state) -> Result<ComplexMatrix> {
    return generator_of(system, state, -1, [&](const M& l) { return times(l.multiply(state), l.adjoint()); });
}

}  // namespace nimblecas
