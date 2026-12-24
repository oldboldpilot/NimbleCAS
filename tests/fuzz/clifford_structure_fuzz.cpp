// Fuzz tests for nimblecas.clifford_structure (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The isomorphisms are pinned by what they are: they keep sums and products, and the way back is the inverse. The ideals
// are checked from their definition, with the products of nimblecas.clifford_algebra.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_structure;
import nimblecas.fuzz;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.quaternion;

using namespace nimblecas;

namespace {

using E = CliffordElement<BigRational>;
using D = CliffordElement<double>;
using Q = Quaternion<BigRational>;
using M = QuaternionMatrix<BigRational>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

struct Case {
    Signature s;
    E a;
    E b;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("[Cl({}, {}, {}): {} | {}]", s.p, s.q, s.r, a.to_string(), b.to_string()); }
};
auto cases(std::size_t most, bool null) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const std::size_t n = s.below(most + 1);
        Signature signature;
        for (std::size_t k = 0; k < n; ++k) {
            const std::uint64_t pick = s.below(5);
            ++(null && pick == 4 ? signature.r : (pick % 2 == 0 ? signature.p : signature.q));
        }
        const CliffordAlgebra algebra = CliffordAlgebra::make(signature).value_or(CliffordAlgebra{});
        const auto draw = [&] {
            const double keep = s.unit();
            std::vector<BigRational> c(algebra.dimension());
            std::ranges::generate(c, [&] {
                const auto v = static_cast<std::int64_t>(s.below(9)) - 4;
                return whole(s.chance(keep) ? v : 0);
            });
            return E::make(algebra, std::move(c)).value_or(E{});
        };
        E a = draw();
        E b = draw();
        return Case{signature, std::move(a), std::move(b)};
    }};
}

auto representation(const Case& c) -> fuzz::Verdict {
    return CliffordRepresentation::make(c.s).transform([&](const CliffordRepresentation& f) -> fuzz::Verdict {
        const auto image = [&](const Result<E>& e) { return e.and_then([&](const E& v) { return f.to_matrices(v); }); };
        const auto join = [](const auto& p, const auto& q, const auto& of) {
            return zip_results(p, q).and_then([&](const auto& both) {
                const auto& [x, y] = both;
                return try_transform(std::views::iota(0UZ, x.size()), [&](std::size_t k) { return of(x[k], y[k]); });
            });
        };
        const auto a = image(c.a);
        const auto b = image(c.b);
        if (image(c.a.multiply(c.b)) != join(a, b, [](const M& x, const M& y) { return x.multiply(y); }) || !a) {
            return "the matrices of a product";
        }
        if (image(c.a.add(c.b)) != join(a, b, [](const M& x, const M& y) { return x.add(y); })) {
            return "the matrices of a sum";
        }
        if (a.and_then([&](const auto& m) { return f.from_matrices(m); }) != c.a) {
            return "the way back";
        }
        if (f.signature() != c.s || a.transform([&](const auto& m) {
                return m.size() == f.type().copies && std::ranges::all_of(m, [&](const M& x) { return x.rows() == f.type().size && x.is_over(f.type().ring); });
            }) != true) {
            return "the size or ring of the matrices";
        }
        const auto real = zip_results(f.to_real_matrices(c.a), f.to_real_matrices(c.b), c.a.multiply(c.b).and_then([&](const E& p) { return f.to_real_matrices(p); }));
        return real.transform([&](const auto& parts) {
            const auto& [x, y, z] = parts;
            for (std::size_t k = 0; k < x.size(); ++k) {
                for (std::size_t i = 0; i < x[k].size(); ++i) {
                    for (std::size_t j = 0; j < x[k].size(); ++j) {
                        BigRational sum;
                        for (std::size_t l = 0; l < x[k].size(); ++l) {
                            sum = sum.add(x[k][i][l].multiply(y[k][l][j]));
                        }
                        if (sum != z[k][i][j]) {
                            return holds(false, "the real matrices of a product");
                        }
                    }
                }
            }
            return fuzz::pass();
        }).value_or("no real matrices");
    }).value_or("no representation");
}

// Every matrix of the right shape is an image.
auto onto(const Case& c, const std::vector<std::int64_t>& entries) -> fuzz::Verdict {
    return CliffordRepresentation::make(c.s).transform([&](const CliffordRepresentation& f) -> fuzz::Verdict {
        std::size_t next = 0;
        const auto draw = [&](bool there) {
            const std::size_t place = next++ % entries.size();
            return whole(there ? entries[place] + static_cast<std::int64_t>(next % 3) : 0);
        };
        const bool complex = f.type().ring != DivisionRing::real;
        const bool quaternion = f.type().ring == DivisionRing::quaternion;
        std::vector<M> matrices;
        for (std::size_t copy = 0; copy < f.type().copies; ++copy) {
            std::vector<std::vector<Q>> rows(f.type().size);
            for (auto& row : rows) {
                for (std::size_t j = 0; j < f.type().size; ++j) {
                    const BigRational w = draw(true);
                    const BigRational x = draw(complex);
                    const BigRational y = draw(quaternion);
                    const BigRational z = draw(quaternion);
                    row.push_back(Q::make(w, x, y, z).value_or(Q{}));
                }
            }
            matrices.push_back(M::from_rows(std::move(rows)).value_or(M{}));
        }
        return holds(f.from_matrices(matrices).and_then([&](const E& e) { return f.to_matrices(e); }) == matrices, "a matrix that is no image");
    }).value_or("no representation");
}

auto modules(const Case& c) -> fuzz::Verdict {
    const auto times = [](const Result<E>& a, const Result<E>& b) { return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); }); };
    return zip_results(spinor_module(c.s), primitive_idempotents(c.s), clifford_type(c.s)).transform([&](const auto& parts) -> fuzz::Verdict {
        const auto& [m, idempotents, type] = parts;
        const E& f = m.idempotent;
        if (m.ring != type.ring || m.basis.size() != type.size || idempotents.size() != std::size_t{1} << m.commuting.size() || idempotents.front() != f) {
            return "the sizes";
        }
        for (const E& t : m.commuting) {
            if (times(t, f) != f || times(f, t) != f || times(t, t) != E::scalar(t.algebra(), whole(1))) {
                return "T f != f";
            }
        }
        for (const E& u : m.ring_units) {
            if (times(u, f) != times(f, u)) {
                return "a unit of the ring does not commute with f";
            }
        }
        if (m.ring_units.size() == 4 && (times(m.ring_units[1], m.ring_units[2]) != m.ring_units[3] || times(times(m.ring_units[3], m.ring_units[3]), f) != f.negate())) {
            return "i j = k, k^2 = -1";
        }
        // f A f lies in the ring: a combination of the units times f.
        const auto inner = times(times(f, c.a), f);
        Result<E> rest = inner;
        for (const E& u : m.ring_units) {
            // The coefficient of u f in f A f, by the grade 0 part of u^-1 f A f.
            const auto weight = times(u.reverse(), inner).and_then([](const E& e) { return e.coefficient(0); });
            const auto of_unit = times(times(u.reverse(), u), f).and_then([](const E& e) { return e.coefficient(0); });
            const auto part = zip_results(weight, of_unit).and_then([](const auto& w) { return std::get<0>(w).divide(std::get<1>(w)); }).and_then([&](const BigRational& w) {
                return times(u, f).and_then([&](const E& uf) { return uf.scale(w); });
            });
            rest = zip_results(rest, part).and_then([](const auto& p) { return std::get<0>(p).subtract(std::get<1>(p)); });
        }
        if (rest.transform(&E::is_zero) != true) {
            return "f A f is not in the ring";
        }
        // The idempotents add up to 1 and have products 0.
        Result<E> sum = E::scalar(f.algebra(), {});
        for (const E& g : idempotents) {
            sum = sum.and_then([&](const E& v) { return v.add(g); });
            if (times(g, g) != g || (g != f && times(f, g).transform(&E::is_zero) != true)) {
                return "the idempotents";
            }
        }
        return holds(sum == E::scalar(f.algebra(), whole(1)), "the sum of the idempotents");
    }).value_or("no module");
}

auto embedded(const CliffordEmbedding& e, const E& a, const E& b) -> bool {
    const auto image = [&](const Result<E>& v) { return v.and_then([&](const E& x) { return embed_element(e, x); }); };
    const auto product = zip_results(image(a), image(b)).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
    return product.has_value() && image(a.multiply(b)) == product && image(a.add(b)) == zip_results(image(a), image(b)).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); }) &&
           (a.is_zero() || image(a).transform(&E::is_zero) == false);
}

auto even_part(const Case& c) -> fuzz::Verdict {
    // Cl(p, q, r) is the even part of Cl(p, q+1, r).
    const Signature large{c.s.p, c.s.q + 1, c.s.r};
    return zip_results(even_subalgebra(large), even_clifford_type(large), clifford_type(c.s)).transform([&](const auto& parts) -> fuzz::Verdict {
        const auto& [e, type, own] = parts;
        if (e.source != c.s || type != own || !embedded(e, c.a, c.b)) {
            return "Cl(p, q) as an even part";
        }
        const auto image = embed_element(e, c.a);
        return holds(image.and_then([](const E& v) { return v.even_part(); }) == image, "an image that is not even");
    }).value_or("no embedding");
}

auto even_part_of_positive(const Case& c) -> fuzz::Verdict {
    // Cl(0, q, r) as the even part of Cl(q + 1, 0, r).
    if (c.s.p != 0) {
        return even_part(c);
    }
    return even_subalgebra({c.s.q + 1, 0, c.s.r}).transform([&](const CliffordEmbedding& e) { return holds(e.source == c.s && embedded(e, c.a, c.b), "Cl(0, q) as an even part"); }).value_or("no embedding");
}

auto extension(const Case& c) -> fuzz::Verdict {
    return nondegenerate_extension(c.s).transform([&](const CliffordEmbedding& e) {
        return holds(e.target.r == 0 && e.target.p == c.s.p + c.s.r && embedded(e, c.a, c.b), "the nondegenerate extension");
    }).value_or("no embedding");
}

auto bott(const Case& c) -> fuzz::Verdict {
    if (c.s.r > 0 || c.s.p + c.s.q > 4) {
        return holds(!bott_factors(c.s).has_value(), "too many generators");
    }
    return bott_factors(c.s).transform([&](const auto& f) -> fuzz::Verdict {
        if (!embedded(f.first, c.a, c.b)) {
            return "the first factor";
        }
        const auto image = embed_element(f.first, c.a);
        for (const E& e : f.second.images) {
            if (image.and_then([&](const E& v) { return v.multiply(e); }) != image.and_then([&](const E& v) { return e.multiply(v); })) {
                return "the factors do not commute";
            }
        }
        const auto type = zip_results(clifford_type(c.s), clifford_type({c.s.p + 8, c.s.q, 0}), clifford_type({c.s.p, c.s.q + 8, 0}));
        return holds(type.transform([](const auto& t) {
            const auto& [small, positive, negative] = t;
            return positive == MatrixAlgebraType{small.ring, 16 * small.size, small.copies} && negative == positive;
        }) == true, "the period 8");
    }).value_or("no factors");
}

auto in_double(const Case& c) -> fuzz::Verdict {
    const auto numeric = [](const E& e) {
        std::vector<double> v;
        std::ranges::transform(e.coefficients(), std::back_inserter(v), [](const BigRational& x) { return x.to_double(); });
        return D::make(e.algebra(), std::move(v));
    };
    return CliffordRepresentation::make(c.s).transform([&](const CliffordRepresentation& f) {
        const auto image = numeric(c.a).and_then([&](const D& a) { return f.to_matrices(a); });
        // Small whole numbers and halves are exact.
        const auto exact = zip_results(f.to_matrices(c.a), image).transform([](const auto& p) {
            const auto& [x, y] = p;
            return std::ranges::equal(x, y, [](const M& u, const QuaternionMatrix<double>& v) {
                return std::ranges::equal(u.row_list(), v.row_list(), [](const auto& r, const auto& s) {
                    return std::ranges::equal(r, s, [](const Q& g, const Quaternion<double>& h) {
                        return std::ranges::equal(g.components(), h.components(), [](const BigRational& i, double k) { return i.to_double() == k; });
                    });
                });
            });
        });
        return holds(exact == true && image.and_then([&](const auto& m) { return f.from_matrices(m); }) == numeric(c.a) &&
                         numeric(c.a).and_then([&](const D& a) { return f.to_real_matrices(a); }).has_value(),
                     "the matrices in double");
    }).value_or("no representation");
}

auto matrices(const std::vector<std::int64_t>& v) -> fuzz::Verdict {
    const auto make = [&](std::size_t shift) {
        std::vector<std::vector<Q>> rows(2);
        std::size_t k = shift;
        const auto next = [&] { return whole(v[k++ % v.size()]); };
        for (auto& row : rows) {
            for (int j = 0; j < 2; ++j) {
                const BigRational w = next();
                const BigRational x = next();
                const BigRational y = next();
                const BigRational z = next();
                row.push_back(Q::make(w, x, y, z).value_or(Q{}));
            }
        }
        return M::from_rows(std::move(rows)).value_or(M{});
    };
    const M a = make(0);
    const M b = make(1);
    const M c = make(3);
    const auto star = [](const Result<M>& m) { return m.transform([](const M& x) { return x.conjugate_transpose(); }); };
    if (star(a.multiply(b)) != b.conjugate_transpose().multiply(a.conjugate_transpose()) || star(a.conjugate_transpose()) != a) {
        return "(A B)* != B* A*";
    }
    if (a.multiply(b).and_then([&](const M& p) { return p.multiply(c); }) != b.multiply(c).and_then([&](const M& p) { return a.multiply(p); })) {
        return "not associative";
    }
    return holds(b.add(c).and_then([&](const M& s) { return a.multiply(s); }) == zip_results(a.multiply(b), a.multiply(c)).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); }) &&
                     a.entry(1, 0) == a.row_list()[1][0] && a.cols() == 2,
                 "not distributive");
}

auto types(const Case& c) -> fuzz::Verdict {
    const std::size_t n = c.s.p + c.s.q;
    return zip_results(clifford_type(c.s), complex_clifford_type(n), clifford_type({c.s.p + 1, c.s.q + 1, 0}), clifford_type({c.s.q + 1, c.s.p, 0}), clifford_type({c.s.p + 1, c.s.q, 0})).transform([&](const auto& parts) {
        const auto& [type, complex, both, turned, more] = parts;
        // Cl(p+1, q+1) = Cl(p, q) (x) M(2, R), and Cl(p+1, q) = Cl(q+1, p).
        return holds(type.dimension() == std::size_t{1} << n && complex.dimension() == std::size_t{2} << n && both == MatrixAlgebraType{type.ring, 2 * type.size, type.copies} && turned == more &&
                         !type.to_string().empty(),
                     "the types");
    }).value_or("no type");
}

}  // namespace

auto main() -> int {
    const auto entries = fuzz::vectors_of(fuzz::integers(-3, 3), 3, 20);
    return fuzz::Suite("nimblecas.clifford_structure", 60)
        .law("clifford_type", types, cases(10, false))
        .law("complex_clifford_type", types, cases(10, false))
        .law("even_clifford_type", even_part, cases(5, true))
        .law("representation", representation, cases(5, false))
        .law("onto", onto, cases(6, false), entries)
        .law("in_double", in_double, cases(5, false))
        .law("spinor_module", modules, cases(6, false))
        .law("primitive_idempotents", modules, cases(5, false))
        .law("even_subalgebra", even_part_of_positive, cases(5, true))
        .law("nondegenerate_extension", extension, cases(5, true))
        .law("bott_factors", bott, cases(5, false))
        .law("embed_element", extension, cases(4, true))
        .law("quaternion_matrices", matrices, entries)
        .run();
}
