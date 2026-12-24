// Factorization over a number field and the adjunction of a root, once for numbers of 64 bits and for numbers
// of any size: nimblecas.splitfield and nimblecas.bigsplitfield give the types.
// @author Olumuyiwa Oluwasanmi
//
// A parameter T names the types and the functions of one kind of number:
//   Number, Polynomial (over Q), Field, Element, FieldPolynomial (over Field), MatrixType (over Q);
//   kTooLarge, the error for degrees that do not fit an int64;
//   element(field, number), a number as an element of the field;
//   resultant(p, q), factors(p) and minimal_polynomial(m) over Q;
//   check_irreducible(p), for a Field whose creation does not verify it.
// The arithmetic of the types returns values or results; here all are results.

export module nimblecas.field_tower;

import std;
import nimblecas.core;
import nimblecas.railway;

export namespace nimblecas::field_tower {

// a b, nullopt when it does not fit.
[[nodiscard]] constexpr auto degree_product(std::int64_t a, std::int64_t b) -> std::optional<std::int64_t> {
    std::int64_t product = 0;
    return __builtin_mul_overflow(a, b, &product) ? std::nullopt : std::optional{product};
}

// 0, 1, -1, 2, -2, ... for k = 0, 1, ...
[[nodiscard]] constexpr auto alternating(std::int64_t k) -> std::int64_t { return k % 2 == 1 ? k / 2 + 1 : -(k / 2); }

// The polynomial of degree less than the number of nodes, which are distinct, with these values there.
template <typename T>
[[nodiscard]] auto interpolate(const std::vector<typename T::Number>& nodes, const std::vector<typename T::Number>& values) -> Result<typename T::Polynomial> {
    using Number = T::Number;
    using Polynomial = T::Polynomial;
    const Number one = Number::from_int(1);
    // value / prod_j (node - node_j) times prod_j (x - node_j), over the other nodes
    const auto term = [&](const Number& node, const Number& value) {
        struct Products {
            Polynomial above;
            Number below;
        };
        return try_fold(nodes, Products{Polynomial::constant(one), one}, [&](Products p, const Number& other) -> Result<Products> {
            if (other == node) {
                return p;
            }
            return Result<Number>{other.negate()}
                .and_then([&](const Number& root) -> Result<Polynomial> { return p.above.multiply(Polynomial::from_coeffs({root, one})); })
                .transform(assign_to(p.above))
                .and_then([&]() -> Result<Number> { return p.below * Result<Number>{node.subtract(other)}; })
                .transform(assign_to(p.below))
                .transform([&] { return std::move(p); });
        }).and_then([&](const Products& p) {
            return (value * one.divide(p.below)).and_then([&](const Number& c) -> Result<Polynomial> { return p.above.scale(c); });
        });
    };
    // An index and not views::zip, on which clang 23 crashes on Windows in an interface.
    return try_fold(std::views::iota(0UZ, std::min(nodes.size(), values.size())), Polynomial{}, [&](const Polynomial& sum, std::size_t i) -> Result<Polynomial> {
        return values[i].is_zero() ? Result<Polynomial>{sum} : sum + term(nodes[i], values[i]);
    });
}

// x + a
template <typename T>
[[nodiscard]] auto linear(const typename T::Field& field, const typename T::Element& a) -> Result<typename T::FieldPolynomial> {
    return T::FieldPolynomial::from_coeffs(field, {a, field.one()});
}

// f(x - a)
template <typename T>
[[nodiscard]] auto shifted(const typename T::FieldPolynomial& f, const typename T::Element& a) -> Result<typename T::FieldPolynomial> {
    using P = T::FieldPolynomial;
    const typename T::Field& field = f.field();
    return a.negate().and_then([&](const typename T::Element& c) { return linear<T>(field, c); }).and_then([&](const P& argument) {
        return try_fold(f.coefficients() | std::views::reverse, P::zero(field), [&](const P& sum, const typename T::Element& c) {
            return sum.multiply(argument) + P::from_coeffs(field, {c});
        });
    });
}

// The image of x under the homomorphism to `field` that takes the generator of the field of x to `image`.
template <typename T>
[[nodiscard]] auto mapped(const typename T::Element& x, const typename T::Field& field, const typename T::Element& image) -> Result<typename T::Element> {
    const typename T::Polynomial& residue = x.value();
    return T::FieldPolynomial::embed(field, residue).evaluate(image);
}
template <typename T>
[[nodiscard]] auto mapped(const typename T::FieldPolynomial& p, const typename T::Field& field, const typename T::Element& image) -> Result<typename T::FieldPolynomial> {
    return try_transform(p.coefficients(), [&](const typename T::Element& c) { return mapped<T>(c, field, image); }).and_then([&](std::vector<typename T::Element> c) {
        return T::FieldPolynomial::from_coeffs(field, std::move(c));
    });
}

// The norm of g over Q, a polynomial of degree [field : Q] deg g = degree. At a rational x it is the resultant of
// the modulus with g(x) as a polynomial in the generator, so it follows from its values.
template <typename T>
[[nodiscard]] auto norm(const typename T::FieldPolynomial& g, std::int64_t degree) -> Result<typename T::Polynomial> {
    using Number = T::Number;
    using Polynomial = T::Polynomial;
    if (degree > 100'000) {
        return make_error<Polynomial>(MathError::not_implemented);  // as many resultants
    }
    const auto nodes = std::views::iota(std::int64_t{0}, degree + 1) | std::views::transform([](std::int64_t k) { return Number::from_int(alternating(k)); }) | std::ranges::to<std::vector>();
    const auto value_at = [&](const Number& x) {
        std::vector<Number> powers{Number::from_int(1)};
        return try_for_each(std::views::iota(1UZ, g.coefficients().size()), [&](std::size_t) {
            return Result<Number>{powers.back().multiply(x)}.transform([&](Number next) { powers.push_back(std::move(next)); });
        }).and_then([&] {
            return try_fold(std::views::iota(0UZ, std::min(g.coefficients().size(), powers.size())), Polynomial{}, [&](const Polynomial& sum, std::size_t i) -> Result<Polynomial> {
                const auto& c = g.coefficients()[i];
                const Polynomial& residue = c.value();
                return sum + Result<Polynomial>{residue.scale(powers[i])};
            });
        }).and_then([&](const Polynomial& p) { return T::resultant(g.field().modulus(), p); });
    };
    return try_transform(nodes, value_at).and_then([&](const std::vector<Number>& values) { return interpolate<T>(nodes, values); }).and_then([&](Polynomial n) {
        // The norm of the leading coefficient is not zero: another degree would be an error of the interpolation.
        return n.degree() == degree ? Result<Polynomial>{std::move(n)} : make_error<Polynomial>(MathError::domain_error);
    });
}

// The monic irreducible factors of a squarefree f, by Trager's algorithm: the norm of f(x - s a), a the generator, is
// squarefree for all but finitely many integers s, and the gcds with its factors over Q are the factors. f lives in the field
// and is not zero; a constant has no factors. not_implemented when no s up to 2 [field : Q] deg f in size will do.
// The product of the factors is compared with f.
template <typename T>
[[nodiscard]] auto factor(const typename T::Field& field, const typename T::FieldPolynomial& f) -> Result<std::vector<typename T::FieldPolynomial>> {
    using P = T::FieldPolynomial;
    using Factors = std::vector<P>;
    using Element = T::Element;
    if (f.degree() <= 1) {
        return f.degree() == 0 ? Result<Factors>{Factors{}} : f.monic().transform([](P monic) { return Factors{std::move(monic)}; });
    }
    const std::optional<std::int64_t> degree = degree_product(field.degree(), f.degree());
    if (!degree) {
        return make_error<Factors>(T::kTooLarge);
    }
    // The factors of f from those of the norm of g(x) = f(x - shift).
    const auto from_norm = [&](const P& g, const typename T::Polynomial& n, const Element& shift) {
        return T::factors(n).and_then([&](const auto& parts) {
            return shift.negate().and_then([&](const Element& back) {
                return try_transform(parts | std::views::keys, [&](const typename T::Polynomial& part) {
                    return g.gcd(P::embed(field, part)).and_then([&](const P& common) { return shifted<T>(common, back); }).and_then([](const P& p) { return p.monic(); });
                });
            });
        });
    };
    const auto verified = [&](Factors factors) {
        return P::from_coeffs(field, {field.one()})
            .and_then([&](P one) { return try_fold(factors, std::move(one), [](const P& product, const P& p) { return product.multiply(p); }); })
            .and_then([&](const P& product) { return product.scale(f.leading_coefficient()); })
            .and_then([&](const P& again) { return again.is_equal(f) ? Result<Factors>{std::move(factors)} : make_error<Factors>(MathError::domain_error); });
    };
    // Nothing when the norm for this s is not squarefree.
    const auto attempt = [&](const Element& generator, std::int64_t s) {
        using Found = std::optional<Factors>;
        return generator.multiply(T::element(field, T::Number::from_int(s))).and_then([&](const Element& shift) {
            return shifted<T>(f, shift).and_then([&](const P& g) {
                return norm<T>(g, *degree).and_then([&](const typename T::Polynomial& n) {
                    return Result<typename T::Polynomial>{n.derivative()}.and_then([&](const typename T::Polynomial& slope) { return n.gcd(slope); }).and_then([&](const auto& repeated) {
                        return repeated.degree() > 0 ? Result<Found>{Found{}}
                                                     : from_norm(g, n, shift).and_then(verified).transform([](Factors factors) { return Found{std::move(factors)}; });
                    });
                });
            });
        });
    };
    const std::int64_t shifts = degree_product(4, *degree).value_or(std::numeric_limits<std::int64_t>::max() - 1) + 1;
    return field.generator()
        .and_then([&](const Element& generator) {
            return try_find_first(std::views::iota(std::int64_t{0}, shifts), [&](std::int64_t k) { return attempt(generator, alternating(k)); });
        })
        .and_then([](std::optional<Factors> found) { return found ? Result<Factors>{*std::move(found)} : make_error<Factors>(MathError::not_implemented); });
}

// -c0 / c1 for c1 x + c0
template <typename T>
[[nodiscard]] auto root_of_linear(const typename T::FieldPolynomial& p) -> Result<typename T::Element> {
    return p.coefficient(0).negate().and_then([&](const typename T::Element& c) { return c.divide(p.coefficient(1)); });
}

// The roots that the linear ones among the factors have.
template <typename T>
[[nodiscard]] auto linear_roots(const std::vector<typename T::FieldPolynomial>& factors) -> Result<std::vector<typename T::Element>> {
    return try_transform(factors | std::views::filter([](const auto& p) { return p.degree() == 1; }), [](const auto& p) { return root_of_linear<T>(p); });
}

template <typename T>
struct Extension {
    typename T::Field field;
    typename T::Element old_generator;  // the image of the generator of the smaller field
    typename T::Element root;
};

// The matrix with these columns.
template <typename T>
[[nodiscard]] auto from_columns(const std::vector<std::vector<typename T::Number>>& columns) -> Result<typename T::MatrixType> {
    std::vector<std::vector<typename T::Number>> rows(columns.front().size());
    for (const auto& column : columns) {
        for (std::size_t i = 0; i < std::min(rows.size(), column.size()); ++i) {
            rows[i].push_back(column[i]);
        }
    }
    return T::MatrixType::from_rows(std::move(rows));
}

// A field with a root b of g, which is irreducible over the field of degree d = [field : Q] and has the degree e >= 2. It
// is Q(b + c a) for the generator a and the first c of 1, -1, 2, -2, ... for which this element is primitive: its minimal
// polynomial, that of the multiplication by it in field[y]/(g), has the degree d e. not_implemented when none of 64 is. That
// g vanishes at the root and the old modulus at the image of a is verified.
template <typename T>
[[nodiscard]] auto adjoin(const typename T::Field& field, const typename T::FieldPolynomial& g) -> Result<Extension<T>> {
    using P = T::FieldPolynomial;
    using Element = T::Element;
    using Vector = std::vector<typename T::Number>;
    using Found = std::optional<Extension<T>>;
    const auto d = static_cast<std::size_t>(field.degree());
    const auto e = static_cast<std::size_t>(g.degree());
    const std::optional<std::int64_t> degree = degree_product(field.degree(), g.degree());
    if (!degree) {
        return make_error<Extension<T>>(T::kTooLarge);
    }
    const auto n = static_cast<std::size_t>(*degree);
    // The coordinates of an element of field[y]/(g) in the basis a^i y^j, at i e + j.
    const auto coordinates = [&](const P& p) {
        Vector out(n);
        for (std::size_t j = 0; const Element& c : p.coefficients()) {
            for (std::size_t i = 0, at = j; i < d; ++i, at += e) {
                out[at] = c.value().coefficient(i);
            }
            ++j;
        }
        return out;
    };
    const auto product = [&](const P& p, const P& q) {
        return p.multiply(q).and_then([&](const P& pq) { return pq.divide(g); }).transform([](auto division) { return std::move(division.remainder); });
    };
    // The basis element a^i y^j
    const auto basis = [&](const Element& power, std::size_t j) {
        std::vector<Element> c(j + 1, field.zero());
        c.back() = power;
        return P::from_coeffs(field, std::move(c));
    };
    const auto multiplication = [&](const Element& a, const P& by) {
        return try_transform(std::views::iota(0UZ, d), [&](std::size_t i) { return a.pow(static_cast<std::int64_t>(i)); })
            .and_then([&](const std::vector<Element>& powers) {
                return try_transform(std::views::iota(0UZ, n), [&](std::size_t k) {
                    const std::size_t i = k / e;
                    return basis(powers[i], k % e).and_then([&](const P& b) { return product(by, b); }).transform(coordinates);
                });
            })
            .and_then([](const std::vector<Vector>& columns) { return from_columns<T>(columns); });
    };
    // The coordinates of a and of y in the powers of the primitive element, as elements of the field m.
    const auto images = [&](const Element& a, const P& primitive, const typename T::Field& m) {
        std::vector<Vector> powers;
        return P::from_coeffs(field, {field.one()})
            .and_then([&](P one) {
                return try_fold(std::views::iota(0UZ, n), std::move(one), [&](const P& power, std::size_t k) {
                    powers.push_back(coordinates(power));
                    return k + 1 < n ? product(power, primitive) : Result<P>{power};
                });
            })
            .and_then([&](const P&) { return zip_results(from_columns<T>(powers), P::from_coeffs(field, {a}), linear<T>(field, field.zero())); })
            .and_then(unpacked([&](const typename T::MatrixType& v, const P& first, const P& second) {
                return from_columns<T>({coordinates(first), coordinates(second)}).and_then([&](const typename T::MatrixType& right) { return v.solve(right); });
            }))
            .and_then([&](const typename T::MatrixType& x) {
                const auto element = [&](std::size_t column) {
                    return m.from_poly(T::Polynomial::from_coeffs(std::views::iota(0UZ, n) | std::views::transform([&](std::size_t i) { return x.at(i, column); }) | std::ranges::to<Vector>()));
                };
                return zip_results(element(0), element(1));
            })
            .transform(unpacked([&](const Element& image, const Element& root) { return Extension<T>{.field = m, .old_generator = image, .root = root}; }));
    };
    const auto verified = [&](Extension<T> x) {
        return mapped<T>(g, x.field, x.old_generator)
            .and_then([&](const P& moved) { return moved.evaluate(x.root); })
            .and_then([&](const Element& at_root) {
                return P::embed(x.field, field.modulus()).evaluate(x.old_generator).transform([&](const Element& at_image) { return at_root.is_zero() && at_image.is_zero(); });
            })
            .and_then([&](bool good) { return good ? Result<Found>{Found{std::move(x)}} : make_error<Found>(MathError::domain_error); });
    };
    // Nothing when y + c a is not primitive.
    const auto attempt = [&](const Element& a, std::int64_t c) {
        return a.multiply(T::element(field, T::Number::from_int(c))).and_then([&](const Element& ca) { return linear<T>(field, ca); }).and_then([&](const P& primitive) {
            return multiplication(a, primitive).and_then([](const auto& m) { return T::minimal_polynomial(m); }).and_then([&](const typename T::Polynomial& minimal) -> Result<Found> {
                if (minimal.degree() != *degree) {
                    return Found{};
                }
                return T::check_irreducible(minimal).and_then([&] { return T::Field::create(minimal); }).and_then([&](const auto& m) { return images(a, primitive, m); }).and_then(verified);
            });
        });
    };
    return field.generator()
        .and_then([&](const Element& a) { return try_find_first(std::views::iota(std::int64_t{1}, std::int64_t{65}), [&](std::int64_t k) { return attempt(a, alternating(k)); }); })
        .and_then([](Found found) { return found ? Result<Extension<T>>{*std::move(found)} : make_error<Extension<T>>(MathError::not_implemented); });
}

// The places of the polynomials in the order by degree, then by the coefficients from the constant one on.
template <typename Polynomial, typename Less>
[[nodiscard]] auto ordered(std::span<const Polynomial> polynomials, Less less) -> std::vector<std::size_t> {
    auto order = std::views::iota(0UZ, polynomials.size()) | std::ranges::to<std::vector>();
    std::ranges::sort(order, [&](std::size_t i, std::size_t j) {
        const Polynomial& p = polynomials[i];
        const Polynomial& q = polynomials[j];
        return p.degree() != q.degree() ? p.degree() < q.degree() : std::ranges::lexicographical_compare(p.coefficients(), q.coefficients(), less);
    });
    return order;
}

// Each polynomial with its roots, of which there have to be as many as its degree and no two the same.
template <typename Polynomial, typename Element>
[[nodiscard]] auto with_all_roots(std::span<const Polynomial> polynomials, std::vector<std::vector<Element>> roots) -> Result<std::vector<std::pair<Polynomial, std::vector<Element>>>> {
    return try_transform(std::views::iota(0UZ, std::min(polynomials.size(), roots.size())), [&](std::size_t i) -> Result<std::pair<Polynomial, std::vector<Element>>> {
        const Polynomial& p = polynomials[i];
        std::vector<Element>& found = roots[i];
        bool distinct = std::cmp_equal(found.size(), p.degree());
        for (std::span<const Element> rest{found}; distinct && !rest.empty(); rest = rest.subspan(1)) {
            distinct = std::ranges::none_of(rest.subspan(1), [&](const Element& x) { return x.is_equal(rest.front()); });
        }
        return distinct ? Result<std::pair<Polynomial, std::vector<Element>>>{std::pair{p, std::move(found)}} : make_error<std::pair<Polynomial, std::vector<Element>>>(MathError::domain_error);
    });
}

}  // namespace nimblecas::field_tower
