// Tables and automorphisms of the octonions, zero divisors of the sedenions: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.octonion_symmetry;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.cayley_dickson_laws;

namespace nimblecas {
namespace {

using Element = CayleyDickson<BigRational>;
using Lines = std::array<FanoLine, 7>;

constexpr Lines kDoublingLines{{{1, 2, 3}, {1, 4, 5}, {1, 7, 6}, {2, 4, 6}, {2, 5, 7}, {3, 4, 7}, {3, 6, 5}}};
constexpr Lines kCyclicLines{{{1, 2, 4}, {2, 3, 5}, {3, 4, 6}, {4, 5, 7}, {5, 6, 1}, {6, 7, 2}, {7, 1, 3}}};

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// Each line from its least index on, the lines in increasing order.
auto canonical(Lines lines) -> Lines {
    for (FanoLine& line : lines) {
        std::ranges::rotate(line, std::ranges::min_element(line));
    }
    std::ranges::sort(lines);
    return lines;
}
auto without_directions(Lines lines) -> Lines {
    std::ranges::for_each(lines, [](FanoLine& line) { std::ranges::sort(line); });
    std::ranges::sort(lines);
    return lines;
}

auto product_of(const OctonionTable& table, const SignedUnit& x, const SignedUnit& y) -> SignedUnit {
    return table.product(x.index, y.index)
        .transform([&](const SignedUnit& p) { return SignedUnit{x.sign * y.sign * p.sign, p.index}; })
        .value_or(SignedUnit{});  // the indices are below 8
}

auto octonions() -> Result<CayleyDicksonAlgebra> { return CayleyDicksonAlgebra::standard(3); }

// The coefficients of an octonion; domain_error for another algebra.
auto checked(const Element& x) -> Result<Element> {
    return x.algebra().steps() == 3 && x.algebra().is_standard() ? Result<Element>{x} : make_error<Element>(MathError::domain_error);
}
auto is_imaginary(const Element& x) -> bool { return x.coefficients().front().is_zero(); }
auto is_number(const Element& x) -> bool {
    return std::ranges::all_of(x.coefficients() | std::views::drop(1), &BigRational::is_zero);
}

auto matrix_of_columns(const std::vector<Element>& images) -> Result<BigMatrix> {
    std::vector<std::vector<BigRational>> rows(images.size());
    for (const Element& e : images) {
        for (std::size_t i = 0; i < rows.size(); ++i) {
            rows[i].push_back(e.coefficients()[i]);
        }
    }
    return BigMatrix::from_rows(std::move(rows));
}

}  // namespace

// --- Tables --------------------------------------------------------------------------------------

OctonionTable::OctonionTable() : OctonionTable(kDoublingLines) {}

OctonionTable::OctonionTable(const Lines& lines) : lines_(canonical(lines)) {
    for (std::size_t i = 0; i < 8; ++i) {
        products_[0][i] = {1, i};
        products_[i][0] = {1, i};
        products_[i][i] = {i == 0 ? 1 : -1, 0};
    }
    for (FanoLine line : lines_) {
        for (int turn = 0; turn < 3; ++turn) {
            const auto [a, b, c] = line;
            products_[a][b] = {1, c};
            products_[b][a] = {-1, c};
            std::ranges::rotate(line, line.begin() + 1);
        }
    }
}

auto OctonionTable::cyclic() -> OctonionTable { return OctonionTable{kCyclicLines}; }

auto OctonionTable::make(const Lines& lines) -> Result<OctonionTable> {
    std::set<std::pair<std::size_t, std::size_t>> pairs;
    for (const auto& [a, b, c] : lines) {
        if (std::ranges::any_of(std::array{a, b, c}, [](std::size_t i) { return i < 1 || i > 7; }) || a == b || b == c || a == c) {
            return make_error<OctonionTable>(MathError::domain_error);
        }
        pairs.insert({std::pair{std::min(a, b), std::max(a, b)}, std::pair{std::min(b, c), std::max(b, c)}, std::pair{std::min(a, c), std::max(a, c)}});
    }
    if (pairs.size() != 21) {
        return make_error<OctonionTable>(MathError::domain_error);
    }
    const OctonionTable table{lines};
    // Alternative: e_i (e_j y) = -e_j (e_i y) for i other than j; the law on the right follows by conjugation.
    for (std::size_t i = 1; i < 8; ++i) {
        for (std::size_t j = 1; j < i; ++j) {
            for (std::size_t y = 1; y < 8; ++y) {
                const SignedUnit one = product_of(table, {1, i}, product_of(table, {1, j}, {1, y}));
                const SignedUnit other = product_of(table, {1, j}, product_of(table, {1, i}, {1, y}));
                if (one != SignedUnit{-other.sign, other.index}) {
                    return make_error<OctonionTable>(MathError::domain_error);
                }
            }
        }
    }
    return table;
}

auto OctonionTable::product(std::size_t i, std::size_t j) const -> Result<SignedUnit> {
    return i < 8 && j < 8 ? Result<SignedUnit>{products_[i][j]} : make_error<SignedUnit>(MathError::domain_error);
}

auto OctonionTable::multiply(const std::array<BigRational, 8>& x, const std::array<BigRational, 8>& y) const -> std::array<BigRational, 8> {
    std::array<BigRational, 8> out;
    for (std::size_t i = 0; i < 8; ++i) {
        for (std::size_t j = 0; j < 8; ++j) {
            const SignedUnit& p = products_[i][j];
            const BigRational term = x[i].multiply(y[j]);
            out[p.index] = p.sign > 0 ? out[p.index].add(term) : out[p.index].subtract(term);
        }
    }
    return out;
}

namespace {

// One directed table on each plane.
auto planes_with_a_table() -> std::map<Lines, Lines> {
    std::map<Lines, Lines> out;
    std::array<std::size_t, 8> names{};
    std::ranges::iota(names, std::size_t{0});
    do {
        Lines lines = kDoublingLines;
        for (FanoLine& line : lines) {
            std::ranges::transform(line, line.begin(), [&](std::size_t i) { return names[i]; });
        }
        out.try_emplace(without_directions(lines), canonical(lines));
    } while (std::ranges::next_permutation(names | std::views::drop(1)).found);
    return out;
}

}  // namespace

auto fano_planes() -> std::vector<Lines> {
    const auto planes = planes_with_a_table();
    return {std::views::keys(planes).begin(), std::views::keys(planes).end()};
}

auto octonion_tables() -> std::vector<OctonionTable> {
    // Two tables on one plane differ by signs of the units: 2^7 choices, 8 for each table.
    std::set<Lines> all;
    for (const Lines& lines : std::views::values(planes_with_a_table())) {
        for (std::uint32_t signs = 0; signs < 128; ++signs) {
            Lines turned = lines;
            for (FanoLine& line : turned) {
                const auto changed = std::ranges::count_if(line, [&](std::size_t i) { return (signs >> (i - 1) & 1U) != 0; });
                if (changed % 2 == 1) {
                    std::ranges::swap(line.front(), line.back());
                }
            }
            all.insert(canonical(turned));
        }
    }
    std::vector<OctonionTable> out;
    for (const Lines& lines : all) {
        std::ignore = OctonionTable::make(lines).transform([&](const OctonionTable& t) {
            out.push_back(t);
            return true;
        });
    }
    return out;
}

auto table_conversions(const OctonionTable& from, const OctonionTable& to) -> std::vector<UnitMap> {
    // e1, e2 and a unit off their line generate the algebra; they can go to any three that lie so.
    const std::size_t third = product_of(from, {1, 1}, {1, 2}).index;
    const std::size_t off = std::ranges::find_if(std::views::iota(std::size_t{3}, std::size_t{8}), [&](std::size_t i) { return i != third; }).operator*();
    std::vector<SignedUnit> units;
    for (std::size_t i = 1; i < 8; ++i) {
        units.push_back({1, i});
        units.push_back({-1, i});
    }
    std::vector<UnitMap> out;
    for (const SignedUnit& a : units) {
        for (const SignedUnit& b : units) {
            if (b.index == a.index) {
                continue;
            }
            const SignedUnit ab = product_of(to, a, b);
            for (const SignedUnit& c : units) {
                if (c.index == a.index || c.index == b.index || c.index == ab.index) {
                    continue;
                }
                UnitMap map{};
                const auto put = [&](const SignedUnit& x, const SignedUnit& image) { map[x.index] = {x.sign * image.sign, image.index}; };
                const auto pair = [&](const SignedUnit& x, const SignedUnit& fx, const SignedUnit& y, const SignedUnit& fy) {
                    put(product_of(from, x, y), product_of(to, fx, fy));
                };
                const SignedUnit e1{1, 1};
                const SignedUnit e2{1, 2};
                const SignedUnit e{1, off};
                put({1, 0}, {1, 0});
                put(e1, a);
                put(e2, b);
                put(e, c);
                pair(e1, a, e2, b);
                pair(e1, a, e, c);
                pair(e2, b, e, c);
                pair(product_of(from, e1, e2), ab, e, c);
                out.push_back(map);
            }
        }
    }
    return out;
}

auto table_conversion(const OctonionTable& from, const OctonionTable& to) -> UnitMap {
    const auto all = table_conversions(from, to);
    return std::ranges::min(all, {}, [](const UnitMap& m) {
        return std::pair{std::ranges::count(m, -1, &SignedUnit::sign), m};
    });
}

auto convert_units(const std::array<BigRational, 8>& x, const UnitMap& map) -> Result<std::array<BigRational, 8>> {
    const std::set<std::size_t> images(std::from_range, map | std::views::transform(&SignedUnit::index));
    if (images.size() != 8 || *images.rbegin() > 7 || std::ranges::any_of(map, [](const SignedUnit& u) { return u.sign != 1 && u.sign != -1; })) {
        return make_error<std::array<BigRational, 8>>(MathError::domain_error);
    }
    std::array<BigRational, 8> out;
    for (std::size_t i = 0; i < 8; ++i) {
        out[map[i].index] = map[i].sign > 0 ? x[i] : x[i].negate();
    }
    return out;
}

// --- Automorphisms -------------------------------------------------------------------------------

auto is_orthogonal_triple(const OctonionTriple& t) -> Result<bool> {
    return zip_results(checked(t.a), checked(t.b), checked(t.c))
        .and_then([](const auto& e) {
            const auto& [a, b, c] = e;
            return zip_results(a.inner(b), a.inner(c), b.inner(c), a.multiply(b).and_then([&](const Element& ab) { return ab.inner(c); }));
        })
        .transform([&](const auto& products) {
            const bool zero = std::apply([](const auto&... p) { return (p.is_zero() && ...); }, products);
            return zero && is_imaginary(t.a) && is_imaginary(t.b) && is_imaginary(t.c);
        });
}

auto is_basic_triple(const OctonionTriple& t) -> Result<bool> {
    return zip_results(is_orthogonal_triple(t), t.a.norm_squared(), t.b.norm_squared(), t.c.norm_squared()).transform([](const auto& p) {
        const auto& [orthogonal, a, b, c] = p;
        return orthogonal && a == whole(1) && b == whole(1) && c == whole(1);
    });
}

auto automorphism_from_triple(const OctonionTriple& t) -> Result<BigMatrix> {
    return is_basic_triple(t).and_then([&](bool basic) -> Result<BigMatrix> {
        if (!basic) {
            return make_error<BigMatrix>(MathError::domain_error);
        }
        // e3 = e1 e2, e5 = e1 e4, e6 = e2 e4, e7 = e3 e4.
        return zip_results(Element::scalar(t.a.algebra(), whole(1)), t.a.multiply(t.b), t.a.multiply(t.c), t.b.multiply(t.c),
                           t.a.multiply(t.b).and_then([&](const Element& ab) { return ab.multiply(t.c); }))
            .and_then([&](const auto& p) {
                const auto& [one, ab, ac, bc, abc] = p;
                return matrix_of_columns({one, t.a, t.b, ab, t.c, ac, bc, abc});
            });
    });
}

auto triple_of_automorphism(const BigMatrix& map) -> Result<OctonionTriple> {
    return octonions().and_then([&](const CayleyDicksonAlgebra& o) {
        return is_automorphism(o, map).and_then([&](bool yes) {
            const auto image = [&](std::size_t i) { return Element::basis(o, i).and_then([&](const Element& e) { return map_element(map, e); }); };
            return !yes ? make_error<OctonionTriple>(MathError::domain_error)
                        : zip_results(image(1), image(2), image(4)).transform([](const auto& p) {
                              return OctonionTriple{std::get<0>(p), std::get<1>(p), std::get<2>(p)};
                          });
        });
    });
}

auto conjugation_automorphism(const Element& u) -> Result<BigMatrix> {
    return zip_results(checked(u).and_then([](const Element& v) { return v.pow(3); }), u.inverse())
        .transform_error([](MathError) { return MathError::domain_error; })
        .and_then([&](const auto& p) -> Result<BigMatrix> {
            const auto& [cube, inverse] = p;
            if (!is_number(u) && !is_number(cube)) {
                return make_error<BigMatrix>(MathError::domain_error);
            }
            return try_transform(std::views::iota(std::size_t{0}, std::size_t{8}), [&](std::size_t i) {
                return Element::basis(u.algebra(), i).and_then([&](const Element& e) { return u.multiply(e); }).and_then([&](const Element& ue) {
                    return ue.multiply(inverse);
                });
            }).and_then(matrix_of_columns);
        });
}

auto map_element(const BigMatrix& map, const Element& x) -> Result<Element> {
    const std::vector<BigRational>& c = x.coefficients();
    if (map.rows() != c.size() || map.cols() != c.size()) {
        return make_error<Element>(MathError::domain_error);
    }
    std::vector<BigRational> out(c.size());
    for (std::size_t i = 0; i < c.size(); ++i) {
        for (std::size_t j = 0; j < c.size(); ++j) {
            out[i] = out[i].add(map.at(i, j).multiply(c[j]));
        }
    }
    return Element::make(x.algebra(), std::move(out));
}

auto octonion_cross_product(const Element& u, const Element& v) -> Result<Element> {
    if (!is_imaginary(u) || !is_imaginary(v)) {
        return make_error<Element>(MathError::domain_error);
    }
    return zip_results(checked(u), checked(v)).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); }).and_then([](const Element& p) {
        std::vector<BigRational> c = p.coefficients();
        c.front() = BigRational{};
        return Element::make(p.algebra(), std::move(c));
    });
}

auto associative_form(const Element& a, const Element& b, const Element& c) -> Result<BigRational> {
    return !is_imaginary(a) ? make_error<BigRational>(MathError::domain_error)
                            : octonion_cross_product(b, c).and_then([&](const Element& p) { return a.inner(p); });
}

// --- Zero divisors of the sedenions --------------------------------------------------------------

auto zero_product_from_triple(const OctonionTriple& t) -> Result<ZeroProduct> {
    return zip_results(is_orthogonal_triple(t), t.a.norm_squared(), t.b.norm_squared()).and_then([&](const auto& p) -> Result<ZeroProduct> {
        const auto& [orthogonal, na, nb] = p;
        if (!orthogonal || na != nb || na.is_zero() || t.c.is_zero()) {
            return make_error<ZeroProduct>(MathError::domain_error);
        }
        // (a, b)(c, d) = (a c - conj(d) b, d a + b conj(c)): the second part is 0 for d = (b c) a^-1, and then the
        // first is, because a and b anti-associate with c: (b c) a = -b (c a).
        const auto d = zip_results(t.b.multiply(t.c), t.a.inverse()).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); });
        const auto join = [](const Element& first, const Element& second) { return Element::join(first, second, whole(-1)); };
        return zip_results(join(t.a, t.b), d.and_then([&](const Element& v) { return join(t.c, v); })).transform([](const auto& f) {
            return ZeroProduct{std::get<0>(f), std::get<1>(f)};
        });
    });
}

auto triple_of_zero_product(const ZeroProduct& p) -> Result<OctonionTriple> {
    const bool sedenions = p.x.algebra().steps() == 4 && p.x.algebra().is_standard() && p.y.algebra() == p.x.algebra();
    if (!sedenions || p.x.is_zero() || p.y.is_zero()) {
        return make_error<OctonionTriple>(MathError::domain_error);
    }
    return p.x.multiply(p.y).and_then([&](const Element& product) {
        return !product.is_zero() ? make_error<OctonionTriple>(MathError::domain_error)
                                  : zip_results(p.x.halves(), p.y.halves()).transform([](const auto& h) {
                                        return OctonionTriple{std::get<0>(h).first, std::get<0>(h).second, std::get<1>(h).first};
                                    });
    });
}

}  // namespace nimblecas
