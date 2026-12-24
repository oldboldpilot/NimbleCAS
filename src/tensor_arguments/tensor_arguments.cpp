// Implementation of nimblecas.tensor_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.tensor_arguments;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.library;
import nimblecas.library.symbolic;
import nimblecas.tensor_algebra;

namespace nimblecas {

namespace {

// The entries of lists nested to a depth, each with `width` items, row by row.
auto nested_entries(const Value& v, std::size_t depth, std::size_t width, std::vector<Expr>& out) -> bool {
    if (depth == 0) {
        const auto e = as_expression(v);
        if (e) {
            out.push_back(*e);
        }
        return e.has_value();
    }
    const auto items = v.get<List>();
    return items && items->size() == width &&
           std::ranges::all_of(*items, [&](const Value& item) { return nested_entries(item, depth - 1, width, out); });
}

}  // namespace

auto Conversion<Tensor>::from(const Value& v) -> std::optional<Tensor> {
    const auto coordinates = member_as<std::vector<std::string>>(v, "coordinates");
    const auto positions = member_as<std::vector<std::string>>(v, "positions");
    const auto components = member_as<Value>(v, "components");
    if (!coordinates || !positions || !components || !has_only_members(v, {"coordinates", "positions", "components"}) || positions->size() > kMaxTensorRank ||
        !std::ranges::all_of(*positions, [](const std::string& p) { return p == "up" || p == "down"; })) {
        return std::nullopt;
    }
    std::vector<Expr> entries;
    if (!nested_entries(*components, positions->size(), coordinates->size(), entries)) {
        auto flat = Conversion<std::vector<Expr>>::from(*components);
        if (!flat) {
            return std::nullopt;
        }
        entries = std::move(*flat);
    }
    std::vector<Position> places;
    std::ranges::transform(*positions, std::back_inserter(places), [](const std::string& p) { return p == "up" ? Position::up : Position::down; });
    const auto out = Tensor::make(*coordinates, std::move(places), std::move(entries));
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<Tensor>::to(const Tensor& x) -> Value {
    List positions;
    for (const Position p : x.positions()) {
        positions.push_back(Value{std::string{p == Position::up ? "up" : "down"}});
    }
    // From one list to lists in lists, the last index first.
    List level;
    for (const Expr& e : x.components()) {
        level.push_back(Conversion<Expr>::to(e));
    }
    for (std::size_t depth = 1; depth < x.rank(); ++depth) {
        List wider;
        for (std::size_t i = 0; i < level.size(); ++i) {
            if (i % x.dimension() == 0) {
                wider.push_back(Value{List{}});
            }
            List row = wider.back().get<List>().value_or(List{});
            row.push_back(level.at(i));
            wider.back() = Value{std::move(row)};
        }
        level = std::move(wider);
    }
    const Value components = x.rank() == 0 ? level.front() : Value{std::move(level)};
    return Value{Record{{"coordinates", Conversion<std::vector<std::string>>::to(x.coords())}, {"positions", Value{std::move(positions)}}, {"components", components}}};
}

}  // namespace nimblecas
