// Implementation of nimblecas.link_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.link_arguments;

import std;
import nimblecas.core;
import nimblecas.knots;
import nimblecas.library;

namespace nimblecas {

namespace {

using topology::Link;
using Codes = std::vector<std::array<std::size_t, 4>>;

auto kept(Result<Link> link) -> std::optional<Link> {
    return std::move(link).transform([](Link x) { return std::optional{std::move(x)}; }).value_or(std::nullopt);
}
auto closed_braid(const std::vector<int>& word, std::size_t strands) -> std::optional<Link> { return kept(Link::from_braid(word, strands)); }

}  // namespace

auto Conversion<Link>::from(const Value& v) -> std::optional<Link> {
    if (const auto name = Conversion<std::string>::from(v)) {
        // Closed braids, after the tables of the Knot Atlas.
        static const std::map<std::string, std::pair<std::vector<int>, std::size_t>, std::less<>> known{
            {"unknot", {{}, 1}},
            {"hopf_link", {{1, 1}, 2}},
            {"trefoil", {{1, 1, 1}, 2}},
            {"figure_eight", {{1, -2, 1, -2}, 3}},
            {"solomon_link", {{1, 1, 1, 1}, 2}},
            {"cinquefoil", {{1, 1, 1, 1, 1}, 2}},
            {"whitehead_link", {{1, -2, 1, -2, -2}, 3}},
            {"borromean_rings", {{1, -2, 1, -2, 1, -2}, 3}}};
        const auto found = known.find(*name);
        return found == known.end() ? std::nullopt : closed_braid(found->second.first, found->second.second);
    }
    if (const auto codes = Conversion<Codes>::from(v)) {
        return kept(Link::from_pd(*codes));
    }
    if (has_member(v, "crossings") && has_only_members(v, {"crossings", "free_loops"})) {
        const auto codes = member_as<Codes>(v, "crossings");
        const auto loops = has_member(v, "free_loops") ? member_as<std::size_t>(v, "free_loops") : std::optional<std::size_t>{0};
        return codes && loops && *loops <= topology::kMaxCrossings ? kept(Link::from_pd(*codes, *loops)) : std::nullopt;
    }
    const auto word = member_as<std::vector<int>>(v, "braid");
    if (!word || !has_only_members(v, {"braid", "strands"})) {
        return std::nullopt;
    }
    std::size_t least = 1;
    for (const int g : *word) {
        least = std::max(least, static_cast<std::size_t>(std::abs(static_cast<std::int64_t>(g))) + 1);
    }
    const auto strands = has_member(v, "strands") ? member_as<std::size_t>(v, "strands") : std::optional{least};
    return strands && *strands <= topology::kMaxCrossings ? closed_braid(*word, *strands) : std::nullopt;
}
auto Conversion<Link>::to(const Link& x) -> Value {
    return Value{Record{{"crossings", Conversion<Codes>::to(x.pd())}, {"free_loops", Conversion<std::size_t>::to(x.free_loops())}}};
}

}  // namespace nimblecas
