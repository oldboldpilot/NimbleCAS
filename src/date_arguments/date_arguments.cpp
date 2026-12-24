// Implementation of nimblecas.date_arguments.
// @author Olumuyiwa Oluwasanmi

module nimblecas.date_arguments;

import std;
import nimblecas.core;
import nimblecas.library;
import nimblecas.finance.date;

namespace nimblecas {

auto Conversion<finance::Date>::from(const Value& v) -> std::optional<finance::Date> {
    std::array<int, 3> parts{};
    if (const auto text = v.get<std::string>()) {
        std::string_view rest = *text;
        for (int& part : parts) {
            const auto read = parse_number(rest, part);
            if (read.ec != std::errc{} || part < 0) {
                return std::nullopt;
            }
            rest.remove_prefix(read.length);
            if (std::addressof(part) != std::addressof(parts.back())) {
                if (!rest.starts_with('-')) {
                    return std::nullopt;
                }
                rest.remove_prefix(1);
            }
        }
        if (!rest.empty()) {
            return std::nullopt;
        }
    } else if (const auto list = Conversion<std::array<int, 3>>::from(v)) {
        parts = *list;
    } else {
        return std::nullopt;
    }
    const auto out = finance::Date::of(parts[0], parts[1], parts[2]);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<finance::Date>::to(const finance::Date& x) -> Value {
    const auto [year, month, day] = x.ymd();
    return Value{std::format("{:04}-{:02}-{:02}", year, month, day)};
}

}  // namespace nimblecas
