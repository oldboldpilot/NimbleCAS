// The null space of a sparse rational matrix: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.rational_null_space;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

using Basis = std::vector<std::vector<BigRational>>;
// The reduced rows by their leading column, each with the leading value 1.
using Reduced = std::map<std::size_t, SparseRow>;

auto subtract(SparseRow& row, const SparseRow& other, const BigRational& factor) -> void {
    for (const auto& [c, v] : other) {
        const BigRational next = row[c].subtract(factor.multiply(v));
        if (next.is_zero()) {
            row.erase(c);
        } else {
            row[c] = next;
        }
    }
}

auto with_row(Reduced reduced, SparseRow row) -> Result<Reduced> {
    // Known leading columns are removed everywhere, not only in front, so one pass is enough.
    std::vector<std::pair<std::size_t, BigRational>> hits;
    std::ranges::copy_if(row, std::back_inserter(hits), [&](const auto& entry) { return reduced.contains(entry.first); });
    for (const auto& [c, v] : hits) {
        subtract(row, reduced.at(c), v);
    }
    if (row.empty()) {
        return reduced;
    }
    const std::size_t lead = row.begin()->first;
    return row.begin()->second.reciprocal().transform([&](const BigRational& scale) {
        for (auto& [c, v] : row) {
            v = v.multiply(scale);
        }
        for (auto& [c, other] : reduced) {
            if (const auto it = other.find(lead); it != other.end()) {
                const BigRational factor = it->second;
                subtract(other, row, factor);
            }
        }
        reduced.emplace(lead, std::move(row));
        return std::move(reduced);
    });
}

}  // namespace

auto rational_null_space(std::vector<SparseRow> rows, std::size_t columns) -> Result<Basis> {
    if (columns > 5000) {
        return make_error<Basis>(MathError::domain_error);
    }
    for (SparseRow& row : rows) {
        std::erase_if(row, [](const auto& entry) { return entry.second.is_zero(); });
        if (!row.empty() && row.rbegin()->first >= columns) {
            return make_error<Basis>(MathError::domain_error);
        }
    }
    return try_fold(std::move(rows), Reduced{}, [](Reduced reduced, SparseRow& row) { return with_row(std::move(reduced), std::move(row)); })
        .transform([&](const Reduced& reduced) {
            Basis out;
            for (std::size_t c = 0; c < columns; ++c) {
                if (reduced.contains(c)) {
                    continue;
                }
                std::vector<BigRational> v(columns);
                v[c] = BigRational::from_int(1);
                for (const auto& [lead, row] : reduced) {
                    if (const auto it = row.find(c); it != row.end()) {
                        v[lead] = it->second.negate();
                    }
                }
                out.push_back(std::move(v));
            }
            return out;
        });
}

}  // namespace nimblecas
