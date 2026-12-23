// NimbleCAS table_field: small finite fields with tables, whose elements are plain numbers.
// @author Olumuyiwa Oluwasanmi
//
// The element of number i is the one of index i in gf::Field::extension(p, n): i = sum c_j p^j for
// the coefficients c_j. So 0 and 1 are zero and one, and 0, ..., p-1 are the integers modulo p. For
// a prime q the field is that of the integers modulo q. Sums and products cost a few table look-ups.

export module nimblecas.table_field;

import std;
import nimblecas.core;

export namespace nimblecas::gf {

class TableField {
public:
    // The field with q elements. domain_error unless q is a power of a prime; overflow for q > 65536.
    [[nodiscard]] static auto make(std::uint64_t q) -> Result<TableField>;

    [[nodiscard]] auto order() const -> std::uint32_t { return q_; }
    [[nodiscard]] auto characteristic() const -> std::uint32_t { return p_; }
    [[nodiscard]] auto degree() const -> std::uint32_t { return n_; }

    // All arguments are taken modulo q.
    [[nodiscard]] auto add(std::uint32_t a, std::uint32_t b) const -> std::uint32_t;
    [[nodiscard]] auto negate(std::uint32_t a) const -> std::uint32_t;
    [[nodiscard]] auto subtract(std::uint32_t a, std::uint32_t b) const -> std::uint32_t { return add(a, negate(b)); }
    [[nodiscard]] auto multiply(std::uint32_t a, std::uint32_t b) const -> std::uint32_t;
    [[nodiscard]] auto inverse(std::uint32_t a) const -> Result<std::uint32_t>;  // division_by_zero
    // a^e, with 0^0 = 1; division_by_zero for 0 to a negative power.
    [[nodiscard]] auto power(std::uint32_t a, std::int64_t e) const -> Result<std::uint32_t>;
    // g^e for the primitive element g that the tables are made from; e is taken modulo q - 1.
    [[nodiscard]] auto exponential(std::int64_t e) const -> std::uint32_t;
    // The e in 0, ..., q-2 with g^e = a. domain_error for a = 0.
    [[nodiscard]] auto logarithm(std::uint32_t a) const -> Result<std::uint32_t>;

    // The numbers in this field of the elements 0, ..., q-1 of a smaller one, so that sums and
    // products agree. domain_error unless that field is contained in this one.
    [[nodiscard]] auto embedding_of(const TableField& smaller) const -> Result<std::vector<std::uint32_t>>;

private:
    TableField() = default;
    std::uint32_t q_ = 0;
    std::uint32_t p_ = 0;
    std::uint32_t n_ = 0;
    std::uint32_t minus_one_ = 0;             // its logarithm
    std::vector<std::uint32_t> powers_;       // of g, q - 1 of them
    std::vector<std::uint32_t> logarithms_;   // of 1, ..., q-1; the first entry means nothing
    std::vector<std::uint32_t> modulus_;      // constant term first
};

}  // namespace nimblecas::gf
