# nimblecas.table_field

Small finite fields with tables, in namespace `nimblecas::gf`.
Elements are plain numbers: the element of number i is the one of index i in
`gf::Field::extension(p, n)`. So 0 and 1 are zero and one, and for a prime q the field is the
integers modulo q.

| Name | Purpose |
| :--- | :--- |
| `TableField` | A field with q elements, built from look-up tables. |

- `TableField`: make, order, characteristic, degree, add, negate, subtract, multiply, inverse,
  power, exponential, logarithm, embedding_of.

| Function | Purpose |
| :--- | :--- |
| `make` | The field with q elements. |
| `order`, `characteristic`, `degree` | q, the prime p, and n, where q = p^n. |
| `add`, `negate`, `subtract`, `multiply` | Field arithmetic from tables, modulo q. |
| `inverse` | The inverse of a non-zero element. |
| `power` | a^e, with 0^0 = 1. |
| `exponential` | g^e for the primitive element g; e is taken modulo q - 1. |
| `logarithm` | The e in 0, ..., q-2 with g^e = a. |
| `embedding_of` | The numbers of a smaller field inside this one, so sums and products agree. |

## Signatures

Declarations as in `src/table_field/table_field.cppm`, without their comments.

```cpp
Result<TableField> TableField::make(std::uint64_t q);
std::uint32_t TableField::order() const;
std::uint32_t TableField::characteristic() const;
std::uint32_t TableField::degree() const;
std::uint32_t TableField::add(std::uint32_t a, std::uint32_t b) const;
std::uint32_t TableField::negate(std::uint32_t a) const;
std::uint32_t TableField::subtract(std::uint32_t a, std::uint32_t b) const;
std::uint32_t TableField::multiply(std::uint32_t a, std::uint32_t b) const;
Result<std::uint32_t> TableField::inverse(std::uint32_t a) const;
Result<std::uint32_t> TableField::power(std::uint32_t a, std::int64_t e) const;
std::uint32_t TableField::exponential(std::int64_t e) const;
Result<std::uint32_t> TableField::logarithm(std::uint32_t a) const;
Result<std::vector<std::uint32_t>> TableField::embedding_of(const TableField& smaller) const;
```

## Limits

- q is at most 65536, and q must be a prime power.
- All arguments are taken modulo q. `add` works on the base p digits of the two numbers.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `make`: q is not a prime power (this includes 0 and 1). |
| `overflow` | `make`: q > 65536. |
| `division_by_zero` | `inverse`: a is 0 (modulo q). |
| `division_by_zero` | `power`: a is 0 and e is negative. |
| `domain_error` | `logarithm`: a is 0 (modulo q). |
| `domain_error` | `embedding_of`: other characteristic, or degree does not divide n. |

Other errors of the underlying field construction are passed on by `make`.

## Example

From `tests/table_field_tests.cpp`, in the `extensions` test: the field with four elements.

```cpp
using nimblecas::gf::TableField;
// GF(4) = {0, 1, x, x + 1} with x^2 = x + 1.
const auto four = TableField::make(4).value();
t.expect(four.multiply(2, 2) == 3 && four.multiply(2, 3) == 1 && four.add(2, 3) == 1 && four.degree() == 2, "four elements");
```

In this field 2 times 2 is 3, 2 times 3 is 1, 2 plus 3 is 1, and the degree is 2. (Indentation is removed.)

## See also

- [finite_field.md](finite_field.md)
- [coding_theory.md](coding_theory.md)
- [Documentation hub](../Index.md)
