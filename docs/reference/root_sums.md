# nimblecas.root_sums

Exact real numbers c1 sqrt(n1) + ... + ck sqrt(nk), with rational ci and whole ni.
The numbers form an ordered field. Sums, differences, products and comparisons are exact.
Every function is exact except `approximate()`.

The names are in `nimblecas`. The interface is `src/root_sums/root_sums.cppm`.

### Types

| Name | Purpose |
| :--- | :--- |
| `RootTerm` | `coefficient` as `BigRational`, and `radicand` as `BigInt`, at least 1 in a sum. |
| `RootSum` | A sum of `RootTerm`s, in normal form. The value is zero when there are no terms. |

### Constructors and factories

| Name | Purpose |
| :--- | :--- |
| `RootSum()` | The number 0. |
| `from_rational` | The rational number as a sum. |
| `from_int` | The integer as a sum. |
| `make` | The sum of the given terms, in any order. `domain_error` for a negative radicand. |
| `root_of` | The square root of a rational number. `domain_error` for a negative one. |

### Inspection

| Name | Purpose |
| :--- | :--- |
| `terms` | The terms by rising radicand, none with coefficient 0. |
| `is_zero` | Whether the value is 0. |
| `rational` | The value as a `BigRational` if it is rational, else `std::nullopt`. |
| `sign` | -1, 0 or 1. |

### Arithmetic

| Name | Purpose |
| :--- | :--- |
| `add` | The sum of two numbers. |
| `subtract` | The difference of two numbers. |
| `multiply` | The product of two numbers. |
| `negate` | The negative of a number. |
| `scale` | The product with a rational number. |
| `reciprocal` | 1/x, with no root in the denominator. `Result`. |
| `divide` | x/o, as `reciprocal` then `multiply`. `Result`. |
| `root` | The square root that is not negative, if it is of this kind. `Result`. |

### Operators

| Name | Purpose |
| :--- | :--- |
| `operator+` | The same as `add`. |
| `operator-` | The same as `subtract`, or `negate` with one operand. |
| `operator*` | The same as `multiply`. |
| `operator==` | Whether the two values are equal. It compares values, not printed forms. |
| `operator<=>` | The order of the two values, by the sign of their difference. |

### Output

| Name | Purpose |
| :--- | :--- |
| `enclosure` | Rational bounds `low <= x <= high` with `high - low <= 2^-bits`. `Result`. |
| `approximate` | The value rounded to a `double`. `Result`. |
| `to_string` | The printed form, such as `1/2 - 3*sqrt(5)`. |

## Signatures

The declarations from `src/root_sums/root_sums.cppm`, in the namespace `nimblecas`. Comments are left out. The prose above covers them.

```cpp declaration
struct RootTerm {
    BigRational coefficient;
    BigInt radicand;
};

class RootSum {
public:
    RootSum() = default;
    [[nodiscard]] static auto from_rational(const BigRational& value) -> RootSum;
    [[nodiscard]] static auto from_int(std::int64_t value) -> RootSum;
    [[nodiscard]] static auto make(std::span<const RootTerm> terms) -> Result<RootSum>;
    [[nodiscard]] static auto root_of(const BigRational& square) -> Result<RootSum>;

    [[nodiscard]] auto terms() const noexcept -> const std::vector<RootTerm>& { return terms_; }
    [[nodiscard]] auto is_zero() const noexcept -> bool { return terms_.empty(); }
    [[nodiscard]] auto rational() const -> std::optional<BigRational>;
    [[nodiscard]] auto sign() const -> int;

    [[nodiscard]] auto add(const RootSum& o) const -> RootSum;
    [[nodiscard]] auto subtract(const RootSum& o) const -> RootSum;
    [[nodiscard]] auto multiply(const RootSum& o) const -> RootSum;
    [[nodiscard]] auto negate() const -> RootSum;
    [[nodiscard]] auto scale(const BigRational& factor) const -> RootSum;
    [[nodiscard]] auto reciprocal() const -> Result<RootSum>;
    [[nodiscard]] auto divide(const RootSum& o) const -> Result<RootSum>;
    [[nodiscard]] auto root() const -> Result<RootSum>;

    [[nodiscard]] auto operator+(const RootSum& o) const -> RootSum { return add(o); }
    [[nodiscard]] auto operator-(const RootSum& o) const -> RootSum { return subtract(o); }
    [[nodiscard]] auto operator*(const RootSum& o) const -> RootSum { return multiply(o); }
    [[nodiscard]] auto operator-() const -> RootSum { return negate(); }
    [[nodiscard]] auto operator==(const RootSum& o) const -> bool { return subtract(o).is_zero(); }
    [[nodiscard]] auto operator<=>(const RootSum& o) const -> std::strong_ordering { return subtract(o).sign() <=> 0; }

    [[nodiscard]] auto enclosure(std::size_t bits) const -> Result<std::pair<BigRational, BigRational>>;
    [[nodiscard]] auto approximate() const -> Result<double>;
    [[nodiscard]] auto to_string() const -> std::string;
};
```

## Limits

- Coefficients are rational. Radicands are whole numbers. `make` refuses a negative radicand.
- `reciprocal`, `divide` and `root` work with at most 6 independent roots. More is an overflow.
- `root()` takes at most 64 steps. If it does not decide within them, it returns `not_implemented`.
- `enclosure` takes at most 16384 bits.
- `approximate()` has a relative error below 2^-52, where the result is not subnormal. It returns 0 for a value below the range of `double`. A value above that range is an overflow.
- A radicand can keep the square of a prime above 1000. Then two equal values can print differently. `operator==` still compares the values.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `make`: a negative radicand. `root_of` and `root()`: a negative number. |
| `division_by_zero` | `reciprocal()` and `divide()`: the divisor is 0. |
| `overflow` | `reciprocal()`, `divide()`, `root()`: more than 6 independent roots. |
| `overflow` | `enclosure()`: more than 16384 bits. |
| `overflow` | `approximate()`: the value is outside the range of `double`. |
| `not_implemented` | `root()`: the root is not a sum of roots, or it was not decided within 64 steps. |

## Example

These lines from `arithmetic` in `tests/root_sums_tests.cpp` check the exact reciprocal of 1 + sqrt(2) + sqrt(3) + sqrt(5), its printed form, its value as a double, and two quotients.

```cpp
import nimblecas.bigint;
import nimblecas.bigrational;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto near(const Result<double>& x, double want) -> bool { return x && std::abs(*x - want) <= 4e-16 * std::abs(want); }

auto root(std::int64_t n, std::int64_t d = 1) -> RootSum { return RootSum::root_of(q(n, d)).value_or(RootSum::from_int(-987654321)); }
auto z(std::int64_t n) -> RootSum { return RootSum::from_int(n); }

                  const auto r = (z(1) + root(2) + root(3) + root(5)).reciprocal();
                  t.expect(r->to_string() == "93/71 - 61/71*sqrt(2) - 55/71*sqrt(3) + 53/71*sqrt(5) + 46/71*sqrt(6) - 34/71*sqrt(10) - 26/71*sqrt(15) + 14/71*sqrt(30)", "four terms");
                  t.expect(near(r->approximate(), 0.1566825332123030547), "its value");
                  t.expect(root(3).divide(root(12)) == RootSum::from_rational(q(1, 2)) && z(1).divide(z(0)) == std::unexpected(MathError::division_by_zero), "quotients");
```

## See also

- [computational_geometry.md](computational_geometry.md)
- [numberfield.md](numberfield.md)
- [algnum.md](algnum.md)
- [Documentation hub](../Index.md)
