# `nimblecas.square_roots` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/square_roots/square_roots.cppm`, `src/square_roots/square_roots.cpp`

Expressions of rational numbers and square roots, nested ones included, in one form for each value,
with no root in a denominator. The numbers are those of [`root_sums`](root_sums.md), which also takes
nested roots apart; roots of sums that have no root there are added here.

```cpp
import nimblecas.square_roots;
```

Depends on [`core`](core.md) and [`symbolic`](symbolic.md).

## Functions

- `square_root_form(e)` returns `Result<Expr>`: the form of an expression of whole and rational
  numbers, with `+`, `*` and powers whose exponents are n/2. The form is a sum of rational
  multiples of products of different square roots. The roots are those of whole numbers, written by
  primes, and of sums that are not squares of such numbers. An expression with the value 0 gives 0.
- `is_square_root_number(e)` returns `bool`: whether `e` is of the kind that `square_root_form`
  puts in this form.

Any other expression is returned with its largest subexpressions of that kind in this form. For
example, `x^(1/2)` is returned unchanged.

## Errors

- `domain_error`: the square root of a negative number.
- `division_by_zero`: a denominator that is 0.
- `overflow`: a number that does not fit an expression, or a denominator with more than 6 independent
  roots.
- `not_implemented`: more than 4 nested roots, or an exponent above 64.

## Limits

- With more than 6 independent roots `RootSum::root` can leave open whether a root is new. Then two
  forms of one value can differ, and a division that depends on it is `not_implemented`.
- `is_square_root_number` answers only for the kind described above. `2^(1/3)` and `pi` are not of
  that kind.

## Example

```cpp
import nimblecas.reader;
import nimblecas.square_roots;

auto read = [](std::string_view s) { return parse(s).value(); };
square_root_form(read("(3 + 2*2^(1/2))^(1/2)"));   // 1 + 2^(1/2)
square_root_form(read("8^(1/2)"));                  // 2*2^(1/2)
square_root_form(read("(2 + 2^(1/2))^(1/2)*(2 - 2^(1/2))^(1/2) - 2^(1/2)"));  // 0
```

## Tests

`tests/square_roots_tests.cpp` checks identities that are verified by squaring by hand. It covers
one form for equal values, squares of rationals, denominators, the value 0, the refusals, and a
small number under a root that exact arithmetic decides. The last group is nested roots:
`3 +- 2 sqrt 2`, `2 + sqrt 3`, the regular pentagon, and a halved angle.

`tests/fuzz/square_roots_fuzz.cpp` builds a tower of roots, one operation for each number, and
checks that the form has the same value and is its own form. It also checks that the difference
from the start of the tower is 0 and the quotient is 1. It checks `(sqrt a + sqrt b)^2` and the
root of `a + b + 2 sqrt(a b)`, which must be taken apart, and it runs `square_root_form` on random
expressions.
