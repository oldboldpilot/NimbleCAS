# nimblecas.elementary_tower

**Author:** Olumuyiwa Oluwasanmi

Expressions as elements of a field Q(t_1, ..., t_n) in which every relation between the generators is known.
Each generator is transcendental over those before it, or a root of an element of their field. The structure theorem of Risch determines whether new exponentials, logarithms, arctangents and roots are algebraic over the field. Circular functions are written by exp(i u) and hyperbolic ones by exp(u). Inverse circular functions are written by atan. Values are real and an expression is read where it is defined: a logarithm has a positive argument, a root and a power with a non-integer exponent have a non-negative base. Only a constant may be negative there: sqrt(-2) and log(-2) are the principal values.
All rational multiples of pi in the expressions share one root of unity exp(i pi/n). The square roots of the primes that divide n are written in it by the sums of Gauss, so that cos(pi/5) - (1 + sqrt(5))/4 is 0.

## Limits

- Two elements are equal exactly when they are the same in normal form. `num` has no common factor with `den`, `den` has no root in it and leading coefficient 1.
- For expressions with absolute values, both signs are tried. A reading says how many signs it asked for.
- `independent` is false with functions that are not known, logarithms of algebraic numbers, some roots of roots, and several constants such as pi and exp(1): their independence is not proved, or is an open question. An element 0 is 0 all the same.
- The order n of the root of unity goes up to 120; for a greater one only sin^2 + cos^2 = 1 and the like are known. A root of an element of its field, such as sqrt(10 - 2 sqrt(5)) = 4 sin(pi/5), stays a generator of its own: that relation is not found, and `independent` is false.
- A constant outside the real domain of an inverse function, such as asin(2), and a logarithm of a number that is not real are generators with `real` false: only the algebra is known of them.
- An expression that is defined nowhere, such as log(0) or log(-1 - x^2), is a `domain_error`. When that depends on the signs taken, `possible` is false instead.

## Types and enums

| Name | Purpose |
| :--- | :--- |
| `TowerElement` | An element of the field: `num` and `den` as multivariate polynomials. |
| `TowerGenerator` | A generator of the field: its name, kind, meaning, argument, degree, and circularity. |
| `GeneratorKind` | An enum of the kinds of generators. |
| `SymbolInterval` | An interval for a single symbol: bounds that are not in the interval. |
| `TowerReading` | The result of `read_tower`: generators, elements, signs asked, and independence. |

## TowerElement struct members

| Member | Purpose |
| :--- | :--- |
| `num` | The numerator as an MvPoly. |
| `den` | The denominator as an MvPoly, with no root and leading coefficient 1. Default is 1. |
| `is_zero()` | Whether the element is 0. |
| `operator==` | Comparison by value. |

## GeneratorKind enum enumerators

| Enumerator | Purpose |
| :--- | :--- |
| `symbol` | A symbol of the expression, or pi. When roots of a symbol x occur, x^(1/n), of which x is a power. |
| `function` | The value of a function that is not known. |
| `unit` | The imaginary unit i. |
| `root` | A positive root, with generator^degree = argument. When `circular`, exp(i a/degree) for an arctangent a, or the root of unity exp(i pi/n). |
| `exponential` | exp(argument); of i times an angle when `circular`. |
| `logarithm` | The logarithm of a positive argument, or of a prime number. |
| `arctangent` | The arctangent function. |
| `step` | A constant on each interval where arctangents are continuous. |

## TowerGenerator struct members

| Member | Purpose |
| :--- | :--- |
| `name` | The name of the generator. |
| `kind` | The kind, as a GeneratorKind. |
| `meaning` | The generator itself as an Expr. For a circular generator, the angle. |
| `argument` | The argument as a TowerElement. |
| `degree` | The degree of a root. 0 for non-roots. |
| `circular` | True for an exponential of i times an angle and for the root of unity. |
| `real` | False for a number of which nothing is known, such as asin(2). |

## SymbolInterval struct members

| Member | Purpose |
| :--- | :--- |
| `symbol` | The name of the symbol. |
| `lower` | The lower bound (not in the interval). |
| `upper` | The upper bound (not in the interval). |

## TowerReading struct members

| Member | Purpose |
| :--- | :--- |
| `generators` | The generators of the field. |
| `elements` | One element for each expression. |
| `signs_asked` | The number of signs that were filled with +1. |
| `possible` | Whether the expressions are defined anywhere. |
| `independent` | Whether non-root generators are proved to be independent, and roots have their claimed degree. |

## Functions

| Name | Purpose |
| :--- | :--- |
| `read_tower` | Read expressions into one field. |
| `tower_expression` | The real and imaginary parts of an element as expressions. |

## Errors

| Error | When |
| :--- | :--- |
| `division_by_zero` | A denominator is identically 0. |
| `domain_error` | An expression is defined nowhere, such as log(0) or log(-1 - x^2), when no sign is asked. |
| `not_implemented` | A double. The budget of terms is exceeded. For `tower_expression`: a generator that is not real. |

## Example

These lines are from the `dependences` and `equal elements` tests. `kinds` counts the generators in the order of `GeneratorKind`: "10001000" is one symbol and one exponential. So exp(x), exp(x/2) and exp(x/3) need a single exponential, exp(x/6).

```cpp
const auto check = [&](std::initializer_list<std::string_view> all, std::string_view want) {
    const std::string have = kinds(tower(all));
    t.expect(have == want, std::format("{} ...: {} for {}", *all.begin(), have, want));
};
check({"exp(x)", "exp(2*x)", "exp(-x)"}, "10001000");
check({"exp(x)", "exp(x/2)", "exp(x/3)"}, "10001000");
check({"log(x)", "log(x^2)", "log(1/x)"}, "10000100");
check({"sqrt(x)", "sqrt(4*x)", "x^(3/2)"}, "10000000");
t.with(tower({"exp(x/2)^2 + sin(x)", "exp(x) + 2*sin(x/2)*cos(x/2)", "exp(x)"}), "one form", [&](const TowerReading& r) {
    t.expect(r.elements.at(0) == r.elements.at(1) && !(r.elements.at(0) == r.elements.at(2)) && r.independent && r.signs_asked == 0, "equal, and not");
});
```

## See also

- [ball_evaluation.md](ball_evaluation.md)
- [zero_test.md](zero_test.md)
- [Documentation hub](../Index.md)
