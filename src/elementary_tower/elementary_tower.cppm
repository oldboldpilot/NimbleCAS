// Expressions as elements of a field Q(t_1, ..., t_n) in which every relation between the generators is known.
// @author Olumuyiwa Oluwasanmi
//
// Each generator is transcendental over those before it, or a root of an element of their field. A new exponential, logarithm,
// arctangent or root is made from the old generators when it depends on them, and is a new generator otherwise. The test is the
// structure theorem of Risch (M. Bronstein, Symbolic Integration I, chapter 9): exp(v) and log(w) are algebraic over the field exactly
// when dv, or dw/w, is a combination with rational coefficients of the differentials dv_j of the exponentials and dw_j/w_j of the
// logarithms. That is a linear system over Q. A coefficient p/q refines the exponential to exp(v_j/q), so that exp(x) and
// exp(x/2), or the functions of an angle and of its half, belong to one generator.
//
// Circular functions are written by exp(i u) and hyperbolic ones by exp(u); inverse circular functions by atan. Values are real
// and an expression is read where it is defined: a logarithm has a positive argument, a root and a power with an exponent that is
// not a whole number a base that is not negative. Only a constant may be negative there: sqrt(-2) and log(-2) are the principal values.
//
// All rational multiples of pi share one root of unity exp(i pi/n), n up to 120 (a greater one is no known number), in which the roots of the primes dividing n are
// written by the sums of Gauss.
//
// The absolute value |s| that a root of s^2 gives is s or -s. Where neither the form of s nor the interval given decides, both are tried:
// a reading is made for a list of signs and says how many it asked for.

export module nimblecas.elementary_tower;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigrational;
import nimblecas.mvpoly;

export namespace nimblecas {

// num / den in the generators' names: den has no root in it and the leading coefficient 1, num is reduced, and no factor is common.
// So two elements are equal exactly when they are the same.
struct TowerElement {
    MvPoly num;
    MvPoly den = MvPoly::one();

    [[nodiscard]] auto is_zero() const -> bool { return num.is_zero(); }
    auto operator==(const TowerElement& other) const -> bool { return num == other.num && den == other.den; }
};

enum class GeneratorKind : std::uint8_t {
    symbol,      // of the expression, or pi; for a symbol x whose roots occur, x^(1/n) of which x is a power
    function,    // the value of a function that is not known here, for its argument
    unit,        // i
    root,        // positive, with generator^degree = argument; when `circular`, exp(i a/degree) for an arctangent a, or exp(i pi/n)
    exponential,  // exp(argument); of i times an angle when `circular`
    logarithm,   // of a positive argument, or of a prime number
    arctangent,
    step,        // constant on each interval on which the arctangents that it relates are continuous
};

struct TowerGenerator {
    std::string name;
    GeneratorKind kind{};
    Expr meaning{Expr::integer(0)};  // the generator; for a circular exponential the angle
    TowerElement argument;
    std::size_t degree = 0;  // of a root
    bool circular = false;
    bool real = true;  // false for a number of which nothing is known, such as asin(2)
};

// The variable lies between the two numbers, which are not in the interval.
struct SymbolInterval {
    std::string symbol;
    BigRational lower;
    BigRational upper;
};

struct TowerReading {
    std::vector<TowerGenerator> generators;
    std::vector<TowerElement> elements;  // one for each expression
    std::size_t signs_asked = 0;         // more than were given: the missing ones were taken as +1
    // False when the expressions are defined nowhere with these signs, as log(x^2 abs(x)/x) is for x < 0. Then there are no elements.
    bool possible = true;
    // Whether the generators that are no roots are proved to be algebraically independent, and the roots of the degree they claim. Not
    // so with a function that is not known, with several constants such as pi and log 2 of which that is an open question, and
    // with roots of roots.
    bool independent = false;
};

// Reads the expressions into one field. signs: for the absolute values in the order in which they turn up, true for -1. overflow is never
// returned for the size of a number; not_implemented for a double and when the terms exceed the
// budget; domain_error for an expression that is defined nowhere and asks for no sign, such as log(0) or log(-1 - x^2); division_by_zero.
[[nodiscard]] auto read_tower(std::span<const Expr> expressions, const std::vector<bool>& signs = {}, const std::optional<SymbolInterval>& interval = {}) -> Result<TowerReading>;

// The real part and the imaginary part of an element as expressions. not_implemented when it has a generator that is not real.
[[nodiscard]] auto tower_expression(const TowerReading& reading, const TowerElement& e) -> Result<std::pair<Expr, Expr>>;

}  // namespace nimblecas
