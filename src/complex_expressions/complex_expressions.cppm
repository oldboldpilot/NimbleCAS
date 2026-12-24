// Expressions of a complex variable: values, real and imaginary parts, the Cauchy-Riemann test,
// harmonic functions and their conjugates.
// @author Olumuyiwa Oluwasanmi
//
// In an expression here the symbol i is the imaginary unit, and pi and e are the constants. Every
// multivalued function takes its principal value, with the argument in (-pi, pi]. On the cuts, asin,
// acos and atanh have their limits from above, atan and asinh those from the right: asin(2) has the
// imaginary part ln(2 + sqrt(3)), where other programs give the opposite sign. The one-argument
// functions conj, re, im, arg and abs are understood besides the elementary ones.
//
// The symbolic results hold wherever they are defined. Off the principal cut the argument of
// u + i v is 2 atan(v / (sqrt(u^2 + v^2) + u)), which is 0/0 on the cut itself, so the parts of
// ln z and of the powers of z have no value there.

export module nimblecas.complex_expressions;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.tensor_algebra.zero;

export namespace nimblecas {

using ComplexBindings = std::map<std::string, std::complex<double>, std::less<>>;

// The value in double precision. A binding of i, pi or e replaces the constant. domain_error for a
// symbol without a value, a function that is not known, a pole, or a value that is not finite.
[[nodiscard]] auto eval_complex(const Expr& e, const ComplexBindings& bindings) -> Result<std::complex<double>>;

struct ComplexParts {
    Expr re;
    Expr im;
};

// The parts of e with the symbol z replaced by x + i y. Every other symbol stands for a real number.
// not_implemented where the sign of a real quantity decides the branch and is not known: sqrt(a) or
// ln(a) for a real symbol a, asin(a); a function of a complex argument that is not elementary; and an
// expression above about 2500 nodes. division_by_zero at a pole. domain_error when z is empty, i, or one
// of x and y.
[[nodiscard]] auto complex_parts(const Expr& e, std::string_view z, std::string_view x, std::string_view y)
    -> Result<ComplexParts>;
// The same for an expression whose symbols are all real.
[[nodiscard]] auto complex_parts(const Expr& e) -> Result<ComplexParts>;

// re + i im, for an expression whose symbols are all real: one form for every way to write a constant
// like 1/(1 + i) or exp(i pi/4). The form is exact, but its value in double precision can lose all digits
// where the value of e does not: asin(w) for |w| above about 1e4 becomes the logarithm of a small difference.
[[nodiscard]] auto cartesian_form(const Expr& e) -> Result<Expr>;

// An equal form of an expression that is real for real values of its symbols: radicals of rational
// numbers in one form, and 0 when that is proved. Expressions of more than 2500 nodes are not_implemented.
[[nodiscard]] auto real_form(const Expr& e) -> Result<Expr>;

// Is e = 0 for all real values of its symbols? See prove_zero, which decides for the two parts;
// undecided when these are large.
[[nodiscard]] auto prove_complex_zero(const Expr& e) -> Result<Proof>;

// Whether u + i v has a complex derivative as a function of x + i y: u_x = v_y and u_y = -v_x. A
// proof in either sense, or undecided. The differences are u_x - v_y and u_y + v_x.
struct CauchyRiemann {
    Proof holds;
    Expr first;
    Expr second;
};
[[nodiscard]] auto cauchy_riemann(const Expr& u, const Expr& v, std::string_view x, std::string_view y)
    -> Result<CauchyRiemann>;
// The same for an expression in z, which may use conj, re, im and abs.
[[nodiscard]] auto is_holomorphic(const Expr& f, std::string_view z) -> Result<Proof>;

// u_xx + u_yy = 0?
[[nodiscard]] auto is_harmonic(const Expr& u, std::string_view x, std::string_view y) -> Result<Proof>;

// v with u + i v holomorphic, fixed up to a constant. domain_error when u is not harmonic,
// not_implemented when that is not decided or an integral is not found. The Cauchy-Riemann equations
// are proved for the result.
[[nodiscard]] auto harmonic_conjugate(const Expr& u, std::string_view x, std::string_view y) -> Result<Expr>;

// f(z) with real part u, by the method of Milne-Thomson, fixed up to an imaginary constant. The real
// part of the result is proved to be u. The errors are those of harmonic_conjugate.
[[nodiscard]] auto holomorphic_completion(const Expr& u, std::string_view x, std::string_view y, std::string_view z)
    -> Result<Expr>;

}  // namespace nimblecas
