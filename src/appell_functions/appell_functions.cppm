// The hypergeometric functions of two variables F1 to F4 of Appell (DLMF 16.13 to 16.16), with complex parameters
// and variables: the double series, and the transformations 16.16.5 to 16.16.10 that lead to them.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too. not_implemented where
// the number r of every series is above 0.9, where its terms fall like r^n, or 512 bits do not reach:
//   F1: max(|u|, |v|) for (u, v) = (x, y), (x/(x-1), y/(y-1)), (x/(x-1), (y-x)/(1-x)), (x, (x-y)/(1-y)) and the last
//       two with x and y exchanged;
//   F2: |u| + |v| for (x, y), (x, y)/(1-x), (x, y)/(1-y) and (x, y)/(1-x-y);
//   F3: max(|x|, |y|);
//   F4: (|u|^(1/2) + |v|^(1/2))^2 for (x, y), (x/y, 1/y) and (1/x, y/x), the second only when y and the third
//       only when x is not a positive number: the cuts of the powers of -y and -x are there.
// When a variable is 0, or x = y in F1, the function is 2F1, which has its values everywhere.
// A series that ends, as for a = -n, is summed for every x and y.
//
// Errors: domain_error for an argument that is not finite and a lower parameter 0, -1, ..; overflow above the range
// of double.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.appell_functions;

import std;
import nimblecas.core;

export namespace nimblecas {

// sum (a)_(m+n) (b)_m (b2)_n / ((c)_(m+n) m! n!) x^m y^n
[[nodiscard]] auto appell_f1(std::complex<double> a, std::complex<double> b, std::complex<double> b2, std::complex<double> c, std::complex<double> x, std::complex<double> y)
    -> Result<std::complex<double>>;
// sum (a)_(m+n) (b)_m (b2)_n / ((c)_m (c2)_n m! n!) x^m y^n
[[nodiscard]] auto appell_f2(std::complex<double> a, std::complex<double> b, std::complex<double> b2, std::complex<double> c, std::complex<double> c2, std::complex<double> x,
                             std::complex<double> y) -> Result<std::complex<double>>;
// sum (a)_m (a2)_n (b)_m (b2)_n / ((c)_(m+n) m! n!) x^m y^n
[[nodiscard]] auto appell_f3(std::complex<double> a, std::complex<double> a2, std::complex<double> b, std::complex<double> b2, std::complex<double> c, std::complex<double> x,
                             std::complex<double> y) -> Result<std::complex<double>>;
// sum (a)_(m+n) (b)_(m+n) / ((c)_m (c2)_n m! n!) x^m y^n
[[nodiscard]] auto appell_f4(std::complex<double> a, std::complex<double> b, std::complex<double> c, std::complex<double> c2, std::complex<double> x, std::complex<double> y)
    -> Result<std::complex<double>>;

}  // namespace nimblecas
