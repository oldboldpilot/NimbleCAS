// Mathieu functions of real order and real parameter q for a complex argument (DLMF 28.12), the second
// solutions fe_n and ge_n (28.5), the modified functions (28.20) and their joining factors (28.22).
// nimblecas.special has the real functions a_n, b_n, ce_n, se_n, Mc_n^(1) and Ms_n^(1) in double precision;
// here ce, se and the radial functions also take integer orders, since the other functions need them.
//
// Accuracy: within 4 units of the last place of the modulus of the result, near the zeros too. not_implemented
// where 512 bits do not reach: when sqrt|q| exp|Im z| (sqrt|q| exp|Re z| for the modified functions) exceeds
// about 120, for |order| > 300 or |q| > 10^5, for an order within about 1e-12 of an integer when the two
// solutions cannot be told apart, and for fe_n and ge_n when |a_n - b_n| is below about 2^-300.
//
// Errors: domain_error for an argument that is not finite, n < 0 (n < 1 for se, ge, Ms, Io, Ko), h <= 0, and a
// kind that is not 1, 2, 3 or 4; overflow above the range of double.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.mathieu_functions;

import std;
import nimblecas.core;

export namespace nimblecas {

// The eigenvalue lambda_nu(q) (28.12.1), a_n for nu = n = 0, 1, .. and b_n for nu = -n = -1, -2, ..
[[nodiscard]] auto mathieu_lambda(double nu, double q) -> Result<double>;

// me_nu(z, q) with the normalization 28.12.5, positive at z = 0 for nu not an integer; for integers 28.12.11:
// me_n = sqrt(2) ce_n and me_-n = -sqrt(2) i se_n (me_0 = sqrt(2) ce_0).
[[nodiscard]] auto mathieu_me(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>;
// ce_nu and se_nu (28.12.12, 28.12.13). For an integer n they are ce_n and se_n, which are not the limits.
[[nodiscard]] auto mathieu_ce_of_order(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_se_of_order(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>;
// The second solutions fe_n = C_n (z ce_n + f_n) and ge_n = S_n (z se_n + g_n) with the normalization 28.5.5.
// C_n and S_n have the sign with C_n f_n -> sin(n z) and S_n g_n -> cos(n z) for q -> 0 from the side of q.
[[nodiscard]] auto mathieu_fe(int n, double q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_ge(int n, double q, std::complex<double> z) -> Result<std::complex<double>>;

// Ce_nu(z) = ce_nu(iz), Se_nu(z) = -i se_nu(iz), Me_nu(z) = me_nu(-iz), Fe_n(z) = -i fe_n(iz) and
// Ge_n(z) = ge_n(iz) (28.20.3 to 28.20.7).
[[nodiscard]] auto mathieu_modified_ce(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_modified_se(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_modified_me(double nu, double q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_modified_fe(int n, double q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_modified_ge(int n, double q, std::complex<double> z) -> Result<std::complex<double>>;

// The radial functions of the kinds j = 1 to 4 for q = h^2, which behave as J, Y, H^(1) and H^(2) of
// 2 h cosh z: M_nu^(j) (28.20.9 to 28.20.12), and Mc_n^(j) = M_n^(j), Ms_n^(j) = (-1)^n M_-n^(j).
[[nodiscard]] auto mathieu_m(int kind, double nu, double h, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_mc(int kind, int n, double h, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_ms(int kind, int n, double h, std::complex<double> z) -> Result<std::complex<double>>;
// For q = -h^2, as I and K of 2 h cosh z (28.20.17 to 28.20.20).
[[nodiscard]] auto mathieu_ie(int n, double h, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_io(int n, double h, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_ke(int n, double h, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto mathieu_ko(int n, double h, std::complex<double> z) -> Result<std::complex<double>>;

// The joining factors g_(e,n), g_(o,n), f_(e,n) and f_(o,n) (28.22.5 to 28.22.10).
[[nodiscard]] auto mathieu_joining_ge(int n, double h) -> Result<double>;
[[nodiscard]] auto mathieu_joining_go(int n, double h) -> Result<double>;
[[nodiscard]] auto mathieu_joining_fe(int n, double h) -> Result<double>;
[[nodiscard]] auto mathieu_joining_fo(int n, double h) -> Result<double>;

// The same functions for complex q, or complex h with Re h > 0 and q = h^2. The eigenvalues are the branches of one function (DLMF
// 28.7): a_n and b_n are continued from q = 0 along the straight line to q, so that their cuts run outwards from the branch
// points, for a_0 and a_2 from q = +-1.4688 i. On a cut the value is that of the points with a smaller |arg q|. The functions follow
// their eigenvalue and keep the normalizations above, which hold without conjugates: int_0^(2 pi) ce_n^2 = pi. So they agree with
// those above for real q and h, and the value for the conjugate arguments is the conjugate.
//
// The signs are those by continuation from q = 0: ce_n -> cos(n z), se_n -> sin(n z), C_n f_n -> sin(n z) and S_n g_n -> cos(n z), and
// C_0 f_0 -> sin(2 z) for Re q >= 0, -sin(2 z) for Re q < 0.
//
// not_implemented also within about 1e-7 |q| of a branch point, where the functions have no normalization.
// The modified functions are Ce_nu(z) = ce_nu(iz) and so on, as above.
[[nodiscard]] auto complex_mathieu_lambda(double nu, std::complex<double> q) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_mathieu_me(double nu, std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_mathieu_ce(double nu, std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_mathieu_se(double nu, std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_mathieu_fe(int n, std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_mathieu_ge(int n, std::complex<double> q, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_mathieu_m(int kind, double nu, std::complex<double> h, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_mathieu_mc(int kind, int n, std::complex<double> h, std::complex<double> z) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_mathieu_ms(int kind, int n, std::complex<double> h, std::complex<double> z) -> Result<std::complex<double>>;

}  // namespace nimblecas
