# nimblecas.free_green

Green functions of partial differential equations in all of space (1 to 100 dimensions). The functions are in `nimblecas::green`.

## Convention

L G = delta at the origin, and at the time 0 with G = 0 before, for the L that is written at each function: -Delta, not Delta. Books with Delta G = delta have the other sign, and those with a factor 4 pi have G without 1 / (4 pi). Waves are outgoing for the time factor exp(-i w t): the operator -Delta - k^2 is -Delta + sigma with sigma = -k^2 and gives exp(i k r) / (4 pi r) in three dimensions.

A kernel depends on r = |x - s| only, unless vectors are given. For every operator that is a function of Delta the kernels of n and n + 2 dimensions are bound by dG_n / dr = -2 pi r G_(n+2), which gives all gradients.

### Static kernels

| Name | Purpose | Operator L |
| :--- | :--- | :--- |
| `laplace_free` | Green function for -Delta: -r / 2, -log(r) / (2 pi), 1 / (4 pi r), .... | -Delta |
| `helmholtz_free` | Green function for -Delta + sigma where sigma is a spectral parameter. | -Delta + sigma |
| `resolvent_power_free` | Green function for (-Delta + sigma)^power where sigma > 0 and power > 0, the covariance of Matern. | (-Delta + sigma)^power |
| `riesz_free` | Green function for (-Delta)^(alpha/2) where 0 < alpha < n, the potential of Riesz. | (-Delta)^(alpha/2) |
| `biharmonic_free` | Green function for Delta^2: r^3 / 12, r^2 log(r) / (8 pi), -r / (8 pi), -log(r) / (8 pi^2), .... | Delta^2 |

### Time-dependent

| Name | Purpose | Operator L |
| :--- | :--- | :--- |
| `heat_free` | Green function for d/dt - D Delta where D > 0 is diffusivity. | d/dt - D Delta |
| `schroedinger_free` | Green function for d/dt - i a Delta where a = hbar / (2 m), for t > 0; for t < 0 the conjugate. | d/dt - i a Delta |

### Waves and sources

| Name | Purpose | Operator L |
| :--- | :--- | :--- |
| `WaveMedium` | Parameters for wave equations: `speed` (> 0), `damping` (>= 0), and `mass` (wave number squared, any sign). The operator is (1/c^2) d^2/dt^2 + damping d/dt - Delta + mass. | (1/c^2) d^2/dt^2 + damping d/dt - Delta + mass |
| `RetardedValue` | The Green function value: `shell` (the delta function part at t = r / c) and `inside` (zero for r > c t). | n/a |
| `wave_free` | Green function for the wave equation with speed, damping, and mass. | From WaveMedium |
| `wave_of_source` | The field at distance r and time t of a source q(t) at the origin, computed by quadrature. | From WaveMedium |

### Anisotropic and advection

| Name | Purpose | Operator L |
| :--- | :--- | :--- |
| `advection_free` | Green function for -D Delta u + v . grad u + sigma u with constant velocity v. The size of x is the dimension. | -D Delta u + v . grad u + sigma u |
| `anisotropic_free` | Green function for -div(A grad u) + sigma u for a symmetric positive definite A. | -div(A grad u) + sigma u |

## Signatures

The declarations from `src/free_green/free_green.cppm`, in the namespace `nimblecas::green`.

```cpp declaration
auto laplace_free(int dimension, double r) -> Result<double>;
auto helmholtz_free(int dimension, std::complex<double> sigma, double r) -> Result<std::complex<double>>;
auto resolvent_power_free(int dimension, double power, double sigma, double r) -> Result<double>;
auto riesz_free(int dimension, double alpha, double r) -> Result<double>;
auto biharmonic_free(int dimension, double r) -> Result<double>;
auto heat_free(int dimension, double diffusivity, double t, double r) -> Result<double>;
auto schroedinger_free(int dimension, double a, double t, double r) -> Result<std::complex<double>>;
struct WaveMedium {
    double speed = 1.0;
    double damping = 0.0;
    double mass = 0.0;
};
struct RetardedValue {
    double shell = 0.0;
    double inside = 0.0;
};
auto wave_free(int dimension, const WaveMedium& medium, double t, double r) -> Result<RetardedValue>;
auto wave_of_source(int dimension, const WaveMedium& medium, const std::function<double(double)>& q, double t, double r) -> Result<double>;
auto advection_free(double diffusivity, std::span<const double> velocity, double sigma, std::span<const double> x) -> Result<double>;
auto anisotropic_free(const RealMatrix& a, std::complex<double> sigma, std::span<const double> x) -> Result<std::complex<double>>;
```

## Limits

- 1 to 100 dimensions; `wave_free` and `wave_of_source` 1 to 3.
- At r = 0 only the kernels that are finite there have a value: `laplace_free` and `helmholtz_free` in one dimension, `biharmonic_free` up to three, `resolvent_power_free` for 2 power > n.
- For sigma = 0 `helmholtz_free` is `laplace_free`, which in one and two dimensions does not fall at infinity.
- In the plane one may add a multiple of r^2 to `biharmonic_free`.
- `wave_of_source` takes a source that has been 0 before t = 0, and integrates by adaptive quadrature.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Arguments outside the stated range or not finite, r = 0 where the kernel is infinite, sizes that do not agree, a matrix that is not symmetric and positive definite. |
| `overflow` | A value beyond `double`. |
| `not_implemented` | The functions of Bessel lose their digits. |
| `not_converged` | `wave_of_source`: the quadrature does not reach its tolerance. |

## Example

The line below is from `static kernels` in `tests/free_green_tests.cpp`. It checks the Laplace kernel in several dimensions.

```cpp
constexpr double kPi = std::numbers::pi;
auto near(const Result<double>& got, double want, double error = 2e-15) -> bool { return got.transform([&](double v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }

t.expect(near(laplace_free(1, 3), -1.5) && near(laplace_free(2, 2), -std::log(2) / (2 * kPi)) && near(laplace_free(3, 2), 1 / (8 * kPi)) && near(laplace_free(4, 2), 1 / (16 * kPi * kPi)) && near(laplace_free(5, 1), 1 / (8 * kPi * kPi)), "Laplace");
```

## See also

- [singular_green.md](singular_green.md)
- [tensor_green.md](tensor_green.md)
- [product_green.md](product_green.md)
- [round_green.md](round_green.md)
- [pde_analysis.md](pde_analysis.md)
- [Documentation hub](../Index.md)
