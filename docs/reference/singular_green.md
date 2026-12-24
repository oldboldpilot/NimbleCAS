# nimblecas.singular_green

Green functions of second-order equations with infinite or singular ends, computed by special functions. The functions are in `nimblecas::green`.

## Convention

L G(x, s) = delta(x - s) with L = -(p u')' + q u as it is written at each function, so that p G' jumps by -1. For a spectral parameter above the lower end of a continuous spectrum the solution is the outgoing one for the time factor exp(-i w t), the limit from energies with a small positive imaginary part.

### Line

| Name | Purpose | Operator L |
| :--- | :--- | :--- |
| `airy_green` | Green function for -u'' + x u on the line, outgoing to the left. | -u'' + x u |
| `oscillator_green` | Green function for -u'' + (x^2 / 4 + a) u on the line. | -u'' + (x^2 / 4 + a) u |

### Bounded interval

| Name | Purpose | Operator L |
| :--- | :--- | :--- |
| `legendre_green` | Green function on (-1, 1), bounded, for -((1 - x^2) u')' + m^2 / (1 - x^2) u - nu (nu + 1) u. | -((1 - x^2) u')' + m^2 / (1 - x^2) u - nu (nu + 1) u |
| `legendre_zero_green` | The generalized form for nu = m = 0 with mean 0. | L G = delta(x - s) - 1/2 |

### Radial

| Name | Purpose |
| :--- | :--- |
| `RadialEnd` | Boundary condition: `value` (u) and `slope` (u'). |
| `RadialProblem` | A radial PDE setup with `dimension` (1 to 100), `angular` (l, the angular number), `sigma` (spectral parameter, -k^2 for waves), `inner` and `outer` boundaries, and `at_inner` and `at_outer` boundary conditions. |
| `radial_green` | Green function for the radial PDE -(1 / r^(n-1)) (r^(n-1) u')' + (l (l + n - 2) / r^2 + sigma) u = delta(r - s) / s^(n-1). `source_derivative` = 0 gives the value; 1 gives the derivative in s from the side opposite r. |
| `radial_reflection` | The contribution from boundary conditions: smooth at r = s, without cancellation. |
| `radial_reflections` | The reflections for angular numbers l, l + 1, ..., l + count - 1 at once by recurrences in double precision. `count` from 1 to 10000. |
| `radial_carriers` | Solutions of the equation without a source that are 1 at one end and obey the condition at the other, for as many angular numbers. `from_outer` = true means 1 at the outer end; false means 1 at the inner end. |

## Signatures

The declarations from `src/singular_green/singular_green.cppm`, in the namespace `nimblecas::green`.

```cpp declaration
auto airy_green(double x, double s) -> Result<std::complex<double>>;
auto oscillator_green(std::complex<double> a, double x, double s) -> Result<std::complex<double>>;
auto legendre_green(std::complex<double> nu, double m, double x, double s) -> Result<std::complex<double>>;
auto legendre_zero_green(double x, double s) -> Result<double>;
struct RadialEnd {
    double value = 1.0;
    double slope = 0.0;
};
struct RadialProblem {
    int dimension = 2;
    double angular = 0.0;
    std::complex<double> sigma;
    double inner = 0.0;
    double outer = std::numeric_limits<double>::infinity();
    RadialEnd at_inner;
    RadialEnd at_outer;
};
auto radial_green(const RadialProblem& problem, double r, double s, int source_derivative = 0) -> Result<std::complex<double>>;
auto radial_reflection(const RadialProblem& problem, double r, double s, int source_derivative = 0) -> Result<std::complex<double>>;
auto radial_reflections(const RadialProblem& problem, double r, double s, std::size_t count) -> Result<std::vector<std::complex<double>>>;
auto radial_carriers(const RadialProblem& problem, double r, bool from_outer, std::size_t count) -> Result<std::vector<std::complex<double>>>;
```

## Limits

- The products are formed in 512-bit arithmetic with error bounds: a value has a relative error of a few units of 2^-53. `radial_reflections` and `radial_carriers` work in double precision with about 1e-12, which grows with \|k r\|.
- For sigma = 0 and l = 0 nothing decays in one and two dimensions: without ends the outer solution is -r or -log r, and outside of an inner end it is the bounded one, a constant.
- `radial_reflections` and `radial_carriers` take 1 to 10000 angular numbers and \|k r\| up to 100000.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Arguments outside the stated range or not finite, and eigenvalues, where there is no Green function: a = -1/2, -3/2, .. for the oscillator, nu = m, m + 1, .. for the operator of Legendre. `radial_carriers`: an end that is 0 or infinite. |
| `overflow` | A value beyond `double`. |
| `not_implemented` | Fewer than 56 bits are certain, as for parameters of many hundreds; \|k r\| above 100000 in the recurrences. |

## Example

The line below is from `line` in `tests/singular_green_tests.cpp`. It checks the Airy Green function for a pair of values (x, s) and its symmetry.

```cpp
using Z = std::complex<double>;

auto near(const Result<Z>& got, Z want, double error = 1e-14) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }

t.expect(near(airy_green(1, -2), {-0.17524247847101908313, 0.096655811786944305991}) && near(airy_green(-2, 1), {-0.17524247847101908313, 0.096655811786944305991}), "Airy");
```

## See also

- [exact_green.md](exact_green.md)
- [free_green.md](free_green.md)
- [round_green.md](round_green.md)
- [Documentation hub](../Index.md)
