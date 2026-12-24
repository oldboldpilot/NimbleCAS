// Implementation of nimblecas.cayley_dickson.quaternion.
// @author Olumuyiwa Oluwasanmi

module nimblecas.cayley_dickson.quaternion;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.quaternion;

namespace nimblecas {

namespace {

template <class S>
auto from_components(std::size_t steps, std::vector<S> c) -> Result<CayleyDickson<S>> {
    return CayleyDicksonAlgebra::standard(steps).and_then([&](const CayleyDicksonAlgebra& a) { return CayleyDickson<S>::make(a, std::move(c)); });
}

template <class S>
auto to_quaternion(const CayleyDickson<S>& x) -> Result<Quaternion<S>> {
    if (x.algebra().steps() != 2 || !x.algebra().is_standard()) {
        return make_error<Quaternion<S>>(MathError::domain_error);
    }
    const std::vector<S>& c = x.coefficients();
    return Quaternion<S>::make(c[0], c[1], c[2], c[3]);
}

}  // namespace

auto as_cayley_dickson(const Quaternion<BigRational>& q) -> Result<CayleyDickson<BigRational>> {
    return from_components<BigRational>(2, {q.components().begin(), q.components().end()});
}
auto as_cayley_dickson(const Quaternion<double>& q) -> Result<CayleyDickson<double>> {
    return from_components<double>(2, {q.components().begin(), q.components().end()});
}
auto as_cayley_dickson(const Octonion& x) -> Result<CayleyDickson<BigRational>> {
    return from_components<BigRational>(3, {x.coefficients().begin(), x.coefficients().end()});
}
auto as_quaternion(const CayleyDickson<BigRational>& x) -> Result<Quaternion<BigRational>> { return to_quaternion(x); }
auto as_quaternion(const CayleyDickson<double>& x) -> Result<Quaternion<double>> { return to_quaternion(x); }
auto as_octonion(const CayleyDickson<BigRational>& x) -> Result<Octonion> {
    if (x.algebra().steps() != 3 || !x.algebra().is_standard()) {
        return make_error<Octonion>(MathError::domain_error);
    }
    std::array<BigRational, 8> c;
    std::ranges::copy(x.coefficients(), c.begin());
    return Octonion::make(std::move(c));
}

}  // namespace nimblecas
