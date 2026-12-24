// NimbleCAS differential forms / exterior calculus (ROADMAP 7).
// @author Olumuyiwa Oluwasanmi
//
// A DifferentialForm is a p-form over a fixed, ordered list of coordinate variable
// names `coords` (dimension n = coords.size()). It is stored sparsely as a map from
// the CANONICAL strictly-increasing index tuples (i_0 < i_1 < ... < i_{p-1}) in
// [0, n) to an exact symbolic Expr coefficient. General antisymmetry is DERIVED, not
// stored: querying an arbitrary index list canonicalises it (each transposition
// flips the sign, a repeated index makes the term identically zero), so only the
// n-choose-p basis components are ever materialised. Every coefficient is passed
// through nimblecas.simplify, so a form's stored components are simplified and any
// component that reduces to 0 is dropped (a form is zero iff its component map is
// empty). All arithmetic is EXACT symbolic — no floating point, no tolerance; the
// only failure channel is the railway (Result<T> / MathError, Rule 32).
//
// Provided operations:
//   * wedge                — graded-antisymmetric exterior product (degree p+q, the
//                            zero form when p+q > n). Sign = permutation parity of the
//                            merged index list; a shared index annihilates the term.
//   * exterior_derivative  — d raising a p-form to a (p+1)-form via nimblecas.diff:
//                            d(sum a_I dx^I) = sum_I sum_j (d a_I / d x_j) dx^j ^ dx^I.
//   * hodge_star           — metric Hodge dual. SCOPE / HONESTY BOUNDARY (below).
//   * interior_product     — contraction ι_V with a vector field V (degree p -> p-1).
//   * is_closed            — decides d w == 0 for coefficients that are rational functions
//                            with polynomial denominators after expansion; not_implemented
//                            where a nonzero-looking coefficient holds a function or a root.
//   * is_exact             — sound but INTENTIONALLY PARTIAL (see below).
//
// HODGE-STAR SCOPE (honesty boundary): hodge_star SOUNDLY supports ONLY the Euclidean
// / orthonormal metric, i.e. the identity matrix. hodge_star(w, metric) validates the
// supplied symbolic metric: if every entry simplifies exactly to the identity
// (metric[i][j] == 1 for i==j, 0 otherwise) it computes the exact Euclidean dual;
// for ANY other (e.g. general, curved, or even diagonal-non-unit) metric it returns
// MathError::not_implemented rather than emit a wrong dual. A general metric Hodge
// star needs sqrt(det g) and the inverse metric contracted against the Levi-Civita
// symbol; sqrt(det) is not representable soundly in the current simplifier's exact
// domain, so it is deliberately NOT faked here. Use hodge_star_euclidean(w) directly
// for the supported case. On the Euclidean metric the classical identities hold
// exactly: *(dx)=dy^dz, *(dx^dy)=dz, and **w = (-1)^{p(n-p)} w.
//
// IS_EXACT scope (honesty boundary): deciding whether a closed form is exact
// (w = d alpha) in general requires solving the coboundary equation / de Rham
// cohomology, which is not decided here. is_exact therefore returns Ok(true) ONLY for
// the identically-zero form (trivially exact) and MathError::not_implemented for every
// nonzero form — it NEVER returns a possibly-wrong true/false. Closedness (a necessary
// condition) is available via is_closed.
//
// Bounds / errors: mismatched coordinate lists between two forms, an index >= n, or an
// index-tuple whose length != the form's degree are MathError::domain_error. A degree
// p > n (or a wedge/derivative whose result degree exceeds n) is the zero form, not an
// error. Coefficient overflow inside a Rational step propagates as MathError::overflow
// from the underlying simplify/diff railway.

export module nimblecas.forms;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.expand;
import nimblecas.simplify;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// DifferentialForm — a p-form over an ordered coordinate list, stored as the
// canonical strictly-increasing basis components with exact symbolic coefficients.
// ---------------------------------------------------------------------------
class DifferentialForm {
public:
    // Map from a canonical strictly-increasing index tuple to its coefficient.
    using ComponentMap = std::map<std::vector<std::size_t>, Expr>;

    // 0-form (scalar field) over the given coordinates.
    [[nodiscard]] static auto scalar(std::vector<std::string> coords, Expr value)
        -> Result<DifferentialForm>;

    // The identically-zero p-form (empty component map).
    [[nodiscard]] static auto zero(std::vector<std::string> coords, std::size_t degree)
        -> DifferentialForm;

    // Single basis component: coeff * dx_{indices[0]} ^ ... ^ dx_{indices.back()}.
    // The indices need not be sorted (antisymmetry supplies the sign) and a repeated
    // index yields the zero form. Out-of-range index -> domain_error.
    [[nodiscard]] static auto basis(std::vector<std::string> coords,
                                    std::vector<std::size_t> indices, Expr coeff)
        -> Result<DifferentialForm>;

    // General builder from a list of {index-tuple, coefficient} terms. Each tuple is
    // canonicalised (signed) and like tuples are summed; coefficients are simplified
    // and zero components dropped. Every tuple must have length == degree and indices
    // in [0, n); otherwise domain_error. Repeated indices in a tuple drop that term.
    [[nodiscard]] static auto from_components(
        std::vector<std::string> coords, std::size_t degree,
        const std::vector<std::pair<std::vector<std::size_t>, Expr>>& terms)
        -> Result<DifferentialForm>;

    [[nodiscard]] constexpr auto dimension() const noexcept -> std::size_t { return coords_.size(); }
    [[nodiscard]] constexpr auto degree() const noexcept -> std::size_t { return degree_; }
    [[nodiscard]] constexpr auto coordinates() const noexcept -> const std::vector<std::string>& {
        return coords_;
    }
    [[nodiscard]] constexpr auto components() const noexcept -> const ComponentMap& { return components_; }
    [[nodiscard]] constexpr auto is_zero() const noexcept -> bool { return components_.empty(); }

    // Coefficient of an arbitrary (possibly unsorted / repeated) index tuple, with the
    // antisymmetry sign applied. A repeated index or an absent component gives 0.
    // Wrong-length tuple or an index >= n is domain_error.
    [[nodiscard]] auto component(const std::vector<std::size_t>& indices) const -> Result<Expr>;

    [[nodiscard]] auto to_string() const -> std::string;

private:
    constexpr DifferentialForm(std::vector<std::string> coords, std::size_t degree, ComponentMap comps)
        : coords_(std::move(coords)), degree_(degree), components_(std::move(comps)) {}

    std::vector<std::string> coords_;
    std::size_t degree_{0};
    ComponentMap components_;
};

// Structural equality: same coordinates, same degree, and structurally-equal
// (already-simplified) components.
[[nodiscard]] auto operator==(const DifferentialForm& lhs, const DifferentialForm& rhs) -> bool;

// Exterior (wedge) product a ^ b. Requires identical coordinate lists (else
// domain_error). Degree p+q; the zero form when p+q > n. Graded-antisymmetric.
[[nodiscard]] auto wedge(const DifferentialForm& a, const DifferentialForm& b)
    -> Result<DifferentialForm>;

// Exterior derivative d, raising a p-form to a (p+1)-form (the zero form when p == n).
[[nodiscard]] auto exterior_derivative(const DifferentialForm& w) -> Result<DifferentialForm>;

// Euclidean / orthonormal Hodge dual (the supported metric — see file header). Maps a
// p-form to an (n-p)-form with the Levi-Civita sign of the (I, complement) split.
[[nodiscard]] auto hodge_star_euclidean(const DifferentialForm& w) -> Result<DifferentialForm>;

// Metric Hodge dual. SOUND ONLY for the identity metric: validates that `metric` is an
// n-by-n symbolic matrix that simplifies exactly to the identity, then delegates to
// hodge_star_euclidean; any other metric returns MathError::not_implemented (never a
// wrong dual). A wrong-sized metric is domain_error.
[[nodiscard]] auto hodge_star(const DifferentialForm& w,
                              const std::vector<std::vector<Expr>>& metric)
    -> Result<DifferentialForm>;

// Interior product (contraction) ι_V with a vector field V = (V^0, ..., V^{n-1}),
// lowering a p-form to a (p-1)-form. A 0-form contracts to the zero scalar. Requires
// field.size() == n (else domain_error).
[[nodiscard]] auto interior_product(const DifferentialForm& w, const std::vector<Expr>& field)
    -> Result<DifferentialForm>;

// True iff d w == 0 (sound and total).
[[nodiscard]] auto is_closed(const DifferentialForm& w) -> Result<bool>;

// Sound but partial (see file header): Ok(true) only for the zero form, otherwise
// MathError::not_implemented. Never returns a possibly-wrong verdict.
[[nodiscard]] auto is_exact(const DifferentialForm& w) -> Result<bool>;

}  // namespace nimblecas
