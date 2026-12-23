/***************************************************************************
 *            set/support_function_set.hpp
 *
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Set.
 *
 *  Ariadne Set is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Set is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Set. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file set/support_function_set.hpp
 *  @brief Exact and validated compact convex sets represented by directional support.
 */

#ifndef ARIADNE_SUPPORT_FUNCTION_SET_HPP
#define ARIADNE_SUPPORT_FUNCTION_SET_HPP

#include <functional>
#include <limits>
#include <memory>
#include <ostream>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "geometry/affine_remainder.hpp"
#include "geometry/set_interface.hpp"
#include "set/affine_set.hpp"
#include "set/polytope.hpp"
#include "set/zonotope.hpp"

namespace Ariadne {

/** @brief Upper estimates for recursive evaluator traversal per directional query.
 *  Depth and visits count evaluator invocations, including exact-to-validated
 *  conversion. An empty set has zero of both. Counts saturate at SizeType max.
 *  They do not measure storage bytes, arithmetic bit complexity or LP work.
 */
struct SupportEvaluationComplexity {
    SizeType depth;
    SizeType node_visits;
};

namespace Detail {

/** @brief Saturating addition for evaluator traversal estimates. */
inline SizeType support_complexity_add(SizeType a, SizeType b) {
    const SizeType limit = std::numeric_limits<SizeType>::max();
    return b > limit - a ? limit : a + b;
}

/** @brief Add one evaluator above one or two child evaluations. */
inline SupportEvaluationComplexity support_composite_complexity(
    SupportEvaluationComplexity a, SupportEvaluationComplexity b = {0u, 0u}) {
    return {support_complexity_add(1u, a.depth > b.depth ? a.depth : b.depth),
            support_complexity_add(1u, support_complexity_add(a.node_visits, b.node_visits))};
}

/** @brief Numerical policy for validated support evaluation with outward rounding. */
template<class X>
struct SupportArithmetic {
    using Raw = typename X::RawType;
    using PR = typename Raw::PrecisionType;
    using Result = FloatUpperBound<PR>;
    using NativeLeaf = AffineRemainder<PR>;
    using NativeBox = typename NativeLeaf::BoxType;
    static constexpr bool exact = false;

    static Raw zero(const NativeLeaf& leaf) { return Raw(0u, leaf.precision()); }
    static Raw one(const Raw& z) { return Raw(1u, z.precision()); }
    static Raw negative_infinity(const Raw& z) { return neg(Raw::inf(z.precision())); }

    static void check_point(const Raw& x, const Raw& z) {
        ARIADNE_PRECONDITION(x.precision() == z.precision() && is_finite(x));
    }

    static void check_scalar(const X& x, const Raw& z) {
        ARIADNE_PRECONDITION(x.precision() == z.precision());
        checked(x);
    }

    static Raw checked(const X& x) {
        if (!is_finite(x.lower_raw()) || !is_finite(x.upper_raw()) ||
            x.lower_raw() > x.upper_raw()) {
            throw std::overflow_error("SupportFunctionSet: nonfinite enclosure");
        }
        return x.upper_raw();
    }

    static typename NativeBox::IntervalType interval(const Raw& lower, const Raw& upper) {
        const X enclosure(lower, upper);
        checked(enclosure);
        return make_interval(enclosure);
    }

    static Raw lower(const typename NativeBox::IntervalType& i) { return i.lower_bound().raw(); }
    static Raw upper(const typename NativeBox::IntervalType& i) { return i.upper_bound().raw(); }
    static Raw leaf_support(const NativeLeaf& leaf, const Vector<Raw>& d) {
        return leaf.support(d).raw();
    }
};

/** @brief Exact rational arithmetic policy; no directed rounding or numerical inflation. */
template<>
struct SupportArithmetic<Rational> {
    using Raw = Rational;
    using Result = Rational;
    using NativeLeaf = RationalVertexPolytope;
    using NativeBox = RationalBox;
    static constexpr bool exact = true;

    static Raw zero(const NativeLeaf&) { return Raw(0); }
    static Raw one(const Raw&) { return Raw(1); }
    static Raw negative_infinity(const Raw&) { return neg(Raw::inf()); }

    static void check_point(const Raw& x, const Raw&) {
        ARIADNE_PRECONDITION(is_finite(x));
    }

    static void check_scalar(const Raw& x, const Raw& z) { check_point(x, z); }

    static Raw checked(const Raw& x) {
        if (!is_finite(x)) {
            throw std::overflow_error("SupportFunctionSet: nonfinite rational");
        }
        return x;
    }

    static RationalInterval interval(const Raw& lower, const Raw& upper) {
        ARIADNE_PRECONDITION(is_finite(lower) && is_finite(upper) && lower <= upper);
        return RationalInterval(lower, upper);
    }

    static Raw lower(const RationalInterval& i) { return i.lower_bound(); }
    static Raw upper(const RationalInterval& i) { return i.upper_bound(); }

    static Raw leaf_support(const NativeLeaf& leaf, const Vector<Raw>& d) {
        // A linear functional attains its maximum at a generating vertex.
        Raw result = dot(d, leaf.vertex(0u).vector());
        for (SizeType i = 1u; i != leaf.number_of_vertices(); ++i) {
            const Raw candidate = dot(d, leaf.vertex(i).vector());
            if (result < candidate) {
                result = candidate;
            }
        }
        return result;
    }
};

} // namespace Detail

template<class X>
class SupportFunctionSet;
template<class X>
SupportFunctionSet<X> minkowski_sum(const SupportFunctionSet<X>&, const SupportFunctionSet<X>&);
template<class X>
SupportFunctionSet<X> convex_hull(const SupportFunctionSet<X>&, const SupportFunctionSet<X>&);
template<class X>
SupportFunctionSet<X> translate(const SupportFunctionSet<X>&, const Vector<typename SupportFunctionSet<X>::Raw>&);
template<class X>
SupportFunctionSet<X> linear_image(const Matrix<X>&, const SupportFunctionSet<X>&);

/** @brief Compact convex set with exact or certified upper support.
 *
 *  X is Rational, FloatDPBounds or FloatMPBounds. The mathematical set is
 *  defined by the originating leaf and geometric operations. Rational support
 *  is exact; validated support is a finite outward upper bound for nonempty
 *  sets. A known empty set has support -infinity in every direction,
 *  including zero. A validated affine-constrained leaf may have unknown
 *  emptiness; its upper evidence remains valid even when it is empty.
 *  Copies own
 *  immutable shared evaluators. Arbitrary point directions are supported.
 *  Native coordinate bounds retain the arithmetic type; the existing
 *  Euclidean compact-set interface exposes a DP outer box.
 */
template<class X>
class SupportFunctionSet : public ValidatedEuclideanCompactSetInterface {
    static_assert(std::is_same_v<X, Rational> || std::is_same_v<X, FloatDPBounds> ||
                  std::is_same_v<X, FloatMPBounds>);
    using Arithmetic = Detail::SupportArithmetic<X>;

  public:
    using Raw = typename Arithmetic::Raw;
    using Bounds = X;
    using Upper = typename Arithmetic::Result;
    using NativeLeaf = typename Arithmetic::NativeLeaf;
    using NativeBox = typename Arithmetic::NativeBox;

    /** @brief Own a native validated affine remainder, preserving its coordinate enclosure. */
    explicit SupportFunctionSet(const NativeLeaf& leaf)
        requires(!Arithmetic::exact)
        : _zero(Arithmetic::zero(leaf)),
          _evaluate(std::make_shared<const Evaluator>(
              [leaf](const Vector<Raw>& d) { return Arithmetic::leaf_support(leaf, d); })),
          _box(leaf.bounding_box()) {
        ARIADNE_PRECONDITION(leaf.dimension() != 0u);
    }

    /** @brief Own a nonempty finite rational vertex polytope. */
    explicit SupportFunctionSet(const NativeLeaf& leaf)
        requires(Arithmetic::exact)
        : SupportFunctionSet(leaf.dimension(), checked_polytope(leaf),
                             [leaf](const Vector<Raw>& d) { return Arithmetic::leaf_support(leaf, d); }) {}

    /** @brief Construct from a finite nonempty rational box without rounding. */
    explicit SupportFunctionSet(const RationalBox& box)
        requires(Arithmetic::exact)
        : SupportFunctionSet(box.dimension(), checked_rational_box(box),
                             [box](const Vector<Raw>& d) {
                                 return Detail::rational_box_support(box, d);
                             }) {}

    /** @brief Construct from an exact floating-point box at an explicit precision. */
    template<class PR>
    SupportFunctionSet(const ExactBoxType& box, PR precision)
        requires(std::is_same_v<X, FloatBounds<PR>>)
        : SupportFunctionSet(AffineRemainder<PR>::from_box(box, precision)) {}

    /** @brief Construct from an exact box at double precision. */
    explicit SupportFunctionSet(const ExactBoxType& box)
        requires(std::is_same_v<X, FloatDPBounds>)
        : SupportFunctionSet(box, dp) {}

    /** @brief Adapt an exact rational set by rounding its exact support outward on demand. */
    template<class PR>
    SupportFunctionSet(const SupportFunctionSet<Rational>& source, PR precision)
        requires(std::is_same_v<X, FloatBounds<PR>>);

    /** @brief Adapt a rational polytope directly, retaining exact directional evaluation. */
    template<class PR>
    SupportFunctionSet(const RationalVertexPolytope& polytope, PR precision)
        requires(std::is_same_v<X, FloatBounds<PR>>)
        : SupportFunctionSet(SupportFunctionSet<Rational>(polytope), precision) {}

    /** @brief Own a rational zonotope without enumerating its vertices. */
    explicit SupportFunctionSet(const Zonotope<X>& set)
        requires(Arithmetic::exact)
        : SupportFunctionSet(set.dimension(), set.centre().zero_element(),
                             [set](const Vector<Raw>& d) { return set.support(d); }) {}

    /** @brief Own a validated zonotope's existing native generator representation. */
    explicit SupportFunctionSet(const Zonotope<X>& set)
        requires(!Arithmetic::exact)
        : SupportFunctionSet(set.affine_remainder()) {}

    /** @brief Construct a known empty rational set in the given positive dimension. */
    static SupportFunctionSet empty_set(DimensionType n)
        requires(Arithmetic::exact)
    {
        return SupportFunctionSet(n, Raw(0), Evaluator{});
    }

    /** @brief Construct a known empty validated set at the requested precision. */
    template<class PR>
    static SupportFunctionSet empty_set(DimensionType n, PR precision)
        requires(std::is_same_v<X, FloatBounds<PR>>)
    {
        return SupportFunctionSet(n, Raw(0u, precision), Evaluator{});
    }

    /** @brief Construct a known empty set at double precision. */
    static SupportFunctionSet empty_set(DimensionType n)
        requires(std::is_same_v<X, FloatDPBounds>)
    {
        return empty_set(n, dp);
    }

    /** @brief Adapt the closed convex hull of a validated affine-constrained image.
     *
     *  Use its existing certified directional kernel, with the original
     *  coordinate enclosure as a finite fallback. For MP directions the
     *  DP query is corrected using exact rational direction differences
     *  and coordinate radii; the source itself remains double precision.
     *  Only independently certified emptiness produces the empty state.
     */
    template<class PR>
    static SupportFunctionSet from_affine_constrained_image(
        const ValidatedAffineConstrainedImageSet& source, PR precision,
        bool attempt_simplex = true)
        requires(std::is_same_v<X, FloatBounds<PR>>)
    {
        const SizeType n = source.dimension();
        ARIADNE_PRECONDITION(n != 0u);
        const auto domain = source.domain();
        for (SizeType i = 0u; i != domain.dimension(); ++i) {
            const auto& lo = domain[i].lower_bound();
            const auto& hi = domain[i].upper_bound();
            if (lo > hi) {
                return empty_set(n, precision);
            }
            ARIADNE_PRECONDITION(is_finite(lo) && is_finite(hi));
        }

        // Natural guard ranges provide independent emptiness certificates.
        // Do not infer either outcome from an approximate solver status.
        bool known_nonempty = true;
        for (const auto& guard: source.constraint_models()) {
            const auto range = guard.function().range();
            const auto& lo = range.lower_bound().raw();
            const auto& hi = range.upper_bound().raw();
            const auto& guard_lo = guard.lower_bound();
            const auto& guard_hi = guard.upper_bound();
            if (hi < guard_lo.lower_raw() || lo > guard_hi.upper_raw() ||
                guard_lo.lower_raw() > guard_hi.upper_raw()) {
                return empty_set(n, precision);
            }
            if (!(lo >= guard_lo.upper_raw() && hi <= guard_hi.lower_raw())) {
                known_nonempty = false;
            }
        }

        const auto enclosure = source.bounding_box();
        RationalBox box(n, RationalInterval(Rational(0), Rational(0)));
        for (SizeType i = 0u; i != n; ++i) {
            const auto& lo = enclosure[i].lower_bound().raw();
            const auto& hi = enclosure[i].upper_bound().raw();
            if (lo > hi) {
                return empty_set(n, precision);
            }
            ARIADNE_PRECONDITION(is_finite(lo) && is_finite(hi));
            box[i] = RationalInterval(Rational(lo), Rational(hi));
        }
        return SupportFunctionSet(n, Raw(0u, precision), [source, box, precision, attempt_simplex](const Vector<Raw>& direction) {
                const Vector<Rational> exact_direction(direction);
                Rational best = Detail::rational_box_support(box, exact_direction);
                Vector<FloatDP> query(direction.size(), FloatDP(0u, dp));
                Rational correction(0);
                bool representable = true;
                for (SizeType i = 0u; i != direction.size(); ++i) {
                    const FloatDP q(exact_direction[i], down, dp);
                    if (!is_finite(q)) {
                        representable = false;
                        break;
                    }
                    query[i] = q;
                    const Rational radius = max(abs(box[i].lower_bound()), abs(box[i].upper_bound()));
                    correction += radius * abs(exact_direction[i] - Rational(q));
                }
                if (representable) {
                    const auto certified = affine_support_upper_bound(source, query, attempt_simplex);
                    if (certified) {
                        const Rational candidate = Rational(certified->raw()) + correction;
                        if (candidate < best) {
                            best = candidate;
                        }
                    }
                }
                return Arithmetic::checked(X(best, precision)); }, known_nonempty);
    }

    /** @brief Adapt a DP affine-constrained source at double precision. */
    static SupportFunctionSet from_affine_constrained_image(
        const ValidatedAffineConstrainedImageSet& source, bool attempt_simplex = true)
        requires(std::is_same_v<X, FloatDPBounds>)
    {
        return from_affine_constrained_image(source, dp, attempt_simplex);
    }

    /** @brief Construct from a bounded rational H-polytope without vertex enumeration.
     *  Exact construction requires certified feasibility or emptiness; exact
     *  support queries require matching primal/dual evidence.
     */
    static SupportFunctionSet from_halfspace_polytope(const RationalHalfspacePolytope& leaf)
        requires(Arithmetic::exact)
    {
        if (definitely(leaf.is_empty())) {
            return empty_set(leaf.dimension());
        }
        if (!definitely(not leaf.is_empty())) {
            throw std::runtime_error("Exact halfspace set has unresolved feasibility");
        }
        return SupportFunctionSet(leaf.dimension(), Raw(0),
                                  [leaf](const Vector<Raw>& d) { return leaf.support(d); });
    }

    /** @brief Native validated adapter, allowing unknown feasibility and box fallback. */
    template<class PR>
    static SupportFunctionSet from_halfspace_polytope(const RationalHalfspacePolytope& leaf, PR precision)
        requires(std::is_same_v<X, FloatBounds<PR>>)
    {
        if (definitely(leaf.is_empty())) {
            return empty_set(leaf.dimension(), precision);
        }
        return SupportFunctionSet(leaf.dimension(), Raw(0u, precision), [leaf, precision](const Vector<Raw>& d) { return Arithmetic::checked(X(leaf.support_upper_bound(Vector<Rational>(d)), precision)); }, definitely(not leaf.is_empty()));
    }

    /** @brief DP convenience adapter. */
    static SupportFunctionSet from_halfspace_polytope(const RationalHalfspacePolytope& leaf)
        requires(std::is_same_v<X, FloatDPBounds>)
    {
        return from_halfspace_polytope(leaf, dp);
    }

    /** @brief Whether this handle is known empty; false is not a nonemptiness certificate. */
    bool empty() const { return !_evaluate; }

    /** @brief Validated emptiness status, distinct from the known-empty representation flag. */
    ValidatedKleenean is_empty() const {
        if (empty()) {
            return true;
        }
        if (_known_nonempty) {
            return false;
        }
        return indeterminate;
    }

    /** @brief Return the ambient dimension. */
    DimensionType dimension() const override { return _box.dimension(); }

    /** @brief Evaluate exact rational support, or -infinity for the empty set. */
    Raw support(const Vector<Raw>& direction) const
        requires(Arithmetic::exact)
    {
        return evaluate(direction);
    }

    /** @brief Evaluate a finite certified support upper bound, or -infinity if empty. */
    Upper support_upper_bound(const Vector<Raw>& direction) const
        requires(!Arithmetic::exact)
    {
        return Upper(evaluate(direction));
    }

    /** @brief Upper estimate of nested evaluator calls, excluding the cost inside leaves. */
    SupportEvaluationComplexity evaluation_complexity() const {
        return empty() ? SupportEvaluationComplexity{0u, 0u} : _complexity;
    }

    /** @brief Apply an explicit traversal budget, optionally retaining 2D correlations.
     *  Return this set unchanged while both estimates fit. Otherwise materialize
     *  an outer enclosure using the existing box or 2D polygon mechanism.
     *  Nonempty directions select exact polygon clipping in 2D, or a
     *  direct rational halfspace leaf in other dimensions.
     *  Validated materialized leaves need two evaluator levels (the native
     *  conversion and exact rational leaf); rational leaves need one.
     *  The budget limits the returned evaluator, not the work of constructing
     *  the input or materializing it, the number of cuts, or leaf arithmetic.
     */
    SupportFunctionSet outer_approximation_if_over_budget(
        SizeType max_depth, SizeType max_node_visits,
        const std::vector<Vector<Raw>>& directions = {}) const {
        constexpr SizeType minimum = Arithmetic::exact ? 1u : 2u;
        ARIADNE_PRECONDITION(max_depth >= minimum && max_node_visits >= minimum);
        if (!directions.empty()) {
            for (const auto& d: directions) {
                check_direction(d);
            }
        }
        const auto complexity = evaluation_complexity();
        if (complexity.depth <= max_depth && complexity.node_visits <= max_node_visits) {
            return *this;
        }
        if (directions.empty()) {
            return outer_box_approximation();
        }
        return dimension() == 2u ? outer_approximation_2d(directions)
                                 : outer_halfspace_approximation(directions);
    }

    /** @brief Return native coordinate bounds without conversion to double precision. */
    NativeBox native_bounding_box() const { return _box; }

    /** @brief Materialize a finite outer polygon of a two-coordinate projection.
     *
     *  Directions are two-dimensional point vectors in the native arithmetic.
     *  The cached native coordinate enclosure initializes exact rational
     *  clipping. Each finite upper support is a certified cut. A query
     *  overflowing numerically is omitted, never replaced by an unsafe cut.
     *  All arguments are validated, even for an empty source.
     *  The returned polygon itself is exact; it is generally only an outer
     *  approximation of the source projection, including for Rational.
     */
    RationalVertexPolytope outer_project2d(SizeType xind, SizeType yind,
                                           const std::vector<Vector<Raw>>& directions) const {
        ARIADNE_PRECONDITION(xind < dimension() && yind < dimension() && xind != yind);
        for (const auto& d: directions) {
            ARIADNE_PRECONDITION(d.size() == 2u);
            Arithmetic::check_point(d.zero_element(), _zero);
            Arithmetic::check_point(d[0u], _zero);
            Arithmetic::check_point(d[1u], _zero);
        }
        if (empty()) {
            return RationalVertexPolytope(2u);
        }
        const std::array<Rational, 4> bounds = {
            Rational(Arithmetic::lower(_box[xind])), Rational(Arithmetic::upper(_box[xind])),
            Rational(Arithmetic::lower(_box[yind])), Rational(Arithmetic::upper(_box[yind]))};
        std::vector<RationalSupportHalfplane2d> cuts;
        cuts.reserve(directions.size());
        Vector<Raw> direction(dimension(), _zero);
        for (const auto& d: directions) {
            direction[xind] = d[0u];
            direction[yind] = d[1u];
            if (d[0u] == _zero && d[1u] == _zero) {
                continue;
            }
            try {
                cuts.push_back({Rational(d[0u]), Rational(d[1u]), Rational(evaluate(direction))});
            } catch (const std::overflow_error&) {
                // A failed directional bound leaves the other enclosure cuts valid.
            }
        }
        return certified_rational_support_polygon_2d(bounds, cuts);
    }

    /** @brief Materialize a finite outer polytope in the full ambient space.
     *
     *  Use native coordinate certificates and finite support cuts. The
     *  intersection is computed exactly by bounded active-basis enumeration.
     *  The supplied budget is a hard limit on candidate bases; exhaustion
     *  throws rather than returning an under-approximating partial hull.
     *  Overflowing support queries are omitted, as in outer_project2d.
     */
    RationalVertexPolytope outer_polytope(const std::vector<Vector<Raw>>& directions,
                                          SizeType max_bases) const {
        ARIADNE_PRECONDITION(max_bases != 0u);
        for (const auto& d: directions) {
            check_direction(d);
        }
        if (empty()) {
            return RationalVertexPolytope(dimension());
        }
        const auto bounds = rational_coordinate_box();
        const auto cuts = rational_support_cuts(directions);
        return certified_rational_support_polytope(bounds, cuts, max_bases);
    }

    /** @brief Materialize certified halfspaces without enumerating active bases. */
    RationalHalfspacePolytope outer_halfspace_polytope(
        const std::vector<Vector<Raw>>& directions) const {
        for (const auto& d: directions) {
            check_direction(d);
        }
        return RationalHalfspacePolytope(rational_coordinate_box(),
                                         empty() ? std::vector<RationalSupportHalfspace>{} : rational_support_cuts(directions));
    }

    /** @brief Detach the lazy history into a bounded halfspace leaf.
     *  Exact queries can throw if the solver cannot certify optimality;
     *  validated queries retain sound coordinate fallback evidence.
     */
    SupportFunctionSet outer_halfspace_approximation(
        const std::vector<Vector<Raw>>& directions) const {
        const auto leaf = outer_halfspace_polytope(directions);
        if constexpr (Arithmetic::exact) {
            return from_halfspace_polytope(leaf);
        } else {
            return from_halfspace_polytope(leaf, _zero.precision());
        }
    }

    /** @brief Detach the full-dimensional lazy history into a new outer polytope.
     *  The result evaluates the materialized set itself, in arbitrary
     *  directions. No original evaluator is retained. The geometry may
     *  enlarge even under Rational arithmetic; see outer_polytope for budget.
     */
    SupportFunctionSet outer_approximation(
        const std::vector<Vector<Raw>>& directions, SizeType max_bases) const {
        const auto polygon = outer_polytope(directions, max_bases);
        if (polygon.empty()) {
            return SupportFunctionSet(dimension(), _zero, Evaluator{});
        }
        return from_rational_enclosure(SupportFunctionSet<Rational>(polygon));
    }

    /** @brief Replace the lazy history by its native coordinate enclosure.
     *  This is an explicit outer approximation, not an exact set identity.
     *  A nonempty enclosure may replace a source with unknown emptiness.
     *  No reference to the original evaluator is retained.
     */
    SupportFunctionSet outer_box_approximation() const {
        if (empty()) {
            return *this;
        }
        RationalBox box(dimension(), RationalInterval(Rational(0), Rational(0)));
        for (SizeType i = 0u; i != dimension(); ++i) {
            box[i] = RationalInterval(Rational(Arithmetic::lower(_box[i])),
                                      Rational(Arithmetic::upper(_box[i])));
        }
        return from_rational_enclosure(SupportFunctionSet<Rational>(box));
    }

    /** @brief Replace a 2D lazy history by its certified outer polygon.
     *  The returned handle evaluates the polygon itself, not the original
     *  source or a finite table of unrelated directional upper bounds.
     */
    SupportFunctionSet outer_approximation_2d(
        const std::vector<Vector<Raw>>& directions) const {
        ARIADNE_PRECONDITION(dimension() == 2u);
        const RationalVertexPolytope polygon = outer_project2d(0u, 1u, directions);
        if (polygon.empty()) {
            return SupportFunctionSet(dimension(), _zero, Evaluator{});
        }
        return from_rational_enclosure(SupportFunctionSet<Rational>(polygon));
    }

    /** @brief Convert coordinate bounds outward to the existing DP geometry contract.
     *  Throws if no finite DP enclosure exists; native queries remain available.
     */
    UpperBoxType bounding_box() const override {
        if (empty()) {
            return UpperBoxType(dimension());
        }
        return Detail::convex_native_box_to_dp(_box);
    }

    /** @brief Certify strict inclusion in an exact box via coordinate bounds. */
    ValidatedLowerKleenean inside(const ExactBoxType& box) const override {
        ARIADNE_PRECONDITION(box.dimension() == dimension());
        if (empty()) {
            return true;
        }
        return widen(bounding_box()).inside(box);
    }

    /** @brief Certify strict separation from a closed box in a supplied direction.
     *
     *  Compare the certified upper support with the exact minimum of the
     *  linear functional on the box. Stored float directions and the
     *  returned float upper bound are interpreted as exact dyadic rationals.
     *  This avoids a second rounding or conversion to a DP bounding box.
     *  An unsuccessful test is inconclusive, not a proof of intersection.
     *  Unbounded projected endpoints give no directional certificate.
     */
    ValidatedLowerKleenean separated_in_direction(const ExactBoxType& box,
                                                  const Vector<Raw>& direction) const {
        ARIADNE_PRECONDITION(box.dimension() == dimension());
        check_direction(direction);
        if (empty()) {
            return true;
        }
        Rational minimum(0);
        bool finite = true;
        for (SizeType i = 0u; i != dimension(); ++i) {
            const auto& lo = box[i].lower_bound();
            const auto& hi = box[i].upper_bound();
            if (lo > hi) {
                return true; // An empty box is disjoint from every set.
            }
            if (direction[i] == _zero) {
                continue;
            }
            const auto& endpoint = direction[i] > _zero ? lo : hi;
            if (!is_finite(endpoint)) {
                finite = false;
                continue;
            }
            minimum += Rational(direction[i]) * Rational(endpoint);
        }
        if (!finite) {
            return false;
        }
        return Rational(evaluate(direction)) < minimum;
    }

    /** @brief Certify strict separation from another support set in a direction.
     *  The two upper certificates bound h_A(d)+h_B(-d). A negative sum
     *  proves disjointness. No lower support oracle or membership is assumed.
     */
    ValidatedLowerKleenean separated_in_direction(const SupportFunctionSet& other,
                                                  const Vector<Raw>& direction) const {
        check_direction(direction);
        ARIADNE_PRECONDITION(other.dimension() == dimension());
        const Vector<Raw> opposite(-direction);
        other.check_direction(opposite);
        if (empty() || other.empty()) {
            return true;
        }
        return Rational(evaluate(direction)) + Rational(other.evaluate(opposite)) < Rational(0);
    }

    /** @brief Certify box separation with a bounded deterministic direction search.
     *  First use native cached coordinate bounds; then try up to direction_budget
     *  two-coordinate signed directions. Zero budget uses only coordinate
     *  certificates. An overflow in a heuristic support query is skipped.
     *  This is a sufficient test, not a complete separation algorithm.
     */
    ValidatedLowerKleenean separated(const ExactBoxType& box, SizeType direction_budget) const {
        ARIADNE_PRECONDITION(box.dimension() == dimension());
        if (empty()) {
            return true;
        }
        for (SizeType i = 0u; i != dimension(); ++i) {
            const auto& lo = box[i].lower_bound();
            const auto& hi = box[i].upper_bound();
            if (lo > hi) {
                return true;
            }
            if ((is_finite(lo) && Rational(Arithmetic::upper(_box[i])) < Rational(lo)) ||
                (is_finite(hi) && Rational(Arithmetic::lower(_box[i])) > Rational(hi))) {
                return true;
            }
        }
        const Raw one = Arithmetic::one(_zero);
        Vector<Raw> direction(dimension(), _zero);
        for (SizeType i = 0u; i != dimension() && direction_budget != 0u; ++i) {
            for (SizeType j = i + 1u; j != dimension() && direction_budget != 0u; ++j) {
                for (int first: {1, -1}) {
                    direction[i] = first == 1 ? one : neg(one);
                    for (int second: {1, -1}) {
                        if (direction_budget == 0u) {
                            return false;
                        }
                        --direction_budget;
                        direction[j] = second == 1 ? one : neg(one);
                        try {
                            if (definitely(separated_in_direction(box, direction))) {
                                return true;
                            }
                        } catch (const std::overflow_error&) {
                            // A failed numerical certificate proves nothing.
                        }
                    }
                }
                direction[j] = _zero;
            }
            direction[i] = _zero;
        }
        return false;
    }

    /** @brief Certify separation using cached bounds and at most 32 extra directions. */
    ValidatedLowerKleenean separated(const ExactBoxType& box) const override {
        return separated(box, 32u);
    }

    /** @brief Return an independently owned handle with the same set semantics.
     *  Keep the covariant return for the existing Geometry set wrappers.
     *  This header-only template is instantiated by its consumers; explicit
     *  class instantiation triggers MSVC C2908 for the covariant clone thunk.
     */
    SupportFunctionSet* clone() const override { return new SupportFunctionSet(*this); }

    /** @brief Write the native coordinate enclosure. */
    OutputStream& _write(OutputStream& os) const override {
        if (empty()) {
            return os << "SupportFunctionSet(dimension=" << dimension() << ", empty)";
        }
        return os << "SupportFunctionSet(dimension=" << dimension() << ", box=" << _box
                  << (_known_nonempty ? ")" : ", emptiness=unknown)");
    }

  private:
    using Evaluator = std::function<Raw(const Vector<Raw>&)>;
    Raw _zero;
    std::shared_ptr<const Evaluator> _evaluate;
    NativeBox _box;
    bool _known_nonempty = true;
    SupportEvaluationComplexity _complexity{1u, 1u};

    /** @brief Convert the cached native bounds exactly, including reversed empty intervals. */
    RationalBox rational_coordinate_box() const {
        RationalBox bounds(dimension(), RationalInterval(Rational(0), Rational(0)));
        for (SizeType i = 0u; i != dimension(); ++i) {
            bounds[i] = RationalInterval(Rational(Arithmetic::lower(_box[i])),
                                         Rational(Arithmetic::upper(_box[i])));
        }
        return bounds;
    }

    /** @brief Generate finite certified cuts for either H or V materialization. */
    std::vector<RationalSupportHalfspace> rational_support_cuts(
        const std::vector<Vector<Raw>>& directions) const {
        std::vector<RationalSupportHalfspace> cuts;
        cuts.reserve(directions.size());
        for (const auto& direction: directions) {
            bool zero = true;
            for (SizeType i = 0u; i != dimension(); ++i) {
                if (direction[i] != _zero) {
                    zero = false;
                    break;
                }
            }
            if (zero) {
                continue;
            }
            try {
                cuts.push_back({Vector<Rational>(direction), Rational(evaluate(direction))});
            } catch (const std::overflow_error&) {
                // A failed cut does not invalidate the coordinate enclosure.
            }
        }
        return cuts;
    }

    /** @brief Adapt a newly materialized rational enclosure, without the source history. */
    SupportFunctionSet from_rational_enclosure(const SupportFunctionSet<Rational>& enclosure) const {
        if constexpr (Arithmetic::exact) {
            return enclosure;
        } else {
            return SupportFunctionSet(enclosure, _zero.precision());
        }
    }

    /** @brief Validate a rational polytope before its evaluator is called. */
    static Raw checked_polytope(const RationalVertexPolytope& leaf)
        requires(Arithmetic::exact)
    {
        ARIADNE_PRECONDITION(leaf.dimension() != 0u && !leaf.empty());
        for (const auto& vertex: leaf.vertices()) {
            ARIADNE_PRECONDITION(vertex.dimension() == leaf.dimension());
            for (SizeType i = 0u; i != vertex.dimension(); ++i) {
                ARIADNE_PRECONDITION(is_finite(vertex[i]));
            }
        }
        return Raw(0);
    }

    /** @brief Validate the finite ordered rational box endpoints. */
    static Raw checked_rational_box(const RationalBox& box)
        requires(Arithmetic::exact)
    {
        ARIADNE_PRECONDITION(box.dimension() != 0u);
        for (SizeType i = 0u; i != box.dimension(); ++i) {
            ARIADNE_PRECONDITION(is_finite(box[i].lower_bound()) &&
                                 is_finite(box[i].upper_bound()) &&
                                 box[i].lower_bound() <= box[i].upper_bound());
        }
        return Raw(0);
    }

    /** @brief Install a certified empty box at the native precision. */
    void mark_empty() {
        _evaluate.reset();
        _complexity = {0u, 0u};
        _known_nonempty = false;
        using I = typename NativeBox::IntervalType;
        const Raw one = Arithmetic::one(_zero);
        _box = NativeBox(dimension(), I(typename I::LowerBoundType(one),
                                        typename I::UpperBoundType(_zero)));
    }

    /** @brief Cache certified axis supports, allowing explicitly unknown emptiness. */
    SupportFunctionSet(DimensionType n, const Raw& zero, Evaluator evaluator,
                       bool known_nonempty = true,
                       SupportEvaluationComplexity complexity = {1u, 1u})
        : _zero(zero), _evaluate(evaluator ? std::make_shared<const Evaluator>(std::move(evaluator))
                                           : nullptr),
          _box(n, Arithmetic::interval(zero, zero)), _known_nonempty(known_nonempty),
          _complexity(complexity) {
        ARIADNE_PRECONDITION(n != 0u);
        const Raw one = Arithmetic::one(_zero);
        if (empty()) {
            mark_empty();
            return;
        }
        Vector<Raw> d(n, _zero);
        for (SizeType i = 0u; i != n; ++i) {
            d[i] = one;
            const Raw upper = evaluate(d);
            d[i] = neg(one);
            const Raw lower = neg(evaluate(d));
            d[i] = _zero;
            // Contradictory certified coordinate bounds prove emptiness,
            // even if neither individual direction established feasibility.
            if (!_known_nonempty && lower > upper) {
                mark_empty();
                return;
            }
            _box[i] = Arithmetic::interval(lower, upper);
        }
    }

    /** @brief Check dimensions and all components, including working precision. */
    void check_direction(const Vector<Raw>& direction) const {
        ARIADNE_PRECONDITION(direction.size() == dimension());
        Arithmetic::check_point(direction.zero_element(), _zero);
        for (SizeType i = 0u; i != dimension(); ++i) {
            Arithmetic::check_point(direction[i], _zero);
        }
    }

    /** @brief Evaluate upper evidence; zero is only an upper bound if emptiness is unknown. */
    Raw evaluate(const Vector<Raw>& direction) const {
        check_direction(direction);
        if (empty()) {
            return Arithmetic::negative_infinity(_zero);
        }
        bool is_zero = true;
        for (SizeType i = 0u; i != dimension(); ++i) {
            if (direction[i] != _zero) {
                is_zero = false;
                break;
            }
        }
        if (is_zero) {
            return _zero;
        }
        const Raw result = (*_evaluate)(direction);
        if (!is_finite(result)) {
            throw std::overflow_error("SupportFunctionSet: nonfinite support");
        }
        return result;
    }

    /** @brief Evaluate the pulled-back direction exactly or with a certified correction. */
    Raw transformed_support(const Matrix<X>& transposed, const Vector<Raw>& d) const {
        const Vector<X> q(transposed * Vector<X>(d));
        if constexpr (Arithmetic::exact) {
            return evaluate(q);
        } else {
            Vector<Raw> point(dimension(), _zero);
            X correction(_zero);
            for (SizeType i = 0u; i != dimension(); ++i) {
                const auto& component = q[i];
                Arithmetic::checked(component);
                point[i] = component.lower_raw();
                const X coordinate(Arithmetic::lower(_box[i]), Arithmetic::upper(_box[i]));
                const X radius = abs(coordinate);
                correction += X(radius.upper_raw()) * abs(component - X(point.get(i)));
            }
            return Arithmetic::checked(X(evaluate(point)) + correction);
        }
    }

    template<class Y>
    friend SupportFunctionSet<Y> minkowski_sum(const SupportFunctionSet<Y>&, const SupportFunctionSet<Y>&);
    template<class Y>
    friend SupportFunctionSet<Y> convex_hull(const SupportFunctionSet<Y>&, const SupportFunctionSet<Y>&);
    template<class Y>
    friend SupportFunctionSet<Y> translate(const SupportFunctionSet<Y>&, const Vector<typename SupportFunctionSet<Y>::Raw>&);
    template<class Y>
    friend SupportFunctionSet<Y> linear_image(const Matrix<Y>&, const SupportFunctionSet<Y>&);
};

using RationalSupportFunctionSet = SupportFunctionSet<Rational>;
using FloatDPValidatedSupportFunctionSet = SupportFunctionSet<FloatDPBounds>;
using FloatMPValidatedSupportFunctionSet = SupportFunctionSet<FloatMPBounds>;

template<class X>
template<class PR>
SupportFunctionSet<X>::SupportFunctionSet(const RationalSupportFunctionSet& source, PR precision)
    requires(std::is_same_v<X, FloatBounds<PR>>)
    : SupportFunctionSet(source.dimension(), Raw(0u, precision),
                         source.empty() ? Evaluator{} : Evaluator([source, precision](const Vector<Raw>& d) {
                             Vector<Rational> exact(d.size(), Rational(0));
                             for (SizeType i = 0u; i != d.size(); ++i) {
                                 exact[i] = Rational(d[i]);
                             }
                             return Arithmetic::checked(X(source.support(exact), precision));
                         }),
                         true, Detail::support_composite_complexity(source.evaluation_complexity())) {}

/** @brief Minkowski sum, with independent operands in the same arithmetic. */
template<class X>
SupportFunctionSet<X> minkowski_sum(const SupportFunctionSet<X>& a, const SupportFunctionSet<X>& b) {
    using S = SupportFunctionSet<X>;
    using A = Detail::SupportArithmetic<X>;
    ARIADNE_PRECONDITION(a.dimension() == b.dimension());
    A::check_point(b._zero, a._zero);
    if (a.empty() || b.empty()) {
        return S(a.dimension(), a._zero, typename S::Evaluator{});
    }
    // For shared immutable evaluators, h(A+A,d)=h(A,d)+h(A,d).
    // Evaluate the identical query once, retaining the same outward addition.
    if (a._evaluate == b._evaluate) {
        return S(a.dimension(), a._zero, [a](const Vector<typename S::Raw>& d) {
            const auto value = a.evaluate(d);
            return A::checked(X(value) + X(value)); }, a._known_nonempty, Detail::support_composite_complexity(a.evaluation_complexity()));
    }
    return S(a.dimension(), a._zero, [a, b](const Vector<typename S::Raw>& d) { return A::checked(X(a.evaluate(d)) + X(b.evaluate(d))); }, a._known_nonempty && b._known_nonempty, Detail::support_composite_complexity(a.evaluation_complexity(), b.evaluation_complexity()));
}

/** @brief Closed convex hull of two operands in the same arithmetic. */
template<class X>
SupportFunctionSet<X> convex_hull(const SupportFunctionSet<X>& a, const SupportFunctionSet<X>& b) {
    using S = SupportFunctionSet<X>;
    using A = Detail::SupportArithmetic<X>;
    ARIADNE_PRECONDITION(a.dimension() == b.dimension());
    A::check_point(b._zero, a._zero);
    if (a.empty()) {
        return b;
    }
    if (b.empty() || a._evaluate == b._evaluate) {
        return a;
    }
    return S(a.dimension(), a._zero, [a, b](const Vector<typename S::Raw>& d) {
        const auto first = a.evaluate(d);
        const auto second = b.evaluate(d);
        return first < second ? second : first; }, a._known_nonempty || b._known_nonempty, Detail::support_composite_complexity(a.evaluation_complexity(), b.evaluation_complexity()));
}

/** @brief Translate by a point displacement. */
template<class X>
SupportFunctionSet<X> translate(const SupportFunctionSet<X>& set, const Vector<typename SupportFunctionSet<X>::Raw>& displacement) {
    using S = SupportFunctionSet<X>;
    using A = Detail::SupportArithmetic<X>;
    set.check_direction(displacement);
    if (set.empty()) {
        return set;
    }
    bool zero_offset = true;
    for (SizeType i = 0u; i != set.dimension(); ++i) {
        if (displacement[i] != set._zero) {
            zero_offset = false;
            break;
        }
    }
    if (zero_offset) {
        return set;
    }
    const Vector<X> offset(displacement);
    return S(set.dimension(), set._zero, [set, offset](const Vector<typename S::Raw>& d) { return A::checked(X(set.evaluate(d)) + dot(Vector<X>(d), offset)); }, set._known_nonempty, Detail::support_composite_complexity(set.evaluation_complexity()));
}

/** @brief Exact rational image or convex hull of all interval matrix images.
 *  Validated matrix entries range independently over the supplied intervals.
 */
template<class X>
SupportFunctionSet<X> linear_image(const Matrix<X>& matrix, const SupportFunctionSet<X>& set) {
    using S = SupportFunctionSet<X>;
    using A = Detail::SupportArithmetic<X>;
    ARIADNE_PRECONDITION(matrix.column_size() == set.dimension() && matrix.row_size() != 0u);
    A::check_scalar(matrix.zero_element(), set._zero);
    for (SizeType i = 0u; i != matrix.row_size(); ++i) {
        for (SizeType j = 0u; j != matrix.column_size(); ++j) {
            A::check_scalar(matrix[i][j], set._zero);
        }
    }
    if (set.empty()) {
        return S(matrix.row_size(), set._zero, typename S::Evaluator{});
    }
    if (matrix.row_size() == set.dimension()) {
        bool identity = true;
        const auto one = A::one(set._zero);
        for (SizeType i = 0u; i != matrix.row_size() && identity; ++i) {
            for (SizeType j = 0u; j != matrix.column_size(); ++j) {
                const auto expected = i == j ? one : set._zero;
                if constexpr (A::exact) {
                    if (matrix[i][j] != expected) {
                        identity = false;
                        break;
                    }
                } else {
                    if (matrix[i][j].lower_raw() != expected || matrix[i][j].upper_raw() != expected) {
                        identity = false;
                        break;
                    }
                }
            }
        }
        if (identity) {
            return set;
        }
    }
    const Matrix<X> transposed(transpose(matrix));
    return S(matrix.row_size(), set._zero, [transposed, set](const Vector<typename S::Raw>& d) { return set.transformed_support(transposed, d); }, set._known_nonempty, Detail::support_composite_complexity(set.evaluation_complexity()));
}

/** @brief Validated image under a matrix of exact point floats. */
template<class X>
SupportFunctionSet<X> linear_image(const Matrix<typename SupportFunctionSet<X>::Raw>& matrix,
                                   const SupportFunctionSet<X>& set)
    requires(!std::is_same_v<X, Rational>)
{
    return linear_image(Matrix<X>(matrix), set);
}

} // namespace Ariadne

#endif // ARIADNE_SUPPORT_FUNCTION_SET_HPP
