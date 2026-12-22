/***************************************************************************
 *            tests/test_support_function_set.cpp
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

/** @file tests/test_support_function_set.cpp
 *  @brief Analytic regression tests of certified directional set representations.
 */

#include <memory>

#include "geometry/set_wrapper.hpp"
#include "logging/test_runner.hpp"
#include "numeric/rational.hpp"
#include "set/support_function_set.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {

using DPSet = FloatDPValidatedSupportFunctionSet;
using R = DPSet::NativeLeaf;
using Raw = DPSet::Raw;

/** @brief Construct a point direction from integer coordinates. */
Vector<Raw> direction(int x, int y) {
    Vector<Raw> result(2u, Raw(x, dp));
    result[1u] = Raw(y, dp);
    return result;
}

/** @brief Construct a two-dimensional exact box. */
ExactBoxType box(int lx, int ux, int ly, int uy) {
    return ExactBoxType({FloatDPExactInterval(Raw(lx, dp), Raw(ux, dp)),
                         FloatDPExactInterval(Raw(ly, dp), Raw(uy, dp))});
}

} // namespace

/** @brief Semantic tests of native leaves, lazy composition and enclosure evidence. */
class TestSupportFunctionSet : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    /** @brief Exercise polymorphic cloning and the existing compact-set handle. */
    template<class S>
    Void check_clone_and_handle(const S& set, const Vector<typename S::Raw>& d) {
        const SetInterfaceBase<RealVector>& base = set;
        const std::unique_ptr<SetInterfaceBase<RealVector>> owned(base.clone());
        const auto* copy = dynamic_cast<const S*>(owned.get());
        ARIADNE_TESTING_PROVE(copy != nullptr);
        if (copy != nullptr) {
            ARIADNE_TESTING_EXPECT_EQUAL(copy->dimension(), set.dimension());
            if constexpr (std::is_same_v<typename S::Bounds, Rational>) {
                ARIADNE_TESTING_PROVE(copy->support(d) == set.support(d));
            } else {
                ARIADNE_TESTING_PROVE(copy->support_upper_bound(d).raw() ==
                                      set.support_upper_bound(d).raw());
            }
        }
        const ValidatedEuclideanCompactSet wrapped(set);
        ARIADNE_TESTING_EXPECT_EQUAL(wrapped.dimension(), set.dimension());
    }

    /** @brief Negative support and correlation must survive the native adapter. */
    Void test_native_leaf() {
        const DPSet set(box(2, 4, -1, 1));
        ARIADNE_TESTING_EXPECT_EQUAL(set.dimension(), 2u);
        ARIADNE_TESTING_PROVE(set.support_upper_bound(direction(-1, 0)).raw() == Raw(-2, dp));
        ARIADNE_TESTING_PROVE(set.support_upper_bound(direction(0, 0)).raw() == Raw(0u, dp));
        ARIADNE_TESTING_PROVE(set.support_upper_bound(direction(1, -2)).raw() == Raw(6u, dp));

        const Matrix<Raw> generators(2u, 1u, Raw(3u, dp));
        const R remainder(direction(1, 0), generators, direction(0, 0));
        const DPSet correlated(remainder);
        ARIADNE_TESTING_PROVE(correlated.support_upper_bound(direction(1, -1)).raw() == Raw(1u, dp));
        ARIADNE_TESTING_PROVE(correlated.support_upper_bound(direction(1, 1)).raw() == Raw(7u, dp));

        const auto enclosed = correlated.bounding_box();
        ARIADNE_TESTING_PROVE(enclosed[0u].lower_bound().raw() == Raw(-2, dp));
        ARIADNE_TESTING_PROVE(enclosed[1u].upper_bound().raw() == Raw(3u, dp));

        std::unique_ptr<DPSet> copy(correlated.clone());
        ARIADNE_TESTING_PROVE(copy->support_upper_bound(direction(1, -1)).raw() == Raw(1u, dp));
        ARIADNE_TESTING_EXPECT_EXCEPTION(set.support_upper_bound(Vector<Raw>(1u, Raw(1u, dp))));
        ARIADNE_TESTING_EXPECT_EXCEPTION(DPSet(R(0u, dp)));
    }

    /** @brief Support identities hold in arbitrary directions after operands expire. */
    Void test_composition() {
        const auto sum = minkowski_sum(DPSet(box(-1, 1, 2, 3)),
                                       DPSet(box(3, 5, -2, 0)));
        ARIADNE_TESTING_PROVE(sum.support_upper_bound(direction(2, -3)).raw() == Raw(12u, dp));
        const auto shifted = translate(sum, direction(-4, 1));
        ARIADNE_TESTING_PROVE(shifted.support_upper_bound(direction(2, -3)).raw() == Raw(1u, dp));
        const auto hull = convex_hull(DPSet(box(0, 0, 2, 2)),
                                      DPSet(box(2, 2, 0, 0)));
        ARIADNE_TESTING_PROVE(hull.support_upper_bound(direction(1, 1)).raw() == Raw(2u, dp));
        ARIADNE_TESTING_PROVE(hull.support_upper_bound(direction(-1, -1)).raw() == Raw(-2, dp));
        ARIADNE_TESTING_PROVE(hull.support_upper_bound(direction(3, -1)).raw() == Raw(6u, dp));
    }

    /** @brief Singular and rectangular maps preserve directional dependencies. */
    Void test_linear_images() {
        const DPSet square(box(-1, 1, -1, 1));
        const Matrix<Raw> singular(2u, 2u, Raw(1u, dp));
        const auto line = linear_image(singular, square);
        ARIADNE_TESTING_PROVE(line.support_upper_bound(direction(1, -1)).raw() == Raw(0u, dp));
        ARIADNE_TESTING_PROVE(line.support_upper_bound(direction(1, 1)).raw() == Raw(4u, dp));

        const Matrix<Raw> projection(1u, 2u, Raw(1u, dp));
        const auto interval = linear_image(projection, square);
        ARIADNE_TESTING_EXPECT_EQUAL(interval.dimension(), 1u);
        ARIADNE_TESTING_PROVE(interval.support_upper_bound(Vector<Raw>(1u, Raw(1u, dp))).raw() == Raw(2u, dp));
        ARIADNE_TESTING_EXPECT_EXCEPTION(linear_image(Matrix<Raw>(2u, 1u, Raw(1u, dp)), square));
    }

    /** @brief Interval matrices and rounded pulled-back directions retain inclusion. */
    Void test_uncertainty_and_rounding() {
        const DPSet initial(box(-1, 1, 0, 0));
        Matrix<FloatDPBounds> uncertain(1u, 2u, FloatDPBounds(0u, dp));
        uncertain[0u][0u] = FloatDPBounds(-1, 2, dp);
        const auto interval = linear_image(uncertain, initial);
        ARIADNE_TESTING_PROVE(interval.support_upper_bound(Vector<Raw>(1u, Raw(1u, dp))).raw() >= Raw(2u, dp));
        ARIADNE_TESTING_PROVE(interval.support_upper_bound(Vector<Raw>(1u, Raw(-1, dp))).raw() >= Raw(2u, dp));

        const FloatDPBounds factor = FloatDPBounds(1u, dp) + FloatDPBounds(Raw::eps(dp));
        const Raw f = factor.upper_raw();
        const DPSet point(R::from_bounds(Vector<FloatDPBounds>(1u, FloatDPBounds(f))));
        const auto image = linear_image(Matrix<Raw>(1u, 1u, f), point);
        const Vector<Raw> query(1u, f);
        // Compare with exact dyadic arithmetic, not another rounded bound.
        const Rational exact_f(ExactDouble(f.get_d()));
        const Rational reference = exact_f * exact_f * exact_f;
        const Rational certified(ExactDouble(image.support_upper_bound(query).raw().get_d()));
        ARIADNE_TESTING_PROVE(certified >= reference);

        const FloatDPBounds huge(Raw(ExactDouble(1e308), dp));
        const DPSet large(R::from_bounds(Vector<FloatDPBounds>(1u, huge)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(large.support_upper_bound(Vector<Raw>(1u, Raw(2u, dp))));
    }

    /** @brief Only positive coordinate enclosure certificates are exposed. */
    Void test_geometric_predicates() {
        const DPSet set(box(-1, 1, -1, 1));
        ARIADNE_TESTING_PROVE(definitely(set.inside(box(-2, 2, -2, 2))));
        ARIADNE_TESTING_PROVE(!definitely(set.inside(box(-1, 1, -1, 1))));
        ARIADNE_TESTING_PROVE(definitely(set.separated(box(2, 3, 0, 1))));
        ARIADNE_TESTING_PROVE(!definitely(set.separated(box(1, 2, 0, 1))));
        ARIADNE_TESTING_EXPECT_EXCEPTION(set.inside(ExactBoxType::unit_box(1u)));
    }
    /** @brief Verify directed certificates and bounded search on correlated sets. */
    template<class S>
    Void check_directional_separation(const S& diagonal, const typename S::Raw& zero,
                                      const typename S::Raw& one) {
        using F = typename S::Raw;
        Vector<F> direction(2u, one);
        direction[1u] = -one;
        const auto away = box(1, 1, -1, -1);
        const auto touching = box(1, 2, 1, 2);
        // All coordinate projections intersect, but the diagonal does not.
        ARIADNE_TESTING_PROVE(!definitely(diagonal.separated(away, 0u)));
        ARIADNE_TESTING_PROVE(definitely(diagonal.separated_in_direction(away, direction)));
        ARIADNE_TESTING_PROVE(definitely(diagonal.separated(away)));
        ARIADNE_TESTING_PROVE(!definitely(diagonal.separated_in_direction(touching, direction)));
        ARIADNE_TESTING_PROVE(!definitely(diagonal.separated(touching)));
        ARIADNE_TESTING_PROVE(!definitely(diagonal.separated_in_direction(away, Vector<F>(2u, zero))));

        Vector<F> offset(2u, zero);
        offset[0u] = one;
        const auto parallel = translate(diagonal, offset);
        ARIADNE_TESTING_PROVE(definitely(diagonal.separated_in_direction(parallel, direction)));
        ARIADNE_TESTING_PROVE(!definitely(diagonal.separated_in_direction(parallel, Vector<F>(-direction))));
        ARIADNE_TESTING_PROVE(!definitely(diagonal.separated_in_direction(diagonal, direction)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(diagonal.separated_in_direction(away, Vector<F>(1u, one)));

        // A non-unit slope needs a direction outside the automatic signed pairs.
        Matrix<F> map(2u, 2u, zero);
        map[0u][0u] = one;
        map[1u][0u] = one;
        map[1u][1u] = one;
        const auto sloped = linear_image(map, diagonal);
        if constexpr (std::is_same_v<F, Rational>) {
            direction[0u] = Rational(2);
        } else {
            direction[0u] = F(2u, one.precision());
        }
        const auto off_line = box(1, 1, 1, 1);
        ARIADNE_TESTING_PROVE(!definitely(sloped.separated(off_line)));
        ARIADNE_TESTING_PROVE(definitely(sloped.separated_in_direction(off_line, direction)));
    }

    /** @brief Direction certificates share exact comparison across all arithmetic types. */
    Void test_directional_separation() {
        const RationalZonotope qline(Vector<Rational>(2u, Rational(0)),
                                    Matrix<Rational>(2u, 1u, Rational(1)));
        check_directional_separation(RationalSupportFunctionSet(qline), Rational(0), Rational(1));
        const FloatDP dz(0u, dp), du(1u, dp);
        const FloatDPValidatedZonotope dline(Vector<FloatDP>(2u, dz), Matrix<FloatDP>(2u, 1u, du));
        check_directional_separation(DPSet(dline), dz, du);
        const MultiplePrecision precision(80u);
        const FloatMP mz(0u, precision), mu(1u, precision);
        const FloatMPValidatedZonotope mline(Vector<FloatMP>(2u, mz), Matrix<FloatMP>(2u, 1u, mu));
        check_directional_separation(FloatMPValidatedSupportFunctionSet(mline), mz, mu);
    }

    /** @brief Exact non-dyadic rational supports and compositions. */
    Void test_rational_support() {
        using Q = Rational;
        const Q third = Q(1) / Q(3);
        Vector<Q> p(2u, Q(0));
        p[0u] = third;
        p[1u] = Q(2);
        Vector<Q> q(2u, Q(0));
        q[0u] = Q(2);
        q[1u] = third;
        const RationalSupportFunctionSet set(RationalVertexPolytope(2u, {RationalPoint(p), RationalPoint(q)}));
        const Vector<Q> diagonal(2u, Q(1));
        const Vector<Q> negative(2u, Q(-1));
        const Q expected = Q(2) + third;
        ARIADNE_TESTING_PROVE(set.support(diagonal) == expected);
        check_clone_and_handle(set, diagonal);
        ARIADNE_TESTING_PROVE(set.support(negative) == -expected);
        ARIADNE_TESTING_PROVE(set.support(Vector<Q>(2u, Q(0))) == Q(0));
        ARIADNE_TESTING_PROVE(set.native_bounding_box()[0u].lower_bound() == third);

        const auto sum = minkowski_sum(set, set);
        const auto translated = translate(sum, Vector<Q>(2u, -third));
        ARIADNE_TESTING_PROVE(translated.support(diagonal) == Q(4));
        const Matrix<Q> projection(1u, 2u, third);
        const auto projected = linear_image(projection, set);
        ARIADNE_TESTING_PROVE(projected.support(Vector<Q>(1u, Q(1))) == expected * third);

        const RationalSupportFunctionSet singleton(RationalBox({
            RationalInterval(Q(1), Q(1)), RationalInterval(Q(1), Q(1))}));
        const auto hull = convex_hull(singleton, set);
        ARIADNE_TESTING_PROVE(hull.support(diagonal) == expected);
        ARIADNE_TESTING_PROVE(hull.support(negative) == Q(-2));
        ARIADNE_TESTING_EXPECT_EXCEPTION(RationalSupportFunctionSet(RationalVertexPolytope(2u)));

        const FloatDPValidatedSupportFunctionSet adapted(
            RationalVertexPolytope(2u, {RationalPoint(p), RationalPoint(q)}), dp);
        ARIADNE_TESTING_PROVE(Rational(adapted.support_upper_bound(direction(1, 1)).raw()) >= expected);

        const auto dp_box = set.bounding_box();
        ARIADNE_TESTING_PROVE(Q(dp_box[0u].lower_bound().raw()) <= third);
        ARIADNE_TESTING_PROVE(Q(dp_box[0u].upper_bound().raw()) >= Q(2));
    }

    /** @brief Exact-to-validated adaptation and shared operations at DP and MP. */
    template<class PR>
    Void check_validated_against_exact(PR precision) {
        using X = FloatBounds<PR>;
        using S = SupportFunctionSet<X>;
        using F = typename S::Raw;
        const Rational third = Rational(1) / Rational(3);
        const RationalSupportFunctionSet exact(RationalBox({
            RationalInterval(third, Rational(2)),
            RationalInterval(-third, third)}));
        const S validated(exact, precision);
        const Vector<F> direction(2u, F(1u, precision));
        const Vector<Rational> rational_direction(2u, Rational(1));
        check_clone_and_handle(validated, direction);
        const auto exact_image = linear_image(Matrix<Rational>(2u, 2u, Rational(2)), exact);
        const auto image = linear_image(Matrix<F>(2u, 2u, F(2u, precision)), validated);
        const auto sum = minkowski_sum(image, validated);
        const auto exact_sum = minkowski_sum(exact_image, exact);
        const Rational reference = exact_sum.support(rational_direction);
        ARIADNE_TESTING_PROVE(Rational(sum.support_upper_bound(direction).raw()) >= reference);

        const S native(box(-1, 1, -1, 1), precision);
        const auto singular = linear_image(Matrix<F>(2u, 2u, F(1u, precision)), native);
        Vector<F> difference(2u, F(1u, precision));
        difference[1u] = F(-1, precision);
        ARIADNE_TESTING_PROVE(singular.support_upper_bound(difference).raw() == F(0u, precision));

        const auto native_box = validated.native_bounding_box();
        ARIADNE_TESTING_PROVE(Rational(native_box[0u].lower_bound().raw()) <= third);
        ARIADNE_TESTING_PROVE(Rational(native_box[0u].upper_bound().raw()) >= Rational(2));
        const auto interface_box = validated.bounding_box();
        ARIADNE_TESTING_PROVE(Rational(interface_box[0u].lower_bound().raw()) <= third);
    }

    /** @brief Check explicit empty-set semantics without changing nonempty constructors. */
    template<class S>
    Void check_empty(const S& empty, const S& nonempty, const typename S::Raw& zero,
                     const typename S::Raw& one) {
        using F = typename S::Raw;
        const Vector<F> origin(2u, zero), d(2u, one);
        ARIADNE_TESTING_PROVE(empty.empty());
        ARIADNE_TESTING_PROVE(!nonempty.empty());
        ARIADNE_TESTING_EXPECT_EQUAL(empty.dimension(), 2u);
        const auto get_support = [](const S& s, const Vector<F>& direction) -> F {
            if constexpr (std::is_same_v<typename S::Bounds, Rational>) {
                return s.support(direction);
            } else {
                return s.support_upper_bound(direction).raw();
            }
        };
        ARIADNE_TESTING_PROVE(is_inf(get_support(empty, origin)));
        ARIADNE_TESTING_PROVE(get_support(empty, origin) < zero);
        ARIADNE_TESTING_PROVE(is_inf(get_support(empty, d)));
        ARIADNE_TESTING_PROVE(get_support(empty, d) < zero);
        ARIADNE_TESTING_PROVE(get_support(nonempty, origin) == zero);
        const auto native = empty.native_bounding_box();
        ARIADNE_TESTING_PROVE(definitely(native[0u].is_empty()));
        ARIADNE_TESTING_PROVE(definitely(empty.bounding_box().is_empty()));
        const auto unit = ExactBoxType::unit_box(2u);
        ARIADNE_TESTING_PROVE(definitely(empty.inside(unit)));
        ARIADNE_TESTING_PROVE(definitely(empty.separated(unit, 0u)));
        ARIADNE_TESTING_PROVE(definitely(empty.separated_in_direction(unit, origin)));
        ARIADNE_TESTING_PROVE(definitely(nonempty.separated_in_direction(empty, origin)));

        ARIADNE_TESTING_PROVE(minkowski_sum(empty, nonempty).empty());
        ARIADNE_TESTING_PROVE(minkowski_sum(nonempty, empty).empty());
        ARIADNE_TESTING_PROVE(minkowski_sum(empty, empty).empty());
        ARIADNE_TESTING_PROVE(convex_hull(empty, empty).empty());
        ARIADNE_TESTING_PROVE(get_support(convex_hull(empty, nonempty), d) == get_support(nonempty, d));
        ARIADNE_TESTING_PROVE(get_support(convex_hull(nonempty, empty), d) == get_support(nonempty, d));
        ARIADNE_TESTING_PROVE(translate(empty, d).empty());
        const auto projected = linear_image(Matrix<F>(1u, 2u, zero), empty);
        ARIADNE_TESTING_PROVE(projected.empty());
        ARIADNE_TESTING_EXPECT_EQUAL(projected.dimension(), 1u);
        ARIADNE_TESTING_PROVE(get_support(projected, Vector<F>(1u, zero)) < zero);
        ARIADNE_TESTING_EXPECT_EXCEPTION(get_support(empty, Vector<F>(1u, one)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(linear_image(Matrix<F>(2u, 1u, one), empty));
        std::unique_ptr<S> copy(empty.clone());
        ARIADNE_TESTING_PROVE(copy->empty());
        const ValidatedEuclideanCompactSet wrapped(empty);
        ARIADNE_TESTING_PROVE(definitely(wrapped.bounding_box().is_empty()));
    }

    /** @brief Empty sets preserve dimension, precision and the composition laws. */
    Void test_empty_sets() {
        const auto qempty = RationalSupportFunctionSet::empty_set(2u);
        const RationalSupportFunctionSet qpoint(RationalBox({
            RationalInterval(Rational(0), Rational(0)), RationalInterval(Rational(0), Rational(0))}));
        check_empty(qempty, qpoint, Rational(0), Rational(1));
        const auto dempty = DPSet::empty_set(2u);
        check_empty(dempty, DPSet(box(0, 0, 0, 0)), Raw(0u, dp), Raw(1u, dp));
        const MultiplePrecision precision(80u);
        using M = FloatMPValidatedSupportFunctionSet;
        const auto mempty = M::empty_set(2u, precision);
        check_empty(mempty, M(box(0, 0, 0, 0), precision), FloatMP(0u, precision), FloatMP(1u, precision));
        const auto converted_dp = DPSet(qempty, dp);
        const auto converted_mp = M(qempty, precision);
        ARIADNE_TESTING_PROVE(converted_dp.empty());
        ARIADNE_TESTING_PROVE(converted_mp.empty());
        ARIADNE_TESTING_PROVE(converted_mp.support_upper_bound(Vector<FloatMP>(2u, FloatMP(0u, precision))).raw() < FloatMP(0u, precision));
        ARIADNE_TESTING_PROVE(converted_mp.native_bounding_box()[0u].lower_bound().raw().precision() == precision);
        ARIADNE_TESTING_EXPECT_EXCEPTION(RationalSupportFunctionSet::empty_set(0u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(minkowski_sum(dempty, DPSet::empty_set(1u)));
    }

    /** @brief Adapt a constrained DP source without confusing upper evidence with feasibility. */
    template<class PR>
    Void check_affine_adapter(PR precision) {
        using S = SupportFunctionSet<FloatBounds<PR>>;
        using F = typename S::Raw;
        const F zero(0u, precision), one(1u, precision);
        const auto domain = ExactBoxType::unit_box(2u);
        const auto x = Affine<FloatDPBounds>::variables(2u, dp);
        ValidatedAffineConstrainedImageSet source(domain, {x[0] + x[1], x[0] - x[1]});
        const Vector<F> direction(2u, one);
        const auto unconstrained = S::from_affine_constrained_image(source, precision, false);
        ARIADNE_TESTING_PROVE(definitely(not unconstrained.is_empty()));
        // Correlation: the support of the image is 2, not the box value 4.
        ARIADNE_TESTING_PROVE(unconstrained.support_upper_bound(direction).raw() == F(2u, precision));

        source.new_parameter_constraint(x[0] <= FloatDPBounds(0u, dp));
        const auto relaxed = S::from_affine_constrained_image(source, precision, false);
        const auto refined = S::from_affine_constrained_image(source, precision, true);
        ARIADNE_TESTING_PROVE(!relaxed.empty());
        ARIADNE_TESTING_PROVE(is_indeterminate(relaxed.is_empty()));
        ARIADNE_TESTING_PROVE(relaxed.support_upper_bound(direction).raw() == F(2u, precision));
        ARIADNE_TESTING_PROVE(refined.support_upper_bound(direction).raw() >= zero);
        ARIADNE_TESTING_PROVE(refined.support_upper_bound(direction).raw() <= F(4u, precision));
        ARIADNE_TESTING_PROVE(relaxed.support_upper_bound(Vector<F>(2u, zero)).raw() == zero);
        ARIADNE_TESTING_PROVE(is_indeterminate(translate(relaxed, direction).is_empty()));
        ARIADNE_TESTING_PROVE(is_indeterminate(minkowski_sum(relaxed, unconstrained).is_empty()));
        ARIADNE_TESTING_PROVE(definitely(not convex_hull(relaxed, unconstrained).is_empty()));
        ARIADNE_TESTING_PROVE(is_indeterminate(linear_image(Matrix<F>(1u, 2u, one), relaxed).is_empty()));
        ARIADNE_TESTING_PROVE(minkowski_sum(relaxed, S::empty_set(2u, precision)).empty());

        // The adapter owns the earlier source; mutation must not affect it.
        source.new_parameter_constraint(x[0] <= FloatDPBounds(-2, dp));
        const auto impossible = S::from_affine_constrained_image(source, precision, false);
        ARIADNE_TESTING_PROVE(impossible.empty());
        ARIADNE_TESTING_PROVE(definitely(impossible.is_empty()));
        ARIADNE_TESTING_PROVE(impossible.support_upper_bound(direction).raw() < zero);
        ARIADNE_TESTING_PROVE(relaxed.support_upper_bound(direction).raw() == F(2u, precision));

        // A non-dyadic direction rounded at the caller's precision.
        Vector<F> non_axis(2u, one);
        non_axis[0u] = F(Rational(1) / Rational(3), down, precision);
        const Rational expected = Rational(2) * max(abs(Rational(non_axis[0u])), Rational(1));
        ARIADNE_TESTING_PROVE(Rational(unconstrained.support_upper_bound(non_axis).raw()) >= expected);
        ARIADNE_TESTING_PROVE(Rational(unconstrained.support_upper_bound(non_axis).raw()) <
                              Rational(3));
    }

    /** @brief Test both output precisions with the same DP affine source. */
    Void test_affine_adapter() {
        check_affine_adapter(dp);
        check_affine_adapter(MultiplePrecision(80u));
    }

    /** @brief Materialization preserves correlated degenerate geometry and bounds cost. */
    template<class S>
    Void check_materialization(const S& line, const typename S::Raw& zero,
                               const typename S::Raw& one) {
        using F = typename S::Raw;
        Vector<F> d(2u, one);
        d[1u] = -one;
        const Vector<F> opposite(-d);
        const std::vector<Vector<F>> directions{d, opposite};
        const auto polygon = line.outer_project2d(0u, 1u, directions);
        ARIADNE_TESTING_EXPECT_EQUAL(polygon.number_of_vertices(), 2u);
        for (const auto& vertex: polygon.vertices()) {
            ARIADNE_TESTING_PROVE(vertex[0u] == vertex[1u]);
        }
        const auto box = line.outer_box_approximation();
        const auto reduced = line.outer_approximation_2d(directions);
        const auto support = [](const S& s, const Vector<F>& v) -> Rational {
            if constexpr (std::is_same_v<typename S::Bounds, Rational>) {
                return s.support(v);
            } else {
                return Rational(s.support_upper_bound(v).raw());
            }
        };
        ARIADNE_TESTING_PROVE(support(reduced, d) == Rational(0));
        ARIADNE_TESTING_PROVE(support(box, d) == Rational(2));
        ARIADNE_TESTING_PROVE(support(reduced, Vector<F>(2u, one)) == Rational(2));
        ARIADNE_TESTING_PROVE(support(reduced, opposite) == Rational(0));
        ARIADNE_TESTING_EXPECT_EQUAL(line.outer_project2d(0u, 1u, {}).number_of_vertices(), 4u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(line.outer_project2d(0u, 0u, directions));
        ARIADNE_TESTING_EXPECT_EXCEPTION(line.outer_project2d(0u, 2u, directions));
        ARIADNE_TESTING_EXPECT_EXCEPTION(line.outer_project2d(0u, 1u, {Vector<F>(1u, one)}));

        // Repeated sums can be detached at an explicit outer-approximation boundary.
        auto chain = line;
        for (SizeType i = 0u; i != 12u; ++i) {
            chain = minkowski_sum(chain, line).outer_approximation_2d(directions);
        }
        ARIADNE_TESTING_PROVE(support(chain, d) == Rational(0));
        ARIADNE_TESTING_PROVE(support(chain, Vector<F>(2u, one)) == Rational(26));

        Matrix<F> map(3u, 2u, zero);
        map[0u][0u] = one;
        map[1u][1u] = one;
        map[2u][0u] = one;
        const auto image = linear_image(map, line);
        const auto projection = image.outer_project2d(2u, 0u, directions);
        ARIADNE_TESTING_EXPECT_EQUAL(projection.number_of_vertices(), 2u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(image.outer_approximation_2d(directions));
    }

    /** @brief Exact and native validated materialization, including sub-DP precision. */
    Void test_materialization() {
        const RationalZonotope qline(Vector<Rational>(2u, Rational(0)),
                                    Matrix<Rational>(2u, 1u, Rational(1)));
        check_materialization(RationalSupportFunctionSet(qline), Rational(0), Rational(1));
        const FloatDP dz(0u, dp), du(1u, dp);
        const FloatDPValidatedZonotope dline(Vector<FloatDP>(2u, dz), Matrix<FloatDP>(2u, 1u, du));
        check_materialization(DPSet(dline), dz, du);
        const MultiplePrecision precision(128u);
        const FloatMP mz(0u, precision), mu(1u, precision);
        const FloatMPValidatedZonotope mline(Vector<FloatMP>(2u, mz), Matrix<FloatMP>(2u, 1u, mu));
        using M = FloatMPValidatedSupportFunctionSet;
        check_materialization(M(mline), mz, mu);

        Rational tiny(1);
        for (SizeType i = 0u; i != 80u; ++i) {
            tiny /= Rational(2);
        }
        const Rational shift = Rational(1) + tiny;
        const RationalSupportFunctionSet point(RationalBox({
            RationalInterval(shift, shift), RationalInterval(tiny, tiny)}));
        const M mp(point, precision);
        const auto polygon = mp.outer_project2d(0u, 1u, {});
        ARIADNE_TESTING_EXPECT_EQUAL(polygon.number_of_vertices(), 1u);
        ARIADNE_TESTING_PROVE(polygon.vertex(0u)[0u] == shift);
        ARIADNE_TESTING_PROVE(polygon.vertex(0u)[1u] == tiny);

        const auto empty = M::empty_set(2u, precision);
        ARIADNE_TESTING_PROVE(empty.outer_project2d(0u, 1u, {}).empty());
        ARIADNE_TESTING_PROVE(empty.outer_box_approximation().empty());
        ARIADNE_TESTING_PROVE(empty.outer_approximation_2d({}).empty());
        ARIADNE_TESTING_EXPECT_EXCEPTION(empty.outer_project2d(0u, 0u, {}));
    }

    /** @brief Exercise shared operands, no-op identities and explicit traversal budgets. */
    template<class S>
    Void check_complexity(const S& line, const typename S::Raw& zero,
                          const typename S::Raw& one) {
        using F = typename S::Raw;
        const Vector<F> direction(2u, one);
        Vector<F> difference(direction);
        difference[1u] = -one;
        const std::vector<Vector<F>> cuts{difference, Vector<F>(-difference)};
        const auto support = [](const S& s, const Vector<F>& v) -> Rational {
            if constexpr (std::is_same_v<typename S::Bounds, Rational>) {
                return s.support(v);
            } else {
                return Rational(s.support_upper_bound(v).raw());
            }
        };
        ARIADNE_TESTING_EXPECT_EQUAL(line.evaluation_complexity().depth, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(line.evaluation_complexity().node_visits, 1u);

        // A shared copy of the same leaf does not require duplicate queries.
        const S copy = line;
        const auto sum = minkowski_sum(line, copy);
        ARIADNE_TESTING_EXPECT_EQUAL(sum.evaluation_complexity().depth, 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(sum.evaluation_complexity().node_visits, 2u);
        ARIADNE_TESTING_PROVE(support(sum, direction) == Rational(4));
        const auto hull = convex_hull(line, copy);
        ARIADNE_TESTING_EXPECT_EQUAL(hull.evaluation_complexity().node_visits, 1u);

        const auto shifted = translate(line, direction);
        const auto combined = minkowski_sum(line, shifted);
        ARIADNE_TESTING_EXPECT_EQUAL(combined.evaluation_complexity().depth, 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(combined.evaluation_complexity().node_visits, 4u);
        ARIADNE_TESTING_PROVE(support(combined, direction) == Rational(6));
        ARIADNE_TESTING_EXPECT_EQUAL(translate(combined, Vector<F>(2u, zero)).evaluation_complexity().node_visits, 4u);
        Matrix<F> identity(2u, 2u, zero);
        identity[0u][0u] = one;
        identity[1u][1u] = one;
        ARIADNE_TESTING_EXPECT_EQUAL(linear_image(identity, combined).evaluation_complexity().node_visits, 4u);

        // Repeated self-sums have linear evaluator traversal, not 2^20 calls.
        S chain = line;
        Rational expected(2);
        for (SizeType i = 0u; i != 20u; ++i) {
            chain = minkowski_sum(chain, chain);
            expected *= Rational(2);
        }
        ARIADNE_TESTING_EXPECT_EQUAL(chain.evaluation_complexity().depth, 21u);
        ARIADNE_TESTING_EXPECT_EQUAL(chain.evaluation_complexity().node_visits, 21u);
        ARIADNE_TESTING_PROVE(support(chain, direction) == expected);
        ARIADNE_TESTING_PROVE(support(chain, difference) == Rational(0));

        const auto unchanged = chain.outer_approximation_if_over_budget(21u, 21u, cuts);
        ARIADNE_TESTING_EXPECT_EQUAL(unchanged.evaluation_complexity().node_visits, 21u);
        const auto reduced = chain.outer_approximation_if_over_budget(2u, 2u, cuts);
        ARIADNE_TESTING_PROVE(reduced.evaluation_complexity().depth <= 2u);
        ARIADNE_TESTING_PROVE(reduced.evaluation_complexity().node_visits <= 2u);
        ARIADNE_TESTING_PROVE(support(reduced, direction) == expected);
        ARIADNE_TESTING_PROVE(support(reduced, difference) == Rational(0));
        const auto boxed = chain.outer_approximation_if_over_budget(2u, 2u);
        ARIADNE_TESTING_PROVE(boxed.evaluation_complexity().node_visits <= 2u);
        ARIADNE_TESTING_PROVE(support(boxed, difference) == expected);
        ARIADNE_TESTING_EXPECT_EXCEPTION(chain.outer_approximation_if_over_budget(0u, 2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(chain.outer_approximation_if_over_budget(
            32u, 32u, {Vector<F>(1u, one)}));
    }

    /** @brief Complexity diagnostics have the same meaning for Rational, DP and MP. */
    Void test_complexity_budget() {
        const RationalZonotope qline(Vector<Rational>(2u, Rational(0)),
                                    Matrix<Rational>(2u, 1u, Rational(1)));
        const RationalSupportFunctionSet qset(qline);
        check_complexity(qset, Rational(0), Rational(1));
        const FloatDP dz(0u, dp), du(1u, dp);
        const FloatDPValidatedZonotope dline(Vector<FloatDP>(2u, dz), Matrix<FloatDP>(2u, 1u, du));
        check_complexity(DPSet(dline), dz, du);
        const MultiplePrecision precision(80u);
        const FloatMP mz(0u, precision), mu(1u, precision);
        const FloatMPValidatedZonotope mline(Vector<FloatMP>(2u, mz), Matrix<FloatMP>(2u, 1u, mu));
        using M = FloatMPValidatedSupportFunctionSet;
        check_complexity(M(mline), mz, mu);

        const auto rational_chain = minkowski_sum(qset, qset);
        const M converted(rational_chain, precision);
        ARIADNE_TESTING_EXPECT_EQUAL(converted.evaluation_complexity().depth, 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(converted.evaluation_complexity().node_visits, 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(M::empty_set(2u, precision).evaluation_complexity().node_visits, 0u);
        const auto limit = std::numeric_limits<SizeType>::max();
        const auto saturated = Detail::support_composite_complexity({limit, limit}, {1u, 1u});
        ARIADNE_TESTING_EXPECT_EQUAL(saturated.depth, limit);
        ARIADNE_TESTING_EXPECT_EQUAL(saturated.node_visits, limit);
    }

    /** @brief Full-dimensional materialization retains correlations beyond 2D. */
    template<class S>
    Void check_full_materialization(const S& line, const typename S::Raw& zero,
                                    const typename S::Raw& one) {
        using F = typename S::Raw;
        const Vector<F> direction(3u, one);
        Vector<F> first(3u, zero), second(3u, zero);
        first[0u] = one;
        first[1u] = -one;
        second[0u] = one;
        second[2u] = -one;
        const std::vector<Vector<F>> cuts{first, Vector<F>(-first), second, Vector<F>(-second)};
        const auto support = [](const S& s, const Vector<F>& v) -> Rational {
            if constexpr (std::is_same_v<typename S::Bounds, Rational>) {
                return s.support(v);
            } else {
                return Rational(s.support_upper_bound(v).raw());
            }
        };
        // Six coordinate cuts plus four supplied cuts: C(10,3)=120 bases.
        const auto polygon = line.outer_polytope(cuts, 120u);
        ARIADNE_TESTING_EXPECT_EQUAL(polygon.dimension(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(polygon.number_of_vertices(), 2u);
        for (const auto& point: polygon.vertices()) {
            ARIADNE_TESTING_PROVE(point[0u] == point[1u]);
            ARIADNE_TESTING_PROVE(point[0u] == point[2u]);
            ARIADNE_TESTING_PROVE(abs(point[0u]) == Rational(1));
        }
        ARIADNE_TESTING_EXPECT_EXCEPTION(line.outer_polytope(cuts, 119u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(line.outer_polytope(cuts, 0u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(line.outer_polytope({Vector<F>(2u, one)}, 120u));
        ARIADNE_TESTING_EXPECT_EQUAL(line.outer_polytope({}, 20u).number_of_vertices(), 8u);
        const auto sum = minkowski_sum(line, line);
        const auto reduced = sum.outer_approximation(cuts, 120u);
        ARIADNE_TESTING_PROVE(reduced.evaluation_complexity().node_visits <= 2u);
        ARIADNE_TESTING_PROVE(support(reduced, direction) == Rational(6));
        ARIADNE_TESTING_PROVE(support(reduced, first) == Rational(0));
        ARIADNE_TESTING_PROVE(support(reduced, second) == Rational(0));
        ARIADNE_TESTING_PROVE(support(sum.outer_box_approximation(), first) == Rational(4));
    }

    /** @brief Exact H-to-V reference materialization at each supported arithmetic. */
    Void test_full_materialization() {
        const RationalZonotope qline(Vector<Rational>(3u, Rational(0)),
                                    Matrix<Rational>(3u, 1u, Rational(1)));
        check_full_materialization(RationalSupportFunctionSet(qline), Rational(0), Rational(1));
        const FloatDP dz(0u, dp), du(1u, dp);
        const FloatDPValidatedZonotope dline(Vector<FloatDP>(3u, dz), Matrix<FloatDP>(3u, 1u, du));
        check_full_materialization(DPSet(dline), dz, du);
        const MultiplePrecision precision(80u);
        const FloatMP mz(0u, precision), mu(1u, precision);
        const FloatMPValidatedZonotope mline(Vector<FloatMP>(3u, mz), Matrix<FloatMP>(3u, 1u, mu));
        using M = FloatMPValidatedSupportFunctionSet;
        check_full_materialization(M(mline), mz, mu);

        const auto empty = M::empty_set(3u, precision);
        ARIADNE_TESTING_PROVE(empty.outer_polytope({}, 1u).empty());
        ARIADNE_TESTING_EXPECT_EQUAL(empty.outer_polytope({}, 1u).dimension(), 3u);
        ARIADNE_TESTING_PROVE(empty.outer_approximation({}, 1u).empty());
        ARIADNE_TESTING_EXPECT_EXCEPTION(empty.outer_polytope({Vector<FloatMP>(2u, mu)}, 1u));
    }

    /** @brief Direct H leaves preserve 3D correlations without active-basis enumeration. */
    template<class S>
    Void check_halfspace_leaf(const S& line, const typename S::Raw& zero,
                              const typename S::Raw& one) {
        using F = typename S::Raw;
        Vector<F> first(3u, zero), second(3u, zero);
        first[0u] = one;
        first[1u] = -one;
        second[0u] = one;
        second[2u] = -one;
        const std::vector<Vector<F>> cuts{first, Vector<F>(-first), second, Vector<F>(-second)};
        const auto leaf = line.outer_halfspace_polytope(cuts);
        ARIADNE_TESTING_PROVE(definitely(not leaf.is_empty()));
        ARIADNE_TESTING_PROVE(leaf.support(Vector<Rational>(first)) == Rational(0));
        ARIADNE_TESTING_PROVE(leaf.support(Vector<Rational>(3u, Rational(1))) == Rational(3));
        const auto sum = minkowski_sum(line, line);
        const auto reduced = sum.outer_halfspace_approximation(cuts);
        const auto chain = minkowski_sum(sum, sum);
        const auto budgeted = chain.outer_approximation_if_over_budget(2u, 2u, cuts);
        const auto support = [](const S& s, const Vector<F>& v) -> Rational {
            if constexpr (std::is_same_v<typename S::Bounds, Rational>) {
                return s.support(v);
            } else {
                return Rational(s.support_upper_bound(v).raw());
            }
        };
        ARIADNE_TESTING_PROVE(support(reduced, first) == Rational(0));
        ARIADNE_TESTING_PROVE(support(reduced, Vector<F>(3u, one)) == Rational(6));
        ARIADNE_TESTING_EXPECT_EQUAL(reduced.evaluation_complexity().node_visits, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(budgeted.evaluation_complexity().node_visits, 1u);
        ARIADNE_TESTING_PROVE(support(budgeted, first) == Rational(0));
        ARIADNE_TESTING_PROVE(support(budgeted, Vector<F>(3u, one)) == Rational(12));
        ARIADNE_TESTING_EXPECT_EXCEPTION(line.outer_halfspace_polytope({Vector<F>(2u, one)}));
    }

    /** @brief Direct H materialization and budget policies at Rational, DP and MP. */
    Void test_halfspace_leaf() {
        const RationalZonotope qline(Vector<Rational>(3u, Rational(0)),
                                    Matrix<Rational>(3u, 1u, Rational(1)));
        check_halfspace_leaf(RationalSupportFunctionSet(qline), Rational(0), Rational(1));
        const FloatDP dz(0u, dp), du(1u, dp);
        const FloatDPValidatedZonotope dline(Vector<FloatDP>(3u, dz), Matrix<FloatDP>(3u, 1u, du));
        check_halfspace_leaf(DPSet(dline), dz, du);
        const MultiplePrecision precision(80u);
        const FloatMP mz(0u, precision), mu(1u, precision);
        const FloatMPValidatedZonotope mline(Vector<FloatMP>(3u, mz), Matrix<FloatMP>(3u, 1u, mu));
        using M = FloatMPValidatedSupportFunctionSet;
        check_halfspace_leaf(M(mline), mz, mu);

        const auto empty = M::empty_set(3u, precision);
        ARIADNE_TESTING_PROVE(definitely(empty.outer_halfspace_polytope({}).is_empty()));
        ARIADNE_TESTING_PROVE(empty.outer_halfspace_approximation({}).empty());
        ARIADNE_TESTING_EXPECT_EXCEPTION(empty.outer_halfspace_polytope({Vector<FloatMP>(2u, mu)}));
    }

    /** @brief Run the same certified arithmetic contract at both precisions. */
    Void test_validated_precisions() {
        check_validated_against_exact(dp);
        check_validated_against_exact(MultiplePrecision(80u));
    }

};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_support_function_set");
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_native_leaf);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_composition);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_linear_images);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_uncertainty_and_rounding);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_geometric_predicates);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_directional_separation);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_rational_support);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_validated_precisions);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_empty_sets);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_affine_adapter);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_materialization);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_complexity_budget);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_full_materialization);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_halfspace_leaf);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
