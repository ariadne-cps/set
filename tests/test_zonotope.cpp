/***************************************************************************
 *            tests/test_zonotope.cpp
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

/** @file tests/test_zonotope.cpp
 *  @brief Exact and certified zonotope semantics and support adapters.
 */

#include "geometry/set_wrapper.hpp"
#include "logging/test_runner.hpp"
#include "set/support_function_set.hpp"
#include "set/zonotope.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

/** @brief Tests explicit generator correlation, images and outer inclusion. */
class TestZonotope : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    /** @brief Non-dyadic exact data, residual promotion, sum and support adapter. */
    Void test_rational() {
        const Rational third = Rational(1) / Rational(3);
        Vector<Rational> centre(2u, third);
        Matrix<Rational> generators(2u, 1u, Rational(2));
        Vector<Rational> error(2u, Rational(0));
        error[0u] = third;
        const RationalZonotope z(centre, generators, error);
        Vector<Rational> d(2u, Rational(1));
        d[1u] = Rational(-1);
        ARIADNE_TESTING_PROVE(z.support(d) == third);
        ARIADNE_TESTING_PROVE(z.native_bounding_box()[0u].lower_bound() == Rational(-2));
        const RationalSupportFunctionSet support(z);
        ARIADNE_TESTING_PROVE(support.support(d) == third);

        Matrix<Rational> map(2u, 2u, Rational(0));
        map[0u][0u] = Rational(1);
        map[1u][0u] = Rational(1);
        const auto image = linear_image(map, z);
        ARIADNE_TESTING_EXPECT_EQUAL(image.number_of_generators(), 2u);
        ARIADNE_TESTING_PROVE(image.support(d) == Rational(0));
        ARIADNE_TESTING_PROVE(minkowski_sum(z, z).support(d) == Rational(2) * third);
        Vector<Rational> offset(2u, Rational(0));
        offset[0u] = Rational(-1);
        ARIADNE_TESTING_PROVE(translate(z, offset).support(d) == third - Rational(1));
        ARIADNE_TESTING_PROVE(affine_image(map, offset, z).support(d) == Rational(-1));

        const RationalZonotope from_box(RationalBox({RationalInterval(third, Rational(2)), RationalInterval(Rational(-1), Rational(1))}));
        ARIADNE_TESTING_PROVE(from_box.support(d) == Rational(3));
        ARIADNE_TESTING_PROVE(from_box.native_bounding_box()[0u].lower_bound() == third);
        ARIADNE_TESTING_PROVE(Rational(from_box.bounding_box()[0u].lower_bound().raw()) <= third);
        const ValidatedEuclideanCompactSet wrapped(z);
        ARIADNE_TESTING_EXPECT_EQUAL(wrapped.dimension(), 2u);

        ARIADNE_TESTING_EXPECT_EXCEPTION(z.support(Vector<Rational>(1u, Rational(1))));
        ARIADNE_TESTING_EXPECT_EXCEPTION(linear_image(Matrix<Rational>(1u, 1u, Rational(1)), z));
        error[0u] = Rational(-1);
        ARIADNE_TESTING_EXPECT_EXCEPTION(RationalZonotope(centre, generators, error));
    }

    /** @brief Qualify rational outer reduction, including ties and non-dyadic radii. */
    Void test_rational_reduction() {
        using Q = Rational;
        const Q third = Q(1) / Q(3);
        Vector<Q> centre(2u, third), error(2u, third);
        Matrix<Q> generators(2u, 4u, Q(0));
        // Scores: 0, 1, 1, 2. Prefer the newer column on a tie.
        generators[0u][0u] = third;
        generators[0u][1u] = Q(1);
        generators[1u][1u] = Q(1);
        generators[0u][2u] = Q(-1);
        generators[1u][2u] = Q(1);
        generators[0u][3u] = Q(2);
        generators[1u][3u] = Q(2);
        const RationalZonotope original(centre, generators, error);
        const auto bounds = original.native_bounding_box();

        auto reduced = original;
        reduced.reduce(2u);
        ARIADNE_TESTING_EXPECT_EQUAL(reduced.number_of_generators(), 2u);
        ARIADNE_TESTING_PROVE(reduced.generators()[0u][0u] == Q(-1));
        ARIADNE_TESTING_PROVE(reduced.generators()[1u][0u] == Q(1));
        ARIADNE_TESTING_PROVE(reduced.generators()[0u][1u] == Q(2));
        ARIADNE_TESTING_PROVE(reduced.generators()[1u][1u] == Q(2));
        ARIADNE_TESTING_PROVE(reduced.error()[0u] == Q(1) + Q(2) * third);
        ARIADNE_TESTING_PROVE(reduced.error()[1u] == Q(1) + third);

        auto boxed = reduced;
        boxed.reduce(0u);
        ARIADNE_TESTING_EXPECT_EQUAL(boxed.number_of_generators(), 0u);
        auto direct_box = original;
        direct_box.reduce(0u);
        auto unchanged = original;
        unchanged.reduce(5u);
        unchanged.reduce(4u);
        ARIADNE_TESTING_EXPECT_EQUAL(unchanged.number_of_generators(), 4u);
        for (SizeType i = 0u; i != 2u; ++i) {
            ARIADNE_TESTING_PROVE(reduced.centre()[i] == centre[i]);
            ARIADNE_TESTING_PROVE(boxed.centre()[i] == centre[i]);
            ARIADNE_TESTING_PROVE(unchanged.error()[i] == error[i]);
            ARIADNE_TESTING_PROVE(boxed.error()[i] == direct_box.error()[i]);
            for (SizeType j = 0u; j != 4u; ++j) {
                ARIADNE_TESTING_PROVE(unchanged.generators()[i][j] == generators[i][j]);
            }
            ARIADNE_TESTING_PROVE(reduced.native_bounding_box()[i].lower_bound() == bounds[i].lower_bound());
            ARIADNE_TESTING_PROVE(reduced.native_bounding_box()[i].upper_bound() == bounds[i].upper_bound());
            ARIADNE_TESTING_PROVE(boxed.native_bounding_box()[i].lower_bound() == bounds[i].lower_bound());
            ARIADNE_TESTING_PROVE(boxed.native_bounding_box()[i].upper_bound() == bounds[i].upper_bound());
        }
        // For each direction compare exact support, not only coordinate extrema.
        const RationalSupportFunctionSet reduced_support(reduced);
        for (Int x = -2; x <= 2; ++x) {
            for (Int y = -2; y <= 2; ++y) {
                Vector<Q> direction(2u, Q(x));
                direction[1u] = Q(y);
                ARIADNE_TESTING_PROVE(original.support(direction) <= reduced.support(direction));
                ARIADNE_TESTING_PROVE(reduced.support(direction) <= boxed.support(direction));
                ARIADNE_TESTING_PROVE(unchanged.support(direction) == original.support(direction));
                ARIADNE_TESTING_PROVE(reduced_support.support(direction) == reduced.support(direction));
            }
        }
        Vector<Q> oblique(2u, Q(1));
        oblique[1u] = Q(-1);
        ARIADNE_TESTING_PROVE(reduced.support(oblique) > original.support(oblique));
        ARIADNE_TESTING_EXPECT_EQUAL(original.number_of_generators(), 4u);
        boxed.reduce(0u);
        ARIADNE_TESTING_PROVE(boxed.support(oblique) == direct_box.support(oblique));
    }

    /** @brief Reuse the native backend and compare its rounded images with exact support. */
    template<class PR>
    Void check_validated(PR precision) {
        using Z = Zonotope<FloatBounds<PR>>;
        using F = typename Z::Raw;
        const F zero(0u, precision);
        const F one(1u, precision);
        Vector<F> centre(2u, one);
        Matrix<F> generators(2u, 1u, F(2u, precision));
        Vector<F> error(2u, zero);
        error[0u] = one;
        const Z z(centre, generators, error);
        Vector<F> d(2u, one);
        d[1u] = F(-1, precision);
        ARIADNE_TESTING_PROVE(z.support_upper_bound(d).raw() == one);
        const SupportFunctionSet<FloatBounds<PR>> support(z);
        ARIADNE_TESTING_PROVE(support.support_upper_bound(d).raw() == one);

        Matrix<F> map(2u, 2u, zero);
        map[0u][0u] = one;
        map[1u][0u] = one;
        const auto image = linear_image(map, z);
        ARIADNE_TESTING_PROVE(image.support_upper_bound(d).raw() == zero);
        ARIADNE_TESTING_PROVE(minkowski_sum(z, z).support_upper_bound(d).raw() == F(2u, precision));
        Vector<F> offset(2u, zero);
        offset[0u] = F(-2, precision);
        ARIADNE_TESTING_PROVE(translate(z, offset).support_upper_bound(d).raw() == F(-1, precision));

        auto reduced = z;
        reduced.reduce(0u);
        ARIADNE_TESTING_EXPECT_EQUAL(reduced.number_of_generators(), 0u);
        ARIADNE_TESTING_PROVE(reduced.support_upper_bound(d).raw() >= z.support_upper_bound(d).raw());
        ARIADNE_TESTING_EXPECT_EQUAL(z.number_of_generators(), 1u);

        Matrix<FloatBounds<PR>> uncertain(1u, 2u, FloatBounds<PR>(zero));
        uncertain[0u][0u] = FloatBounds<PR>(-1, 2, precision);
        const auto family = linear_image(uncertain, z);
        ARIADNE_TESTING_PROVE(family.support_upper_bound(Vector<F>(1u, one)).raw() >= F(8u, precision));

        const Z boxed(ExactBoxType::unit_box(2u), precision);
        ARIADNE_TESTING_PROVE(boxed.support_upper_bound(Vector<F>(2u, one)).raw() == F(2u, precision));
        ARIADNE_TESTING_PROVE(definitely(boxed.inside(ExactBoxType({FloatDPExactInterval(FloatDP(-2, dp), FloatDP(2, dp)),
                                                                    FloatDPExactInterval(FloatDP(-2, dp), FloatDP(2, dp))}))));
        const ValidatedEuclideanCompactSet wrapped(z);
        ARIADNE_TESTING_EXPECT_EQUAL(wrapped.dimension(), 2u);
    }

    /** @brief Check membership and disjointness with overlapping coordinate boxes. */
    template<class X>
    Void check_feasibility(const Zonotope<X>& diagonal, const typename Zonotope<X>::Raw& zero,
                           const typename Zonotope<X>::Raw& one) {
        using F = typename Zonotope<X>::Raw;
        const Vector<F> origin(2u, zero);
        Vector<F> endpoint(2u, one);
        ARIADNE_TESTING_PROVE(definitely(diagonal.contains(origin)));
        ARIADNE_TESTING_PROVE(definitely(diagonal.contains(endpoint)));
        endpoint[1u] = -one;
        ARIADNE_TESTING_PROVE(definitely(not diagonal.contains(endpoint)));

        Vector<F> offset(2u, zero);
        offset[1u] = one;
        const auto parallel = translate(diagonal, offset);
        ARIADNE_TESTING_PROVE(definitely(not diagonal.intersects(parallel)));
        ARIADNE_TESTING_PROVE(definitely(diagonal.intersects(diagonal)));
        Matrix<F> no_generators(2u, 0u, zero);
        const Zonotope<X> singleton(origin, no_generators);
        ARIADNE_TESTING_PROVE(definitely(singleton.contains(origin)));
        ARIADNE_TESTING_PROVE(definitely(not singleton.contains(endpoint)));
        ARIADNE_TESTING_PROVE(definitely(diagonal.intersects(singleton)));

        const ExactBoxType away({FloatDPExactInterval(FloatDP(1u, dp), FloatDP(1u, dp)),
                                 FloatDPExactInterval(FloatDP(-1, dp), FloatDP(-1, dp))});
        ARIADNE_TESTING_PROVE(definitely(diagonal.separated(away)));
        const ExactBoxType touching({FloatDPExactInterval(FloatDP(1u, dp), FloatDP(2u, dp)),
                                     FloatDPExactInterval(FloatDP(1u, dp), FloatDP(2u, dp))});
        ARIADNE_TESTING_PROVE(definitely(diagonal.intersects(touching)));
        ARIADNE_TESTING_PROVE(!definitely(diagonal.separated(touching)));
    }

    /** @brief Use the same exact certificate kernel for all three stored scalar types. */
    Void test_feasibility() {
        check_feasibility(RationalZonotope(Vector<Rational>(2u, Rational(0)),
                                           Matrix<Rational>(2u, 1u, Rational(1))),
                          Rational(0), Rational(1));
        const FloatDP dz(0u, dp), du(1u, dp);
        check_feasibility(FloatDPValidatedZonotope(Vector<FloatDP>(2u, dz),
                                                   Matrix<FloatDP>(2u, 1u, du)),
                          dz, du);
        const MultiplePrecision precision(80u);
        const FloatMP mz(0u, precision), mu(1u, precision);
        check_feasibility(FloatMPValidatedZonotope(Vector<FloatMP>(2u, mz),
                                                   Matrix<FloatMP>(2u, 1u, mu)),
                          mz, mu);

        // Non-dyadic centre and axis residuals, plus a disjoint point
        // strictly inside the coordinate enclosure of a correlated set.
        const Rational third = Rational(1) / Rational(3);
        Vector<Rational> centre(2u, third), error(2u, Rational(0));
        error[0u] = third;
        const RationalZonotope strip(centre, Matrix<Rational>(2u, 1u, Rational(1)), error);
        Vector<Rational> point(centre);
        point[0u] += third;
        ARIADNE_TESTING_PROVE(definitely(strip.contains(point)));
        point[0u] += third;
        ARIADNE_TESTING_PROVE(definitely(not strip.contains(point)));
    }

    /** @brief Qualify both native validated precisions. */
    Void test_validated() {
        check_validated(dp);
        check_validated(MultiplePrecision(80u));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_zonotope");
    ARIADNE_TESTING_ADD_TEST(TestZonotope, test_rational);
    ARIADNE_TESTING_ADD_TEST(TestZonotope, test_rational_reduction);
    ARIADNE_TESTING_ADD_TEST(TestZonotope, test_validated);
    ARIADNE_TESTING_ADD_TEST(TestZonotope, test_feasibility);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
