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

#include "logging/test_runner.hpp"
#include "numeric/rational.hpp"
#include "set/support_function_set.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {

using R = SupportFunctionSet::Remainder;
using Raw = SupportFunctionSet::Raw;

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

    /** @brief Negative support and correlation must survive the native adapter. */
    Void test_native_leaf() {
        const SupportFunctionSet set(box(2, 4, -1, 1));
        ARIADNE_TESTING_EXPECT_EQUAL(set.dimension(), 2u);
        ARIADNE_TESTING_PROVE(set.support_upper_bound(direction(-1, 0)).raw() == Raw(-2, dp));
        ARIADNE_TESTING_PROVE(set.support_upper_bound(direction(0, 0)).raw() == Raw(0u, dp));
        ARIADNE_TESTING_PROVE(set.support_upper_bound(direction(1, -2)).raw() == Raw(6u, dp));

        const Matrix<Raw> generators(2u, 1u, Raw(3u, dp));
        const R remainder(direction(1, 0), generators, direction(0, 0));
        const SupportFunctionSet correlated(remainder);
        ARIADNE_TESTING_PROVE(correlated.support_upper_bound(direction(1, -1)).raw() == Raw(1u, dp));
        ARIADNE_TESTING_PROVE(correlated.support_upper_bound(direction(1, 1)).raw() == Raw(7u, dp));

        const auto enclosed = correlated.bounding_box();
        ARIADNE_TESTING_PROVE(enclosed[0u].lower_bound().raw() == Raw(-2, dp));
        ARIADNE_TESTING_PROVE(enclosed[1u].upper_bound().raw() == Raw(3u, dp));

        std::unique_ptr<SupportFunctionSet> copy(correlated.clone());
        ARIADNE_TESTING_PROVE(copy->support_upper_bound(direction(1, -1)).raw() == Raw(1u, dp));
        ARIADNE_TESTING_EXPECT_EXCEPTION(set.support_upper_bound(Vector<Raw>(1u, Raw(1u, dp))));
        ARIADNE_TESTING_EXPECT_EXCEPTION(SupportFunctionSet(R(0u, dp)));
    }

    /** @brief Support identities hold in arbitrary directions after operands expire. */
    Void test_composition() {
        const auto sum = minkowski_sum(SupportFunctionSet(box(-1, 1, 2, 3)),
                                       SupportFunctionSet(box(3, 5, -2, 0)));
        ARIADNE_TESTING_PROVE(sum.support_upper_bound(direction(2, -3)).raw() == Raw(12u, dp));
        const auto shifted = translate(sum, direction(-4, 1));
        ARIADNE_TESTING_PROVE(shifted.support_upper_bound(direction(2, -3)).raw() == Raw(1u, dp));
        const auto hull = convex_hull(SupportFunctionSet(box(0, 0, 2, 2)),
                                      SupportFunctionSet(box(2, 2, 0, 0)));
        ARIADNE_TESTING_PROVE(hull.support_upper_bound(direction(1, 1)).raw() == Raw(2u, dp));
        ARIADNE_TESTING_PROVE(hull.support_upper_bound(direction(-1, -1)).raw() == Raw(-2, dp));
        ARIADNE_TESTING_PROVE(hull.support_upper_bound(direction(3, -1)).raw() == Raw(6u, dp));
    }

    /** @brief Singular and rectangular maps preserve directional dependencies. */
    Void test_linear_images() {
        const SupportFunctionSet square(box(-1, 1, -1, 1));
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
        const SupportFunctionSet initial(box(-1, 1, 0, 0));
        Matrix<FloatDPBounds> uncertain(1u, 2u, FloatDPBounds(0u, dp));
        uncertain[0u][0u] = FloatDPBounds(-1, 2, dp);
        const auto interval = linear_image(uncertain, initial);
        ARIADNE_TESTING_PROVE(interval.support_upper_bound(Vector<Raw>(1u, Raw(1u, dp))).raw() >= Raw(2u, dp));
        ARIADNE_TESTING_PROVE(interval.support_upper_bound(Vector<Raw>(1u, Raw(-1, dp))).raw() >= Raw(2u, dp));

        const FloatDPBounds factor = FloatDPBounds(1u, dp) + FloatDPBounds(Raw::eps(dp));
        const Raw f = factor.upper_raw();
        const SupportFunctionSet point(R::from_bounds(Vector<FloatDPBounds>(1u, FloatDPBounds(f))));
        const auto image = linear_image(Matrix<Raw>(1u, 1u, f), point);
        const Vector<Raw> query(1u, f);
        // Compare with exact dyadic arithmetic, not another rounded bound.
        const Rational exact_f(ExactDouble(f.get_d()));
        const Rational reference = exact_f * exact_f * exact_f;
        const Rational certified(ExactDouble(image.support_upper_bound(query).raw().get_d()));
        ARIADNE_TESTING_PROVE(certified >= reference);

        const FloatDPBounds huge(Raw(ExactDouble(1e308), dp));
        const SupportFunctionSet large(R::from_bounds(Vector<FloatDPBounds>(1u, huge)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(large.support_upper_bound(Vector<Raw>(1u, Raw(2u, dp))));
    }

    /** @brief Only positive coordinate enclosure certificates are exposed. */
    Void test_geometric_predicates() {
        const SupportFunctionSet set(box(-1, 1, -1, 1));
        ARIADNE_TESTING_PROVE(definitely(set.inside(box(-2, 2, -2, 2))));
        ARIADNE_TESTING_PROVE(!definitely(set.inside(box(-1, 1, -1, 1))));
        ARIADNE_TESTING_PROVE(definitely(set.separated(box(2, 3, 0, 1))));
        ARIADNE_TESTING_PROVE(!definitely(set.separated(box(1, 2, 0, 1))));
        ARIADNE_TESTING_EXPECT_EXCEPTION(set.inside(ExactBoxType::unit_box(1u)));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_support_function_set");
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_native_leaf);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_composition);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_linear_images);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_uncertainty_and_rounding);
    ARIADNE_TESTING_ADD_TEST(TestSupportFunctionSet, test_geometric_predicates);
    return Ariadne::Testing::run_logging_suite(ariadne_test_suite, argc, argv);
}
