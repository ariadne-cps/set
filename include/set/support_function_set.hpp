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
 *  @brief Compact convex sets represented by certified directional support.
 */

#ifndef ARIADNE_SUPPORT_FUNCTION_SET_HPP
#define ARIADNE_SUPPORT_FUNCTION_SET_HPP

#include <functional>
#include <memory>

#include "geometry/affine_remainder.hpp"
#include "geometry/set_interface.hpp"

namespace Ariadne {

/** @brief Nonempty compact convex set with a certified upper support oracle.
 *
 *  The mathematical set is defined by the originating leaf and the
 *  geometric operations applied to it. An evaluation is a finite outward
 *  upper bound on its support, not necessarily an exact support value.
 *  Copies own immutable shared evaluators. Arbitrary point directions
 *  are supported; there is no fixed template of sampled directions.
 *
 *  This initial implementation uses double precision and exposes only
 *  upper geometric evidence, not the LocatedSet contract.
 */
class SupportFunctionSet
    : public ValidatedEuclideanCompactSetInterface {
  public:
    using Raw = FloatDP;
    using Bounds = FloatDPBounds;
    using Upper = FloatDPUpperBound;
    using Remainder = AffineRemainder<DoublePrecision>;

    /** @brief Own a copy of the native affine-generator enclosure.
     *  @pre The ambient dimension is positive.
     */
    explicit SupportFunctionSet(const Remainder& remainder);

    /** @brief Enclose a finite nonempty exact box using Geometry's native adapter. */
    explicit SupportFunctionSet(const ExactBoxType& box);

    /** @brief Return the ambient dimension. */
    DimensionType dimension() const override;

    /** @brief Evaluate a finite certified support upper bound.
     *  @pre The direction has matching dimension and finite components.
     *  @throws std::overflow_error If finite arithmetic cannot be certified.
     */
    Upper support_upper_bound(const Vector<Raw>& direction) const;

    /** @brief Return a certified coordinate enclosure. */
    UpperBoxType bounding_box() const override;

    /** @brief Certify strict inclusion in the interior of a box. */
    ValidatedLowerKleenean inside(const ExactBoxType& box) const override;

    /** @brief Certify separation using the coordinate enclosure.
     *  Failure to certify is not evidence of intersection.
     */
    ValidatedLowerKleenean separated(const ExactBoxType& box) const override;

    /** @brief Return an independently owned handle with the same set semantics. */
    SupportFunctionSet* clone() const override;

    /** @brief Write a description of the set and its coordinate enclosure. */
    OutputStream& _write(OutputStream& os) const override;

    /** @brief Represent the Minkowski sum, with independent operands. */
    friend SupportFunctionSet minkowski_sum(const SupportFunctionSet& first, const SupportFunctionSet& second);

    /** @brief Represent the closed convex hull of two sets. */
    friend SupportFunctionSet convex_hull(const SupportFunctionSet& first, const SupportFunctionSet& second);

    /** @brief Translate by a finite point vector. */
    friend SupportFunctionSet translate(const SupportFunctionSet& set, const Vector<Raw>& displacement);

    /** @brief Represent the image under an exact point matrix. */
    friend SupportFunctionSet linear_image(const Matrix<Raw>& matrix, const SupportFunctionSet& set);

    /** @brief Represent the convex hull of images under an interval matrix family.
     *  Each matrix entry ranges independently over its supplied interval.
     */
    friend SupportFunctionSet linear_image(const Matrix<Bounds>& matrix, const SupportFunctionSet& set);

  private:
    using Evaluator = std::function<Upper(const Vector<Raw>&)>;

    /** @brief Construct from an internal certified evaluator and cache its coordinate bounds. */
    SupportFunctionSet(DimensionType dimension, Evaluator evaluator);

    std::shared_ptr<const Evaluator> _evaluate;
    UpperBoxType _box;
};

SupportFunctionSet minkowski_sum(const SupportFunctionSet& first, const SupportFunctionSet& second);
SupportFunctionSet convex_hull(const SupportFunctionSet& first, const SupportFunctionSet& second);
SupportFunctionSet translate(const SupportFunctionSet& set, const Vector<FloatDP>& displacement);
SupportFunctionSet linear_image(const Matrix<FloatDP>& matrix, const SupportFunctionSet& set);
SupportFunctionSet linear_image(const Matrix<FloatDPBounds>& matrix, const SupportFunctionSet& set);

} // namespace Ariadne

#endif // ARIADNE_SUPPORT_FUNCTION_SET_HPP
