/***************************************************************************
 *            src/support_function_set.cpp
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

/** @file src/support_function_set.cpp
 *  @brief Certified support evaluation and lazy convex-set operations.
 */

#include <ostream>
#include <stdexcept>
#include <utility>

#include "set/support_function_set.hpp"

namespace Ariadne {

namespace {

using Raw = SupportFunctionSet::Raw;
using Bounds = SupportFunctionSet::Bounds;
using Upper = SupportFunctionSet::Upper;

// A numerical failure is explicit; never return a nonfinite certificate.
void require_finite(const Bounds& value) {
    if (!is_finite(value.lower_raw()) || !is_finite(value.upper_raw()) ||
        value.lower_raw() > value.upper_raw()) {
        throw std::overflow_error("SupportFunctionSet: nonfinite enclosure");
    }
}

Upper checked_upper(const Bounds& value) {
    require_finite(value);
    return Upper(value.upper_raw());
}

void check_direction(const Vector<Raw>& direction, DimensionType dimension) {
    ARIADNE_PRECONDITION(direction.size() == dimension);
    for (SizeType i = 0u; i != dimension; ++i) {
        ARIADNE_PRECONDITION(is_finite(direction[i]));
    }
}

// Reuse the matrix/vector product and bound any rounding of M^T d.
// The lower endpoint is an exact point direction; the coordinate box
// bounds the error between that point and every direction in the interval.
Upper transformed_support(const Matrix<Bounds>& transposed,
                          const SupportFunctionSet& set, const Vector<Raw>& direction) {
    const Vector<Bounds> enclosed_direction(transposed * Vector<Bounds>(direction));
    Vector<Raw> point(set.dimension(), Raw(0u, dp));
    const auto box = set.bounding_box();
    Bounds correction(0u, dp);
    for (SizeType i = 0u; i != set.dimension(); ++i) {
        const auto& component = enclosed_direction[i];
        require_finite(component);
        point[i] = component.lower_raw();
        const Bounds coordinate(box[i].lower_bound().raw(), box[i].upper_bound().raw());
        const Bounds radius = abs(coordinate);
        correction += Bounds(radius.upper_raw()) * abs(component - Bounds(point.get(i)));
    }
    return checked_upper(Bounds(set.support_upper_bound(point).raw()) + correction);
}

} // namespace

SupportFunctionSet::SupportFunctionSet(const Remainder& remainder)
    : _evaluate(std::make_shared<const Evaluator>(
          [remainder](const Vector<Raw>& direction) { return remainder.support(direction); })),
      _box(remainder.bounding_box()) {
    ARIADNE_PRECONDITION(remainder.dimension() != 0u);
}

SupportFunctionSet::SupportFunctionSet(const ExactBoxType& box)
    : SupportFunctionSet(Remainder::from_box(box, dp)) {}

SupportFunctionSet::SupportFunctionSet(DimensionType dimension, Evaluator evaluator)
    : _evaluate(std::make_shared<const Evaluator>(std::move(evaluator))), _box(dimension) {
    ARIADNE_PRECONDITION(dimension != 0u);
    const Raw zero(0u, dp);
    Vector<Raw> direction(dimension, zero);
    for (SizeType i = 0u; i != dimension; ++i) {
        direction[i] = Raw(1u, dp);
        const Raw upper = support_upper_bound(direction).raw();
        direction[i] = Raw(-1, dp);
        const Raw lower = neg(support_upper_bound(direction).raw());
        direction[i] = zero;
        const Bounds enclosure(lower, upper);
        require_finite(enclosure);
        _box[i] = make_interval(enclosure);
    }
}

DimensionType SupportFunctionSet::dimension() const {
    return _box.dimension();
}

SupportFunctionSet::Upper SupportFunctionSet::support_upper_bound(const Vector<Raw>& direction) const {
    check_direction(direction, dimension());
    const Raw zero(0u, dp);
    Bool is_zero = true;
    for (SizeType i = 0u; i != dimension(); ++i) {
        if (direction[i] != zero) {
            is_zero = false;
            break;
        }
    }
    if (is_zero) {
        return Upper(zero);
    }
    const Upper result = (*_evaluate)(direction);
    if (!is_finite(result.raw())) {
        throw std::overflow_error("SupportFunctionSet: nonfinite support");
    }
    return result;
}

UpperBoxType SupportFunctionSet::bounding_box() const {
    return _box;
}

ValidatedLowerKleenean SupportFunctionSet::inside(const ExactBoxType& box) const {
    ARIADNE_PRECONDITION(box.dimension() == dimension());
    return widen(_box).inside(box);
}

ValidatedLowerKleenean SupportFunctionSet::separated(const ExactBoxType& box) const {
    ARIADNE_PRECONDITION(box.dimension() == dimension());
    return widen(_box).separated(box);
}

SupportFunctionSet* SupportFunctionSet::clone() const {
    return new SupportFunctionSet(*this);
}

OutputStream& SupportFunctionSet::_write(OutputStream& os) const {
    return os << "SupportFunctionSet(dimension=" << dimension() << ", box=" << _box << ")";
}

SupportFunctionSet minkowski_sum(const SupportFunctionSet& first, const SupportFunctionSet& second) {
    ARIADNE_PRECONDITION(first.dimension() == second.dimension());
    return SupportFunctionSet(first.dimension(), [first, second](const Vector<Raw>& direction) {
        return checked_upper(Bounds(first.support_upper_bound(direction).raw()) +
                             Bounds(second.support_upper_bound(direction).raw()));
    });
}

SupportFunctionSet convex_hull(const SupportFunctionSet& first, const SupportFunctionSet& second) {
    ARIADNE_PRECONDITION(first.dimension() == second.dimension());
    return SupportFunctionSet(first.dimension(), [first, second](const Vector<Raw>& direction) {
        const Upper a = first.support_upper_bound(direction);
        const Upper b = second.support_upper_bound(direction);
        return a.raw() < b.raw() ? b : a;
    });
}

SupportFunctionSet translate(const SupportFunctionSet& set, const Vector<Raw>& displacement) {
    check_direction(displacement, set.dimension());
    const Vector<Bounds> offset(displacement);
    return SupportFunctionSet(set.dimension(), [set, offset](const Vector<Raw>& direction) {
        return checked_upper(Bounds(set.support_upper_bound(direction).raw()) +
                             dot(Vector<Bounds>(direction), offset));
    });
}

SupportFunctionSet linear_image(const Matrix<Raw>& matrix, const SupportFunctionSet& set) {
    return linear_image(Matrix<Bounds>(matrix), set);
}

SupportFunctionSet linear_image(const Matrix<Bounds>& matrix, const SupportFunctionSet& set) {
    ARIADNE_PRECONDITION(matrix.column_size() == set.dimension() && matrix.row_size() != 0u);
    for (SizeType i = 0u; i != matrix.row_size(); ++i) {
        for (SizeType j = 0u; j != matrix.column_size(); ++j) {
            require_finite(matrix[i][j]);
        }
    }
    const Matrix<Bounds> transposed(transpose(matrix));
    return SupportFunctionSet(matrix.row_size(), [transposed, set](const Vector<Raw>& direction) {
        return transformed_support(transposed, set, direction);
    });
}

} // namespace Ariadne
