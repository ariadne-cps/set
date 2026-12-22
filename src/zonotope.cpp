/***************************************************************************
 *            src/zonotope.cpp
 *
 *  Copyright  2008-20  Alberto Casagrande, Pieter Collins
 *  Copyright  2026     Luca Geretti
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

/** @file src/zonotope.cpp
 *  @brief Exact rational generator operations for zonotopes.
 */

#include "set/zonotope.hpp"

#include <limits>

namespace Ariadne {
namespace Detail {

namespace {

/** @brief Allocate rational generator storage with checked size. */
Matrix<Rational> generator_matrix(SizeType rows, SizeType columns) {
    if (rows != 0u && columns > std::numeric_limits<SizeType>::max() / rows) {
        throw std::length_error("Zonotope: generator matrix too large");
    }
    return Matrix<Rational>(rows, columns, Rational(0));
}

/** @brief Guard column-count addition. */
SizeType generator_count(SizeType a, SizeType b) {
    if (b > std::numeric_limits<SizeType>::max() - a) {
        throw std::length_error("Zonotope: too many generators");
    }
    return a + b;
}

} // namespace

RationalZonotopeData::RationalZonotopeData(
    const Vector<Raw>& centre, const Matrix<Raw>& generators, const Vector<Raw>& error)
    : _centre(centre), _generators(generators), _error(error) {
    ARIADNE_PRECONDITION(centre.size() != 0u && generators.row_size() == centre.size() &&
                         error.size() == centre.size());
    for (SizeType i = 0u; i != dimension(); ++i) {
        ARIADNE_PRECONDITION(is_finite(centre[i]) && is_finite(error[i]) && error[i] >= Raw(0));
        for (SizeType j = 0u; j != number_of_generators(); ++j) {
            ARIADNE_PRECONDITION(is_finite(generators[i][j]));
        }
    }
}

RationalZonotopeData RationalZonotopeData::from_box(const BoxType& box) {
    ARIADNE_PRECONDITION(box.dimension() != 0u);
    Vector<Raw> centre(box.dimension(), Raw(0));
    Vector<Raw> radius(box.dimension(), Raw(0));
    for (SizeType i = 0u; i != box.dimension(); ++i) {
        const Raw lower = box[i].lower_bound();
        const Raw upper = box[i].upper_bound();
        ARIADNE_PRECONDITION(is_finite(lower) && is_finite(upper) && lower <= upper);
        centre[i] = (lower + upper) / Raw(2);
        radius[i] = (upper - lower) / Raw(2);
    }
    return RationalZonotopeData(centre, generator_matrix(box.dimension(), 0u), radius);
}

Rational RationalZonotopeData::support(const Vector<Raw>& direction) const {
    ARIADNE_PRECONDITION(direction.size() == dimension());
    for (SizeType i = 0u; i != dimension(); ++i) {
        ARIADNE_PRECONDITION(is_finite(direction[i]));
    }
    Raw value = dot(direction, _centre);
    const Vector<Raw> projected(transpose(_generators) * direction);
    for (SizeType j = 0u; j != projected.size(); ++j) {
        value += abs(projected[j]);
    }
    for (SizeType i = 0u; i != dimension(); ++i) {
        value += abs(direction[i]) * _error[i];
    }
    return value;
}

RationalBox RationalZonotopeData::bounding_box() const {
    BoxType result(dimension(), RationalInterval(Raw(0), Raw(0)));
    for (SizeType i = 0u; i != dimension(); ++i) {
        Raw radius = _error[i];
        for (SizeType j = 0u; j != number_of_generators(); ++j) {
            radius += abs(_generators[i][j]);
        }
        result[i] = RationalInterval(_centre[i] - radius, _centre[i] + radius);
    }
    return result;
}

RationalZonotopeData RationalZonotopeData::linear_image(const Matrix<Raw>& matrix) const {
    ARIADNE_PRECONDITION(matrix.column_size() == dimension() && matrix.row_size() != 0u);
    for (SizeType i = 0u; i != matrix.row_size(); ++i) {
        for (SizeType j = 0u; j != matrix.column_size(); ++j) {
            ARIADNE_PRECONDITION(is_finite(matrix[i][j]));
        }
    }
    SizeType axes = 0u;
    for (SizeType i = 0u; i != dimension(); ++i) {
        if (_error[i] != Raw(0)) {
            ++axes;
        }
    }
    Matrix<Raw> explicit_generators = generator_matrix(
        dimension(), generator_count(axes, number_of_generators()));
    SizeType column_index = 0u;
    for (SizeType i = 0u; i != dimension(); ++i) {
        if (_error[i] != Raw(0)) {
            explicit_generators[i][column_index++] = _error[i];
        }
    }
    for (SizeType i = 0u; i != dimension(); ++i) {
        for (SizeType j = 0u; j != number_of_generators(); ++j) {
            explicit_generators[i][axes + j] = _generators[i][j];
        }
    }
    return RationalZonotopeData(Vector<Raw>(matrix * _centre),
        Matrix<Raw>(matrix * explicit_generators), Vector<Raw>(matrix.row_size(), Raw(0)));
}

RationalZonotopeData RationalZonotopeData::minkowski_sum(const RationalZonotopeData& other) const {
    ARIADNE_PRECONDITION(dimension() == other.dimension());
    Matrix<Raw> generators = generator_matrix(
        dimension(), generator_count(number_of_generators(), other.number_of_generators()));
    for (SizeType i = 0u; i != dimension(); ++i) {
        for (SizeType j = 0u; j != number_of_generators(); ++j) {
            generators[i][j] = _generators[i][j];
        }
        for (SizeType j = 0u; j != other.number_of_generators(); ++j) {
            generators[i][number_of_generators() + j] = other._generators[i][j];
        }
    }
    return RationalZonotopeData(Vector<Raw>(_centre + other._centre), generators,
                                 Vector<Raw>(_error + other._error));
}

} // namespace Detail
} // namespace Ariadne
