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

#include "geometry/generator_reduction.hpp"

#include "linear-programming/linear_simplex_algorithm.hpp"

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

/** @brief Certify feasibility of A*z=b, -1<=z_j<=1.
 *
 *  Use the existing exact simplex as a candidate producer. Artificial
 *  positive/negative residual variables make the phase-I equality matrix
 *  full row rank, even for points and lower-dimensional zonotopes. Every
 *  positive answer is checked against the original equations and bounds.
 *  Every negative answer is checked by a strict rational separating
 *  functional. Solver failure or absent evidence is inconclusive.
 */
ValidatedKleenean generator_feasible(const Matrix<Rational>& original,
                                     const Vector<Rational>& rhs) {
    using Q = Rational;
    const SizeType m = original.row_size();
    const SizeType n = original.column_size();
    const Q zero(0), one(1);
    ARIADNE_PRECONDITION(rhs.size() == m);
    if (n == 0u) {
        for (SizeType i = 0u; i != m; ++i) {
            if (rhs[i] != zero) {
                return false;
            }
        }
        return true;
    }

    // Axis separation is an exact and cheap certificate, also useful
    // when the original matrix has zero or dependent rows.
    for (SizeType i = 0u; i != m; ++i) {
        Q radius(0);
        for (SizeType j = 0u; j != n; ++j) {
            radius += abs(original[i][j]);
        }
        if (abs(rhs[i]) > radius) {
            return false;
        }
    }

    const SizeType total = generator_count(n, generator_count(m, m));
    Matrix<Q> A = generator_matrix(m, total);
    Matrix<Q> inverse_basis = generator_matrix(m, m);
    Vector<Q> lower(total, zero), upper(total, zero), cost(total, zero);
    Array<Slackness> types(total);
    Array<SizeType> permutation(total);
    for (SizeType j = 0u; j != total; ++j) {
        types[j] = Slackness::LOWER;
    }
    for (SizeType j = 0u; j != n; ++j) {
        lower[j] = -one;
        upper[j] = one;
    }
    for (SizeType i = 0u; i != m; ++i) {
        Q residual = rhs[i];
        Q radius = abs(rhs[i]) + one;
        for (SizeType j = 0u; j != n; ++j) {
            A[i][j] = original[i][j];
            residual += original[i][j];
            radius += abs(original[i][j]);
        }
        const SizeType positive = n + i;
        const SizeType negative = n + m + i;
        A[i][positive] = one;
        A[i][negative] = -one;
        upper[positive] = radius;
        upper[negative] = radius;
        cost[positive] = one;
        cost[negative] = one;
        const bool positive_basis = residual >= zero;
        const SizeType basic = positive_basis ? positive : negative;
        permutation[i] = basic;
        types[basic] = Slackness::BASIS;
        inverse_basis[i][i] = positive_basis ? one : -one;
    }
    SizeType next = m;
    for (SizeType j = 0u; j != total; ++j) {
        if (types[j] != Slackness::BASIS) {
            permutation[next++] = j;
        }
    }

    try {
        const RationalLinearSimplexSolver solver;
        const Vector<Q> candidate = solver.hotstarted_minimise(
            cost, lower, upper, A, rhs, types, permutation, inverse_basis);

        // Do not infer membership merely from an optimizer's status.
        Vector<Q> coefficients(n, zero);
        bool in_bounds = true;
        for (SizeType j = 0u; j != n; ++j) {
            coefficients[j] = candidate[j];
            if (!is_finite(coefficients[j]) || abs(coefficients[j]) > one) {
                in_bounds = false;
            }
        }
        if (in_bounds) {
            const Vector<Q> image(original * coefficients);
            bool equal = true;
            for (SizeType i = 0u; i != m; ++i) {
                if (image[i] != rhs[i]) {
                    equal = false;
                }
            }
            if (equal) {
                return true;
            }
        }

        // Candidate dual: y = B^T*c_B, with B the inverse basis matrix.
        // Its feasibility or optimality is irrelevant to the final proof.
        Vector<Q> basic_cost(m, zero);
        for (SizeType i = 0u; i != m; ++i) {
            if (permutation[i] >= total) {
                return indeterminate;
            }
            basic_cost[i] = cost[permutation[i]];
        }
        const Vector<Q> y(transpose(inverse_basis) * basic_cost);
        for (SizeType i = 0u; i != m; ++i) {
            if (!is_finite(y[i])) {
                return indeterminate;
            }
        }
        const Vector<Q> dual(transpose(original) * y);
        Q support(0);
        for (SizeType j = 0u; j != n; ++j) {
            support += abs(dual[j]);
        }
        if (abs(dot(y, rhs)) > support) {
            return false;
        }
    } catch (const std::exception&) {
        return indeterminate;
    }
    return indeterminate;
}

/** @brief Append explicit generator columns and nonzero axis radii. */
SizeType append_generators(Matrix<Rational>& result, SizeType first,
                           const RationalZonotopeData& data) {
    for (SizeType j = 0u; j != data.number_of_generators(); ++j) {
        for (SizeType i = 0u; i != data.dimension(); ++i) {
            result[i][first] = data.generators()[i][j];
        }
        ++first;
    }
    for (SizeType i = 0u; i != data.dimension(); ++i) {
        if (data.error()[i] != Rational(0)) {
            result[i][first++] = data.error()[i];
        }
    }
    return first;
}

/** @brief Count explicit and nonzero independent axis generators. */
SizeType total_generators(const RationalZonotopeData& data) {
    SizeType axes = 0u;
    for (SizeType i = 0u; i != data.dimension(); ++i) {
        if (data.error()[i] != Rational(0)) {
            ++axes;
        }
    }
    return generator_count(data.number_of_generators(), axes);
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

void RationalZonotopeData::reduce(SizeType max_generators) {
    reduce_affine_generators<Rational>(_generators, _error, max_generators);
}

ValidatedKleenean RationalZonotopeData::contains(const Vector<Raw>& point) const {
    ARIADNE_PRECONDITION(point.size() == dimension());
    for (SizeType i = 0u; i != dimension(); ++i) {
        ARIADNE_PRECONDITION(is_finite(point[i]));
    }
    Matrix<Raw> generators = generator_matrix(dimension(), total_generators(*this));
    append_generators(generators, 0u, *this);
    return generator_feasible(generators, Vector<Raw>(point - _centre));
}

ValidatedKleenean RationalZonotopeData::intersects(const RationalZonotopeData& other) const {
    ARIADNE_PRECONDITION(dimension() == other.dimension());
    Matrix<Raw> generators = generator_matrix(
        dimension(), generator_count(total_generators(*this), total_generators(other)));
    const SizeType next = append_generators(generators, 0u, *this);
    // Each coefficient ranges over a symmetric interval; changing the sign
    // of the other set's columns is unnecessary.
    append_generators(generators, next, other);
    return generator_feasible(generators, Vector<Raw>(other._centre - _centre));
}

} // namespace Detail
} // namespace Ariadne
