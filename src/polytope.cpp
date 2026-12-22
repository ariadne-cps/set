/***************************************************************************
 *            src/polytope.cpp
 *
 *  Copyright  2007-20  Alberto Casagrande, Pieter Collins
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

/** @file src/polytope.cpp
 *  @brief Exact vertex-hull operations and two-dimensional projection.
 */

#include "set/polytope.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "algebra/matrix.hpp"
#include "algebra/vector.hpp"
#include "numeric/builtin.hpp"

namespace Ariadne {
namespace {

bool lexicographic_less_2d(const RationalPoint& lhs, const RationalPoint& rhs) {
    if (lhs[0] < rhs[0])
        return true;
    if (rhs[0] < lhs[0])
        return false;
    return lhs[1] < rhs[1];
}

bool same_point_2d(const RationalPoint& lhs, const RationalPoint& rhs) {
    return lhs[0] == rhs[0] && lhs[1] == rhs[1];
}

Rational oriented_area_twice(const RationalPoint& a,
                             const RationalPoint& b,
                             const RationalPoint& c) {
    return (b[0] - a[0]) * (c[1] - a[1]) -
           (b[1] - a[1]) * (c[0] - a[0]);
}

} // namespace

Polytope::Polytope(DimensionType dimension)
    : _dimension(dimension) {}

Polytope::Polytope(DimensionType dimension, const std::vector<VertexType>& points)
    : _dimension(dimension) {
    for (const auto& point: points) {
        this->new_vertex(point);
    }
}

void Polytope::new_vertex(const VertexType& point) {
    if (point.dimension() != _dimension) {
        throw std::invalid_argument("Polytope generator dimension does not match ambient dimension");
    }
    _vertices.push_back(point);
}

void Polytope::reduce2d() {
    if (_dimension != 2u) {
        throw std::invalid_argument("Polytope::reduce2d requires dimension two");
    }

    // Keep all original points immutable throughout the hull computation.
    // Sorting and maintaining indices avoids moving or assigning RationalPoint
    // instances while they may still be used by geometric predicates.
    std::vector<SizeType> order;
    order.reserve(_vertices.size());
    for (SizeType i = 0u; i != _vertices.size(); ++i) {
        if (_vertices[i].dimension() != 2u) {
            throw std::logic_error("Polytope contains a generator with invalid dimension");
        }
        order.push_back(i);
    }
    std::sort(order.begin(), order.end(),
              [this](SizeType lhs, SizeType rhs) {
                  return lexicographic_less_2d(_vertices[lhs], _vertices[rhs]);
              });
    order.erase(std::unique(order.begin(), order.end(),
                            [this](SizeType lhs, SizeType rhs) {
                                return same_point_2d(_vertices[lhs], _vertices[rhs]);
                            }),
                order.end());

    // The hull holds indices only. In particular, no point is modified by
    // either pass of the monotone-chain convex hull algorithm.
    std::vector<SizeType> hull;
    hull.reserve(2u * order.size());
    const Rational zero(0);

    for (const auto index: order) {
        // Keep the size guard separate: Rational comparisons return Ariadne
        // Boolean, whose overloaded conjunction does not short-circuit.
        while (hull.size() >= 2u) {
            if (oriented_area_twice(_vertices[hull[hull.size() - 2u]],
                                    _vertices[hull.back()], _vertices[index]) > zero)
                break;
            hull.pop_back();
        }
        hull.push_back(index);
    }
    const SizeType lower_size = hull.size();
    if (order.size() > 1u) {
        for (SizeType i = order.size() - 1u; i != 0u; --i) {
            const SizeType index = order[i - 1u];
            while (hull.size() > lower_size) {
                if (oriented_area_twice(_vertices[hull[hull.size() - 2u]],
                                        _vertices[hull.back()], _vertices[index]) > zero)
                    break;
                hull.pop_back();
            }
            hull.push_back(index);
        }
        hull.pop_back(); // Remove the repeated first vertex.
    }

    std::vector<VertexType> reduced;
    reduced.reserve(hull.size());
    for (const SizeType index: hull) {
        reduced.push_back(_vertices[index]);
    }
    _vertices.swap(reduced);
}

Polytope convex_hull(const Polytope& p1, const Polytope& p2) {
    if (p1.dimension() != p2.dimension()) {
        throw std::invalid_argument("Convex hull requires matching ambient dimensions");
    }
    Polytope result(p1.dimension());
    for (const auto& point: p1.vertices())
        result.new_vertex(point);
    for (const auto& point: p2.vertices())
        result.new_vertex(point);
    if (result.dimension() == 2u)
        result.reduce2d();
    return result;
}

Polytope project2d(const Polytope& p, SizeType xind, SizeType yind) {
    if (xind >= p.dimension() || yind >= p.dimension() || xind == yind) {
        throw std::invalid_argument("Invalid or repeated projection coordinates for Polytope");
    }
    Polytope result(2u);
    for (const auto& point: p.vertices()) {
        Vector<Rational> xy(2u, Rational(0));
        xy[0] = point[xind];
        xy[1] = point[yind];
        result.new_vertex(RationalPoint(xy));
    }
    result.reduce2d();
    return result;
}

RationalPoint mean_of_generators(const Polytope& p) {
    if (p.empty()) {
        throw std::invalid_argument("Cannot compute mean of an empty polytope's generators");
    }
    Vector<Rational> sum(p.dimension(), Rational(0));
    for (const auto& point: p.vertices()) {
        for (SizeType i = 0u; i != p.dimension(); ++i)
            sum[i] += point[i];
    }
    const Rational count(p.number_of_vertices());
    for (SizeType i = 0u; i != p.dimension(); ++i)
        sum[i] /= count;
    return RationalPoint(sum);
}

Polytope certified_support_polygon_2d(
    const std::array<double, 4>& bounds,
    const std::vector<CertifiedSupportHalfplane2d>& halfplanes) {
    const auto exact = [](double value) -> Rational {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Support polygon requires finite binary64 coefficients");
        }
        return Rational(ExactDouble(value));
    };
    const std::array<Rational, 4> exact_bounds = {
        exact(bounds[0]), exact(bounds[1]), exact(bounds[2]), exact(bounds[3])
    };
    std::vector<RationalSupportHalfplane2d> cuts;
    cuts.reserve(halfplanes.size());
    for (const auto& plane: halfplanes) {
        cuts.push_back({exact(plane.nx), exact(plane.ny), exact(plane.upper)});
    }
    return certified_rational_support_polygon_2d(exact_bounds, cuts);
}

Polytope certified_rational_support_polygon_2d(
    const std::array<Rational, 4>& bounds,
    const std::vector<RationalSupportHalfplane2d>& halfplanes) {
    using Vertex = std::pair<Rational, Rational>;
    for (const auto& bound: bounds) {
        if (!is_finite(bound)) {
            throw std::invalid_argument("Support polygon requires finite rational bounds");
        }
    }
    if (bounds[0] > bounds[1] || bounds[2] > bounds[3]) {
        throw std::invalid_argument("Support polygon initial box is reversed");
    }
    // Validate all coefficients even if an earlier cut makes the polygon empty.
    for (const auto& plane: halfplanes) {
        if (!is_finite(plane.nx) || !is_finite(plane.ny) || !is_finite(plane.upper)) {
            throw std::invalid_argument("Support polygon requires finite rational coefficients");
        }
    }
    std::vector<Vertex> clipped = {
        {bounds[0], bounds[2]},
        {bounds[1], bounds[2]},
        {bounds[1], bounds[3]},
        {bounds[0], bounds[3]}
    };
    const Rational zero(0);
    for (const auto& plane: halfplanes) {
        const Rational& a = plane.nx;
        const Rational& b = plane.ny;
        const Rational& c = plane.upper;
        const auto distance = [&](const Vertex& point) {
            return a * point.first + b * point.second - c;
        };

        std::vector<Vertex> next;
        if (clipped.empty())
            break;
        next.reserve(clipped.size() + 2u);
        Vertex previous = clipped.back();
        Rational previous_distance = distance(previous);
        for (const Vertex& current: clipped) {
            const Rational current_distance = distance(current);
            const bool was_inside = previous_distance <= zero;
            const bool is_inside = current_distance <= zero;
            if (was_inside != is_inside) {
                const Rational t = previous_distance / (previous_distance - current_distance);
                next.emplace_back(previous.first + t * (current.first - previous.first),
                                  previous.second + t * (current.second - previous.second));
            }
            if (is_inside)
                next.push_back(current);
            previous = current;
            previous_distance = current_distance;
        }
        clipped.swap(next);
    }

    // Use the generic exact V-polytope representation. Its reduction
    // removes duplicate/collinear generators and preserves degenerate sets.
    Polytope result(2u);
    for (const auto& vertex: clipped) {
        Vector<Rational> coordinates(2u, Rational(0));
        coordinates[0] = vertex.first;
        coordinates[1] = vertex.second;
        result.new_vertex(RationalPoint(coordinates));
    }
    result.reduce2d();
    return result;
}

Polytope certified_rational_support_polytope(
    const RationalBox& bounds,
    const std::vector<RationalSupportHalfspace>& halfspaces,
    SizeType max_bases) {
    using Q = Rational;
    const Q zero(0), one(1);
    const SizeType n = bounds.dimension();
    if (n == 0u || max_bases == 0u) {
        throw std::invalid_argument("Support polytope requires positive dimension and basis budget");
    }
    bool empty = false;
    for (SizeType i = 0u; i != n; ++i) {
        if (!is_finite(bounds[i].lower_bound()) || !is_finite(bounds[i].upper_bound())) {
            throw std::invalid_argument("Support polytope requires finite bounds");
        }
        if (bounds[i].lower_bound() > bounds[i].upper_bound()) {
            empty = true;
        }
    }
    for (const auto& cut: halfspaces) {
        if (cut.normal.size() != n || !is_finite(cut.upper)) {
            throw std::invalid_argument("Invalid support halfspace dimension or bound");
        }
        for (SizeType i = 0u; i != n; ++i) {
            if (!is_finite(cut.normal[i])) {
                throw std::invalid_argument("Nonfinite support halfspace normal");
            }
        }
    }
    Polytope result(n);
    if (empty) {
        return result;
    }

    // Count active bases exactly, without integer overflow. This also
    // bounds the work for degenerate and contradictory intersections.
    const SizeType limit = std::numeric_limits<SizeType>::max();
    if (n > (limit - halfspaces.size()) / 2u) {
        throw std::length_error("Too many support halfspaces");
    }
    const SizeType m = 2u * n + halfspaces.size();
    Q combinations(1);
    for (SizeType k = 1u; k <= n; ++k) {
        combinations *= Q(m - k + 1u);
        combinations /= Q(k);
        if (combinations > Q(max_bases)) {
            throw std::length_error("Support polytope active-basis budget exceeded");
        }
    }

    std::vector<RationalSupportHalfspace> cuts;
    cuts.reserve(m);
    for (SizeType i = 0u; i != n; ++i) {
        Vector<Q> direction(n, zero);
        direction[i] = one;
        cuts.push_back({direction, bounds[i].upper_bound()});
        direction[i] = -one;
        cuts.push_back({direction, -bounds[i].lower_bound()});
    }
    cuts.insert(cuts.end(), halfspaces.begin(), halfspaces.end());

    if (n > limit / n) {
        throw std::length_error("Support polytope basis matrix too large");
    }
    Matrix<Q> basis(n, n, zero);
    Vector<Q> rhs(n, zero);
    std::vector<SizeType> active(n);
    for (SizeType i = 0u; i != n; ++i) {
        active[i] = i;
    }
    while (true) {
        for (SizeType i = 0u; i != n; ++i) {
            const auto& cut = cuts[active[i]];
            rhs[i] = cut.upper;
            for (SizeType j = 0u; j != n; ++j) {
                basis[i][j] = cut.normal[j];
            }
        }
        try {
            const Vector<Q> vertex = solve(basis, rhs);
            // Do not accept a point unless the active equations and every
            // original inequality hold exactly.
            const Vector<Q> image(basis * vertex);
            for (SizeType i = 0u; i != n; ++i) {
                if (!is_finite(vertex[i]) || image[i] != rhs[i]) {
                    throw std::runtime_error("Exact support polytope basis solve failed");
                }
            }
            bool feasible = true;
            for (const auto& cut: cuts) {
                if (dot(cut.normal, vertex) > cut.upper) {
                    feasible = false;
                    break;
                }
            }
            if (feasible) {
                bool duplicate = false;
                for (const auto& existing: result.vertices()) {
                    bool equal = true;
                    for (SizeType i = 0u; i != n; ++i) {
                        if (existing[i] != vertex[i]) {
                            equal = false;
                            break;
                        }
                    }
                    if (equal) {
                        duplicate = true;
                        break;
                    }
                }
                if (!duplicate) {
                    result.new_vertex(RationalPoint(vertex));
                }
            }
        } catch (const SingularMatrixException&) {
            // A dependent active basis cannot identify a unique vertex.
        }
        SizeType k = n;
        while (k != 0u && active[k - 1u] == m - n + k - 1u) {
            --k;
        }
        if (k == 0u) {
            break;
        }
        ++active[k - 1u];
        for (SizeType i = k; i != n; ++i) {
            active[i] = active[i - 1u] + 1u;
        }
    }
    if (n == 2u) {
        result.reduce2d();
    }
    return result;
}

} // namespace Ariadne
