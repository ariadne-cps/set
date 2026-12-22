/***************************************************************************
 *            set/polytope.hpp
 *
 *  Copyright  2005-20  Alberto Casagrande, Pieter Collins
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

/** @file set/polytope.hpp
 *  @brief Exact vertex-represented polytopes and two-dimensional projections.
 */

#ifndef ARIADNE_POLYTOPE_HPP
#define ARIADNE_POLYTOPE_HPP

#include <array>
#include <optional>
#include <vector>

#include "geometry/box.hpp"
#include "geometry/point.hpp"
#include "numeric/rational.hpp"
#include "utility/typedefs.hpp"

namespace Ariadne {

/** @brief A bounded convex polytope represented by the convex hull of exact rational points.
 *
 *  The ambient dimension is retained even when no vertices are present. In
 *  dimensions greater than two, the stored points need not be extreme; no
 *  general vertex/facet conversion or arbitrary-dimensional hull reduction is
 *  implied by this representation.
 */
class RationalVertexPolytope {
  public:
    using VertexType = RationalPoint;
    using ConstIterator = std::vector<VertexType>::const_iterator;

    /** @brief Construct the empty zero-dimensional polytope. */
    RationalVertexPolytope() = default;
    /** @brief Construct an empty polytope with specified ambient dimension. */
    explicit RationalVertexPolytope(DimensionType dimension);
    /** @brief Construct the convex hull of the supplied points in a specified ambient dimension. */
    RationalVertexPolytope(DimensionType dimension, const std::vector<VertexType>& points);

    /** @brief Return the ambient dimension, including for empty polytopes. */
    DimensionType dimension() const { return _dimension; }
    /** @brief Return true if the generating set has no points. */
    bool empty() const { return _vertices.empty(); }
    /** @brief Return the number of stored generating points; some may be non-extreme. */
    SizeType number_of_vertices() const { return _vertices.size(); }
    /** @brief Return the selected generating point. */
    const VertexType& vertex(SizeType i) const { return _vertices.at(i); }
    /** @brief Return the stored generating points. */
    const std::vector<VertexType>& vertices() const { return _vertices; }
    /** @brief Return the first generating point. */
    ConstIterator vertices_begin() const { return _vertices.begin(); }
    /** @brief Return the one-past-the-last generating point. */
    ConstIterator vertices_end() const { return _vertices.end(); }

    /** @brief Adjoin a point to the generating set, preserving ambient dimension. */
    void new_vertex(const VertexType& point);
    /** @brief Remove non-extreme and duplicate generators in 2D using exact predicates.
     *
     *  Throws for dimensions other than two. Correctly handles the empty,
     *  singleton and collinear cases without constructing an artificial area.
     */
    void reduce2d();

  private:
    DimensionType _dimension = 0u;
    std::vector<VertexType> _vertices;
};

/** @brief A halfplane nx*x+ny*y<=upper, interpreted as exact binary64 dyadics.
 *
 *  The calling algorithm must establish that upper is a conservative
 *  support bound. Exact clipping cannot certify an incorrectly supplied cut.
 */
struct CertifiedSupportHalfplane2d {
    double nx;
    double ny;
    double upper;
};

/** @brief Intersect a certified enclosing box and certified halfplanes exactly.
 *
 *  All binary64 coefficients are converted to exact rationals before any
 *  predicate or intersection. The result encloses the original projected
 *  set if and only if the caller supplied an enclosing box and sound support
 *  upper bounds. No heuristic clipping epsilon or display conversion occurs.
 *  Invalid or nonfinite inputs throw. Empty and degenerate intersections
 *  are returned explicitly.
 */
RationalVertexPolytope certified_support_polygon_2d(
    const std::array<double, 4>& bounds,
    const std::vector<CertifiedSupportHalfplane2d>& halfplanes);

/** @brief Exact rational halfplane nx*x+ny*y<=upper. */
struct RationalSupportHalfplane2d {
    Rational nx;
    Rational ny;
    Rational upper;
};

/** @brief Intersect a finite rational box and rational halfplanes exactly.
 *  Bounds are ordered as xmin,xmax,ymin,ymax. The caller must certify
 *  every enclosing bound and cut. No conversion to binary64 is performed.
 */
RationalVertexPolytope certified_rational_support_polygon_2d(
    const std::array<Rational, 4>& bounds,
    const std::vector<RationalSupportHalfplane2d>& halfplanes);

/** @brief Exact rational halfspace normal*x<=upper in arbitrary dimension. */
struct RationalSupportHalfspace {
    Vector<Rational> normal;
    Rational upper;
};

namespace Detail {
/** @brief Exact support of a finite ordered rational box in a matching rational direction. */
Rational rational_box_support(const RationalBox& box, const Vector<Rational>& direction);
} // namespace Detail

/** @brief Bounded exact H-polytope, stored without enumerating vertices.
 *
 *  Represents the intersection of a finite rational box and rational
 *  halfspaces. Exact primal/dual evidence is checked independently of
 *  the existing simplex solver. An unsuccessful optimization never
 *  manufactures an exact support value or a feasibility conclusion.
 */
class RationalHalfspacePolytope {
  public:
    /** @brief Own finite box bounds and halfspaces and certify feasibility when possible. */
    RationalHalfspacePolytope(const RationalBox& bounds,
                              const std::vector<RationalSupportHalfspace>& halfspaces);

    /** @brief Ambient dimension, including for empty intersections. */
    DimensionType dimension() const { return _bounds.dimension(); }
    /** @brief Original enclosing coordinate box, not necessarily tight. */
    const RationalBox& enclosing_box() const { return _bounds; }
    /** @brief Stored halfspaces; coordinate bounds are implicit. */
    const std::vector<RationalSupportHalfspace>& halfspaces() const { return _halfspaces; }
    /** @brief Validated emptiness, which may remain indeterminate. */
    ValidatedKleenean is_empty() const { return _empty; }

    /** @brief Exact support, or -infinity for certified emptiness.
     *  Throws if matching primal and dual certificates cannot be obtained.
     */
    Rational support(const Vector<Rational>& direction) const;

    /** @brief Certified upper support, falling back to the enclosing box.
     *  Returns -infinity only for independently certified emptiness.
     */
    Rational support_upper_bound(const Vector<Rational>& direction) const;

  private:
    RationalBox _bounds;
    std::vector<RationalSupportHalfspace> _halfspaces;
    ValidatedKleenean _empty = indeterminate;

    /** @brief Verified upper bound and optional attained objective value. */
    struct Evidence {
        Rational upper;
        std::optional<Rational> attained;
    };

    /** @brief Produce and verify directional primal and dual evidence. */
    Evidence evaluate(const Vector<Rational>& direction) const;
};

/** @brief Enumerate the vertices of a finite rational box intersected with halfspaces.
 *
 *  The caller must certify containment by the box and each cut. The result
 *  is the exact intersection, including empty and lower-dimensional cases.
 *  Enumerate all ambient-dimensional active bases, solving their equalities
 *  using Algebra. max_bases bounds the number of candidate bases, not the
 *  arithmetic cost per basis. If the combinatorial count exceeds the budget,
 *  throw std::length_error before enumeration; never return a partial hull.
 *  Intended for small dimensions and modest cut counts. Use the dedicated
 *  exact clipping routine for large two-dimensional cut lists.
 */
RationalVertexPolytope certified_rational_support_polytope(
    const RationalBox& bounds,
    const std::vector<RationalSupportHalfspace>& halfspaces,
    SizeType max_bases);

/** @brief Convex hull of two vertex-represented polytopes of the same ambient dimension. */
RationalVertexPolytope convex_hull(const RationalVertexPolytope& p1, const RationalVertexPolytope& p2);

/** @brief Exact convex hull of a coordinate projection, without an N-dimensional hull computation.
 *
 *  The two coordinates must be distinct and valid even if the polytope is
 *  empty. This operation is geometric, not a drawing operation.
 */
RationalVertexPolytope project2d(const RationalVertexPolytope& p, SizeType xind, SizeType yind);

/** @brief Arithmetic mean of the stored generators, not the polytope's volume centroid.
 *
 *  Throws if the polytope has no generators.
 */
RationalPoint mean_of_generators(const RationalVertexPolytope& p);

} // namespace Ariadne

#endif /* ARIADNE_POLYTOPE_HPP */
