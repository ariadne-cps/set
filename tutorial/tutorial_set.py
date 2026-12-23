#!/usr/bin/env python3
# tutorial_set.py
# Copyright  2026  Luca Geretti
#
# This file is part of Ariadne.
#
# Ariadne is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# Ariadne is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with Ariadne.  If not, see <https://www.gnu.org/licenses/>.

"""Concrete sets and curves: companion to tutorial_set.cpp."""
import builtins

from pyariadne_set import *

def section(title):
    print(f"\n== {title} ==")

def show(name, value):
    print(f"{name}: {value}")

def tutorial_rational_convex_sets():
    section("Rational zonotopes and support functions")
    zero, one = Rational(0), Rational(1)
    third = one / Rational(3)
    centre = RationalVector(2, third)
    segment = RationalZonotope(centre, RationalMatrix(2, 1, one))
    normal = RationalVector([one, -one])
    opposite = RationalVector([-one, one])
    cuts = [normal, opposite]
    show("zonotope", segment)
    show("exact support in direction (1,-1)", segment.support(normal))
    show("contains centre", segment.contains(centre))
    show("coordinate bounds", segment.native_bounding_box())
    reduced = RationalZonotope(segment)
    reduced.reduce(0)
    # Exact arithmetic still gives an outer approximation after reduction.
    show("reduced generator count", reduced.number_of_generators())
    show("reduced support in direction (1,-1)", reduced.support(normal))

    support = RationalSupportFunctionSet(segment)
    shifted = translate(support, normal)
    hull = convex_hull(support, shifted)
    total = minkowski_sum(support, support)
    show("translated support", shifted.support(normal))
    show("convex hull support", hull.support(normal))
    show("sum support in direction (1,1)", total.support(RationalVector(2, one)))
    show("identity image support", linear_image(RationalMatrix.identity(2), support).support(normal))
    show("lazy sum depth", total.evaluation_complexity().depth)
    show("lazy sum node visits", total.evaluation_complexity().node_visits)
    polygon = support.outer_project2d(0, 1, cuts)
    show("outer polygon vertex count", polygon.number_of_vertices())
    show("first exact vertex", polygon.vertex(0))
    detached = total.outer_approximation_if_over_budget(1, 1, cuts)
    show("materialized sum depth", detached.evaluation_complexity().depth)
    show("materialized sum support", detached.support(normal))
    show("box-only support", support.outer_box_approximation().support(normal))

    section("Rational H/V polytopes in three dimensions")
    # Ariadne also exports range() for polynomial enclosures.
    bounds = RationalBox([RationalInterval(-one, one) for _ in builtins.range(3)])
    xy = RationalVector([one, -one, zero])
    xz = RationalVector([one, zero, -one])
    directions = [xy, RationalVector([-one, one, zero]),
                  xz, RationalVector([-one, zero, one])]
    # Four inequalities impose x=y=z. H support needs no vertex enumeration.
    halfspaces = [RationalSupportHalfspace(d, zero) for d in directions]
    h = RationalHalfspacePolytope(bounds, halfspaces)
    show("H-polytope empty", h.is_empty())
    show("H-polytope diagonal support", h.support(RationalVector(3, one)))
    h_support = RationalSupportFunctionSet.from_halfspace_polytope(h)
    show("H-leaf correlation support", h_support.support(xy))
    # Enumerate only when the candidate-basis count fits the explicit budget.
    v = certified_rational_support_polytope(bounds, halfspaces, 120)
    show("V-polytope vertex count", v.number_of_vertices())
    show("V-leaf diagonal support", RationalSupportFunctionSet(v).support(RationalVector(3, one)))
    show("H materialization support", h_support.outer_halfspace_approximation(directions).support(xy))
    show("V materialization vertex count", h_support.outer_polytope(directions, 120).number_of_vertices())
    show("empty support set", RationalSupportFunctionSet.empty_set(3).is_empty())


def tutorial_validated_convex_sets(precision, prefix, label, affine_set):
    import pyariadne_set as ar

    section(label + " zonotopes and support functions")
    raw = getattr(ar, prefix)
    vector = getattr(ar, prefix + "Vector")
    matrix = getattr(ar, prefix + "Matrix")
    bounds_matrix = getattr(ar, prefix + "BoundsMatrix")
    zonotope = getattr(ar, prefix + "ValidatedZonotope")
    support_set = getattr(ar, prefix + "ValidatedSupportFunctionSet")
    zero, one = raw(0, precision), raw(1, precision)
    centre = vector(2, zero)
    segment = zonotope(centre, matrix(2, 1, one))
    normal = vector(2, one)
    normal[1] = -one
    opposite = vector(2, -one)
    opposite[1] = one
    cuts = [normal, opposite]
    show("certified support in direction (1,-1)", segment.support_upper_bound(normal))
    show("contains origin", segment.contains(centre))
    reduced = zonotope(segment)
    reduced.reduce(0)
    show("reduced support", reduced.support_upper_bound(normal))
    point_map = matrix.identity(2, precision)
    interval_map = bounds_matrix([[1, 0], [0, 1]], precision)
    show("point linear image support", linear_image(point_map, segment).support_upper_bound(normal))
    show("interval linear image support", linear_image(interval_map, segment).support_upper_bound(normal))
    support = support_set(segment)
    total = minkowski_sum(support, support)
    show("sum support in direction (1,1)", total.support_upper_bound(vector(2, one)))
    polygon = support.outer_project2d(0, 1, cuts)
    show("exact rational outer polygon vertex count", polygon.number_of_vertices())
    h = support.outer_halfspace_polytope(cuts)
    show("direct H support", h.support(RationalVector([Rational(1), Rational(-1)])))
    show("native H approximation support", support.outer_halfspace_approximation(cuts).support_upper_bound(normal))
    show("box-only support", support.outer_box_approximation().support_upper_bound(normal))
    # This adapter supplies certified upper evidence, not a proof of
    # nonemptiness when the affine image's constraints are unresolved.
    adapted = support_set.from_affine_constrained_image(affine_set, precision, False)
    show("affine hull emptiness", adapted.is_empty())
    show("affine hull support", adapted.support_upper_bound(normal))


def tutorial_set():
    section("Effective and validated constrained images")
    u0 = EffectiveScalarMultivariateFunction.coordinate(2, 0)
    u1 = EffectiveScalarMultivariateFunction.coordinate(2, 1)
    function = EffectiveVectorMultivariateFunction([u0 + u1, u0 * u1])
    domain = FloatDPExactBox([
        {exact(-1): exact(1)},
        {exact(-1): exact(1)},
    ])
    real_domain = RealBox([RealInterval(Real(-1), Real(1)),
                           RealInterval(Real(-1), Real(1))])
    effective = ConstrainedImageSet(real_domain, function)
    show("effective set", effective)
    show("effective domain", effective.domain())
    show("image dimension", effective.dimension())
    show("parameters", effective.number_of_parameters())
    show("effective bounding box", effective.bounding_box())
    effective_left, effective_right = effective.split(0)
    show("effective split 1", effective_left.bounding_box())
    show("effective split 2", effective_right.bounding_box())

    section("Validated dependence, reduction and restriction")
    image = ValidatedConstrainedImageSet(domain, function)
    show("validated set", image)
    show("validated domain", image.domain())
    show("validated bounding box", image.bounding_box())
    show("number of parameters", image.number_of_parameters())
    show("number of constraints", image.number_of_constraints())
    image.reduce()
    show("reduced domain", image.reduced_domain())
    half = FloatDPExactBox([
        {exact(-1): exact(0)}, {exact(-1): exact(1)}
    ])
    show("restricted image", image.restriction(half).bounding_box())
    first, second = image.split(0)
    show("split 1", first.bounding_box())
    show("split 2", second.bounding_box())

    section("Affine constrained approximation")
    affine = image.affine_over_approximation()
    show("affine image", affine)
    show("affine dimension", affine.dimension())
    show("affine bounds", affine.bounding_box())
    show("is bounded", affine.is_bounded())

    tutorial_rational_convex_sets()
    tutorial_validated_convex_sets(DoublePrecision(), "FloatDP", "Double precision", affine)
    tutorial_validated_convex_sets(MultiplePrecision(128), "FloatMP", "Multiple precision", affine)

    section("ListSet: finite unions of boxes")
    pieces = ListSetFloatDPExactBox()
    pieces.adjoin(domain)
    pieces.adjoin(half)
    show("number of box pieces", pieces.size())
    show("combined bounds", pieces.bounding_box())

    section("Smooth curves defined by functions")
    t = EffectiveScalarUnivariateFunction.coordinate()
    smooth = Curve(EffectiveVectorUnivariateFunction([t, t * t]))
    show("curve dimension", smooth.dimension())
    show("curve point", smooth.value(FloatDP(exact(0.5), DoublePrecision())))

    section("Interpolated sampled curve")
    dp = DoublePrecision()
    p0 = FloatDPPoint([
        FloatDP(exact(0), dp), FloatDP(exact(0), dp)
    ])
    p1 = FloatDPApproximationPoint([
        FloatDPApproximation(1, dp), FloatDPApproximation(1, dp)
    ])
    trajectory = InterpolatedCurve(FloatDP(exact(0), dp), p0)
    trajectory.insert(FloatDP(exact(1), dp), p1)
    show("trajectory", trajectory)
    show("samples", trajectory.size())
    show("dimension", trajectory.dimension())
    show("bounding box", trajectory.bounding_box())

    print("\nSee tutorial_geometry for primitives, tutorial_paving for grids.")

if __name__ == "__main__":
    tutorial_set()
