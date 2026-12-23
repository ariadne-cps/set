# test_set.py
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

from pyariadne_set import *

def test_validated_constrained_image_set_dimension():
    """The image dimension is independent of its parameter-domain dimension."""
    u0 = EffectiveScalarMultivariateFunction.coordinate(2, 0)
    u1 = EffectiveScalarMultivariateFunction.coordinate(2, 1)
    domain = FloatDPExactBox([
        {exact(-1): exact(1)},
        {exact(-1): exact(1)},
    ])
    mapping = EffectiveVectorMultivariateFunction([u0 + u1])
    image = ValidatedConstrainedImageSet(domain, mapping)
    assert image.number_of_parameters() == 2
    assert image.dimension() == 1



def test_new_set_tutorial_bindings():
    box = FloatDPExactBox([{exact(-1): exact(1)}])
    boxes = ListSetFloatDPExactBox()
    boxes.adjoin(box)
    assert boxes.size() == 1
    assert boxes.bounding_box().dimension() == 1
    t = EffectiveScalarUnivariateFunction.coordinate()
    smooth = Curve(EffectiveVectorUnivariateFunction([t, t * t]))
    assert smooth.dimension() == 2
    dp = DoublePrecision()
    assert len(str(smooth.value(FloatDP(exact(0.5), dp)))) > 0


def test_effective_constrained_image_set_real_box_domain():
    """A RealBox is constructed from intervals, not dicts keyed by Real."""
    real_domain = RealBox([
        RealInterval(Real(-1), Real(1)),
        RealInterval(Real(-1), Real(1)),
    ])
    u0 = EffectiveScalarMultivariateFunction.coordinate(2, 0)
    u1 = EffectiveScalarMultivariateFunction.coordinate(2, 1)
    mapping = EffectiveVectorMultivariateFunction([u0 + u1, u0 * u1])
    image = ConstrainedImageSet(real_domain, mapping)
    assert image.number_of_parameters() == 2
    assert image.dimension() == 2


def test_interpolated_curve_python_constructor_and_insert():
    """Python exposes a seeded constructor, not the C++ default constructor."""
    dp = DoublePrecision()
    p0 = FloatDPPoint([FloatDP(exact(0), dp), FloatDP(exact(0), dp)])
    p1 = FloatDPApproximationPoint([
        FloatDPApproximation(1, dp), FloatDPApproximation(1, dp)
    ])
    trajectory = InterpolatedCurve(FloatDP(exact(0), dp), p0)
    trajectory.insert(FloatDP(exact(1), dp), p1)
    assert trajectory.size() == 2
    assert trajectory.dimension() == 2
    assert trajectory.bounding_box().dimension() == 2


def test_rational_zonotope():
    third = Rational(1) / Rational(3)
    centre = RationalVector(2, third)
    generators = RationalMatrix(2, 1, Rational(1))
    direction = RationalVector([Rational(1), Rational(-1)])
    z = RationalZonotope(centre, generators)
    assert isinstance(z, ValidatedCompactSet)
    assert z.dimension() == 2
    assert z.number_of_generators() == 1
    assert z.support(direction) == Rational(0)
    assert definitely(z.contains(centre))
    assert definitely(z.intersects(z))
    assert z.native_bounding_box().dimension() == 2

    detached = z.generators()
    detached[0, 0] = Rational(7)
    assert z.generators()[0, 0] == Rational(1)
    reduced = RationalZonotope(z)
    reduced.reduce(0)
    assert reduced.number_of_generators() == 0
    assert reduced.support(direction) == Rational(2)
    assert z.number_of_generators() == 1
    assert minkowski_sum(z, z).support(direction) == Rational(0)
    offset = RationalVector([third, Rational(0)])
    assert translate(z, offset).support(direction) == third
    identity = RationalMatrix.identity(2)
    assert linear_image(identity, z).support(direction) == Rational(0)
    assert affine_image(identity, offset, z).support(direction) == third
    box = RationalBox([RationalInterval(-third, third), RationalInterval(-third, third)])
    assert RationalZonotope(box).support(direction) == third + third


def test_validated_zonotope_dp_mp():
    import pyariadne_set as ar

    dp = DoublePrecision()
    unit = FloatDP(1, dp)
    box = FloatDPExactBox([(-unit, unit), (-unit, unit)])
    for precision, prefix in ((dp, "FloatDP"), (MultiplePrecision(80), "FloatMP")):
        cls = getattr(ar, prefix + "ValidatedZonotope")
        raw = getattr(ar, prefix)
        vector = getattr(ar, prefix + "Vector")
        matrix = getattr(ar, prefix + "Matrix")
        bounds_matrix = getattr(ar, prefix + "BoundsMatrix")
        zero = raw(0, precision)
        one = raw(1, precision)
        centre = vector(2, zero)
        generators = matrix(2, 1, one)
        direction = vector(2, one)
        direction[1] = -one
        z = cls(centre, generators)
        assert isinstance(z, ValidatedCompactSet)
        assert z.support_upper_bound(direction).raw().get_d() == 0
        assert definitely(z.contains(centre))
        assert definitely(z.intersects(box))
        assert z.native_bounding_box().dimension() == 2
        assert cls(box, precision).support_upper_bound(direction).raw().get_d() == 2

        detached = z.affine_remainder()
        detached.reduce(0)
        assert z.number_of_generators() == 1
        assert cls(detached).support_upper_bound(direction).raw().get_d() == 2
        identity = matrix.identity(2, precision)
        interval_identity = bounds_matrix([[1, 0], [0, 1]], precision)
        assert linear_image(identity, z).support_upper_bound(direction).raw().get_d() == 0
        assert linear_image(interval_identity, z).support_upper_bound(direction).raw().get_d() == 0
        assert affine_image(identity, centre, z).support_upper_bound(direction).raw().get_d() == 0
        assert minkowski_sum(z, z).number_of_generators() == 2
        z.reduce(0)
        assert z.number_of_generators() == 0
        assert z.support_upper_bound(direction).raw().get_d() == 2


def test_rational_support_sets_and_polytopes():
    q = Rational
    v = RationalVector
    one = q(1)
    zero = q(0)
    d = v([one, -one])
    cuts = [d, v([-one, one])]
    z = RationalZonotope(v(2, zero), RationalMatrix(2, 1, one))
    s = RationalSupportFunctionSet(z)
    assert isinstance(s, ValidatedCompactSet)
    assert s.support(d) == zero
    assert not possibly(s.is_empty())
    assert s.outer_box_approximation().support(d) == q(2)
    polygon = s.outer_project2d(0, 1, cuts)
    assert polygon.number_of_vertices() == 2
    assert RationalSupportFunctionSet(polygon).support(d) == zero
    points = polygon.vertices()
    points[0][0] = q(7)
    assert polygon.vertex(0)[0] != q(7)
    assert s.outer_polytope(cuts, 100).number_of_vertices() == 2
    halfspaces = s.outer_halfspace_polytope(cuts)
    assert halfspaces.support(d) == zero
    assert halfspaces.support_upper_bound(d) == zero
    assert RationalSupportFunctionSet.from_halfspace_polytope(halfspaces).support(d) == zero
    assert s.outer_halfspace_approximation(cuts).support(d) == zero
    chain = minkowski_sum(s, s)
    assert chain.evaluation_complexity().depth == 2
    assert chain.outer_approximation_if_over_budget(1, 1, cuts).support(d) == zero
    assert chain.outer_approximation(cuts, 100).support(d) == zero
    assert chain.outer_approximation_2d(cuts).support(d) == zero
    assert convex_hull(s, chain).support(v(2, one)) == q(4)
    assert translate(s, v([one, zero])).support(d) == one
    assert linear_image(RationalMatrix.identity(2), s).support(d) == zero

    p = RationalVertexPolytope(2, [v([zero, zero]), v([one, one])])
    p.new_vertex(v([q(1) / q(3), q(1) / q(3)]))
    p.reduce2d()
    assert p.number_of_vertices() == 2
    assert project2d(p, 0, 1).number_of_vertices() == 2
    assert mean_of_generators(p)[0] == q(1) / q(2)
    box = RationalBox([RationalInterval(-one, one), RationalInterval(-one, one)])
    h = RationalHalfspacePolytope(box, [RationalSupportHalfspace(n, zero) for n in cuts])
    assert h.support(d) == zero
    assert certified_rational_support_polytope(box, h.halfspaces(), 100).number_of_vertices() == 2
    assert certified_rational_support_polygon_2d(
        [-one, one, -one, one],
        [RationalSupportHalfplane2d(one, -one, zero), RationalSupportHalfplane2d(-one, one, zero)],
    ).number_of_vertices() == 2
    empty = RationalSupportFunctionSet.empty_set(2)
    assert empty.empty()
    assert definitely(empty.is_empty())
    assert empty.outer_polytope([], 1).empty()


def test_validated_support_sets_dp_mp():
    import pyariadne_set as ar

    dp = DoublePrecision()
    unit = FloatDP(1, dp)
    box = FloatDPExactBox([(-unit, unit), (-unit, unit)])
    rational = RationalSupportFunctionSet(
        RationalZonotope(RationalVector(2, Rational(0)), RationalMatrix(2, 1, Rational(1)))
    )
    for precision, prefix in ((dp, "FloatDP"), (MultiplePrecision(128), "FloatMP")):
        cls = getattr(ar, prefix + "ValidatedSupportFunctionSet")
        zonotope = getattr(ar, prefix + "ValidatedZonotope")
        raw = getattr(ar, prefix)
        vector = getattr(ar, prefix + "Vector")
        matrix = getattr(ar, prefix + "Matrix")
        zero, one = raw(0, precision), raw(1, precision)
        d = vector(2, one)
        d[1] = -one
        opposite = vector(2, -one)
        opposite[1] = one
        cuts = [d, opposite]
        z = zonotope(vector(2, zero), matrix(2, 1, one))
        s = cls(z)
        assert s.support_upper_bound(d).raw().get_d() == 0
        assert cls(rational, precision).support_upper_bound(d).raw().get_d() == 0
        assert cls(box, precision).support_upper_bound(d).raw().get_d() == 2
        assert s.outer_project2d(0, 1, cuts).number_of_vertices() == 2
        h = s.outer_halfspace_polytope(cuts)
        assert h.support(RationalVector([Rational(1), Rational(-1)])) == Rational(0)
        assert cls.from_halfspace_polytope(h, precision).support_upper_bound(d).raw().get_d() == 0
        chain = minkowski_sum(minkowski_sum(s, s), s)
        assert chain.outer_approximation_if_over_budget(2, 2, cuts).support_upper_bound(d).raw().get_d() == 0
        assert cls.empty_set(2, precision).outer_halfspace_approximation([]).empty()
