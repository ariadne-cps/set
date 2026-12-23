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
