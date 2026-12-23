/***************************************************************************
 *            set/affine_set.hpp
 *
 *  Copyright  2009-20  Pieter Collins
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

/** @file set/affine_set.hpp
 *  @brief Affine constraints and validated affine constrained image sets.
 */

#ifndef ARIADNE_AFFINE_SET_HPP
#define ARIADNE_AFFINE_SET_HPP

#include <iostream>
#include <list>
#include <optional>
#include <string>
#include <vector>

#include "function/affine.hpp"
#include "function/affine_model.hpp"
#include "function/constraint.hpp"
#include "geometry/declarations.hpp"
#include "logging/logging.hpp"
#include "set/polytope.hpp"
#include "utility/container.hpp"

namespace Ariadne {

template<class X, class B = X>
using AffineConstraint = Constraint<Affine<X>, B>;
template<class F>
using ValidatedAffineConstraint = Constraint<Affine<Bounds<F>>, Bounds<F>>;
template<class F>
using ValidatedAffineModel = AffineModel<ValidatedTag, F>;
template<class F>
using ValidatedAffineModelConstraint = Constraint<ValidatedAffineModel<F>, Bounds<F>>;

using EffectiveAffineConstraint = AffineConstraint<EffectiveNumber>;
using RealAffineConstraint = AffineConstraint<Real>;

using ValidatedAffineModelDP = ValidatedAffineModel<FloatDP>;
using ValidatedAffineConstraintDP = ValidatedAffineConstraint<FloatDP>;
using ValidatedAffineModelConstraintDP = ValidatedAffineModelConstraint<FloatDP>;

template<class X>
AffineConstraint<X> operator<=(const SelfType<X>& l, const Affine<X>& a) {
    X u(+infty, l.precision());
    return AffineConstraint<X>(l, a, u);
}
template<class X>
AffineConstraint<X> operator<=(const Affine<X>& a, const SelfType<X>& u) {
    X l(-infty, u.precision());
    return AffineConstraint<X>(l, a, u);
}
template<class X>
AffineConstraint<X> operator<=(const AffineConstraint<X>& ac, const SelfType<X>& u) {
    ARIADNE_ASSERT(decide(ac.upper_bound() == infty));
    return AffineConstraint<X>(ac.lower_bound(), ac.function(), u);
}
template<class X>
AffineConstraint<X> operator==(const Affine<X>& a, const SelfType<X>& c) {
    return AffineConstraint<X>(c, a, c);
}

template<class F>
ValidatedAffineModelConstraint<F> operator<=(const Bounds<F>& l, const ValidatedAffineModel<F>& am) {
    return ValidatedAffineModelConstraint<F>(l, am, +infty);
}
template<class F>
ValidatedAffineModelConstraint<F> operator<=(const ValidatedAffineModel<F>& am, const Bounds<F>& u) {
    return ValidatedAffineModelConstraint<F>(-infty, am, u);
}
template<class F>
ValidatedAffineModelConstraint<F> operator<=(const ValidatedAffineModelConstraint<F>& amc, const Bounds<F>& u) {
    ARIADNE_ASSERT(decide(amc.upper_bound() == infty));
    return ValidatedAffineModelConstraint<F>(amc.lower_bound(), amc.function(), u);
}
template<class F>
ValidatedAffineModelConstraint<F> operator==(const ValidatedAffineModel<F>& am, const Bounds<F>& c) {
    return ValidatedAffineModelConstraint<F>(c, am, c);
}

//! \brief A constrained image set defined by affine functions.
//!  Defines a set of the form \f$S=\{ f(x) \mid x\in D \mid g(x)\leq 0 \wedge h(x)=0 \}\f$
//!  where \f$f\f$, \f$g\f$ and \f$h\f$ are vector-valued affine functions on \f$\R^n\f$ and \f$D\f$ is a box in \f$\R^n\f$.
//!
//! Includes the class of zonotopes \f$Z=\{ f(x) \mid x\in D\}\f$, polyhedra \f$\{ f(x) \mid x\in\R^n \mid g(x)\leq 0\}\f$ and polytopes \f$\{ f(x) \mid x\in[0,\infty)^n \mid \sum_{i=1}^{n} x_i -1 = 0\}\f$.
//! \sa ValidatedConstrainedImageSet
class ValidatedAffineConstrainedImageSet
    : public virtual ValidatedEuclideanCompactSetInterface

{
    ExactBoxType _domain;
    Vector<ValidatedAffineModelDP> _space_models;
    List<ValidatedAffineModelConstraintDP> _constraint_models;

  public:
    //!\brief The set \f$\{ y \mid y\in D\}\f$.
    ValidatedAffineConstrainedImageSet(const ExactBoxType& D);
    //!\brief The set \f$\{ Gy+c \mid y\in D\}\f$.
    ValidatedAffineConstrainedImageSet(const ExactBoxType& D, const Matrix<FloatDP>& G, const Vector<FloatDP>& c);
    //!\brief The set \f$\{ x_i=f_i(s) \mid s\in D \}\f$.
    ValidatedAffineConstrainedImageSet(const ExactBoxType& D, const Vector<Affine<FloatDPBounds>>& f);
    //!\brief The set \f$\{ x_i=f_i(s) \mid s\in D \mid c(s) \}\f$.
    ValidatedAffineConstrainedImageSet(const ExactBoxType& D, const Vector<Affine<FloatDPBounds>>& f, const List<AffineConstraint<FloatDPBounds>>& c);
    //!\brief The set \f$\{ x_i=f_i(s) \mid s\in [-1,+1]^n \mid c(s) \}\f$.
    explicit ValidatedAffineConstrainedImageSet(const Vector<ValidatedAffineModelDP>& f, const List<ValidatedAffineModelConstraintDP>& c);
    /** @brief Construct an affine image set without additional constraints. */
    explicit ValidatedAffineConstrainedImageSet(const Vector<ValidatedAffineModelDP>& f);

    ValidatedAffineConstrainedImageSet(const ExactBoxType& D, const Vector<ValidatedAffineModelDP>& f, const List<ValidatedAffineModelConstraintDP>& c);

    //!\brief The set \f$\{ x \mid x\in B\}\f$.
    ValidatedAffineConstrainedImageSet(const RealBox& B);
    //!\brief The set \f$\{ x \mid x\in B\}\f$.
    ValidatedAffineConstrainedImageSet(const Box<Interval<FloatDPBall>>& B);

    virtual ValidatedAffineConstrainedImageSet* clone() const override;
    Void new_parameter_constraint(const EffectiveAffineConstraint& c);
    Void new_parameter_constraint(const ValidatedAffineConstraintDP& c);
    Void new_constraint(const ValidatedAffineModelConstraintDP& c);

    virtual DimensionType dimension() const override;
    SizeType number_of_parameters() const;
    SizeType number_of_constraints() const;
    ExactBoxType domain() const;

    ValidatedKleenean is_bounded() const;
    virtual UpperBoxType bounding_box() const override;
    virtual ValidatedLowerKleenean separated(const ExactBoxType& bx) const override;
    virtual ValidatedLowerKleenean inside(const ExactBoxType& bx) const override;
    ValidatedLowerKleenean is_empty() const;

    //! \brief Compute the image of \f$S\f$ under the function \f$h\f$.
    friend ValidatedAffineConstrainedImageSet image(ValidatedAffineConstrainedImageSet set, const ValidatedVectorMultivariateFunction& h);

    const Vector<ValidatedAffineModelDP>& space_models() const { return _space_models; }
    const List<ValidatedAffineModelConstraintDP>& constraint_models() const { return _constraint_models; }
    //! Build the affine feasibility constraints A*x=b with l<=x<=u.
    Void construct_linear_constraints(Matrix<FloatDP>& A, Vector<FloatDP>& b, Vector<FloatDP>& l, Vector<FloatDP>& u) const;

    List<Pair<double, double>> boundary(SizeType xc, SizeType yc) const;
    virtual OutputStream& _write(OutputStream& os) const override;

  private:
    Void construct(const ExactBoxType& D, const Matrix<FloatDP>& G, const Vector<FloatDP>& c);
};

/** @brief Certified directional upper bound for a constrained affine image.
 *
 *  The direction has the full output dimension and finite point coefficients.
 *  Candidate simplex multipliers are not trusted; their support certificate
 *  is recomputed outward. Disabling simplex uses zero dual multipliers.
 *  A missing result means no finite certificate was obtained. An upper
 *  bound does not establish feasibility, nonemptiness, or exact support.
 */
std::optional<FloatDPUpperBound> affine_support_upper_bound(
    const ValidatedAffineConstrainedImageSet& set,
    const Vector<FloatDP>& direction, bool attempt_simplex = true);

/** @brief Validated two-coordinate outer projection, independent of boundary traversal.
 *
 *  Optimisation supplies candidate dual multipliers only. Each support
 *  bound is recomputed with outward interval arithmetic and exact rational
 *  halfplane clipping. The result is a conservative mathematical polygon,
 *  not the exact affine constrained boundary and not display coordinates.
 *  The initial enclosure must be finite; invalid axes or a zero direction
 *  budget throw. Higher budgets change accuracy but not soundness.
 */
/** @brief Diagnostics for the certified outer projection, not a feasibility proof.
 *
 *  `certified_cuts` counts finite outward support inequalities; some may
 *  be redundant. `relaxed_cuts` counts cuts computed with zero dual
 *  multipliers, either by explicit choice or after a simplex failure.
 *  An empty source set may have a nonempty outer projection: this report
 *  does not claim to decide source-set emptiness.
 */
struct OuterProjection2dResult {
    RationalVertexPolytope polygon;
    SizeType requested_directions;
    SizeType certified_cuts;
    SizeType simplex_cuts;
    SizeType relaxed_cuts;
    SizeType simplex_failures;
    bool box_unchanged;

    /** @brief True when the exact result coincides with the initial enclosing box.
     *
     *  This is a geometric equality check, not merely a count of certified
     *  halfplanes: all valid halfplanes may be redundant.
     */
    bool box_only() const { return box_unchanged; }
    /** @brief True if any constrained support used zero dual multipliers. */
    bool used_relaxation() const { return relaxed_cuts != 0u; }
};

/** @brief Compute a certified outer polygon together with support diagnostics.
 *
 *  If attempt_simplex is false, constrained support bounds use zero dual
 *  multipliers. This is less accurate but remains certified and avoids all
 *  simplex iterations. Failed simplex attempts likewise fall back to zero
 *  multipliers. If no finite support can be constructed, the validated
 *  initial bounding box is retained. No emptiness claim is made.
 */
OuterProjection2dResult outer_project2d_with_report(
    const ValidatedAffineConstrainedImageSet& set,
    SizeType xind, SizeType yind, SizeType directions = 48u,
    bool attempt_simplex = true);

/** @brief Convenience API returning only the conservative mathematical polygon. */
RationalVertexPolytope outer_project2d(const ValidatedAffineConstrainedImageSet& set,
                                       SizeType xind, SizeType yind, SizeType directions = 48u);

inline OutputStream& operator<<(OutputStream& os, const ValidatedAffineConstrainedImageSet& as) {
    return as._write(os);
}

} // namespace Ariadne

#endif // ARIADNE_AFFINE_SET_HPP
