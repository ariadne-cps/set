/***************************************************************************
 *            set/zonotope.hpp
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

/** @file set/zonotope.hpp
 *  @brief Explicit exact and validated zonotopes in Euclidean space.
 */

#ifndef ARIADNE_ZONOTOPE_HPP
#define ARIADNE_ZONOTOPE_HPP

#include <ostream>
#include <stdexcept>
#include <type_traits>

#include "geometry/affine_remainder.hpp"
#include "geometry/set_interface.hpp"
#include "numeric/rational.hpp"

namespace Ariadne {

namespace Detail {

/** @brief Convert a native coordinate enclosure to Geometry's DP interface.
 *  Native rational and MP queries are independent of this conversion.
 */
template<class B>
UpperBoxType convex_native_box_to_dp(const B& box) {
    if constexpr (std::is_same_v<B, UpperBoxType>) {
        return box;
    } else {
        UpperBoxType result(box.dimension());
        for (SizeType i = 0u; i != box.dimension(); ++i) {
            const auto& interval = box[i];
            const FloatDPBounds enclosed = [&]() {
                if constexpr (std::is_same_v<B, RationalBox>) {
                    return FloatDPBounds(interval.lower_bound(), interval.upper_bound(), dp);
                } else {
                    return FloatDPBounds(FloatDP(interval.lower_bound().raw(), down, dp),
                                         FloatDP(interval.upper_bound().raw(), up, dp));
                }
            }();
            if (!is_finite(enclosed.lower_raw()) || !is_finite(enclosed.upper_raw()) ||
                enclosed.lower_raw() > enclosed.upper_raw()) {
                throw std::overflow_error("Nonfinite DP convex set enclosure");
            }
            result[i] = make_interval(enclosed);
        }
        return result;
    }
}

/** @brief Exact generator storage, using Algebra's rational matrix/vector operations.
 *  Validated generator storage instead uses Geometry's AffineRemainder directly.
 */
class RationalZonotopeData {
  public:
    using Raw = Rational;
    using BoxType = RationalBox;

    /** @brief Store finite exact centre, generators and nonnegative axis radii. */
    RationalZonotopeData(const Vector<Raw>& centre, const Matrix<Raw>& generators,
                         const Vector<Raw>& error);

    /** @brief Convert a finite nonempty rational box exactly. */
    static RationalZonotopeData from_box(const BoxType& box);

    /** @brief Return ambient dimension. */
    DimensionType dimension() const { return _centre.size(); }
    /** @brief Return number of explicit generators, excluding axis radii. */
    SizeType number_of_generators() const { return _generators.column_size(); }
    /** @brief Return point centre. */
    const Vector<Raw>& centre() const { return _centre; }
    /** @brief Return generator columns. */
    const Matrix<Raw>& generators() const { return _generators; }
    /** @brief Return exact independent axis radii. */
    const Vector<Raw>& error() const { return _error; }
    /** @brief Exact directional support. */
    Raw support(const Vector<Raw>& direction) const;
    /** @brief Exact coordinate extrema. */
    BoxType bounding_box() const;
    /** @brief Exact linear image, retaining transformed axis generators. */
    RationalZonotopeData linear_image(const Matrix<Raw>& matrix) const;
    /** @brief Exact Minkowski sum, concatenating independent generators. */
    RationalZonotopeData minkowski_sum(const RationalZonotopeData& other) const;

    /** @brief Reduce explicit columns into exact coordinate radii, enclosing the original set. */
    void reduce(SizeType max_generators);

    /** @brief Certified membership of an exact point; may be inconclusive. */
    ValidatedKleenean contains(const Vector<Raw>& point) const;
    /** @brief Certified intersection with another exact generator representation. */
    ValidatedKleenean intersects(const RationalZonotopeData& other) const;

  private:
    Vector<Raw> _centre;
    Matrix<Raw> _generators;
    Vector<Raw> _error;
};

/** @brief Select the existing validated generator backend. */
template<class X>
struct ZonotopeBackend {
    using Type = AffineRemainder<typename X::RawType::PrecisionType>;
};

/** @brief Select exact rational generator storage. */
template<>
struct ZonotopeBackend<Rational> {
    using Type = RationalZonotopeData;
};

} // namespace Detail

/** @brief Nonempty zonotope c + G[-1,1]^m + diag(e)[-1,1]^n.
 *
 *  Rational operations are exact; validated DP/MP operations return
 *  outward enclosures when arithmetic or coefficient uncertainty requires it.
 *  The independent coordinate radii e are not counted as explicit columns.
 *  No vertex enumeration is needed. The validated backend is the existing
 *  AffineRemainder, not a second implementation of its numerical algorithms.
 */
template<class X>
class Zonotope : public ValidatedEuclideanCompactSetInterface {
    static_assert(std::is_same_v<X, Rational> || std::is_same_v<X, FloatDPBounds> ||
                  std::is_same_v<X, FloatMPBounds>);
    static constexpr bool exact = std::is_same_v<X, Rational>;

  public:
    using Backend = typename Detail::ZonotopeBackend<X>::Type;
    using Raw = typename Backend::Raw;
    using NativeBox = typename Backend::BoxType;

    /** @brief Own a generator representation in positive ambient dimension. */
    explicit Zonotope(const Backend& data) : _data(data) {
        ARIADNE_PRECONDITION(data.dimension() != 0u);
    }

    /** @brief Construct from finite point data and nonnegative coordinate radii. */
    Zonotope(const Vector<Raw>& centre, const Matrix<Raw>& generators, const Vector<Raw>& error)
        : Zonotope(Backend(centre, generators, error)) {}

    /** @brief Construct a zonotope with no independent residual radii. */
    Zonotope(const Vector<Raw>& centre, const Matrix<Raw>& generators)
        : Zonotope(centre, generators, Vector<Raw>(centre.size(), centre.zero_element())) {}

    /** @brief Convert a rational box exactly. */
    explicit Zonotope(const RationalBox& box)
        requires(exact)
        : Zonotope(Backend::from_box(box)) {}

    /** @brief Enclose an exact floating-point box at an explicit precision. */
    template<class PR>
    Zonotope(const ExactBoxType& box, PR precision)
        requires(std::is_same_v<X, FloatBounds<PR>>)
        : Zonotope(Backend::from_box(box, precision)) {}

    /** @brief Enclose an exact box at double precision. */
    explicit Zonotope(const ExactBoxType& box)
        requires(std::is_same_v<X, FloatDPBounds>)
        : Zonotope(box, dp) {}

    /** @brief Ambient dimension. */
    DimensionType dimension() const override { return _data.dimension(); }
    /** @brief Number of explicitly stored generator columns. */
    SizeType number_of_generators() const { return _data.number_of_generators(); }
    /** @brief Point centre. */
    const Vector<Raw>& centre() const { return _data.centre(); }
    /** @brief Explicit generator columns. */
    const Matrix<Raw>& generators() const { return _data.generators(); }
    /** @brief Nonnegative coordinate radii. */
    const Vector<Raw>& error() const { return _data.error(); }

    /** @brief Exact support in a rational direction. */
    Rational support(const Vector<Raw>& direction) const
        requires(exact)
    {
        return _data.support(direction);
    }

    /** @brief Certified upper support in a finite point direction. */
    auto support_upper_bound(const Vector<Raw>& direction) const
        requires(!exact)
    {
        return _data.support(direction);
    }

    /** @brief Expose the native validated generator backend for sound adaptation. */
    const Backend& affine_remainder() const
        requires(!exact)
    { return _data; }

    /** @brief Native coordinate bounds, without conversion to DP. */
    NativeBox native_bounding_box() const { return _data.bounding_box(); }

    /** @brief Coordinate enclosure in Geometry's existing DP interface. */
    UpperBoxType bounding_box() const override {
        return Detail::convex_native_box_to_dp(native_bounding_box());
    }

    /** @brief Certify strict interior inclusion via coordinate extrema. */
    ValidatedLowerKleenean inside(const ExactBoxType& box) const override {
        ARIADNE_PRECONDITION(box.dimension() == dimension());
        return widen(bounding_box()).inside(box);
    }

    /** @brief Certified membership in the represented closed zonotope.
     *  Float data are interpreted exactly as stored, not as the unknown set
     *  that a preceding validated operation might have enclosed.
     */
    ValidatedKleenean contains(const Vector<Raw>& point) const {
        ARIADNE_PRECONDITION(point.size() == dimension());
        return exact_data().contains(Vector<Rational>(point));
    }

    /** @brief Certified intersection of two represented closed zonotopes. */
    ValidatedKleenean intersects(const Zonotope& other) const {
        ARIADNE_PRECONDITION(other.dimension() == dimension());
        return exact_data().intersects(other.exact_data());
    }

    /** @brief Certified intersection with a finite closed exact box. */
    ValidatedKleenean intersects(const ExactBoxType& box) const {
        ARIADNE_PRECONDITION(box.dimension() == dimension());
        RationalBox rational_box(dimension(), RationalInterval(Rational(0), Rational(0)));
        for (SizeType i = 0u; i != dimension(); ++i) {
            const auto& lo = box[i].lower_bound();
            const auto& hi = box[i].upper_bound();
            ARIADNE_PRECONDITION(is_finite(lo) && is_finite(hi));
            if (lo > hi) {
                return false;
            }
            rational_box[i] = RationalInterval(Rational(lo), Rational(hi));
        }
        return exact_data().intersects(Detail::RationalZonotopeData::from_box(rational_box));
    }

    /** @brief Certify separation using the box or a certified feasibility query. */
    ValidatedLowerKleenean separated(const ExactBoxType& box) const override {
        ARIADNE_PRECONDITION(box.dimension() == dimension());
        // Retain the inexpensive coordinate certificate and allow unbounded
        // boxes to use that path. Native MP/rational data need not fit in DP.
        try {
            if (definitely(widen(bounding_box()).separated(box))) {
                return true;
            }
        } catch (const std::overflow_error&) {
            // The exact generator query below does not require DP conversion.
        }
        for (SizeType i = 0u; i != dimension(); ++i) {
            if (!is_finite(box[i].lower_bound()) || !is_finite(box[i].upper_bound())) {
                return false;
            }
        }
        return definitely(not intersects(box));
    }

    /** @brief Copy the explicit generator data. */
    Zonotope* clone() const override { return new Zonotope(*this); }

    /** @brief Write the generator representation. */
    OutputStream& _write(OutputStream& os) const override {
        return os << "Zonotope(centre=" << centre() << ", generators=" << generators()
                  << ", error=" << error() << ")";
    }

    /** @brief Limit explicit generators by outer reduction using the shared Geometry policy.
     *  Discarded columns become coordinate radii, exactly for Rational and
     *  outward for validated floating arithmetic. The centre is unchanged.
     *  Even in rational arithmetic this generally enlarges the represented set.
     */
    void reduce(SizeType max_generators) { _data.reduce(max_generators); }

    /** @brief Exact rational or validated interval linear image. */
    friend Zonotope linear_image(const Matrix<X>& matrix, const Zonotope& set) {
        ARIADNE_PRECONDITION(matrix.row_size() != 0u);
        return Zonotope(set._data.linear_image(matrix));
    }

    /** @brief Validated linear image under a finite point matrix. */
    friend Zonotope linear_image(const Matrix<Raw>& matrix, const Zonotope& set)
        requires(!exact)
    {
        ARIADNE_PRECONDITION(matrix.row_size() != 0u);
        return Zonotope(set._data.linear_image(matrix));
    }

    /** @brief Minkowski sum with independent generator coefficients. */
    friend Zonotope minkowski_sum(const Zonotope& a, const Zonotope& b) {
        return Zonotope(a._data.minkowski_sum(b._data));
    }

    /** @brief Translate by a point vector, preserving certified rounding semantics. */
    friend Zonotope translate(const Zonotope& set, const Vector<Raw>& offset) {
        ARIADNE_PRECONDITION(offset.size() == set.dimension());
        return minkowski_sum(set, Zonotope(offset,
                                           Matrix<Raw>(set.dimension(), 0u, offset.zero_element())));
    }

  private:
    /** @brief Interpret stored point data as exact rationals, without enclosure loss. */
    Detail::RationalZonotopeData exact_data() const {
        if constexpr (exact) {
            return _data;
        } else {
            return Detail::RationalZonotopeData(
                Vector<Rational>(centre()), Matrix<Rational>(generators()), Vector<Rational>(error()));
        }
    }

    Backend _data;
};

using RationalZonotope = Zonotope<Rational>;
using FloatDPValidatedZonotope = Zonotope<FloatDPBounds>;
using FloatMPValidatedZonotope = Zonotope<FloatMPBounds>;

/** @brief Affine image using the same linear image and translation operations. */
template<class X, class M>
Zonotope<X> affine_image(const Matrix<M>& matrix, const Vector<typename Zonotope<X>::Raw>& offset,
                         const Zonotope<X>& set) {
    return translate(linear_image(matrix, set), offset);
}

} // namespace Ariadne

#endif // ARIADNE_ZONOTOPE_HPP
