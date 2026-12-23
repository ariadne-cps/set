/***************************************************************************
 *            python/bindings/support_function_set_submodule.cpp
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

/** @file python/bindings/support_function_set_submodule.cpp
 *  @brief Python access to exact polytopes and native support-function sets.
 */

#include <sstream>
#include <type_traits>
#include <vector>

#include "pybind11.hpp"
#include <pybind11/stl.h>
#include "set/support_function_set.hpp"

using namespace Ariadne;

namespace {

/** @brief Bind exact polytope representations and certificate materialization. */
void export_polytopes(pybind11::module& module) {
    using Q = Rational;
    using V = Vector<Q>;
    using P = RationalVertexPolytope;
    using H = RationalHalfspacePolytope;
    using Cut = RationalSupportHalfspace;
    using Cut2 = RationalSupportHalfplane2d;
    using BinaryCut2 = CertifiedSupportHalfplane2d;

    // Geometry registers RationalVector but not RationalPoint. Transfer
    // vertex coordinates as exact vectors without another type registration.
    pybind11::class_<P>(module, "RationalVertexPolytope")
        .def(pybind11::init<>())
        .def(pybind11::init<const P&>())
        .def(pybind11::init<DimensionType>(), pybind11::arg("dimension"))
        .def(pybind11::init([](DimensionType dimension, const std::vector<V>& points) {
            std::vector<RationalPoint> vertices;
            vertices.reserve(points.size());
            for (const auto& point : points) {
                vertices.emplace_back(point);
            }
            return P(dimension, vertices);
        }), pybind11::arg("dimension"), pybind11::arg("points"))
        .def("dimension", &P::dimension)
        .def("empty", &P::empty)
        .def("number_of_vertices", &P::number_of_vertices)
        .def("vertex", [](const P& p, SizeType i) { return V(p.vertex(i).vector()); }, pybind11::arg("index"))
        .def("vertices", [](const P& p) {
            std::vector<V> result;
            result.reserve(p.number_of_vertices());
            for (const auto& point : p.vertices()) {
                result.emplace_back(point.vector());
            }
            return result;
        })
        .def("new_vertex", [](P& p, const V& point) { p.new_vertex(RationalPoint(point)); }, pybind11::arg("point"))
        .def("reduce2d", &P::reduce2d);

    pybind11::class_<Cut>(module, "RationalSupportHalfspace")
        .def(pybind11::init([](const V& normal, const Q& upper) { return Cut{normal, upper}; }),
             pybind11::arg("normal"), pybind11::arg("upper"))
        .def_property_readonly("normal", [](const Cut& cut) { return cut.normal; })
        .def_property_readonly("upper", [](const Cut& cut) { return cut.upper; });
    pybind11::class_<Cut2>(module, "RationalSupportHalfplane2d")
        .def(pybind11::init([](const Q& nx, const Q& ny, const Q& upper) { return Cut2{nx, ny, upper}; }),
             pybind11::arg("nx"), pybind11::arg("ny"), pybind11::arg("upper"))
        .def_readonly("nx", &Cut2::nx)
        .def_readonly("ny", &Cut2::ny)
        .def_readonly("upper", &Cut2::upper);
    pybind11::class_<BinaryCut2>(module, "CertifiedSupportHalfplane2d")
        .def(pybind11::init([](double nx, double ny, double upper) { return BinaryCut2{nx, ny, upper}; }),
             pybind11::arg("nx"), pybind11::arg("ny"), pybind11::arg("upper"))
        .def_readonly("nx", &BinaryCut2::nx)
        .def_readonly("ny", &BinaryCut2::ny)
        .def_readonly("upper", &BinaryCut2::upper);

    pybind11::class_<H>(module, "RationalHalfspacePolytope")
        .def(pybind11::init<const H&>())
        .def(pybind11::init<const RationalBox&, const std::vector<Cut>&>(),
             pybind11::arg("bounds"), pybind11::arg("halfspaces"))
        .def("dimension", &H::dimension)
        .def("enclosing_box", &H::enclosing_box, pybind11::return_value_policy::copy)
        .def("halfspaces", [](const H& p) { return p.halfspaces(); })
        .def("is_empty", &H::is_empty)
        .def("support", &H::support, pybind11::arg("direction"))
        .def("support_upper_bound", &H::support_upper_bound, pybind11::arg("direction"));

    module.def("convex_hull", [](const P& a, const P& b) { return convex_hull(a, b); });
    module.def("project2d", [](const P& p, SizeType x, SizeType y) { return project2d(p, x, y); }, pybind11::arg("polytope"), pybind11::arg("xind"), pybind11::arg("yind"));
    module.def("mean_of_generators", [](const P& p) { return V(mean_of_generators(p).vector()); });
    module.def("certified_support_polygon_2d", &certified_support_polygon_2d,
               pybind11::arg("bounds"), pybind11::arg("halfplanes"));
    module.def("certified_rational_support_polygon_2d", &certified_rational_support_polygon_2d,
               pybind11::arg("bounds"), pybind11::arg("halfplanes"));
    module.def("certified_rational_support_polytope", &certified_rational_support_polytope,
               pybind11::arg("bounds"), pybind11::arg("halfspaces"), pybind11::arg("max_bases"));
}

/** @brief Bind the same certified geometric operations for each arithmetic. */
template<class X>
void export_support_set(pybind11::module& module, const char* name) {
    using S = SupportFunctionSet<X>;
    using Raw = typename S::Raw;
    using V = Vector<Raw>;
    using Directions = std::vector<V>;
    using H = RationalHalfspacePolytope;
    using P = RationalVertexPolytope;
    using QSet = RationalSupportFunctionSet;

    pybind11::class_<S, pybind11::bases<ValidatedEuclideanCompactSetInterface>>
        cls(module, name, pybind11::multiple_inheritance());
    cls.def(pybind11::init<const S&>())
        .def(pybind11::init<const Zonotope<X>&>(), pybind11::arg("zonotope"))
        .def("dimension", &S::dimension)
        .def("empty", &S::empty)
        .def("is_empty", &S::is_empty)
        .def("native_bounding_box", &S::native_bounding_box)
        .def("bounding_box", &S::bounding_box)
        .def("inside", &S::inside, pybind11::arg("box"))
        .def("separated", [](const S& s, const ExactBoxType& box) { return s.separated(box); }, pybind11::arg("box"))
        .def("separated", [](const S& s, const ExactBoxType& box, SizeType budget) {
            return s.separated(box, budget);
        }, pybind11::arg("box"), pybind11::arg("direction_budget"))
        .def("separated_in_direction", [](const S& s, const ExactBoxType& box, const V& d) {
            return s.separated_in_direction(box, d);
        }, pybind11::arg("box"), pybind11::arg("direction"))
        .def("separated_in_direction", [](const S& s, const S& other, const V& d) {
            return s.separated_in_direction(other, d);
        }, pybind11::arg("other"), pybind11::arg("direction"))
        .def("evaluation_complexity", &S::evaluation_complexity)
        .def("outer_project2d", &S::outer_project2d,
             pybind11::arg("xind"), pybind11::arg("yind"), pybind11::arg("directions"))
        .def("outer_polytope", &S::outer_polytope,
             pybind11::arg("directions"), pybind11::arg("max_bases"))
        .def("outer_halfspace_polytope", &S::outer_halfspace_polytope, pybind11::arg("directions"))
        .def("outer_box_approximation", &S::outer_box_approximation)
        .def("outer_approximation_2d", &S::outer_approximation_2d, pybind11::arg("directions"))
        .def("outer_halfspace_approximation", &S::outer_halfspace_approximation, pybind11::arg("directions"))
        .def("outer_approximation", &S::outer_approximation,
             pybind11::arg("directions"), pybind11::arg("max_bases"))
        .def("outer_approximation_if_over_budget", &S::outer_approximation_if_over_budget,
             pybind11::arg("max_depth"), pybind11::arg("max_node_visits"), pybind11::arg("directions") = Directions{})
        .def("__str__", [](const S& s) {
            std::ostringstream stream;
            s._write(stream);
            return stream.str();
        });

    module.def("minkowski_sum", [](const S& a, const S& b) { return minkowski_sum(a, b); });
    module.def("convex_hull", [](const S& a, const S& b) { return convex_hull(a, b); });
    module.def("translate", [](const S& s, const V& offset) { return translate(s, offset); });
    module.def("linear_image", [](const Matrix<X>& matrix, const S& s) { return linear_image(matrix, s); });

    if constexpr (std::is_same_v<X, Rational>) {
        cls.def(pybind11::init<const RationalBox&>(), pybind11::arg("box"))
            .def(pybind11::init<const P&>(), pybind11::arg("polytope"))
            .def_static("empty_set", [](DimensionType n) { return S::empty_set(n); }, pybind11::arg("dimension"))
            .def_static("from_halfspace_polytope", [](const H& h) { return S::from_halfspace_polytope(h); }, pybind11::arg("polytope"))
            .def("support", &S::support, pybind11::arg("direction"));
    } else {
        using PR = typename Raw::PrecisionType;
        using Leaf = typename S::NativeLeaf;
        cls.def(pybind11::init<const Leaf&>(), pybind11::arg("remainder"))
            .def(pybind11::init<const ExactBoxType&, PR>(), pybind11::arg("box"), pybind11::arg("precision"))
            .def(pybind11::init<const QSet&, PR>(), pybind11::arg("source"), pybind11::arg("precision"))
            .def(pybind11::init<const P&, PR>(), pybind11::arg("polytope"), pybind11::arg("precision"))
            .def_static("empty_set", [](DimensionType n, PR pr) { return S::empty_set(n, pr); },
                        pybind11::arg("dimension"), pybind11::arg("precision"))
            .def_static("from_halfspace_polytope", [](const H& h, PR pr) { return S::from_halfspace_polytope(h, pr); },
                        pybind11::arg("polytope"), pybind11::arg("precision"))
            .def_static("from_affine_constrained_image", [](const ValidatedAffineConstrainedImageSet& a, PR pr, bool attempt) {
                return S::from_affine_constrained_image(a, pr, attempt);
            }, pybind11::arg("source"), pybind11::arg("precision"), pybind11::arg("attempt_simplex") = true)
            .def("support_upper_bound", &S::support_upper_bound, pybind11::arg("direction"));
        if constexpr (std::is_same_v<X, FloatDPBounds>) {
            cls.def(pybind11::init<const ExactBoxType&>(), pybind11::arg("box"))
                .def_static("empty_set", [](DimensionType n) { return S::empty_set(n); }, pybind11::arg("dimension"))
                .def_static("from_halfspace_polytope", [](const H& h) { return S::from_halfspace_polytope(h); }, pybind11::arg("polytope"))
                .def_static("from_affine_constrained_image", [](const ValidatedAffineConstrainedImageSet& a, bool attempt) {
                    return S::from_affine_constrained_image(a, attempt);
                }, pybind11::arg("source"), pybind11::arg("attempt_simplex") = true);
        }
        module.def("linear_image", [](const Matrix<Raw>& matrix, const S& s) { return linear_image(matrix, s); });
    }
}

} // namespace

/** @brief Register representations before support sets that consume them. */
void support_function_set_submodule(pybind11::module& module) {
    export_polytopes(module);
    pybind11::class_<SupportEvaluationComplexity>(module, "SupportEvaluationComplexity")
        .def_readonly("depth", &SupportEvaluationComplexity::depth)
        .def_readonly("node_visits", &SupportEvaluationComplexity::node_visits);
    export_support_set<Rational>(module, "RationalSupportFunctionSet");
    export_support_set<FloatDPBounds>(module, "FloatDPValidatedSupportFunctionSet");
    export_support_set<FloatMPBounds>(module, "FloatMPValidatedSupportFunctionSet");
}
