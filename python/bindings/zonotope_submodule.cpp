/***************************************************************************
 *            python/bindings/zonotope_submodule.cpp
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

/** @file python/bindings/zonotope_submodule.cpp
 *  @brief Python access to rational and validated zonotopes.
 */

#include <sstream>
#include <type_traits>

#include "pybind11.hpp"
#include "set/zonotope.hpp"

using namespace Ariadne;

namespace {

/** @brief Bind native arithmetic without converting coordinates to double. */
template<class X>
void export_zonotope(pybind11::module& module, const char* name) {
    using Z = Zonotope<X>;
    using Raw = typename Z::Raw;
    using V = Vector<Raw>;
    using M = Matrix<Raw>;
    using Backend = typename Z::Backend;

    pybind11::class_<Z, pybind11::bases<ValidatedEuclideanCompactSetInterface>>
        cls(module, name, pybind11::multiple_inheritance());
    cls.def(pybind11::init<const Z&>())
        .def(pybind11::init<const V&, const M&, const V&>(),
             pybind11::arg("centre"), pybind11::arg("generators"), pybind11::arg("error"))
        .def(pybind11::init<const V&, const M&>(),
             pybind11::arg("centre"), pybind11::arg("generators"))
        .def("dimension", &Z::dimension)
        .def("number_of_generators", &Z::number_of_generators)
        .def("centre", &Z::centre, pybind11::return_value_policy::copy)
        .def("generators", &Z::generators, pybind11::return_value_policy::copy)
        .def("error", &Z::error, pybind11::return_value_policy::copy)
        .def("native_bounding_box", &Z::native_bounding_box)
        .def("bounding_box", &Z::bounding_box)
        .def("inside", &Z::inside, pybind11::arg("box"))
        .def("separated", &Z::separated, pybind11::arg("box"))
        .def("contains", &Z::contains, pybind11::arg("point"))
        .def("intersects", [](const Z& set, const Z& other) { return set.intersects(other); }, pybind11::arg("other"))
        .def("intersects", [](const Z& set, const ExactBoxType& box) { return set.intersects(box); }, pybind11::arg("box"))
        .def("reduce", &Z::reduce, pybind11::arg("max_generators"))
        .def("__str__", [](const Z& set) {
            std::ostringstream stream;
            set._write(stream);
            return stream.str();
        });

    module.def("minkowski_sum", [](const Z& a, const Z& b) { return minkowski_sum(a, b); },
               pybind11::arg("a"), pybind11::arg("b"));
    module.def("translate", [](const Z& set, const V& offset) { return translate(set, offset); },
               pybind11::arg("set"), pybind11::arg("offset"));
    module.def("linear_image", [](const Matrix<X>& matrix, const Z& set) { return linear_image(matrix, set); },
               pybind11::arg("matrix"), pybind11::arg("set"));
    module.def("affine_image", [](const Matrix<X>& matrix, const V& offset, const Z& set) {
        return affine_image(matrix, offset, set);
    }, pybind11::arg("matrix"), pybind11::arg("offset"), pybind11::arg("set"));

    if constexpr (std::is_same_v<X, Rational>) {
        cls.def(pybind11::init<const RationalBox&>(), pybind11::arg("box"))
            .def("support", &Z::support, pybind11::arg("direction"));
    } else {
        using PR = typename Raw::PrecisionType;
        cls.def(pybind11::init<const Backend&>(), pybind11::arg("remainder"))
            .def(pybind11::init<const ExactBoxType&, PR>(), pybind11::arg("box"), pybind11::arg("precision"))
            .def("support_upper_bound", &Z::support_upper_bound, pybind11::arg("direction"))
            .def("affine_remainder", &Z::affine_remainder, pybind11::return_value_policy::copy);
        if constexpr (std::is_same_v<X, FloatDPBounds>) {
            cls.def(pybind11::init<const ExactBoxType&>(), pybind11::arg("box"));
        }
        module.def("linear_image", [](const M& matrix, const Z& set) { return linear_image(matrix, set); },
                   pybind11::arg("matrix"), pybind11::arg("set"));
        module.def("affine_image", [](const M& matrix, const V& offset, const Z& set) {
            return affine_image(matrix, offset, set);
        }, pybind11::arg("matrix"), pybind11::arg("offset"), pybind11::arg("set"));
    }
}

} // namespace

/** @brief Register zonotopes after their scalar, algebra, box and set-interface types. */
void zonotope_submodule(pybind11::module& module) {
    export_zonotope<Rational>(module, "RationalZonotope");
    export_zonotope<FloatDPBounds>(module, "FloatDPValidatedZonotope");
    export_zonotope<FloatMPBounds>(module, "FloatMPValidatedZonotope");
}
