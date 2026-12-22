/***************************************************************************
 *            src/support_function_set.cpp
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

/** @file src/support_function_set.cpp
 *  @brief Explicit instantiations of exact and validated support representations.
 */

#include "set/support_function_set.hpp"

namespace Ariadne {

template class SupportFunctionSet<Rational>;
template class SupportFunctionSet<FloatDPBounds>;
template class SupportFunctionSet<FloatMPBounds>;

} // namespace Ariadne
