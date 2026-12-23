/***************************************************************************
 *            src/affine_outer_projection.cpp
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

/** @file src/affine_outer_projection.cpp
 *  @brief Certified directional support and outer projection of constrained affine images.
 */

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "algebra/matrix.hpp"
#include "algebra/vector.hpp"
#include "set/affine_set.hpp"

#include "linear-programming/linear_simplex_algorithm.hpp"

namespace Ariadne {

namespace {

/** @brief A finite directional certificate when available, with solver provenance. */
struct DirectionalSupport {
    std::optional<FloatDPUpperBound> upper;
    bool used_simplex;
};

/** @brief Directional certificates from one reusable relaxation and simplex state. */
struct SupportBatch {
    std::vector<DirectionalSupport> supports;
    SizeType simplex_failures;
};

/** @brief Evaluate arbitrary directions on the selected output coordinates.
 *  The relaxation, candidate multiplier generation and outward certificate
 *  are shared by the public full-dimensional query and 2D outer projection.
 */
SupportBatch evaluate_affine_supports(
    const ValidatedAffineConstrainedImageSet& set,
    const std::vector<SizeType>& axes,
    const std::vector<Vector<FloatDP>>& directions,
    bool attempt_simplex) {
    const SizeType nx = set.number_of_parameters();
    const SizeType nc = set.number_of_constraints();
    const SizeType np = nx + nc + axes.size();
    const auto& constraints = set.constraint_models();
    const auto bd = [](double v) { return FloatDPBounds(ExactDouble(v), dp); };
    const auto from_float = [&](const FloatDP& v) { return bd(v.get_d()); };
    const FloatDPBounds zero = bd(0.0);
    const FloatDPBounds one = bd(1.0);
    const FloatDPBounds unit_interval(ExactDouble(-1.0), ExactDouble(1.0), dp);

    // An enclosing relaxation A*z=b, lower<=z<=upper. All coefficients,
    // bounds and affine-model errors are independently outward enclosed.
    std::vector<FloatDPBounds> lower(np, zero), upper(np, zero), rhs(nc, zero);
    std::vector<std::vector<FloatDPBounds>> coefficients(
        nc, std::vector<FloatDPBounds>(np, zero));
    for (SizeType j = 0u; j != nx; ++j) {
        lower[j] = -one;
        upper[j] = one;
    }
    for (SizeType i = 0u; i != nc; ++i) {
        const auto& constraint = constraints[i];
        const auto& fm = constraint.function();
        rhs[i] = from_float(fm.value());
        FloatDPBounds natural_range = from_float(fm.value());
        for (SizeType j = 0u; j != nx; ++j) {
            coefficients[i][j] = -from_float(fm.gradient(j));
            natural_range += from_float(fm.gradient(j)) * unit_interval;
        }
        coefficients[i][nx + i] = one;
        const FloatDPBounds error = bd(fm.error().raw().get_d());
        lower[nx + i] = bd(natural_range.lower_raw().get_d());
        upper[nx + i] = bd(natural_range.upper_raw().get_d());

        // The guard endpoints are validated outward bounds, not central values.
        const double cl = constraint.lower_bound().lower_raw().get_d();
        const double cu = constraint.upper_bound().upper_raw().get_d();
        if (std::isfinite(cl))
            lower[nx + i] = max(lower[nx + i], bd(cl) - error);
        if (std::isfinite(cu))
            upper[nx + i] = min(upper[nx + i], bd(cu) + error);
    }
    for (SizeType k = 0u; k != axes.size(); ++k) {
        const FloatDPBounds error = from_float(set.space_models()[axes[k]].error().raw());
        lower[nx + nc + k] = -error;
        upper[nx + nc + k] = error;
    }

    // The approximate simplex may suggest *any* dual multipliers: the
    // certificate below does not trust its feasibility or optimality.
    LinearSimplexSolver<FloatDPApproximation> solver;
    Matrix<FloatDPApproximation> A(nc, np, dp);
    Vector<FloatDPApproximation> b(nc, dp);
    Vector<FloatDPApproximation> l(np, dp), u(np, dp);
    Array<Slackness> vt;
    Array<SizeType> p(nc);
    Matrix<FloatDPApproximation> B(nc, nc, dp);
    Vector<FloatDPApproximation> x(np, dp), y(nc, dp);
    bool lp_ready = false;
    SizeType simplex_failures = 0u;

    if (nc != 0u && attempt_simplex) {
        for (SizeType j = 0u; j != nx; ++j) {
            l[j] = FloatDPApproximation(-1.0_x, dp);
            u[j] = FloatDPApproximation(+1.0_x, dp);
        }
        for (SizeType i = 0u; i != nc; ++i) {
            const auto& constraint = constraints[i];
            const auto& fm = constraint.function();
            for (SizeType j = 0u; j != nx; ++j) {
                A[i][j] = neg(numeric_cast<FloatDPApproximation>(fm.gradient(j)));
            }
            for (SizeType j = nx; j != np; ++j)
                A[i][j] = 0.0_x;
            A[i][nx + i] = 1.0_x;
            const FloatDPApproximation fe =
                numeric_cast<FloatDPApproximation>(fm.error().raw());
            b[i] = numeric_cast<FloatDPApproximation>(fm.value());
            l[nx + i] = numeric_cast<FloatDPApproximation>(constraint.lower_bound().value()) - fe;
            u[nx + i] = numeric_cast<FloatDPApproximation>(constraint.upper_bound().value()) + fe;
        }
        for (SizeType k = 0u; k != axes.size(); ++k) {
            const auto error = set.space_models()[axes[k]].error().raw();
            l[nx + nc + k] = static_cast<FloatDPApproximation>(-error);
            u[nx + nc + k] = static_cast<FloatDPApproximation>(+error);
        }
        try {
            lp_ready = possibly(solver.hotstarted_feasible(
                l, u, A, b, vt, p, B, x, y));
        } catch (const std::exception&) {
            lp_ready = false;
            ++simplex_failures;
        }
    }

    std::vector<DirectionalSupport> supports;
    supports.reserve(directions.size());
    for (const auto& direction: directions) {
        ARIADNE_PRECONDITION(direction.size() == axes.size());
        std::vector<FloatDPBounds> objective(np, zero);
        Vector<FloatDPApproximation> cost(np, FloatDPApproximation(0.0_x, dp));
        FloatDPBounds support = zero;
        for (SizeType k = 0u; k != axes.size(); ++k) {
            const auto& model = set.space_models()[axes[k]];
            const FloatDPBounds weight = from_float(direction[k]);
            const FloatDPApproximation approx_weight = numeric_cast<FloatDPApproximation>(direction[k]);
            support += weight * from_float(model.value());
            for (SizeType j = 0u; j != nx; ++j) {
                objective[j] += weight * from_float(model.gradient(j));
                cost[j] -= approx_weight * FloatDPApproximation(model.gradient(j));
            }
            objective[nx + nc + k] = weight;
            cost[nx + nc + k] = -approx_weight;
        }

        std::vector<FloatDPBounds> multipliers(nc, zero);
        bool used_simplex = false;
        if (lp_ready) {
            try {
                solver.hotstarted_minimise(cost, l, u, A, b, vt, p, B);
                for (SizeType i = 0u; i != nc; ++i) {
                    FloatDPApproximation estimate(0.0_x, dp);
                    for (SizeType k = 0u; k != nc; ++k) {
                        if (p[k] >= np)
                            throw std::runtime_error("Invalid dual basis index");
                        estimate -= cost[p[k]] * B[k][i];
                    }
                    multipliers[i] = bd(estimate.raw().get_d());
                }
                used_simplex = true;
            } catch (const std::exception&) {
                lp_ready = false;
                ++simplex_failures;
                std::fill(multipliers.begin(), multipliers.end(), zero);
            }
        }

        // For any multiplier y: c*z <= y*b + sum(max((c-A^T*y)*l,
        //                                             (c-A^T*y)*u)).
        // Outward interval operations prove the bound independently of LP.
        for (SizeType i = 0u; i != nc; ++i)
            support += multipliers[i] * rhs[i];
        bool finite = true;
        for (SizeType j = 0u; j != np; ++j) {
            FloatDPBounds reduced = objective[j];
            for (SizeType i = 0u; i != nc; ++i) {
                reduced -= multipliers[i] * coefficients[i][j];
            }
            if (!std::isfinite(lower[j].lower_raw().get_d()) ||
                !std::isfinite(upper[j].upper_raw().get_d())) {
                finite = false;
                break;
            }
            support += max(reduced * lower[j], reduced * upper[j]);
        }
        const FloatDP certified_upper = support.upper_raw();
        if (!finite || !is_finite(certified_upper)) {
            supports.push_back({std::nullopt, used_simplex});
        } else {
            supports.push_back({FloatDPUpperBound(certified_upper), used_simplex});
        }
    }
    return {std::move(supports), simplex_failures};
}

} // namespace

std::optional<FloatDPUpperBound> affine_support_upper_bound(
    const ValidatedAffineConstrainedImageSet& set,
    const Vector<FloatDP>& direction, bool attempt_simplex) {
    ARIADNE_PRECONDITION(direction.size() == set.dimension());
    std::vector<SizeType> axes;
    for (SizeType i = 0u; i != direction.size(); ++i) {
        ARIADNE_PRECONDITION(is_finite(direction[i]));
        if (direction[i] != FloatDP(0u, dp)) {
            axes.push_back(i);
        }
    }
    // Zero is a sound upper bound even if the constrained source is empty.
    if (axes.empty()) {
        return FloatDPUpperBound(FloatDP(0u, dp));
    }
    Vector<FloatDP> query(axes.size(), FloatDP(0u, dp));
    for (SizeType k = 0u; k != axes.size(); ++k) {
        query[k] = direction[axes[k]];
    }
    return evaluate_affine_supports(set, axes, {query}, attempt_simplex).supports.front().upper;
}

OuterProjection2dResult outer_project2d_with_report(
    const ValidatedAffineConstrainedImageSet& set,
    SizeType xind, SizeType yind, SizeType directions, bool attempt_simplex) {
    if (xind >= set.dimension() || yind >= set.dimension() || xind == yind) {
        throw std::invalid_argument("Invalid or repeated affine projection coordinates");
    }
    if (directions == 0u) {
        throw std::invalid_argument("Outer projection requires at least one support direction");
    }

    const auto box = set.bounding_box();
    const double xl = box[xind].lower_bound().raw().get_d();
    const double xu = box[xind].upper_bound().raw().get_d();
    const double yl = box[yind].lower_bound().raw().get_d();
    const double yu = box[yind].upper_bound().raw().get_d();
    if (!std::isfinite(xl) || !std::isfinite(xu) ||
        !std::isfinite(yl) || !std::isfinite(yu) ||
        xl > xu || yl > yu) {
        throw std::invalid_argument("Outer projection requires a finite validated bounding box");
    }

    // Retain the same two-axis relaxation and hot-start sequence as before.
    std::vector<Vector<FloatDP>> queries;
    queries.reserve(directions);
    for (SizeType direction = 0u; direction != directions; ++direction) {
        const double angle = 2.0 * std::numbers::pi *
                             static_cast<double>(direction) / static_cast<double>(directions);
        Vector<FloatDP> query(2u, FloatDP(ExactDouble(std::cos(angle)), dp));
        query[1u] = FloatDP(ExactDouble(std::sin(angle)), dp);
        queries.push_back(std::move(query));
    }
    const auto batch = evaluate_affine_supports(set, {xind, yind}, queries, attempt_simplex);
    std::vector<CertifiedSupportHalfplane2d> cuts;
    cuts.reserve(directions);
    SizeType simplex_cuts = 0u;
    SizeType relaxed_cuts = 0u;
    for (SizeType i = 0u; i != directions; ++i) {
        const auto& result = batch.supports[i];
        if (!result.upper) {
            continue;
        }
        const auto& query = queries[i];
        cuts.push_back({query[0u].get_d(), query[1u].get_d(), result.upper->raw().get_d()});
        if (set.number_of_constraints() != 0u) {
            if (result.used_simplex) {
                ++simplex_cuts;
            } else {
                ++relaxed_cuts;
            }
        }
    }
    const std::array<double, 4> bounds{xl, xu, yl, yu};
    RationalVertexPolytope polygon = certified_support_polygon_2d(bounds, cuts);
    const RationalVertexPolytope initial_box = certified_support_polygon_2d(bounds, {});
    bool box_unchanged = polygon.number_of_vertices() == initial_box.number_of_vertices();
    if (box_unchanged) {
        for (SizeType i = 0u; i != polygon.number_of_vertices(); ++i) {
            if (polygon.vertex(i)[0] != initial_box.vertex(i)[0] ||
                polygon.vertex(i)[1] != initial_box.vertex(i)[1]) {
                box_unchanged = false;
                break;
            }
        }
    }
    return {std::move(polygon), directions, cuts.size(), simplex_cuts,
            relaxed_cuts, batch.simplex_failures, box_unchanged};
}

RationalVertexPolytope outer_project2d(const ValidatedAffineConstrainedImageSet& set,
                                       SizeType xind, SizeType yind, SizeType directions) {
    return outer_project2d_with_report(set, xind, yind, directions).polygon;
}

} // namespace Ariadne
