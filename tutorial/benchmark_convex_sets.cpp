/***************************************************************************
 *            tutorial/benchmark_convex_sets.cpp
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

/** @file tutorial/benchmark_convex_sets.cpp
 *  @brief Deterministic native convex geometry benchmarks and semantic smoke checks.
 */

#include <chrono>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "ariadne-set.hpp"

using namespace Ariadne;
namespace {
using Q = Rational;
using Clock = std::chrono::steady_clock;

template<class B>
void require(const B& condition, const char* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

template<class F>
auto measure(F operation) {
    const auto start = Clock::now();
    auto result = operation();
    const double ns = std::chrono::duration<double, std::nano>(Clock::now() - start).count();
    return std::pair{std::move(result), ns};
}

struct Case {
    const char* family;
    const char* arithmetic;
    SizeType dimension;
    SizeType size;

    template<class T>
    void row(const char* scenario, const char* metric, const T& value, const char* unit) const {
        std::cout << family << ',' << arithmetic << ',' << dimension << ',' << size
                  << ',' << scenario << ',' << metric << ',' << value << ',' << unit << '\n';
    }
};

template<class X, class S>
typename S::Raw native_support(const S& set, const Vector<typename S::Raw>& direction) {
    if constexpr (std::is_same_v<X, Q>) {
        return set.support(direction);
    } else {
        return set.support_upper_bound(direction).raw();
    }
}

// Store every result so each timed query remains observable. Conversion to
// Rational and comparison with reference values happen after the timer.
template<class F, class R>
auto queries(const Case& c, const char* scenario, const std::vector<Vector<R>>& directions,
             SizeType rounds, F evaluate) {
    using Result = std::decay_t<decltype(evaluate(directions.front()))>;
    std::vector<Result> values;
    values.reserve(rounds * directions.size());
    const auto start = Clock::now();
    for (SizeType i = 0u; i != rounds; ++i) {
        for (const auto& d: directions) {
            values.push_back(evaluate(d));
        }
    }
    const double ns = std::chrono::duration<double, std::nano>(Clock::now() - start).count();
    c.row(scenario, "queries", values.size(), "count");
    c.row(scenario, "support", ns / static_cast<double>(values.size()), "ns/query");
    return values;
}

template<class R>
std::vector<Vector<R>> directions_for(SizeType n, const R& zero, const R& one) {
    std::vector<Vector<R>> directions;
    for (SizeType i = 0u; i != n; ++i) {
        Vector<R> axis(n, zero);
        axis[i] = one;
        directions.push_back(axis);
        axis[i] = -one;
        directions.push_back(axis);
    }
    Vector<R> difference(n, zero);
    difference[0u] = one;
    difference[1u] = -one;
    directions.push_back(difference);
    directions.push_back(Vector<R>(-difference));
    directions.push_back(Vector<R>(n, one));
    return directions;
}

// Paired rows have identical coefficients. Boxing therefore loses a known
// correlation, rather than producing a misleading all-axis fixture.
template<class X>
void zonotope_case(const char* arithmetic, SizeType n, SizeType m,
                   const typename Zonotope<X>::Raw& zero,
                   const typename Zonotope<X>::Raw& one,
                   const typename Zonotope<X>::Raw& two, SizeType rounds) {
    using Z = Zonotope<X>;
    using S = SupportFunctionSet<X>;
    using R = typename Z::Raw;
    const Case c{"zonotope", arithmetic, n, m};
    Matrix<R> generators(n, m, zero);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != m; ++j) {
            R value = one;
            if (j % 3u == 0u) {
                // Constructed as an exact point at the caller's native precision.
                value = two;
            }
            if ((i / 2u + j) % 2u != 0u) {
                value = -value;
            }
            generators[i][j] = value;
        }
    }
    const Vector<R> centre(n, zero);
    const Z z(centre, generators);
    const RationalZonotope exact{Vector<Q>(centre), Matrix<Q>(generators)};
    const auto directions = directions_for(n, zero, one);
    const auto baseline = queries(c, "direct", directions, rounds,
                                  [&](const auto& d) { return native_support<X>(z, d); });
    auto [leaf, adapter_ns] = measure([&] { return S(z); });
    c.row("leaf", "adapter", adapter_ns, "ns");
    const auto adapted = queries(c, "leaf", directions, rounds,
                                 [&](const auto& d) { return native_support<X>(leaf, d); });
    std::vector<Q> reference;
    for (const auto& d: directions) {
        reference.push_back(exact.support(Vector<Q>(d)));
    }
    for (SizeType i = 0u; i != baseline.size(); ++i) {
        // All generated data and sums are small integers, exactly representable
        // at each of the selected precisions.
        require(Q(baseline[i]) == reference[i % directions.size()], "incorrect direct support");
        require(Q(adapted[i]) == reference[i % directions.size()], "incorrect adapted support");
    }

    for (const SizeType budget: {m / 4u, SizeType(0u)}) {
        const char* scenario = budget == 0u ? "box" : "quarter";
        Z reduced(z); // Exclude the input copy from reduction timing.
        const auto start = Clock::now();
        reduced.reduce(budget);
        const double ns = std::chrono::duration<double, std::nano>(Clock::now() - start).count();
        c.row(scenario, "reduce", ns, "ns");
        c.row(scenario, "retained", reduced.number_of_generators(), "count");
        require(reduced.number_of_generators() <= budget, "generator budget exceeded");
        const auto values = queries(c, scenario, directions, rounds,
                                    [&](const auto& d) { return native_support<X>(reduced, d); });
        Q max_gap(0);
        for (SizeType i = 0u; i != values.size(); ++i) {
            const SizeType k = i % directions.size();
            const Q gap = Q(values[i]) - reference[k];
            require(gap >= Q(0), "reduction lost support");
            if (k < 2u * n) {
                require(gap == Q(0), "coordinate support changed");
            }
            if (gap > max_gap) {
                max_gap = gap;
            }
        }
        if (budget == 0u) {
            require(Q(values[2u * n]) > reference[2u * n], "boxing did not lose correlation");
        }
        c.row(scenario, "max_sampled_support_gap", max_gap, "exact");
    }
}

void lazy_case(SizeType copies, SizeType rounds) {
    using S = RationalSupportFunctionSet;
    const Case c{"lazy", "Rational", 2u, copies};
    const Q zero(0), one(1);
    const RationalZonotope z(Vector<Q>(2u, zero), Matrix<Q>(2u, 1u, one));
    const S leaf(z);
    const auto directions = directions_for(2u, zero, one);
    // Opposite cuts retain the diagonal segment exactly, unlike a box.
    const std::vector<Vector<Q>> cuts{directions[4u], directions[5u]};
    auto [chain, chain_ns] = measure([&] {
        S s(z); // Distinct evaluator avoids the shared-child shortcut.
        for (SizeType i = 1u; i != copies; ++i) {
            s = minkowski_sum(s, leaf);
        }
        return s;
    });
    auto [shared, shared_ns] = measure([&] {
        S s(leaf);
        for (SizeType i = 1u; i < copies; i *= 2u) {
            s = minkowski_sum(s, s);
        }
        return s;
    });
    auto [materialized, materialized_ns] = measure([&] {
        return chain.outer_approximation_if_over_budget(1u, 1u, cuts);
    });
    auto [boxed, boxed_ns] = measure([&] {
        return chain.outer_approximation_if_over_budget(1u, 1u);
    });
    const auto sample = [&](const char* scenario, const S& s, double construction_ns, bool exact) {
        const auto complexity = s.evaluation_complexity();
        c.row(scenario, "construct_or_materialize", construction_ns, "ns");
        c.row(scenario, "depth", complexity.depth, "count");
        c.row(scenario, "node_visits_estimate", complexity.node_visits, "count");
        const auto values = queries(c, scenario, directions, rounds,
                                    [&](const auto& d) { return s.support(d); });
        Q max_gap(0);
        for (SizeType i = 0u; i != values.size(); ++i) {
            const Q expected = Q(static_cast<unsigned int>(copies)) * leaf.support(directions[i % directions.size()]);
            const Q gap = values[i] - expected;
            require(gap >= Q(0), "lazy/materialized support underestimated");
            if (exact) {
                require(gap == Q(0), "exact diagonal support changed");
            }
            if (gap > max_gap) {
                max_gap = gap;
            }
        }
        c.row(scenario, "max_sampled_support_gap", max_gap, "exact");
        if (!exact) {
            require(max_gap > Q(0), "box control did not lose correlation");
        }
    };
    sample("chain", chain, chain_ns, true);
    sample("shared_doubling", shared, shared_ns, true);
    sample("correlation_materialized", materialized, materialized_ns, true);
    sample("box_materialized", boxed, boxed_ns, false);
    require(chain.evaluation_complexity().depth == copies, "unexpected chain depth");
    require(shared.evaluation_complexity().node_visits < chain.evaluation_complexity().node_visits,
            "shared evaluator did not reduce traversal");
    require(materialized.evaluation_complexity().depth == 1u &&
                materialized.evaluation_complexity().node_visits == 1u,
            "materialized budget exceeded");
}

void polytope_case(SizeType n, SizeType rounds) {
    const Case c{"polytope", "Rational", n, 1u};
    const Q zero(0), one(1);
    const RationalBox box(n, RationalInterval(-one, one));
    Vector<Q> cut(n, zero);
    cut[0u] = one;
    cut[1u] = one;
    const std::vector<RationalSupportHalfspace> cuts{
        {cut, one}
    };
    // C(2n+1,n), with n <= 6 in the fixed campaign.
    SizeType bases = 1u;
    for (SizeType i = 1u; i <= n; ++i) {
        bases = bases * (n + 1u + i) / i;
    }
    c.row("V", "candidate_bases", bases, "count");
    auto [h, h_ns] = measure([&] { return RationalHalfspacePolytope(box, cuts); });
    c.row("H", "construct", h_ns, "ns");
    auto [v, v_ns] = measure([&] { return certified_rational_support_polytope(box, cuts, bases); });
    c.row("V", "enumerate", v_ns, "ns");
    c.row("V", "vertices", v.number_of_vertices(), "count");
    // Include leaf construction separately: adapters can evaluate axes.
    auto [hs, hs_ns] = measure([&] { return RationalSupportFunctionSet::from_halfspace_polytope(h); });
    auto [vs, vs_ns] = measure([&] { return RationalSupportFunctionSet(v); });
    c.row("H_leaf", "adapter", hs_ns, "ns");
    c.row("V_leaf", "adapter", vs_ns, "ns");
    auto directions = directions_for(n, zero, one);
    directions.push_back(Vector<Q>(n, -one));
    const auto h_values = queries(c, "H", directions, rounds,
                                  [&](const auto& d) { return h.support(d); });
    const auto hs_values = queries(c, "H_leaf", directions, rounds,
                                   [&](const auto& d) { return hs.support(d); });
    const auto vs_values = queries(c, "V_leaf", directions, rounds,
                                   [&](const auto& d) { return vs.support(d); });
    for (SizeType i = 0u; i != h_values.size(); ++i) {
        // All coordinate extrema and the +/- difference survive this cut.
        const SizeType k = i % directions.size();
        const Q expected = k < 2u * n ? one : k < 2u * n + 2u ? Q(2)
                                        : k == 2u * n + 2u    ? Q(static_cast<unsigned int>(n - 1u))
                                                              : Q(static_cast<unsigned int>(n));
        require(h_values[i] == expected && hs_values[i] == expected && vs_values[i] == expected,
                "H/V support disagrees with analytic reference");
    }
    bool rejected = false;
    try {
        static_cast<void>(certified_rational_support_polytope(box, cuts, bases - 1u));
    } catch (const std::length_error&) {
        rejected = true;
    }
    require(rejected, "insufficient basis budget was accepted");
}

void run(bool smoke) {
    const SizeType rounds = smoke ? 1u : 32u;
    const std::vector<SizeType> dimensions = smoke ? std::vector<SizeType>{2u, 4u}
                                                   : std::vector<SizeType>{2u, 8u, 16u, 32u};
    const std::vector<SizeType> counts = smoke ? std::vector<SizeType>{8u}
                                               : std::vector<SizeType>{8u, 32u, 128u, 512u};
    const MultiplePrecision mp(128u);
    for (const auto n: dimensions) {
        for (const auto m: counts) {
            zonotope_case<Q>("Rational", n, m, Q(0), Q(1), Q(2), rounds);
            zonotope_case<FloatDPBounds>("DP", n, m, FloatDP(0u, dp), FloatDP(1u, dp), FloatDP(2u, dp), rounds);
            zonotope_case<FloatMPBounds>("MP128", n, m, FloatMP(0u, mp), FloatMP(1u, mp), FloatMP(2u, mp), rounds);
        }
    }
    for (const auto copies: (smoke ? std::vector<SizeType>{4u} : std::vector<SizeType>{4u, 16u, 64u})) {
        lazy_case(copies, rounds);
    }
    // Exact LP and basis enumeration are costlier than a generator dot product.
    for (SizeType n = 2u; n <= (smoke ? 3u : 6u); ++n) {
        polytope_case(n, smoke ? 1u : 4u);
    }
}
} // namespace

int main(int argc, char** argv) {
    const bool smoke = argc == 2 && std::string(argv[1]) == "--smoke";
    if (argc != 1 && !smoke) {
        std::cerr << "Usage: benchmark_convex_sets [--smoke]\n";
        return 2;
    }
    try {
        std::cout << "family,arithmetic,dimension,size,scenario,metric,value,unit\n";
        run(smoke);
    } catch (const std::exception& e) {
        std::cerr << "Convex benchmark failed: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
