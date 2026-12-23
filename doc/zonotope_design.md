# Zonotope design

Author: Luca Geretti

## Scope and representation

Restore the previously uncompiled legacy Zonotope in Ariadne Set. The public class is a value-semantic generator representation, not a second validated remainder implementation. For positive dimension it represents a nonempty centrally symmetric compact convex set

    Z = c + G[-1,1]^m + diag(e)[-1,1]^n, e >= 0.

Each explicit column has one independent scalar coefficient. The coordinate radii are implicit axis generators, not counted in the explicit generator budget. Singular and rectangular maps, points and lower-dimensional sets are supported. Finite point data are required. No empty or zero-dimensional representation in this increment.

## Arithmetic and reuse

- Zonotope<Rational> represents rational data exactly. Its generator backend is implemented in src/zonotope.cpp using existing Rational, Vector, Matrix, dot, transpose and matrix products. Axis residuals are promoted to columns before linear maps. Box construction, support, coordinate extrema, linear/affine images, translations and sums are exact. No vertex enumeration.
- Zonotope<FloatDPBounds> and Zonotope<FloatMPBounds> directly own the pinned Geometry AffineRemainder<PR> backend. Its validated support, box conversion, linear image, sum and reduction are reused without reproducing the outward-rounding or generator-selection algorithms. Images and sums may enlarge the exact set because of rounding; interval matrix images are outer enclosures of the union, not generally exact zonotopes.
- Public geometric wrapper, data access, translation via Minkowski sum with a singleton, affine image via linear image and translation, native-box conversion to the existing DP geometry contract and SupportFunctionSet adaptation are shared. Do not duplicate validated generator kernels in Set.
- Rational is not a precision parameter of AffineRemainder. Its current contract is specific to floating point and error propagation. Rather than modify pinned dependencies and all consumers in this increment, keep the exact backend narrowly scoped and use Algebra for exact arithmetic. Investigate extraction of truly shared generator kernels to Geometry if a lower-level exact consumer emerges. In particular do not copy the existing validated Girard reduction to Rational without reviewing a common policy. Rational reduction would produce an outer approximation even if all arithmetic is exact.
- SupportFunctionSet owns a copy of the exact rational zonotope (evaluating support lazily), or its existing validated affine remainder. This preserves correlation and never materializes vertices. Converting a rational support set to DP/MP uses the existing outward conversion.

## Geometric contract

Implement ValidatedEuclideanCompactSetInterface for interoperability, with conservative coordinate enclosure certificates for inside and separated. Native exact/MP bounding boxes remain available even where DP conversion is impossible. No claim that a failed separation proves overlap. General membership and disjointness use the exact generator feasibility kernel described below, returning inconclusive when no certificate is obtained. No unsupported LocatedSet contract.

### Certified feasibility

For membership solve G*xi + diag(e)*eta = p-c with coefficients in [-1,1]. For intersection of two zonotopes, concatenate the two sets of generator columns and use the centre difference as right-hand side; signs of the second columns are immaterial because coefficients range symmetrically. A finite closed box is a special zonotope. Use exact Rational data for all three public representations: FloatDP and FloatMP stored coefficients are exact dyadics, including their certified error radii. No conversion via double or rounding of MP values.

The pinned RationalLinearSimplexSolver is a candidate producer only. The phase-I problem adds positive/negative residual variables with finite bounds chosen to contain all possible residuals, starts with a signed identity basis and minimizes the sum of residuals. This handles rank-deficient original generator matrices without adding fake uncertainty to the represented set. Verify a positive result using the original equalities and coefficient bounds, exactly. Verify a negative result using a candidate dual direction y and the strict inequality |y^T b| > sum_j |y^T G_j|, exactly. No assumption of dual optimality or solver status enters either proof. Failure or no certificate means indeterminate; not a false result. The represented enclosure is tested, not any unknown source that a prior validated operation enclosed.

Membership is on the closed set including boundary, unlike the strict inside predicate. Box separation keeps the existing coordinate certificate fast path; finite boxes can additionally use the feasibility test. Unbounded boxes retain the coordinate-only path. Exact rational LP may be costly for large/high-precision inputs; approximate candidate production with exact verification can be investigated later.

## Legacy migration

The previous header and 791-line source were not registered in the library and contain obsolete interfaces, numerical types and unimplemented LP placeholders. Replace that inactive implementation with the modern representation rather than re-enable it unchanged. Preserve existing file copyright attribution and add Luca Geretti. The old source is retained in Git history, not as a redundant compiled path. The inactive commented Python export is not a compatibility contract. No active external consumers were found in the repository search. Public template names follow SupportFunctionSet; do not promise source compatibility for the previously inactive API.

## Qualification plan

1. Register the source, umbrella and C++ tests. Qualify exact and validated construction, support, residual correlation under transformations, sums, translation, box predicates, reduction, interface and support adapter. Verify all platforms, including MSVC.
2. Extend exact and validated cross-checks, invalid inputs and uncertain coefficients; review rational reduction using shared lower-layer mechanisms and certified containment.
3. Add certified membership/separation beyond coordinate bounds using existing LP machinery; review splitting and useful legacy overapproximation algorithms on their merits. Do not resurrect unimplemented stubs.
4. Add bindings, tutorial, and benchmarks. Keep the scope exclusively geometric, coordinated with support_function_set_design.md.

## Journal

### 2026-12-22 — first active implementation

- Based on qualified [535baad](https://github.com/ariadne-cps/set/commit/535baad3fa3c9d972c19b4567b7d12036fbec396). Introduced RationalZonotope, FloatDPValidatedZonotope and FloatMPValidatedZonotope, registered src/zonotope.cpp in SET_SRC and test_zonotope in UNIT_TESTS, added umbrella header and same-arithmetic SupportFunctionSet adapters.
- Rational backend uses exact matrix/vector operations, validated backends delegate to existing Geometry. Added analytic tests of non-dyadic support, shared generator cancellation, exact residual promotion, sum, translation and affine maps, interval images, validated reduction, box construction, invalid dimensions/radii and polymorphic handle compatibility.
- Source-reviewed only; CI of this increment pending. Membership, non-axis separation, rational reduction, Python/tutorials and benchmarks not yet implemented. No integrators or evolvers, no changes to Geometry or gitlinks.

### 2026-12-22 — qualify restored zonotope; certified feasibility

- Baseline [7cc5aae](https://github.com/ariadne-cps/set/commit/7cc5aaea183555b10935ab82580a8e7936db67f9) passed [Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51090923446), [macOS](https://github.com/ariadne-cps/set/actions/runs/51090923823), [Windows](https://github.com/ariadne-cps/set/actions/runs/51090923357), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51090923658) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51090923403).
- Add contains(point), intersects(zonotope), intersects(finite closed box), and strengthen separated(box) using one exact generator feasibility path for Rational, DP and MP. Reuse the pinned RationalLinearSimplexSolver; independently certify both possible conclusive outcomes. No LP implementation or validated generator kernel is duplicated. Handle rank deficiency by signed artificial residual columns only in the candidate optimization.
- Tests cover correlated rank-deficient line segments, endpoints, parallel disjoint segments with overlapping coordinate boxes, singleton, touching/degenerate boxes, rational non-dyadic centre and nonzero residual. Preserve all prior assertions.
- Source-reviewed only; this increment awaits CI. Rational reduction still needs a lower-layer shared policy review; Python, tutorials, benchmarks and broader support-set predicates remain open. No changes outside Set.

### 2026-12-22 — qualify exact feasibility and review shared reduction

- [f116e49](https://github.com/ariadne-cps/set/commit/f116e496fe55f9f27d4c331c57a4550eb8f1519b) passed [Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51095387894), [macOS](https://github.com/ariadne-cps/set/actions/runs/51095387944), [Windows](https://github.com/ariadne-cps/set/actions/runs/51095388079), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51095388112) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51095388400); membership and intersection certificate tests now qualified across all three arithmetic modes.
- The current Geometry AffineRemainder reduction is specialized to floating point bounds and private storage. The existing pinned Geometry commit is 422ca0aff1f1c5bb78915e6dd2165e5f9a459d91 via Function, NonlinearProgramming and ConstraintSolving. Introducing a genuinely common rational/validated policy requires extraction and propagation of the dependency change through these repositories. No duplicate Girard implementation or dependency update is introduced here. The present increment adds general directional separation to SupportFunctionSet instead; see its design journal. Rational reduction remains open.

### 2026-12-22 — propagate aligned Geometry and Algebra dependencies

- Set baseline [66f84ab](https://github.com/ariadne-cps/set/commit/66f84ab614d83ec9bfbbaf9f303380efdcb31679) passed all five workflows. Update both gitlinks atomically: ss/csl to [56c4702](https://github.com/ariadne-cps/constraint-solving/commit/56c470257b034c5c18ed5334efc9f5fc6a4711b3) and ss/lin to [7177b3e](https://github.com/ariadne-cps/linear-programming/commit/7177b3e0bffe04ee95b4a662f7ca509b011044f2). Verified both paths resolve to Algebra 13b7871, Logging fd10a5a and Build 5e6444f, satisfying the Set root convergence checks. The Constraint Solving path includes Geometry [f14476d](https://github.com/ariadne-cps/geometry/commit/f14476d239200bb65a1562e781d0dc0d74712a66) through Function 27ee6b1 and Nonlinear Programming fb74a2d.
- Reviewed all 35 owned C++/Python source, header, fixture, binding, test and tutorial files for removed global two and transpose compatibility. No obsolete global two references or vector/covector transpose calls remain; existing matrix transpose calls are unchanged. No source, test or numerical algorithm modifications in this increment.
- At the user's request publish preventively: Algebra and Nonlinear Programming have all six workflows green; Constraint Solving has Format, Coverage and Sanitizers green, and Linear Programming has Sanitizers green, with remaining workflows pending at inspection. Function retains the previously reported Format failure. Full Set and dependency qualification remains a gate before further propagation. No apply-format or local build.
- The pinned Geometry now exposes the checked shared reduce_affine_generators<X, Raw> kernel in geometry/generator_reduction.hpp. RationalZonotope can reuse it in a subsequent focused increment, without duplicating the Girard algorithm. This commit only establishes the dependency; rational reduction itself is not implemented or qualified here.

### 2026-12-23 — enable rational generator reduction

- Dependency-only baseline [d6ea7e9](https://github.com/ariadne-cps/set/commit/d6ea7e939f2fcdd3ac1ceda4e3754925a35e33e1) passed all five workflows (Windows, macOS, Ubuntu, Coverage, Sanitizers). Geometry, Constraint Solving and Linear Programming also passed all six workflows; Function retains its separate Format failure.
- Expose the same reduce(max_generators) API for Rational, DP and MP. RationalZonotopeData delegates to Geometry's public reduce_affine_generators<Rational> using its owned matrix and radii; validated storage continues calling AffineRemainder::reduce. No second Girard ranking or accumulation implementation. Exact arithmetic preserves the centre and coordinate extrema but may enlarge the zonotope in oblique directions. Budget counts explicit columns only.
- Add exact non-dyadic regressions for tie preference and retained order, existing radii, zero and sufficient budgets, sequential versus direct boxing, unchanged original, exact coordinate extrema, 25 directional support comparisons including strict enlargement and SupportFunctionSet adaptation. Preserve existing DP/MP tests and feasibility tests. No other dependency or repository changes. Source review only; qualification pending.

### 2026-12-23 — Python zonotope API

- Baseline [f0425d1](https://github.com/ariadne-cps/set/commit/f0425d14b026a59ea60d3be21be1957eaad357b9) passed Ubuntu, macOS, Coverage and Sanitizers; Windows still running at inspection. Add a separate binding translation unit to the existing Set object target and register after the existing compact-set interface.
- Register RationalZonotope, FloatDPValidatedZonotope and FloatMPValidatedZonotope. Reuse the registered scalar, vector, matrix, box, logical and AffineRemainder classes; no duplicate types or precision conversion. Expose constructors, native and interface boxes, certified predicates, support, in-place reduction and geometric free functions. Return independent copies of generator data and validated backends. Internal Detail storage and raw clone pointer are not Python API.
- Python regression exercises exact non-dyadic arithmetic, detached data, rational and validated reduction, native precision, point/interval maps, Minkowski sum, box constructors and certified predicates. No C++ algorithm or dependency changes. Source review only; Python build and execution await CI. SupportFunctionSet and polytope bindings follow separately.

### 2026-12-23 — qualify Python zonotope and rational reduction

- Both f0425d1 and [9c89f45](https://github.com/ariadne-cps/set/commit/9c89f45432ecff4b62c753739a559863f350b738) passed all five workflows, including Ubuntu Debug Python tests. The support-set Python bindings now adapt the registered zonotope classes directly. No zonotope algorithm changes in this increment.

### 2026-12-23 — equivalent C++ and Python convex-geometry tutorials

- Extend the existing installed tutorial targets without changing their build integration. Demonstrate rational non-dyadic zonotopes, explicit outer reduction, exact support and lazy composition, coordinate versus correlation-aware approximation, traversal budgeting, bounded H/V polytopes in 3D, and direct support without enumeration. Use a candidate budget of 120 for the four supplied cuts and six coordinate inequalities in dimension three.
- Demonstrate DP and 128-bit MP through the same validated API, native point/interval maps, rational outer projections, direct H materialization and the affine-constrained image adapter. Both tutorial languages preserve native arithmetic and use only public API; no drawing or dynamical evolution dependencies.
- Binding baseline [584243a](https://github.com/ariadne-cps/set/commit/584243a39f3cefda5ef459e4e0b46e3e12c855d8) passed macOS and Sanitizers at inspection; remaining CI in progress. Tutorial execution and final qualification are pending. No source algorithm, test or dependency changes. Scalability benchmarks remain to be added.

### 2026-12-23 — repair Python tutorial builtin name collision

- Tutorial baseline [284bda8](https://github.com/ariadne-cps/set/commit/284bda87cdc2ff03a0260aec2ace3556f5380236) passed Coverage and Sanitizers, but all four Ubuntu Release jobs and macOS Release failed in Check Python Set Tutorial. Ubuntu and macOS Debug jobs passed. Windows remained in progress at inspection. The binding baseline [584243a](https://github.com/ariadne-cps/set/commit/584243a39f3cefda5ef459e4e0b46e3e12c855d8) passed Ubuntu, macOS, Windows and Sanitizers; Coverage was still in progress.
- The wildcard import exposes Ariadne's polynomial enclosure range overloads, shadowing Python's builtin range. The 3D rational H/V example now explicitly invokes builtins.range(3), preserving the same three intervals, four correlation cuts and candidate budget. Reviewed the tutorial for other uses of range; this was the only one. Retain the public polynomial range API and all geometric examples, assertions, C++ code and dependency gitlinks unchanged.
- The existing installed Python tutorial CI step is the end-to-end regression for this failure; no local extension execution is claimed. Tutorial qualification awaits a clean rerun, including the subsequent DP and MP examples. Scalability benchmarks and final qualification remain open.

### 2026-12-23 — deterministic convex geometry benchmark suite

- The tutorial repair [071068c](https://github.com/ariadne-cps/set/commit/071068c13014cbc32a3fb8f92e3d76c9c1f392af) passed Ubuntu, macOS, Coverage and Sanitizers at inspection; Windows remained in progress. In particular, Ubuntu and macOS now complete the entire Python tutorial. Binding baseline 584243a has four green workflows, with Coverage still pending.
- Add the installed-library C++ benchmark and [methodology](convex_geometry_benchmarks.md): Rational/DP/MP128 generator-count and dimension sweeps, direct/adapter query costs, shared reduction cost and exact sampled support gap; equal-set distinct-chain/shared-doubling traversal and budgeted polygon versus box; rational H/V construction, bounded enumeration and directional support. Timed sections exclude reference calculations; exact/native semantic checks remain active in Release. No timing thresholds or algorithm, dependency, or existing regression changes.
- Build the benchmark alongside the standalone tutorial and execute only its small smoke subset in existing Ubuntu/macOS/Windows Release checks. Full optimized CSV sweeps remain manual and are not yet measured. This increment is source-reviewed only; compilation and execution await CI. Final qualification and downstream propagation remain gated.

### 2026-12-23 — repair native benchmark point construction

- Benchmark baseline [0af29ca](https://github.com/ariadne-cps/set/commit/0af29caf06f1fd9a6ac6ce2f08a064da61770ef9) failed all four Ubuntu Release jobs and macOS Release at the standalone C++ tutorial build; Debug, Coverage and Sanitizers passed. Format separately failed at Check formatting; Windows remained in progress at inspection. The previous tutorial repair [071068c](https://github.com/ariadne-cps/set/commit/071068c13014cbc32a3fb8f92e3d76c9c1f392af) passed the five platform, sanitizer and coverage workflows.
- DP/MP raw floating-point addition produces Bounds rather than a raw point, so assigning one + one to the raw generator coefficient fails. Pass the exact native point two explicitly alongside zero and one (Rational(2), FloatDP(2u, dp), FloatMP(2u, mp)). No midpoint extraction, rounding conversion or global scalar constant. The same integer-valued matrices, all precisions, cases, semantic checks and timing boundaries are retained. Reviewed remaining raw-point assignments in the benchmark: copies and unary negation only.
- Source and patch review only; benchmark compilation and smoke execution await CI. The separately failing Format check and full timing sweep remain open. No geometry algorithm, existing test, workflow or dependency change in this repair.

### 2026-12-23 — qualify benchmark smoke and collect full reference sweep

- Benchmark repair [56cf30a](https://github.com/ariadne-cps/set/commit/56cf30a44c5f68876137341430367a362d96c9d6) passed [Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51393024442), [macOS](https://github.com/ariadne-cps/set/actions/runs/51393024598), [Windows](https://github.com/ariadne-cps/set/actions/runs/51393024479), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51393024472) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51393024587). All seven Release jobs completed the installed C++ tutorial and benchmark smoke, and then the Python tutorial. [Format](https://github.com/ariadne-cps/set/actions/runs/51393024538) remains red at Check formatting; job logs were unavailable through the connector, so the exact diagnostics are not inferred. No apply-format or formatting policy change.
- Explicitly optimize the standalone Ubuntu Release build and execute the full benchmark once per main push, on Ubuntu x86 GCC 13 only. Publish the CSV and environment metadata in an Actions artifact; keep the matrix-wide smoke checks and all semantic conditions. No speed threshold; the 20-minute step timeout bounds runner usage. The complete reference sweep is not yet executed at publication, and no numerical performance conclusion is claimed.
- Downstream source/gitlink audit: Drawing 407aaac, Expression Set b1619a3 and Paving 26256ed all pin Set 7d9ea22. Drawing still uses Polytope in src/affine_set_draw.cpp, include/drawing/geometry_draw.hpp and tests/test_drawer.cpp. Migrate to RationalVertexPolytope together with the qualified Set gitlink. Drawing's Labelled/Symbolic and Expression Set's Symbolic resolve Function f7b0d66, but the new Set path through Constraint Solving 56c4702 and Nonlinear Programming fb74a2d resolves Function 27ee6b1. Their root Function convergence checks therefore prohibit an isolated Set gitlink update; coordinate dependency propagation before migration. Paving's other convergence paths need independent verification. No downstream repositories or gitlinks changed.

### 2026-12-23 — full reference sweep completed; remove temporary CI steps

- [aa2a063](https://github.com/ariadne-cps/set/commit/aa2a063639f87feef768413a68c3bc5b34e9bc9c) passed Ubuntu, macOS, Windows, Sanitizers and Coverage. The [Ubuntu GCC 13 x86 Release job](https://github.com/ariadne-cps/set/actions/runs/51399622939/job/158815248268) completed the full sweep and upload; [artifact 17690364776](https://github.com/ariadne-cps/set/actions/runs/51399622939/artifacts/17690364776) was verified in the GitHub listing. The supplied ZIP contains CSV and environment metadata matching the source commit; 852 unique metric rows and complete sweep grids checked. See [reference measurements and limitations](convex_geometry_benchmarks.md#reference-measurements--2026-12-23). One runner and one run only; no universal timing or accuracy guarantee. Artifact expiry 2027-01-22.
- Remove only the two temporary full-sweep execution/upload steps and their introductory comment from Ubuntu. Keep the optimized Release configuration, all platform smoke checks, the standalone C++ benchmark and manual instructions. No Python benchmark, algorithm, test, dependency or downstream changes. The cleanup itself awaits CI.
- Format remains red on aa2a063 and downstream convergence restrictions remain unchanged. No apply-format or final propagation in this increment.
