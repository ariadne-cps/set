# Support-function set design

Author: Luca Geretti

Status: initial design and dependency audit, 2026-12-22. This document is the living design and implementation journal for the support-function representation in Ariadne Set. Linear differential reachability motivates the representation, but this campaign is restricted to generic set representation and operations. No integrator, linear evolver, system, orbit or flowpipe implementation is in scope.

## Ownership

- Geometry owns the abstract geometric set contracts and affine remainder primitives. Introduce a lower-level support capability only when an actual consumer requires it.
- Algebra owns vector, covector and matrix arithmetic, matrix exponential, phi functions and semigroup estimates.
- Function owns existing scalar/vector function evaluation, composition and certified function models where their contracts apply. Do not introduce a parallel support-function hierarchy here.
- Set owns the concrete SupportFunctionSet, its oracle, generic set operations and finite outer approximations.
- Integration owns validated numerical integration and flow certificates; it must not depend on Set.
- Evolution owns the construction of reachable sets, step selection and orbit storage.

Preserve the [functional dependency DAG](https://github.com/ariadne-cps/ariadne/blob/main/doc/structure.md). Reuse lower-layer functionality instead of duplicating implementations.

## Reuse audit

The dependency chain pinned by Set at the time of this audit is:

| Repository | Pinned commit |
| --- | --- |
| constraint-solving | 49afc2d3a35000be3f42d0edc5007a246333cfaa |
| nonlinear-programming | 3e3849d722ed5887aebff77d170e80bcb7a48aef |
| function | f7b0d66e0db0ee9154df53a884b7fbbc32ba6e38 |
| geometry | 422ca0aff1f1c5bb78915e6dd2165e5f9a459d91 |
| algebra | 15cab6a305677bdcd502e5949b15af3a4515ec16 |
| linear-programming | 5d76bbbdccde720632ded7020581cc162aad824c |

Both paths to Algebra select the same commit.

| Existing implementation | Reuse decision |
| --- | --- |
| [Algebra matrix/vector/covector](https://github.com/ariadne-cps/algebra/tree/15cab6a305677bdcd502e5949b15af3a4515ec16/include/algebra) | Use existing products, transpose and outward arithmetic. |
| [MatrixExponential](https://github.com/ariadne-cps/algebra/blob/15cab6a305677bdcd502e5949b15af3a4515ec16/include/algebra/matrix_exponential.hpp) | Validated and approximate DP/MP exponentials. Check result status. |
| [MatrixPhiFunctions](https://github.com/ariadne-cps/algebra/blob/15cab6a305677bdcd502e5949b15af3a4515ec16/include/algebra/matrix_phi_functions.hpp) | Reuse for constant affine forcing, not arbitrary nonsmooth support integrals. |
| [Semigroup bounds](https://github.com/ariadne-cps/algebra/blob/15cab6a305677bdcd502e5949b15af3a4515ec16/include/algebra/matrix_semigroup.hpp) | Reuse logarithmic norms and semigroup integral bounds. |
| [AffineRemainder](https://github.com/ariadne-cps/geometry/blob/422ca0aff1f1c5bb78915e6dd2165e5f9a459d91/include/geometry/affine_remainder.hpp) | Reuse support, from_box, bounding_box, linear_image, minkowski_sum and reduce. Do not recode its directional support formula. |
| [Function composition](https://github.com/ariadne-cps/function/blob/f7b0d66e0db0ee9154df53a884b7fbbc32ba6e38/include/function/function.hpp) | Reuse existing scalar/vector composition and arithmetic when applicable. Audit nonsmooth evaluation. |
| [FunctionInterface](https://github.com/ariadne-cps/function/blob/f7b0d66e0db0ee9154df53a884b7fbbc32ba6e38/include/function/function_interface.hpp) | Requires derivative and differential/model calls. Do not impose it on all support functions or supply fictitious derivatives. |
| [Symbolic remainder design](https://github.com/ariadne-cps/function/blob/f7b0d66e0db0ee9154df53a884b7fbbc32ba6e38/doc/symbolic_remainder_taylor_function_design.md) | Explicitly assigns geometric set operations outside Function. Reuse the native remainder representation. |
| [Affine outer projection](../src/affine_outer_projection.cpp) | Extract its outward-certified dual support computation into a reusable dimension-independent kernel, preserving the zero-dual fallback and regression tests. |
| [RationalVertexPolytope](../include/set/polytope.hpp) | Reuse certified_support_polygon_2d for outer projection; clipping does not certify supplied cuts. |

This audit inspected source, not a compiled dependency checkout. Before changing gitlinks verify dependency consistency. Do not upgrade dependencies just to use an operation already present.

## Mathematical and numerical contract

For a nonempty compact convex set X, h_X(d) = sup_{x in X} d^T x uniquely determines X. For a nonconvex set it represents the closed convex hull. Support functions are positively homogeneous and subadditive but generally nonsmooth.

Distinguish mathematical h_X from a certified upper oracle u(d) >= h_X(d). An upper oracle need not itself be sublinear or exact. An arbitrary callback is not a trusted validated constructor. Upper evidence alone does not establish nonemptiness, overlap, exact membership or exact support equality. Constructors must establish the semantics of the represented set/enclosure. If arbitrary cuts define an outer polyhedron, operations must bound that polyhedron itself, not just its original target.

Require compact sets in positive ambient dimension, finite point directions, consistent precision and certified finite coordinate bounds for nonempty sets. A known empty set is an explicit representation with support -infinity for all directions, including zero; it is not the singleton origin. Unbounded sets remain out of scope. Zero direction has exact zero support for nonempty sets. Negative support values are valid. Prefer precision-parametric DP/MP design; qualify each separately.

Expose support_upper_bound(direction) or the equivalent existing naming convention. A two-sided support enclosure is a separate capability where available. Numerical failure must be explicit or use a sound finite bounding-box fallback. Provide the existing CompactSetInterface semantics where types and wrapper contracts permit: coordinate bounds for bounding_box and strict inside; separated may be proved by a separating direction but inconclusive evidence is not overlap. Do not claim LocatedSet semantics from upper evidence alone.

### Transformed directions

For exact M, h_{MX}(d) = h_X(M^T d). Even exact point-float inputs can produce a rounded direction. Evaluating only the midpoint of the computed interval direction is unsound. For q in Q, point q0 and certified coordinate bounds |x_i| <= r_i, use

    h_X(q) <= u_X(q0) + sum_i r_i * sup_{q in Q}|q_i - q0_i|.

Use outward arithmetic throughout, or a proven interval-direction oracle. Reuse equivalent lower-level primitives. Define the semantics of interval matrix images explicitly, including loss of correlation.

### Exact rational representation (design direction)

For nonempty rational polytopes and rational directions, the support value is rational and can be evaluated exactly. Rational point matrices, translations, Minkowski sums, convex hulls and projections preserve rational polytopes. Reuse Polytope and Algebra's Rational arithmetic; do not duplicate geometric composition for exact and validated modes. A Rational specialization must return an exact Rational support value, whereas validated DP/MP evaluation returns a certified upper bound. These are distinct contracts. Not every compact convex set has rational support in rational directions (e.g. the Euclidean unit ball). The represented set is still a subset of real Euclidean space. Exact-to-validated adaptation must enclose the exact support without an uncertified rounding step. Existing geometric interface compatibility, template parameters and names must be verified before implementation. The first generic implementation uses these three arithmetic types; its qualification is tracked in the journal.

## Composition and storage

Provide immutable, value-semantic handles, with shared const nodes if useful. No dangling references. The exact support identities are:

| Set operation | Support |
| --- | --- |
| Minkowski sum | h_X(d) + h_Y(d) |
| Linear image | h_X(M^T d) |
| Translation | h_X(d) + d^T b |
| Convex hull of union | max(h_X(d), h_Y(d)) |
| Projection | h_X(P^T d) |

Use a single shared implementation per operation. Native leaves and adapters reuse existing primitives. Intersection is not min(h_X,h_Y), which only bounds its support. A lazy support oracle accepts arbitrary directions; a finite template polyhedron is a separate representation. Cache only immutable evidence. Investigate flattening sums, composition of consecutive exact maps, shared subgraphs and certified reduction to prevent unbounded history growth.

Proposed files: include/set/support_function_set.hpp, src/support_function_set.cpp (if required), tests/test_support_function_set.cpp, umbrella registration, Python bindings and tutorial. Public names remain subject to API review.

## Linear differential dynamics (motivation only; out of scope)

For x' = A x + B u + b, fixed real A,B,b, t >= 0, nonempty compact convex X0,U and arbitrary measurable time-varying u in U,

    h_R(t)(d) = h_X0(exp(A^T t)d)
              + d^T [t phi_1(A t)b]
              + integral_0^t h_U(B^T exp(A^T s)d) ds.

The formula represents fixed-time reachability, not the swept flowpipe. For a single unknown constant input, use the support of the image by t phi_1(A t) B instead. For A=0 the integral simplifies to t h_U(B^T d). Singleton forcing uses phi functions. The general integrand may have kinks; smooth quadrature assumptions must be justified, or use certified interval subdivision and Lipschitz bounds. Do not apply a phi function through a nonlinear support oracle.

Evolution assembles sets from Algebra certificates and appropriate Integration services. Set must not depend on either the integrator or the system type. A lazy integral leaf may use a certified immutable producer contract, with explicit semantic provenance. Flowpipe convexification over time requires a separate enclosure proof.

## Implementation and qualification sequence

1. Establish the initial support contract and native AffineRemainder adapter. Test nonzero centres, negative support, zero directions, shared-generator cancellation, dimension/precision errors and overflow. Register public umbrella and tests.
2. Add generic composition and rigorous transformed directions. Test non-axis, non-dyadic, cancellation-heavy directions, singular and rectangular matrices, interval uncertainty, and independent rational references. Validate bounding_box, strict inside and separated.
3. Reuse boxes, zonotopes, polytopes and constrained affine sets. Refactor the dual support kernel without changing its certificate or legacy projection behavior.
4. Add finite template materialization and 2D adapters in their owning modules; verify outer inclusion after reduction. Profile repeated propagation, caching and memory growth.
5. Qualify the generic exact Rational and validated DP/MP implementation with independent exact references and cross-precision tests; extend native adapters and numerical edge cases as needed.
6. Complete Python parity, tutorials, benchmarks and format checks. Run Set tests and downstream compatibility checks without implementing dynamics, integration, or evolution.

## Source conventions

Match the existing Ariadne Set file banner, GPL notice, copyright year, include guards, Doxygen conventions and formatting for every new C++ source, header and test. Use Luca Geretti as author and copyright holder for new files, not a generic contributor attribution. Preserve existing attribution in modified files. Document implementation increments here with links, verification, limitations and remaining work.

## Journal

### 2026-12-22 — initial design

- Established module ownership, lower-layer reuse audit, directional contract, storage and qualification plan.
- Set's pinned Algebra dependency agrees on both paths; the relevant affine remainder and matrix-function headers exist at the pinned commits.
- Function's derivative contract is not suitable as a universal support oracle.
- No C++ implementation, dependency updates, builds, tests or benchmarks in this documentation increment. Source inspection is not numerical qualification.
- Next: implement and qualify the native leaf/contract and first composition operations.

### 2026-12-22 — initial C++ support representation

- Based on [design baseline c76ffc9](https://github.com/ariadne-cps/set/commit/c76ffc99ad07c3bccd35a17d6c236c5378e83795). This entry belongs to the commit introducing the implementation; its history is available in [the journal history](https://github.com/ariadne-cps/set/commits/main/doc/support_function_set_design.md).
- Added a concrete DP `SupportFunctionSet` implementing the existing validated Euclidean compact-set interface. Native affine remainder and exact box constructors delegate to Geometry's existing implementation. No unrestricted callback constructor is public.
- Added lazy sum, hull, translation, and exact/interval linear image. Shared immutable evaluators own operand values; coordinate enclosures are cached at construction. Algebra's transpose, matrix-vector product and dot are reused. The pulled-back interval direction is anchored at its lower endpoints and corrected with the certified coordinate radii. Interval matrices denote the convex hull of all independent-entry matrix images.
- Predicates initially use only coordinate enclosure certificates; no general directional separation search, overlap, empty-set representation or general support lower bound. DP-only public API follows the current DP Euclidean geometric interface; MP, Python, reduction, constrained support extraction and Evolution integration remain pending.
- Registered the C++ implementation and test target, and added analytic tests for native support, negative values, zero direction, correlation, lazy ownership, compositions, singular/rectangular maps, interval uncertainty, exact rational rounding containment, overflow and strict geometric predicates. Source-level inspection only: no local checkout or compiler qualification available (GitHub DNS inaccessible in the execution environment). CI and formatting must be checked before declaring this increment qualified.

### 2026-12-22 — resolve compiler name lookup conflicts

- Previous implementation: [922ac81](https://github.com/ariadne-cps/set/commit/922ac8132d768a7fecbd3d86d8749a680bea5a5d). The supplied AppleClang release build log reports 15 errors in support_function_set.cpp from ambiguous lookup of Bounds and Upper: anonymous-namespace aliases collide with Ariadne's existing templates. Ubuntu/macOS/coverage/sanitizer runs also reported build failures; their detailed diagnostics were not available.
- Remove those aliases from the implementation and use FloatDPBounds and FloatDPUpperBound directly. Remove the analogous Bounds alias from the test translation unit proactively. Public class aliases and signatures are unchanged; no numerical algorithms or test expectations are changed.
- Correct campaign scope: generic support-function sets only, not linear dynamics integrators or evolvers. Record exact rational representation as a design direction, not implemented functionality.
- Verified source substitutions against previous commit; compiler and regression qualification remain pending. Do not start the generic refactoring until the current build has been qualified.

### 2026-12-22 — generalize arithmetic after successful DP baseline

- Baseline [8f40be0](https://github.com/ariadne-cps/set/commit/8f40be068e945a80a59868fb0ebae448eeb6246c) qualified: [Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51079194527), [macOS](https://github.com/ariadne-cps/set/actions/runs/51079194536), [Windows](https://github.com/ariadne-cps/set/actions/runs/51079194576), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51079194577), and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51079194500) all completed successfully; debug C++ and Python test steps and sanitizer test steps succeeded.
- Generalize to SupportFunctionSet<X> with Rational, FloatDPBounds and FloatMPBounds and public aliases RationalSupportFunctionSet, FloatDPValidatedSupportFunctionSet and FloatMPValidatedSupportFunctionSet. This changes the initial concrete type name into a class template. All three share evaluator ownership, axis-bound caching, sum, hull, translation, linear image and validation flow; only leaf evaluation and numerical policy differ.
- Rational leaves use existing Polytope vertices and RationalBox intervals. Rational support returns the exact value; validated support returns the appropriate FloatUpperBound. No numerical correction on exact pulled-back directions; validated directions retain the prior outward correction. Exact-to-validated adaptation evaluates the original rational support in the exactly converted float direction and rounds the result outward; it does not replace the source by its bounding box.
- Native bounding boxes preserve rational/DP/MP coordinates. Existing ValidatedEuclideanCompactSetInterface requires a DP outer box; only that interface conversion rounds native endpoints outward, and fails explicitly if finite DP bounds cannot be represented. This is not a new ExactTag geometric interface or a claim that arbitrary set predicates are decidable by the support oracle.
- Retain the previous DP tests with explicit alias and add non-dyadic rational, exact negative support, rational composition, exact-to-validated conversion, shared DP/MP composition and native/DP bounding-box tests. No expectations of existing tests changed. No integration/evolution work, dependency updates, Python bindings, constraint-support refactor or reduction in this increment.
- New code is source-reviewed only; local compilation unavailable. CI qualification of this new commit remains pending.

### 2026-12-22 — MSVC explicit instantiation regression

- Previous commit [6ceb2aa](https://github.com/ariadne-cps/set/commit/6ceb2aa04c4addefc9fb14bdf8f7c200d4bae047): macOS, Coverage and Sanitizers workflows completed successfully; Windows failed and Ubuntu was still running when inspected. The supplied MSVC release build reports C2908 for the generated covariant clone override for all three specializations while compiling the explicit-instantiation translation unit.
- Preserve the covariant SupportFunctionSet<X>* clone() contract: Geometry's wrap<C>() constructs its typed handle from s.clone(), so weakening the return to SetInterfaceBase<RealVector>* would break that path. The template is fully defined in its public header and has no extern-template declarations. Remove the unnecessary explicit class instantiation translation unit and its CMake entry; consumers instantiate the template normally. No numerical changes, compiler-specific branches, or warning suppression.
- Retain all previous tests and add polymorphic cloning via SetInterfaceBase<RealVector>, dynamic type/support checks, and construction of ValidatedEuclideanCompactSet for Rational, DP and MP. All three are still exercised by the registered C++ test target.
- This is a targeted workaround for the reported MSVC template-instantiation failure, not a confirmed Windows qualification. New CI must verify the implicit instantiation path; no local MSVC compiler available.

### 2026-12-22 — qualified generic baseline; share affine support kernel

- Generic baseline [e14b4d6](https://github.com/ariadne-cps/set/commit/e14b4d6e486e04df975febc84206a5ce2cf60a4c) qualified on all five workflows: [Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51086918722), [macOS](https://github.com/ariadne-cps/set/actions/runs/51086918717), [Windows](https://github.com/ariadne-cps/set/actions/runs/51086918628), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51086918605), [Coverage](https://github.com/ariadne-cps/set/actions/runs/51086918684). MSVC C2908 workaround now passes CI.
- Refactor existing affine_outer_projection.cpp to use one internal batch directional-support evaluator: select output axes, build the existing affine relaxation once, generate candidate simplex multipliers with the existing hot-start path, and certify each direction with the same outward dual formula. Both the original 2D projection and new full-dimensional affine_support_upper_bound use it; the former retains the two-axis relaxation, ordered queries, cut reporting and exact clipping. The new API omits zero-weight axes and returns optional finite upper evidence; it does not claim feasibility or exact support. Existing projection tests unchanged.
- A possibly empty constrained image cannot yet be a native leaf of the nonempty SupportFunctionSet contract. Do not construct it by blindly trusting an LP or arbitrary upper oracle. A sound nonempty enclosure/witness or an explicit empty-aware representation is required before completing that adapter. The kernel is now available independently of that decision.
- Add validated Polytope construction via the existing exact rational leaf and directed conversion; no vertex rounding or boxing. Add test of direct construction and independent analytic support values in three output dimensions (non-axis direction, correlated affine image, guard and zero-dual fallback, sparse/zero directions, dimension mismatch).
- Zonotope header appears to be legacy: its base uses an unspecialized CompactSetInterface and no corresponding implementation is registered in Set's current CMake. Do not include or revive it blindly; native AffineRemainder already provides the generator/error backend. Audit the legacy representation before deciding whether a separate adapter is meaningful.
- This increment is source-reviewed only; new CI remains pending. No integrator/evolver work, no gitlink updates.

### 2026-12-22 — qualify affine support; restore Zonotope

- Baseline [535baad](https://github.com/ariadne-cps/set/commit/535baad3fa3c9d972c19b4567b7d12036fbec396) passed [Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51088922437), [macOS](https://github.com/ariadne-cps/set/actions/runs/51088922569), [Windows](https://github.com/ariadne-cps/set/actions/runs/51088922363), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51088922239) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51088922497).
- Campaign extended to restore the public Zonotope representation, with its own [design and journal](zonotope_design.md). Add direct same-arithmetic SupportFunctionSet construction from Zonotope: exact rational support without vertex enumeration, validated support via the existing AffineRemainder. Share native-to-DP box conversion across both representations. New tests exercise correlation and geometry wrappers.
- C++ library and umbrella registration, exact and validated core operations and tests are published together; qualification of this increment, exact reduction, stronger predicates, and Python/tutorial work remain pending. No evolution/integration or dependency changes.

### 2026-12-22 — zonotope baseline qualified; stronger zonotope predicates

- [7cc5aae](https://github.com/ariadne-cps/set/commit/7cc5aaea183555b10935ab82580a8e7936db67f9) passed all five CI workflows. See [Zonotope journal](zonotope_design.md) for links and the shared rational feasibility certificate used by the three Zonotope variants.
- This increment concerns explicit generator sets, not general support oracles. It does not imply membership of an arbitrary SupportFunctionSet or decide emptiness of a constrained affine source. No changes to the support representation or its tests. New zonotope predicate tests await CI.

### 2026-12-22 — qualify zonotope feasibility; directional separation

- Baseline [f116e49](https://github.com/ariadne-cps/set/commit/f116e496fe55f9f27d4c331c57a4550eb8f1519b) passed [Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51095387894), [macOS](https://github.com/ariadne-cps/set/actions/runs/51095387944), [Windows](https://github.com/ariadne-cps/set/actions/runs/51095388079), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51095388112) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51095388400). The exact primal/dual certificate tests for zonotope membership and intersection are qualified.
- Add separated_in_direction for support-set versus closed exact box and same-arithmetic support-set versus support-set. Compare h_A(d) with min_B(d*x), or compare h_A(d)+h_B(-d) with zero. Use exact rational comparisons of rational or stored dyadic directions, endpoints and finite upper support certificates; no extra outward-rounding or DP conversion of native support evidence. Strict inequalities are required; failure does not certify intersection. A nonfinite projected endpoint is inconclusive.
- Upgrade separated(box) to use native cached axis bounds and then a bounded deterministic signed-coordinate-pair search. Default budget 32 additional directions; explicit zero budget retains coordinate-only behavior. Explicit user directions are not limited to those pairs. Overflow during the heuristic search is inconclusive. No completeness claim, membership oracle or change to support evaluation semantics.
- New tests use diagonal rank-deficient sets with overlapping coordinate boxes, touching cases, parallel sets, orientation, zero direction, custom slope directions outside the automatic search and dimension errors, at Rational, DP and MP. Existing tests unchanged. New CI pending.
- Rational generator reduction is intentionally not duplicated in Set. The current Geometry implementation is tied to FloatBounds and the pinned dependency path is Set -> ConstraintSolving -> NonlinearProgramming -> Function -> Geometry. A shared selection/accumulation policy in Geometry requires a coordinated gitlink migration and independent qualification of the affected lower layers. Defer that migration rather than silently updating four dependency repos during this Set increment. No changes outside Set.

### 2026-12-22 — qualify directional separation; explicit empty sets

- Baseline [8973826](https://github.com/ariadne-cps/set/commit/89738260400b482b74fe00b191ec15f5e5279ce6) passed [Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51097427798), [macOS](https://github.com/ariadne-cps/set/actions/runs/51097427905), [Windows](https://github.com/ariadne-cps/set/actions/runs/51097428014), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51097427728) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51097427957). Directional separation tests are qualified.
- Introduce empty_set(n[,precision]) and empty() for Rational/DP/MP. A null immutable evaluator is the known-empty state, preserving positive ambient dimension and native precision. Support is extended to -infinity on this state (including the zero direction); nonempty evaluation still requires finite upper evidence. Use reversed native interval endpoints and the Geometry empty DP box, never feed empty intervals into validated numerical bounds arithmetic.
- Empty is absorbing under Minkowski sum, translation and linear image; it is the identity for convex hull. Linear image preserves the requested output dimension. Validate dimensions, directions and matrix precisions even on empty operands. Rational-to-validated conversion preserves known emptiness. Strict inclusion and separation are vacuously certified for known empty sets, including directional queries; clone preserves the state.
- Explicit factory is distinct from an unknown feasibility result. Existing nonempty leaf constructors retain their original preconditions (including empty Polytope rejection); no silent API change for those constructors. Constrained affine sources with unknown feasibility still need a separate semantic contract or a certified outer enclosure. Do not claim that a finite upper support proves nonemptiness or that solver failure proves emptiness.
- Added shared tests for the three arithmetic types, zero/nonzero support, native and interface empty boxes, precision, composition, rectangular image, conversion, clone, compact wrapper, predicates and invalid dimensions. Existing assertions retained. New CI pending; no dependency changes. Rational zonotope reduction remains deferred pending a shared lower-layer design.

### 2026-12-22 — affine-constrained image adapter

- Baseline [9541cd2](https://github.com/ariadne-cps/set/commit/9541cd272d61e4b724498172d0c8aa23dd83be47): macOS, Windows, Sanitizers and Coverage passed; Ubuntu in_progress ([Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51098909293), [macOS](https://github.com/ariadne-cps/set/actions/runs/51098909392), [Windows](https://github.com/ariadne-cps/set/actions/runs/51098909308), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51098909483) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51098909236)).
- Add from_affine_constrained_image for validated DP/MP support representations. It owns a copy of the source and represents its closed convex hull, not the intersection of arbitrary upper support cuts. Use the existing affine_support_upper_bound kernel; bound the same source with its certified coordinate box when that kernel returns no finite evidence. No arbitrary callback, LP duplication or dependence on integration/evolution.
- Distinguish known empty, known nonempty and unknown feasibility via is_empty() (ValidatedKleenean). Existing empty() is only the known-empty representation flag. Finite support evidence is valid even for unknown emptiness; zero direction is then an upper bound, not a nonemptiness proof. Empty domains, disjoint outward guard ranges, contradictory outward guard bounds or contradictory certified axis bounds prove emptiness; unconstrained finite domains or guards satisfied over their entire ranges establish nonemptiness. Never use an approximate solver status to assert either result.
- Propagate nonemptiness evidence through sum (both), hull (either), translation and linear image; preserve known-empty composition identities. Contradictory cached support bounds of an unknown source certify emptiness. Nonempty exact constructors and rational arithmetic are unchanged.
- For MP directions, evaluate a rounded finite DP point direction and add the exact rational correction sum_i radius_i * |d_i-q_i| from the original enclosure. Compare with the exact rational box fallback, and round outward only at the requested result precision. If the rounded DP direction is not finite use the exact box fallback. The constrained-source kernel itself remains DP; MP result precision does not recover source precision. No conversion of arbitrary source to an exact Rational set is claimed.
- Tests cover correlation not lost to boxing, natural guard exclusion, unresolved feasibility, immutable ownership, empty and unknown composition, DP/MP direction correction and finite support. Existing tests retained. New CI pending; no dependency changes.

### 2026-12-22 — affine adapter test compilation correction

- All five workflows for [a2e3333](https://github.com/ariadne-cps/set/commit/a2e3333e85050db1426c7491a777316f22c890db) failed. The supplied Apple Clang build log identifies two compilation errors in test_support_function_set.cpp at lines 391 and 407: the const affine expression requires a FloatDPBounds endpoint in operator<=, whereas the ExactDouble literals cannot be implicitly converted by that overload.
- Explicitly construct FloatDPBounds(0u, dp) and FloatDPBounds(-2, dp) at those sites. Both endpoints are exactly representable. Retain the const affine vector, all constraints and all assertions. No implementation, production overload, mathematical scenario or dependency changes.
- Verified the source diff against the failing revision: exactly two test lines changed. Compilation and regression qualification of this correction remains pending.

### 2026-12-22 — certified materialization and explicit history detachment

- Empty-set baseline [9541cd2](https://github.com/ariadne-cps/set/commit/9541cd272d61e4b724498172d0c8aa23dd83be47) is now fully qualified (Ubuntu completed successfully). Adapter correction [d967935](https://github.com/ariadne-cps/set/commit/d9679351474760b31da3bf414212cc27b2aea233): macOS, Windows, Sanitizers and Coverage passed; Ubuntu in_progress ([Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51129604603), [macOS](https://github.com/ariadne-cps/set/actions/runs/51129604679), [Windows](https://github.com/ariadne-cps/set/actions/runs/51129604596), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51129604739) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51129604489)).
- Extract one exact rational halfplane clipping implementation in Polytope; preserve the binary64 entry point as an exact conversion wrapper. Rational cuts and native MP dyadics do not pass through double. Validate all finite coefficients, including cuts following an empty intersection; no geometric algorithm duplication.
- SupportFunctionSet::outer_project2d(x,y,directions) initializes clipping from native axis certificates, evaluates the supplied two-dimensional directions lifted into the original ambient space, and returns a rational V-polytope enclosing that projection. Omit overflowing queries; invalid dimensions/precision are rejected. Zero directions are redundant. Empty source returns empty 2D polytope. Zero additional cuts yields the enclosing coordinate box. Empty certified intersection also proves source projection empty; a nonempty polygon does not prove source nonemptiness.
- Add explicit outer_box_approximation() in arbitrary dimension and outer_approximation_2d(directions) for 2D. Each replaces the evaluator history by a newly owned exact rational box or polygon, adapted to the requested native precision when validated. The resulting set is the outer enclosure itself, not an oracle for the original source. Even for Rational these operations generally enlarge the mathematical set; exact arithmetic is not exact set reduction. Unknown source emptiness may become a known nonempty outer approximation. No reference to the prior evaluator is retained. The caller controls when and which approximation to apply; no hidden automatic loss of precision.
- New tests cover correlated line segments, exact non-dyadic cuts, projection in higher dimension, empty/invalid inputs, repeated sum followed by explicit history detachment, and a 128-bit MP singleton differing from 1 by 2^-80. Previous clipping and support tests retained. New CI pending. No lower-layer dependency changes.
- General-dimensional template polyhedra, automatic complexity budgeting, structural sharing/flattening and benchmarking remain open. This increment is a bounded-history mechanism, not a proof of globally bounded evaluation cost without caller materialization.

### 2026-12-22 — traversal diagnostics and opt-in complexity budgets

- Materialization baseline [836a0ec](https://github.com/ariadne-cps/set/commit/836a0ec18fc1cf7bdfc75903a6a9288c86ccee6e): macOS, Windows, Sanitizers and Coverage passed; Ubuntu in_progress ([Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51135694499), [macOS](https://github.com/ariadne-cps/set/actions/runs/51135694493), [Windows](https://github.com/ariadne-cps/set/actions/runs/51135694468), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51135694666) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51135694425)). Adapter correction Ubuntu [51129604603](https://github.com/ariadne-cps/set/actions/runs/51129604603) is in_progress.
- Introduce SupportEvaluationComplexity (depth, node_visits), a saturating upper estimate of recursive evaluator traversal for a single direction. Count exact-to-validated adaptation including its rational child; empty states count zero. Leaf work (vertices, generators, LP, coefficient bit complexity) and actual storage bytes are not measured by these estimates. Counts are conservative when a pulled-back direction is zero.
- Eliminate duplicate evaluation for Minkowski self-sums of shared immutable evaluator handles, preserving outward addition. Return the original handle for convex hull with itself, translation by zero and exact identity matrices (including singleton interval entries). Do not reassociate approximate arithmetic or collapse uncertain matrix products. These simplifications need no geometric outer approximation. Sharing is based on evaluator identity, not an expensive geometric equality test.
- Add outer_approximation_if_over_budget(max_depth,max_node_visits[,directions]): unchanged if within both bounds; otherwise use the existing independent rational box or 2D outer polygon leaf. Explicit caller opt-in, no silent reduction in ordinary composition. The minimum admissible budget is one for Rational and two for validated (conversion plus rational leaf). Nonempty directions select 2D materialization. Bounds apply to the returned evaluator traversal, not the construction cost, number of directions/vertices, or total memory. Callers must budget regularly before the lazy chain becomes impractically large.
- Tests cover shared and distinct operands, 20 repeated doublings with independent exact support and linear traversal count, zero translations/identity maps, unchanged and reduced budgets, preservation of diagonal correlation versus deliberate box enlargement, cross-arithmetic adaptation, empty counts, invalid arguments and saturation. No previous test expectations changed. Source-reviewed only; new CI pending.
- General-dimensional template polyhedra, broader DAG simplification, leaf-cost/bit-complexity metrics, rational generator reduction and bindings/tutorials/benchmarks remain open. No other repository or dependency modified.

### 2026-12-22 — bounded exact multidimensional materialization

- Baseline [8748f46](https://github.com/ariadne-cps/set/commit/8748f46eb63130a1c322c9e91445f5e8d451f6c2) passed all five workflows: [Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51138670360), [macOS](https://github.com/ariadne-cps/set/actions/runs/51138670211), [Windows](https://github.com/ariadne-cps/set/actions/runs/51138670194), [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51138670186) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51138670217). Materialization baseline [836a0ec](https://github.com/ariadne-cps/set/commit/836a0ec18fc1cf7bdfc75903a6a9288c86ccee6e) also passed its remaining Ubuntu workflow. Adapter correction's older Ubuntu workflow was still in progress at inspection; its tests are present in both fully qualified descendant commits.
- Introduce RationalSupportHalfspace and certified_rational_support_polytope in Polytope. Intersect a finite rational box with certified halfspaces in any positive ambient dimension. Enumerate independent active bases using the existing exact Algebra solve; reject singular bases, independently verify every candidate against all inequalities and active equalities, remove duplicates. The intersection is bounded, so every vertex has an ambient-dimensional independent active basis, including lower-dimensional intersections. An empty complete enumeration represents the empty intersection. The specialized 2D clipping path remains available.
- Preflight the exact binomial basis count C(2n+m,n), where m is the supplied cut count. If the explicit budget is insufficient, throw before solving any basis; a partial vertex hull would not enclose the source. This is a deliberately bounded H-to-V reference algorithm for small dimensions, not a scalable direct H-polytope support oracle. It reuses Algebra without adding another linear solver. Arithmetic and vertex count costs remain data-dependent.
- Add outer_polytope(directions,max_bases) and outer_approximation(directions,max_bases) to SupportFunctionSet. Build cuts from native axis and finite directional upper certificates; skip numeric-overflow cuts. Return an exact rational V-polytope or detach the lazy history into a new support set over that outer polytope. No loss through binary64 conversion for MP. No inference of original nonemptiness from a nonempty enclosure. Budget failures are explicit; no silent box fallback or hidden approximation.
- Tests cover exact non-dyadic simplex and degenerate equality plane, empty intersection, invalid coefficients/dimensions, exact basis-count threshold, 3D diagonal correlation with Rational/DP/MP, arbitrary-dimensional history detachment and empty source. Existing tests retained. New CI pending.
- Next: use this bounded exact reference to qualify a direct semispace LP backend, which can avoid exponential vertex enumeration, and integrate its policy into traversal budgeting. Rational generator reduction, bindings, tutorials and benchmarks remain open. No changes outside Set or to dependency gitlinks.

### 2026-12-22 — direct bounded rational H-polytope support

- Baseline [564ffbc](https://github.com/ariadne-cps/set/commit/564ffbc211c306e4e555c9a011770150d38fdfcb): [Ubuntu](https://github.com/ariadne-cps/set/actions/runs/51143043720), [macOS](https://github.com/ariadne-cps/set/actions/runs/51143043874) and [Coverage](https://github.com/ariadne-cps/set/actions/runs/51143043870) passed. [Windows](https://github.com/ariadne-cps/set/actions/runs/51143044112) success; [Sanitizers](https://github.com/ariadne-cps/set/actions/runs/51143043686) success at inspection.
- Introduce RationalHalfspacePolytope, a finite rational box intersected with rational halfspaces. Validate inputs via the same helper as the independent H-to-V reference. Eliminate redundant cuts and detect single-cut contradictions exactly. Store no vertices; use bounded equality form G*x+s=h with finite slack bounds and identity slack basis. Reuse RationalLinearSimplexSolver feasibility and optimization routines. All mutable simplex state is query-local; no new solver or shared mutable cache.
- Verify exact primal feasibility in the original bounded equality form. For any candidate multiplier y, max c*z <= y*b + sum_j max((c-A^T*y)_j*l_j,(c-A^T*y)_j*u_j). Evaluate exactly; a strict negative bound for zero objective certifies emptiness. Matching feasible objective and upper bound certifies exact support. Failure is inconclusive; exact support throws without matching certificates, while validated support uses certified upper evidence or the original box. A known empty H-polytope returns -infinity. Unknown feasibility is not nonemptiness. Constructor uses finite box/individual-cut checks and the existing solver. No completeness or polynomial-time complexity claim for simplex.
- Add direct Rational/DP/MP SupportFunctionSet::from_halfspace_polytope, outer_halfspace_polytope and outer_halfspace_approximation. Validated queries convert directions to exact rationals and round the certified result outward at native precision. Exact construction rejects unresolved feasibility. The leaf owns the outer enclosure independently of source history. Share cut generation with H-to-V materialization and rational box support with existing adapters. Existing 2D clipping remains the 2D budget policy; nonempty directions in other dimensions now select a direct H leaf. No implicit geometric reduction, no vertex enumeration in direct H path.
- Tests cross-check exact supports against the independently enumerated simplex, equality-plane degeneration, joint and single-cut contradictions, a 12D simplex cut beyond the active-basis budget, 3D correlation and opt-in traversal budgeting for all three arithmetics, empty states and invalid dimensions. Existing assertions retained. This increment is source-reviewed only, awaiting CI.
- Remaining: qualification of degeneracy/failure paths and scalability benchmarks, shared rational generator reduction, Python bindings and tutorials. No dependency or other repository changes.

### 2026-12-22 — symmetric public polytope names

- Rename the concrete exact V-representation class Polytope to RationalVertexPolytope, matching RationalHalfspacePolytope. Both have rational arithmetic and differ by representation, not by paradigm. No speculative arithmetic template and no permanent or transitional Polytope alias. The shared polytope.hpp / polytope.cpp filenames, geometric function names and test target remain appropriate for both representations and are unchanged.
- Migrate Set's constructors, affine projection result and APIs, support leaf and materialization return types, implementations, tests and diagnostics. Remove the inactive commented-out legacy Python zonotope/polytope export block, whose old interfaces are obsolete. Actual Python bindings remain a separate increment. No changes to algorithms, test scenarios or numeric expectations.
- Organization search identified active C++ uses in Drawing (src/affine_set_draw.cpp, include/drawing/geometry_draw.hpp, tests/test_drawer.cpp). Verified Drawing main [407aaac](https://github.com/ariadne-cps/drawing/commit/407aaac2ce41d1115b0feab31d7e84f1e220a344) currently pins Set [7d9ea22](https://github.com/ariadne-cps/set/commit/7d9ea22b6cc6e9abc45704a0969bbaf191e8d99b) through ss/set; no immediate break of that pinned build. Migrate Drawing's explicit type names together with the qualified Set gitlink update before propagating the new API. Existing source users of the old type must rename and recompile. Evolution's inspected enclosure.cpp includes the header but does not name the old type. Older Ariadne prose also refers to the historical names and needs review at integration. Do not modify downstream dependencies in this unqualified rename increment.
- Baseline [41ff5ad](https://github.com/ariadne-cps/set/commit/41ff5ada2b79819fef5c751c57417c168b32d0c6) macOS and Sanitizers passed at inspection; Windows, Ubuntu and Coverage were still in progress. This rename increment is source-reviewed; its CI is pending.

### 2026-12-22 — propagate aligned Geometry and Algebra dependencies

- Set baseline [66f84ab](https://github.com/ariadne-cps/set/commit/66f84ab614d83ec9bfbbaf9f303380efdcb31679) passed all five workflows. Update both gitlinks atomically: ss/csl to [56c4702](https://github.com/ariadne-cps/constraint-solving/commit/56c470257b034c5c18ed5334efc9f5fc6a4711b3) and ss/lin to [7177b3e](https://github.com/ariadne-cps/linear-programming/commit/7177b3e0bffe04ee95b4a662f7ca509b011044f2). Verified both paths resolve to Algebra 13b7871, Logging fd10a5a and Build 5e6444f, satisfying the Set root convergence checks. The Constraint Solving path includes Geometry [f14476d](https://github.com/ariadne-cps/geometry/commit/f14476d239200bb65a1562e781d0dc0d74712a66) through Function 27ee6b1 and Nonlinear Programming fb74a2d.
- Reviewed all 35 owned C++/Python source, header, fixture, binding, test and tutorial files for removed global two and transpose compatibility. No obsolete global two references or vector/covector transpose calls remain; existing matrix transpose calls are unchanged. No source, test or numerical algorithm modifications in this increment.
- At the user's request publish preventively: Algebra and Nonlinear Programming have all six workflows green; Constraint Solving has Format, Coverage and Sanitizers green, and Linear Programming has Sanitizers green, with remaining workflows pending at inspection. Function retains the previously reported Format failure. Full Set and dependency qualification remains a gate before further propagation. No apply-format or local build.
- Remaining support-set work is unchanged: scalability qualification, Python bindings and tutorials. The shared reduction API is now reachable through the pinned Geometry; see the zonotope journal.

### 2026-12-23 — qualified dependency baseline and rational zonotope reduction

- [d6ea7e9](https://github.com/ariadne-cps/set/commit/d6ea7e939f2fcdd3ac1ceda4e3754925a35e33e1) passed all five workflows. The shared Geometry reducer is now used by RationalZonotope, with exact support-adapter regression; see the zonotope journal. No change to SupportFunctionSet algorithms or representations. This increment awaits CI.

### 2026-12-23 — Python support sets and exact polytopes

- Baselines f0425d1 (rational reduction) and [9c89f45](https://github.com/ariadne-cps/set/commit/9c89f45432ecff4b62c753739a559863f350b738) (zonotope Python API) passed all five workflows; Ubuntu Debug Python tests passed on x86/arm with both GCC and Clang.
- Register both rational polytope representations, cut records, exact clipping/enumeration and geometric operations; expose vertex coordinates as RationalVector values because pinned Geometry does not register RationalPoint. This is a lossless binding adapter, not a new geometry representation. Return detached data, preserve explicit ambient dimension and the caller's responsibility for certified cuts.
- Bind the three native SupportFunctionSet classes, registered leaves, precision-aware adapters, emptiness, directional support and separation, lazy geometric operations, all H/V and box materializations, and traversal/basis budgets. No implicit approximation or conversion to binary64. Complexity records expose read-only counters. C++ private state and clone pointers are not Python API.
- Python regression exercises exact and validated materialization, degeneracy, native arithmetic, detached vertices, direct H support, composition and budgeting. No C++ geometry algorithm or dependency changes. Source review only; qualification pending. Tutorials and benchmarks remain open.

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
