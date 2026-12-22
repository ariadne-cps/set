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

Implement ValidatedEuclideanCompactSetInterface for interoperability, with conservative coordinate enclosure certificates for inside and separated. Native exact/MP bounding boxes remain available even where DP conversion is impossible. No claim that a failed separation proves overlap. General membership and disjointness of two zonotopes require sound feasibility evidence; use existing linear programming and certificates in a later increment. No unsupported LocatedSet contract.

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
