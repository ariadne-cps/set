# Native convex geometry benchmarks

The standalone installed-library executable `benchmark_convex_sets` emits
long-form CSV (one metric per row), uses deterministic inputs and never gates
CI on elapsed time. Run the full sweep with an optimized build:

```sh
cmake -S tutorial -B build-benchmark -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=/path/to/install
cmake --build build-benchmark --target benchmark_convex_sets --config Release
./build-benchmark/benchmark_convex_sets > convex-benchmarks.csv
```

Set the usual installed-library runtime path for your platform, as for the
tutorial. On multi-config generators use the corresponding Release executable.
Use `--smoke` for the small deterministic subset executed by the Ubuntu, macOS
and Windows installed-library checks. A failed semantic check returns nonzero
even in Release. The full sweep has no performance threshold. On pushes to main, a single
Ubuntu x86 GCC 13 Release job also runs the full optimized sweep and uploads
the raw CSV plus compiler, CPU, OS and commit metadata as a GitHub Actions
artifact (30-day retention). It fails on semantic errors, not on relative
performance; the 20-minute step timeout is an infrastructure guard. Other
platforms and pull requests continue to run only the smoke subset.

| Family | Arithmetic | Sweep | Measurements |
| --- | --- | --- | --- |
| Zonotope | Rational, DP, MP (128 bits) | dimensions 2, 8, 16, 32; generators 8, 32, 128, 512 | direct and adapted support, adapter construction, reduction to 1/4 or zero generators, retained count, sampled gap |
| Lazy | Rational | 4, 16, 64 copies of one correlated segment | distinct chain vs shared doubling, construction, depth and traversal estimate, polygon and box materialization, support and gap |
| H/V | Rational | dimensions 2 through 6, one oblique cut plus coordinate bounds | H construction, exact V enumeration and candidate bases, leaf adaptation, exact support in both representations |

The CSV columns are family, arithmetic, dimension, size (generator count,
operand count or explicit cut count respectively), scenario, metric, value,
unit. Support timing is the mean wall-clock nanoseconds per query over a
fixed directional batch repeated 32 times (4 for H/V; once in smoke mode).
Direction allocation, result validation, and exact reference calculations are
outside the timer; result storage is included. Construction/reduction and
materialization timings are single observations, not statistical estimates.
Reduction input copying is excluded. No speedup or asymptotic complexity
claim follows from one run. Repeat on the same optimized build and machine
for comparisons, recording compiler, configuration and hardware.

The zonotope matrices are integer-valued with paired identical rows, so
the exact rational representation supplies an independent arithmetic reference
for DP/MP support and known lost correlation when boxed. All coordinate
supports must be preserved in this fixture and reduction must enclose all
sampled directions. Maximum sampled support gap is an exact absolute
directional difference (not a Hausdorff distance or a proof over all
directions). The lazy fixture has an analytic reference: both histories
represent the same scaled diagonal segment; the two opposite cuts preserve
it, while the box deliberately loses correlation. Reported node visits are
the public structural estimate, not measured calls or leaf cost.

The H/V fixture is the full-dimensional cube intersected by x0+x1<=1.
Its analytic support on the selected directions checks both exact
representations. Direct H queries do not enumerate vertices. The exact
V conversion checks C(2n+1,n) candidates and rejects a budget one below
that count; the benchmark does not attempt unbounded enumeration.
The fixture is a controlled comparison, not a representative survey of
all polytopes. Timings are not available until the executable is run.
