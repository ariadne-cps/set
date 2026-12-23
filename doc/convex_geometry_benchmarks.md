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
even in Release. The full sweep has no performance threshold and is now manual only. The
one-off optimized Ubuntu x86 GCC 13 reference campaign has completed; its
two temporary execution/upload steps have been removed from the ordinary
Ubuntu workflow. All platforms retain the smoke subset. The executable
remains C++ only.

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
all polytopes.


## Reference measurements — 2026-12-23

- Source: [aa2a063](https://github.com/ariadne-cps/set/commit/aa2a063639f87feef768413a68c3bc5b34e9bc9c), [Ubuntu run 51399622939](https://github.com/ariadne-cps/set/actions/runs/51399622939), [GCC 13 x86 Release job](https://github.com/ariadne-cps/set/actions/runs/51399622939/job/158815248268), [artifact 17690364776](https://github.com/ariadne-cps/set/actions/runs/51399622939/artifacts/17690364776).
- Both the full benchmark (65 seconds) and upload completed successfully. GitHub lists the artifact as non-expired at inspection, with expiry on 2027-01-22. Download before expiry; the archive is not permanently retained by this repository.
- Inspected the user-supplied ZIP containing convex-benchmarks.csv and environment.txt. ZIP CRC checks passed. Metadata identifies the same commit, Release, Linux/X64, GCC 13.3.0 and an AMD EPYC 9V74 virtual runner with four logical CPUs. The uploaded ZIP was repackaged with macOS metadata and does not have the same digest as the original GitHub archive. CSV SHA-256: a698b385aa694cacece222c75ab3549203093c0085dd858b5e5aef15379d8571.
- The CSV contains 852 unique metric rows (720 zonotope, 72 lazy, 60 H/V), no missing/nonfinite values, the full 48-case zonotope grid, all three lazy sizes and all five H/V dimensions. Verified recorded query counts for the zonotope grid, retained generator counts and the H/V candidate/vertex counts against the configured fixtures. Successful execution establishes passage of the benchmark's built-in semantic assertions, not a proof over all inputs.

### Zonotope support at dimension 32, 512 explicit generators

| Arithmetic | Direct (us/query) | Support-set leaf (us/query) | 128 generators (us/query) | Box (us/query) |
| --- | ---: | ---: | ---: | ---: |
| Rational | 1012.13 | 1014.69 | 255.13 | 5.08 |
| DP | 2591.36 | 2587.53 | 650.89 | 9.97 |
| MP128 | 3642.78 | 3644.75 | 913.81 | 15.84 |

Quarter reduction yields about fourfold faster support in this case, with
maximum sampled support gap 13664 in each arithmetic. Boxing gives gap 21856.
The gap is absolute and depends on the fixture and direction scale. The
measured Rational leaf adapter construction took 88.78 ms, versus 0.39 ms DP
and 3.82 ms MP128; adapter construction and subsequent queries have different
costs. Rational is faster than DP on this integer fixture, not a general
ranking of arithmetic types.

### Lazy representation, 64 copies of a diagonal segment

| Scenario | Depth | Estimated visits | us/query | Max sampled gap |
| --- | ---: | ---: | ---: | ---: |
| Distinct chain | 64 | 127 | 56.00 | 0 |
| Shared doubling | 7 | 7 | 1.57 | 0 |
| Correlation materialization | 1 | 1 | 0.54 | 0 |
| Box materialization | 1 | 1 | 0.39 | 128 |

Shared doubling and correlation-aware materialization reduce the observed
query cost by about 36 and 104 times respectively relative to this chain.
Correlation materialization itself took 128.14 us; box materialization
took 3.02 us. The two cuts exactly retain this particular segment, not
arbitrary convex sets. Structural visit estimates exclude leaf costs.

### Exact H/V reference

| Dimension | Candidate bases | Vertices | V enumeration (ms) | H direct (us/query) | V leaf (us/query) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 | 10 | 5 | 0.187 | 48.89 | 1.24 |
| 3 | 35 | 10 | 0.274 | 53.71 | 2.97 |
| 4 | 126 | 20 | 1.391 | 54.43 | 6.95 |
| 5 | 462 | 40 | 6.879 | 55.87 | 16.19 |
| 6 | 1716 | 80 | 33.704 | 61.43 | 36.55 |

The H oracle avoids enumeration and its observed query cost grows less
rapidly over this range. V leaf queries are faster for these small examples
once the vertices exist, but conversion cost rises sharply. Construction
and adapter costs are separate CSV metrics. No extrapolation to larger
dimensions or other cut families is established.

These are descriptive observations from one optimized run on a virtual
runner, not replicated timing distributions or performance guarantees.
The integer zonotope fixture, correlated segment and single-cut cube do
not represent all geometric workloads. No change to numerical algorithms
is justified solely by these timings. All five functional/platform,
sanitizer and coverage workflows passed for aa2a063; [Format](https://github.com/ariadne-cps/set/actions/runs/51399622574)
still failed separately. Formatting and downstream dependency convergence
remain qualification gates.
