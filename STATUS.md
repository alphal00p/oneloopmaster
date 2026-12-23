# Native OneLOop status

This page preserves the September 8 development snapshot. See the
[Symbolica main migration report](SYMBOLICA_3_MIGRATION.md) for the current
dependency setup and validation.

## Boxes with two purely imaginary squared masses (2026-12-23)

`D0(-1, -2, -3, -1.25, -8, -1.5; -i, 1, -i, 2)` was NaN on every route and at
every precision; its value is 0.04532705353078 + 0.03827002488875i. With the
masses `-i` and `-i (1 + 2^-20)` `Float` lost 40 bits. The contour box took the
principal root of the product of the two masses, which has the wrong sign there.
- The expressions and the hand-written kernels take the right root. The
  generated D0 kernel and the SymJIT asset are not regenerated; the points
  concerned do not take their values (NATIVE_BACKEND.md).
- 100 random boxes with two to four imaginary masses, equal, close or far apart,
  and 60 with positive invariants are finite on every route and agree with an
  integral computed without this crate, within its own accuracy. The 100 lose
  8 bits in the median and up to 24 where the masses differ by orders of
  magnitude, the same as with a real part of `1e-40` on the former code.
- All reference rows and 2,000 random points without two imaginary masses are
  bit-identical to the former code.
- C0 is not affected: the sign of its root of a product of masses does not
  matter. 60 triangles
  with two or three imaginary masses agree with an independent integral.
- Real squared masses of opposite sign also have a negative product. They keep
  the principal root and their values (`tests/box_limits.rs`).
- Open: masses with a negative real part and a width, even `-1e-20 - i`, keep
  the principal root, which can be the wrong one. Two equal ones still give NaN.

## `Float` boxes and triangles next to a mass shell (2026-12-23)

`Float` tracks precision, so `m_k² - p_ik²` of a massless line `i` and a
massive line `k` keeps one to three bits where `p_ik²` is a last bit away from
`Re m_k²`. Its logarithm is large and cancels between groups of terms that
round it differently (`box_finite_two_adjacent` for two adjacent massless
lines): `D0(-9, -0.75, -2.25, 2 - 2^-126, -3, -1.25; 0, 0, 1, 2)` came out as
1.2 instead of 0.11746 at 128 bits. The same bits are lost where `p_ik²` is
exactly `Re m_k²` and the line has a small width:
`D0(1.75, -1.25, -7, 3.25, -3, -5.5; 0, 1.75 - iw, 2.5, 3.25 - iw)` came out
as 0.0104 + 8.25i instead of 4.3335 + 0.0871i at 113 bits for `w = 2^-112`,
with 111 bits reported. Binary64 and DoubleFloat do not lose the first kind.
They do lose the second and are not changed: with both widths at `2^-40` that
box is 6e-5 off in binary64, at `2^-52` 6 % off; DoubleFloat is right to
binary64's precision down to `2^-52` and 7 % off at `2^-112`. Evaluate such
points in `Float`.

- C0 and D0 points with a relative difference `0 < δ < 1/16`, `δ` formed from
  the larger of the real offset and the width, are evaluated at the same
  arguments with `2 log2(1/δ) + 16` more bits and rounded once
  (`src/near_shell.rs`), on the native route and in the interpreter. The rule
  looks at every pair of a massless and a massive line, legs and channels, so
  it does not depend on the labelling or on the sector, and the smallest `δ`
  decides. Points with no offset and no width, with `δ >= 1/16`, of A0, B0 and
  dB0, and all fixed-precision types take the code they took.
- A width may be far below the last bit of the real part. `δ` is supported
  down to `2^-2112`, or to `2^-(bits + 2)` where that is smaller; a smaller
  width is refused with an error (PRECISION.md).
- A box whose massless line has all three partners at `p² = Re m²` exactly, two
  or three of them with a width, took a wrong sheet in 3 to 5 % of the
  evaluations, at any precision and any width. One of the invariants is
  now moved off `Re m²` by `2^-8` of the last bit of the result, relative to
  the width, and the precision raised to resolve it (`resolved_shell`). Partners
  off their shells by much less than the widths are not covered and can lose
  most of their bits, which the reported precision shows to within about 9 bits.
- **Known wrong, not changed:** D0 with one massless line, complex masses and
  the three massive lines in the region of an anomalous threshold: each pair is
  below its threshold, but `Σ m_i² x_i² + Σ (m_i² + m_j² - p_ij²) x_i x_j` over
  the three is negative somewhere at `x_i > 0`. With the invariants
  `(10.984375, 14.90625, 4, 2.109375, 11.734375, 3.796875)` and the squared
  masses `(3.109375 - i/16, 3.109375 - i/16, 4.40625, 0)` the box is
  -2.1632 - 0.9282i and comes out as 2.5777 - 1.3169i in binary64, DoubleFloat
  and `Float` at every precision, with all bits but at most one reported. It is a wrong branch,
  not a loss of digits, and needs no shell nearby, so a comparison with a
  higher precision does not show it. 14 of 79 random boxes of this region were wrong by about
  twice their value, 12 of them among the 40 with a line on three shells.
- Random points on a shell with widths of `2^-3` to `2^-360` (1,694 boxes and
  316 triangles) and 963 evaluations of boxes with a line on three shells lose
  no bit against a higher precision of the same formulas. Random boxes at
  ordinary distances from a shell can still lose up to 71 bits where an
  invariant is itself close to zero, and report up to 10 bits too many outside
  the window, as before.
- Of the 9,888 reference values of `tests/data` in `Float`, the 9,216 without a
  near-shell pair are bit-identical to the former code.
- A massless line with three partners exactly on shell and no width at all gives
  NaN, as before.
- dB0 has the same difference in its logarithm and is not changed. One last
  bit off the shell it keeps about 10 bits (0.3 % off at 53 bits) and reports
  10 to 15; at an offset of `2^-20` it loses 10 to 13 bits.
- `tests/d0_near_shell_float.rs` compares nine boxes with values of a
  one-dimensional integral and six boxes with a width with values of a
  two-dimensional one, both computed without this crate, and the rest with a
  higher working precision.

## Builds without GMP, MPFR and SymJIT: the `native` and `wasm` features (2026-12-03)

pp_hj evaluates B0, C0 and D0 through `NativeEvaluator` in `f64`, `DoubleFloat`
and `Float`, and its Pyodide build (`wasm32-unknown-emscripten`) uses
Symbolica's `wasm` features, without GMP, MPFR and SymJIT. HEPKit's browser
build leaves OneLOop out because it required them. The manifest asked Symbolica for `integer-gmp`, `float-mpfr` and
`native_code_generation` unconditionally and depended on `symjit`;
`src/evaluators.rs` used the JIT evaluator and `NativeFloat::hypot` of `Float`
called `mpfr_hypot`.

- The `native` Cargo feature (in the default features) carries those three
  Symbolica features and `symjit`; the `wasm` feature selects Symbolica's
  `wasm` set (Malachite, Astro) instead. Exactly one is required. A
  dependency with `default-features = false` has to name one: where its host
  selects Symbolica's arithmetic itself and names neither, the crate stops
  with a `compile_error!`, since a silent choice would have removed SymJIT
  from a host that expects it. With both, Symbolica's numerics stop the
  build (their backends are mutually exclusive), so `cargo check
  --all-features` and a bare `--no-default-features`, which built before, do
  not: the features are named. Selecting by target
  (`[target.'cfg(...)'.dependencies]`) would need no such change, but the
  pure-Rust configuration could not be built or tested on a host, and a host
  build that selects `symbolica/wasm` through its other dependencies (RustFlow
  and the FeynKIT crates select it by feature) would not compile.
- Without `native`, `src/evaluators_disabled.rs` keeps `ScalarEvaluator`,
  `JitEvaluator` and `rebuild_cached_evaluator` with constructors that return a
  configuration error, as `native/disabled.rs` does for `NativeEvaluator`
  without `generated-evaluators`. `EvaluationBackend::SymJit.is_available()`
  is false, `jit_settings` is absent, `initialize` warms the remaining
  backends, and `prebuilt` embeds nothing. No interpreter takes SymJIT's
  place under its name. The README lists the entry points.
- `NativeFloat::hypot` of `Float` keeps `mpfr_hypot` with `native` and takes
  `special_hypot` without: an infinite argument gives `+inf` also beside a
  NaN, a NaN otherwise gives NaN, two zeros of either sign give `+0`, at the
  larger precision. `tests/native_primitives.rs` holds both to these rules,
  and so `special_hypot` to the MPFR route where MPFR is built.
- The Laurent-tag groups of the native and expression backends moved from the
  SymJIT module to `src/coefficient_groups.rs`, unchanged.
- Tests that need SymJIT are built with `native` or skip the SymJIT route
  where `is_available()` is false; with `native` they run as before.
- `oneloop-python` forwards `native` (default) and `wasm` and stops with a
  `compile_error!` for neither; the development host selects `native`.
  Without SymJIT, `backend="symjit"` raises a `ValueError` that names the
  backend and the `native` feature, and the module constant
  `AVAILABLE_BACKENDS` lists the backends of the build. A Decimal result
  carries the requested digits in both arithmetics: Astro's
  `to_string_radix` ignores the count and printed every stored digit (for
  `a0(Decimal("0.1"), prec=20)` 38 digits, the last eight not digits of the
  value), so the adapter formats through `Float` there.

With `native`, release, against cb60f3d: with `generated-evaluators` the 364
tests of cb60f3d have the same outcomes (352 pass, 4 fail, 8 are ignored) and
the same failure output, and five are new (355, 4 and 10); with the default
features 220 pass and 6 are ignored (218 and 6). The four failures are those
of `main` in this environment (Rust 1.99.1, SymJIT 2.29.4 from a fresh
lockfile), all in binary64:
`nearly_coincident_triangle_roots_match_oneloop_on_every_route`,
`contour_box_with_a_double_real_pole_is_not_silently_wrong`,
`contour_boxes_with_unresolved_charts_are_not_silently_wrong` and
`expression_and_symjit_backends_match_oneloop`. The Python suite (40
tests) passes with the standalone extension (16 skipped, and 12 with
`generated-evaluators`) and with `python/host` (6 skipped). `python/host`
with `generated-evaluators` does not compile, on cb60f3d either: its
manifest pins Symbolica f514a7fe, and `src/native/pseudo_triangle.rs` uses a
later `Float` interface.

### What the `wasm` feature computes

`tests/arithmetic_parity.rs` holds B0, C0 and D0 of `NativeEvaluator` to 216
values of the `native` feature (x86-64 Linux): 36 top-loop points in units of
the squared top mass, with thresholds, invariants 1e8 apart and the soft
limit of the two-mass triangle, in binary64, `DoubleFloat` and `Float` at
128, 256, 512 and 1024 bits. Agreement per coefficient, relative to its
modulus, release builds:

| build | binary64 | `DoubleFloat` | `Float`, least agreement in bits at 128 / 256 / 512 / 1024 |
|---|---|---|---|
| `wasm` feature, x86-64 Linux | 36 of 36 rows equal | 36 of 36 equal | B0 115 / 245 / 500 / 1013; C0 92 / 221 / 477 / 988; D0 107 / 235 / 490 / 1003 |
| `wasm` feature, `wasm32-unknown-emscripten` under Node 24 | 34 of 36 equal, the other two (D0) to 51 bits | 36 of 36 equal | the same figures |

The least `Float` agreement is at the soft limit `C0(0, b (1 + 2^-30), b)`,
where the kernels themselves track 97, 225, 481 and 993 bits; over these 216
rows the agreement stays within 4 to 13 bits of the tracked precision, and the
test allows 16. Of the 144 `Float` rows, 112 are the same decimal digits on wasm32
and on the host with the `wasm` feature. The two binary64 D0 rows differ by a
rounding residue of the imaginary part below threshold and by one unit in the
last place; the C library's elementary functions differ between the targets.

The test asserts three things. The build that wrote the reference, `native`
on x86-64 Linux with glibc, has to reproduce all 216 rows character for
character (it does in release and debug builds with Rust 1.99.1 and in
release with 1.98.1). Every other build is
held to the tolerances: 40 bits in binary64, 92 in `DoubleFloat`, and in
`Float` the precision tracked for the larger part of a coefficient less 16
bits. And the precision a build tracks for that part may be at most 8 bits
below the reference's, so that losing precision does not lower the
requirement; with Astro it is one bit below at most. The 16 bits fit these
36 points. The measure compares a coefficient with the precision of its
larger part, and a smaller part can be the less precise one: for
`B0(4 + 2^-40; 1, 1)` at 128 bits both arithmetics track the imaginary part,
2^-20 of the real one, at 91 bits and the real part at 128, they agree to 91
and to 128 bits in the two parts, and the measure reads 111 bits (106 at
`4 + 2^-50`, where the imaginary part is tracked at 81). Such a point needs
its parts compared one by one.

Binary64 and `DoubleFloat` do not depend on the arithmetic: on one target the
two features give the same bits. They depend on the target, whose C library
supplies the elementary functions, so between x86-64 and wasm32 they are not
reproducible bit for bit in general, in either carrier. `Float` depends on
the arithmetic, and outside those points the test suite shows where.

With `--no-default-features --features wasm,generated-evaluators` on x86-64
Linux, release, the suite has 360 tests; nine of the `native` suite need
SymJIT or MPFR itself and are not built. 339 pass, 9 are ignored as with
`native`, 9 fail and 3 do not finish within 40 minutes (a full run before the
two test changes for Astro, and the four tests they concern rerun after
them). The 75 targets timed in both configurations take 707 s with `native`
and 6953 s with `wasm`. Four failures are those of `main` with `native`, with
the same output. The others:

| test | with Astro |
|---|---|
| `four_mass_boxes_are_independent_of_the_labelling_at_128_bits` | row 16, a pair exactly at its threshold: in native `Float` at 128 bits 22 of the 24 labellings differ from the first by up to 9.8e-21, where 2e-30 is required; the values print 19 to 21 digits |
| `interpreted_float_agrees_in_every_labelling` of `tests/d0_pseudo_thresholds.rs` | `four-masses-leg-and-channel`: interpreted `Float` at 128 bits is 3e-19 off in all eight labellings |
| `float_routes_match_the_references_at_every_precision` | row 0 at 128 and 192 bits, native and interpreted: errors up to 9.7e-22 and 2.3e-31 with 82 to 86 and 114 to 117 tracked bits, 12 to 16 bits beyond the tracked precision, where the test allows 8 |
| `double_double_d0_thresholds` (unit test) | one of its 600 boxes has no resolved `Float` reference in either arithmetic (below); against Astro's the comparison fails |
| `signed_zero_and_nonfinite_addition_keep_numerical_behavior` | `(+0) - (+0)` is `-0` |
| `tests/native_dilog.rs` (two tests) | not finished in 40 minutes; 1.8 s with `native` |
| `complex_one_mass_triangle_matches_original_mapped_continuation` | not finished in 40 minutes, after `complete_complex_triangle_preserves_a_thousand_digits` passed; 15 s for both with `native` |

On wasm32 under Node, the 25 test files that start no thread there ran
(among them `branch_limits`, `c0_derivatives`, `native_handwritten`, the
tensor and small-momentum files and `backend_features`). Of the 111 tests of
24 files, 107 pass, 3 are ignored and the signed-zero test fails as on the
host; `tests/native_dilog.rs` was stopped after 23 minutes without a result.
Of the library's 91 unit tests there, 77 pass and one is ignored; twelve
fail for the missing thread and `double_double_d0_thresholds` as on the
host. Two of the files that start a thread, `tests/initialization.rs` and
`tests/native_startup.rs`, fail there earlier, for the child process they
start (`no /proc/self/exe available`).

Three unit tests, `b0_`, `b1_` and `db0_is_a_transparent_native_expression`,
looked for `if(` in `Atom::to_string()`. Symbolica colours that output where
stdout is a terminal, which Emscripten's always is, and the escape sequences
split the text, so the three failed on wasm32 (and fail with `native` under
`SYMBOLICA_COLOR=1`). They print without colour now.

These are properties of Symbolica's Astro backend that the `wasm` feature
inherits; nothing here works around them:

- Astro keeps a precision in whole words. A value of 266 bits carries 320,
  an input and the same value out of an evaluator differ in the excess, and
  equality holds to the precision only
  (`composite_norms_keep_real_comparisons` and two tests of
  `tests/precision.rs` compare to the precision with `wasm`).
- At a pair exactly at its threshold or pseudo-threshold the `Float` kernels
  can keep about half their bits with Astro, and the tracked precision says
  so (the 128-bit values print 19 to 21 digits). Inferred, not traced to an
  operation: a quantity that MPFR's correctly rounded operations leave
  exactly zero keeps a rounding residue.
- The tracked precision is more optimistic than with MPFR: up to 13 bits
  beyond the agreement with `native` on the parity rows and up to 16 beyond
  the error on row 0 of `tests/data/float_exact_products.txt`. pp_hj distrusts
  it by 16 bits.
- `0 ± 0` takes the sign of the right operand: `(+0) - (+0)` and
  `(+0) + (-0)` are `-0`, where IEEE and MPFR give `+0`. The imaginary part
  of `(1.5 + 0i) (-2.5 + 0i)`, formed as `primitives::inline_mul` forms it, is
  then `-0` with Astro and `+0` with MPFR. `primitives::log` and
  `primitives::sqrt` read that sign on the negative real axis. No kernel
  test was traced to it.
- Symbolica's generic `polylog(2, z)` of `Complex<Float>`, behind the
  registered callback of the expression routes and the reference of
  `tests/native_dilog.rs`, takes 0.36 s at `z = -3.5` and 106 bits (52 µs
  with MPFR). The native dilogarithm of the kernels takes 0.16 ms (18 µs).
- On wasm32, `Float::to_f64` returns a value of at most 32 bits of precision
  rounded to ten decimal digits, where a 64-bit build returns the stored
  value: `1/3` at 32 bits gives `3.333333334e-1` on wasm32 and
  `3.3333333337213844e-1` on x86-64. The kernels call it for magnitudes only
  (the length of the dilogarithm series, binary exponents and the extra bits
  of the small-momentum C0, the modulus of nearly equal masses), and no row
  of the parity test moved beyond the host's figures. A consumer that
  converts low-precision results inherits it.
- Astro is slower: the 216 rows of the parity test take 0.4 s with `native`,
  1.5 s with `wasm` on the host and 2.6 s on wasm32 under Node; the unit tests
  82 s and 782 s on the host.

One box of the unit test `double_double_d0_thresholds` has no stable `Float`
value with either arithmetic, `native` included:
`D0(8, 2.226340533129582, 0, 8; 2.291443548411729, 0; 0.8499530509060239,
0.8104863808252706, 0.3502538692149197, 0.8104863808252706)` at
`mu² = 0.4323214719179567`. The generated binary64 and double-double kernels
and `Float` at 1024 bits give `-1.6133279 - 0.3937379 i`; the hand-written
binary64 and double-double kernels give `-2.949 + 33.607 i`. `Float` with MPFR
gives `-2.71 + 76.1 i` at 128 bits (10 bits tracked), `-0.4951 - 0.2622 i` at
192 (170 tracked), `-2.88 + 71.1 i` at 256 (9), `-4.52 + 93.4 i` at 320 (9) and
`0.6231 - 0.3937 i` at 512 (491 tracked). With Astro it gives the 1024-bit
value at 320 bits (299 tracked) and `-0.4951 - 0.2622 i` at 192 and at 512
(490 tracked). With MPFR the test passes there because the hand-written
kernel's distance from the 512-bit value, 46 times its modulus, is within 16
times the generated kernel's 3.0 (computed from these values); with Astro's
512-bit value the two are 61 and 2.0. This box is open.

Not covered:

- The Python adapter with `wasm` has run on x86-64 Linux only: the
  standalone extension and a variant of the development host whose manifest
  selects `wasm` pass the Python suite (40 tests; 19 skipped standalone,
  15 with `generated-evaluators`, 6 in the host variant). For
  `wasm32-unknown-emscripten` it passes `cargo check` against Pyodide 314's
  cross Python; it is not linked there, and no wheel is made.
- On wasm32 the tests that start a thread did not run: the target's standard
  library has none (`Os { code: 138, kind: Unsupported }`). That is most of
  the suite, including the master callbacks, inspection and the expression
  routes of the D0 files.
- The suite with `wasm` and without `generated-evaluators`.
- A0, dB0 and the tensor kernels have no stored `native` values; they are
  compared between the arithmetics only through the suite.
- The causes of the `Float` differences above, beyond what is stated.

## Binary64 B0, C0 and D0 with a light propagator beside heavy ones (2026-11-30)

The review of TIRust's move to fb2e118 found binary64 boxes with an electron
line beside heavy ones served as `Direct`, `Success` well off: a rank-0 box
1.7e-5 and a rank-1 box 7e-3, with well-conditioned inputs. The defect is in
the masters. A light propagator that meets an invariant on the shell of the
other line it joins makes the point a soft or collinear singularity as its
mass goes to zero, and the binary64 kernels lose up to about `20 u S / |m_l|`
there on every route (`S` the largest modulus among the invariants and
squared masses). One unit in the last place of any input moved the electron
boxes by at most 2.1e-12. Against 1024 bits:

| master, light line | native route | worst other route |
|---|---|---|
| D0, an electron beside tops, Ws or Zs | 0.65 | 1.3 |
| D0, a muon | 1.6e-8 | 3.7e-8 |
| D0, a charm quark at `2.9e-6 S` | 8.5e-9 | 9.8e-9 |
| C0, an electron | 4.2e-5 | 2.0e-3 |
| C0, a muon | 1.8e-9 | 1.6e2 (SymJIT) |
| B0, an electron | 2.1e-10 | 2.6e-5 |

A box whose light line has both legs on the shells of its neighbours (a soft
line) loses roughly as `(S / |m_l|)^1.5` (8.6e-9 for a b quark beside Zs at
`1.1e-6 S`), and with two opposite soft lines up to about `u (S / |m_l|)² / 4`
(2e-7 for tau leptons beside Ws at `1.1e-5 S`). The generated code of the
SymJIT and expression routes also loses where a light B0 or C0 line meets an
invariant on its own shell beside a heavy one; the native kernels are right
there.

The fix: these binary64 points take the native `DoubleFloat` kernels and are
rounded once, on the native route (every kernel selection), at the SymJIT
entry points and on the binary64 expression route, with the threshold window
of #28 and #34:
- B0, C0 and D0 with a propagator of squared mass `0 < |m_l| < 2^-16 S` and an
  invariant within `2^-16 S` of the shell of the other line it joins
  (`native::regulated_by_light_mass`);
- D0 with a soft line, its legs within `2^-16 S` of the shells, and
  `|m_l| < 2^-11 S`, or two with `|m_1| |m_2| < 2^-16 S²`
  (`native::d0_soft_light_lines`);
- on the SymJIT and expression routes also B0 and C0 with the invariant on
  the light line's own shell (`native::light_mass_on_generated_routes`).

A Coulomb triangle exactly at its threshold keeps the binary64 kernels, and on
the native route a C0 point in the domain of the momentum series (`ρ ≤ 1/16`)
keeps the series and the general expression (`small_momentum_c0`); the
SymJIT and expression routes have no series and take it. A box with fewer
than two non-zero invariants keeps the binary64 kernels too, and where
`DoubleFloat` is not finite or a box is exactly zero in `DoubleFloat`, the
binary64 kernels decide: there `DoubleFloat` is wrong for part of the masses
where binary64 is right (from the review of #35: vacuum boxes, 314 of 1,139,
such as `D0(0, 0, 0, 0, 0, 0; m_μ², 0, 0, m_H²)`, -0.0021166 instead of
-0.0832440; a single leg between the two massive lines of a box with two
massless ones, 120 of 250; boxes with an exactly vanishing channel, exactly
zero, seven in 120,000).

`DoubleFloat` is within 4e-21 at the points of these scans, except for two
electron lines as opposite soft lines beside tops, where it is still up to
1e-8 off (`Float` at 128 bits is within 2e-14 there). At higher energies
(`S / m_e²` about 1e15) the review finds it up to 2.6e-3 off, also with one
electron line, never worse than binary64.

Checks:
- `tests/light_mass_singularities.rs`: the worst points of the scans below,
  boxes with electron, muon, charm, tau and b quark lines, triangles and
  bubbles with electron and muon lines, on every binary64 route within 1e-15 of
  1024 bits on all three coefficients; five of its six tests fail on
  fb2e118. The sixth checks the degenerate boxes: the vacuum box above against
  the partial fractions of two vacuum triangles at 1024 bits on all three
  coefficients (within 1e-12), and the box with an exactly vanishing channel
  against the review's 2.48937e-8. It passes on fb2e118 and fails on this
  change's first commit, dd8298d.
- `native::threshold_tests`: the point tests in the labellings, a D0 channel,
  the soft lines, and the points left alone (a heavier light mass, a leg off
  the shell, a massless line, a width, no hierarchy, fewer than two non-zero
  invariants of a box), and the wider test of the SymJIT and expression
  routes.
- Scans of 14,200 points against 1024 bits: 7,000 B0, C0 and D0 points with an
  electron, muon, tau, charm or b quark line beside tops, Ws, Zs and Higgs
  bosons, and 7,200 boxes with one or two electron lines. Every value the test
  leaves alone is fb2e118's bit for bit, within 1.0e-10 on the native route (B0
  1.5e-14, C0 3.0e-12; the 298 C0 points in the series' domain 1.4e-12). Every
  value it takes is the reference rounded, but for one box with two electron
  lines (7.3e-10). Before, the worst was 0.65 on the
  native route and 157 on SymJIT. A scan of 576 soft and collinear
  configurations across scales: every soft box is now the reference rounded;
  the worst left alone is 1.1e-11.
- Bit for bit against fb2e118: of the 47,500 random binary64 values of #34, 180
  change (75 C0 and 105 D0 values, of 44 points, most with a mass of 1 beside
  heavy ones), all inside the test; every other value is unchanged.
- TIRust (main cfa617f built against this branch): 120 binary64 boxes with
  MadGraph's facade options against TIRust at 1024 bits on the same inputs,
  seven mass patterns with an electron or muon line beside tops, Ws or Zs and
  the legs on the heavy shells, ranks 0 to 3, three angles. On fb2e118 TIRust
  serves all of them `Direct`, `Success`, 106 more than 1e-8 off, the worst
  2.35. With this branch no lane changes its route or status. The 96 lanes
  without two electron lines as opposite soft lines are within 1.6e-12, the
  other 24 between 6.1e-11 and 6.4e-8.
- Full release suite with `generated-evaluators`: 77 binaries, 352 passed,
  4 failed, 8 ignored. The four failures are the pre-existing ones, with
  fb2e118's failure output, except that
  `contour_boxes_with_unresolved_charts_are_not_silently_wrong` no longer fails
  on the native route at its row 2 (0.40 off before): its `t = -2.7e8` makes
  every mass light, and the double-double value is within 1.2e-14. `clippy`
  reports fb2e118's 18 library warnings and none for the new test; `rustfmt`
  adds no hunk.
- Cost: binary64 `NativeEvaluator` over the recorded Ninja rows of
  `tests/data/ninja_master_rows.txt`, none inside the test: 1,989 retired
  instructions per B0 call against 1,828 (+8.8 %, the 1,485 bubbles of the C0
  rows' legs), 18,702 per C0 call against 18,471 (+1.3 %, 495 rows), 104,990
  per D0 call against 104,246 (+0.7 %, 288 rows). A point the test takes
  costs a `DoubleFloat` evaluation, over four points each: 13.1 times the
  instructions for B0 (4.6 µs per call instead of 0.2 µs), 6.8 times for C0
  (29 µs instead of 2.5 µs), 11.9 times for D0 (290 µs instead of 14 µs).

Not covered:
- Boxes with two electron lines as opposite soft lines beside tops: double-
  double is still up to 1e-8 off (TIRust lanes up to 6.4e-8); `Float` at 128
  bits would do. At higher energies (`S / m_e²` about 1e15) the review finds
  double-double up to 2.6e-3 off, also with one electron line or a massless
  line beside it, never worse than binary64.
- Just outside the test, binary64 keeps fb2e118's values: the review finds up
  to 1.7e-6 (C0 with both legs 2.5e-5 off the shells, a light mass of
  `5.6e-10 S`) and 7.2e-7 (D0 with two soft lines 2e-5 off, `1.8e-10 S`); from
  about `1e-6 S` on, below 1.5e-9.
- The native route on C0 with a light line next to a leg on its own shell is
  not always right: `C0(m_t², 0, m_t²; m_W², m_e², m_t²)` is wrong by a factor
  3e5 on it, as on fb2e118 (the review). Its expression route moves from
  2.5e-16 to the double-double value, 1.1e-10 off; SymJIT, wrong on fb2e118,
  takes that value too.
- Degenerate boxes that keep binary64 are wrong on fb2e118 too at part of the
  masses (the review: 1,295 of the 2,716 vacuum boxes the test does not take).
- The SymJIT route on C0 with a massless leg between two equal light lines
  that the test leaves alone (charm, tau, b quarks beside heavy ones): up to
  1.2e-4 off, e.g. `C0(m_c², 0, m_c²; m_H², m_c², m_H²)`; the native and
  expression routes are right there. This is in the prebuilt asset.
- A root-cause fix would form the light mass's combinations exactly in the
  kernels.

## Binary64 B0 and C0 next to a two-particle threshold (2026-11-29)

The review of TIRust's move to 870387c found binary64 rank-3 boxes next to a
two-particle threshold no more accurate after #28: their D0 is now the
reference rounded, but the triangles they pinch to are not. On 870387c the
lower-point masters lose bits next to a threshold of a leg's two massive
propagators on every binary64 route, against 256 bits:

| master | worst binary64 |
|---|---|
| `B0((m_W + m_b)²; m_W², m_b²)` | 3.2e-8 |
| `B0(4 m_t² (1 + 1e-15); m_t², m_t²)` | 4.0e-9 |
| `C0(m_t², (m_W + m_b)², m_t²; m_t², m_W², m_b²)` | 2.9e-7 |
| equal-mass pairs at `4 m²` beside a third mass (t t W, W W Z, b b Z) | 6.1e-9 |
| `C0(4 m² (1 ± 1e-15), m², m²; m², m², 0)` (Coulomb, top and W) | 3.6e-2 |

`DoubleFloat` is within 2.1e-25 of the references at every finite point of
these scans.

Masses are MadGraph's (`m_t = 173`, `m_W = 80.419002`, `m_Z = 91.188`,
`m_b = 4.7`), squared in binary64. The kernels take `√λ` of a Källén function
formed in binary64, or the r-functions of `k = a / (√m_i √m_j)` with
`√(k² - 4)`, and lose about `u |a| / √|λ|`. In a scan of 3,480 triangles in
ten mass patterns that was up to 2.9e-7 at a threshold, 9e-8 one part in 1e14
from it and 1e-10 at 1e-9. A massless propagator between two legs on the shell
of their massive neighbours loses about `u a² / |λ|` instead, from the Coulomb
singularity of the finite part: 2.8e-3 at 1e-14, 3e-8 at 1e-9, 3e-11 at 1e-6.

The fix: binary64 B0 and C0 points with a leg in D0's window (`Re a < 0` and
`|λ| < 2^-12 |a|²`, `native::b0_next_to_threshold` and
`native::c0_next_to_threshold`) take the native `DoubleFloat` kernels and are
rounded once, on the native route (every kernel selection), at the SymJIT
entry points and on the binary64 expression route, as D0 does. With the same
window a box and the triangles and bubbles it pinches to switch together.
Every other point is evaluated as before. Where `DoubleFloat` is not finite,
the binary64 kernels decide. So they do at a Coulomb triangle exactly at its
threshold (`native::c0_coulomb_at_threshold`: the third propagator exactly
massless, the other legs exactly on shell, `λ` formed in `DoubleFloat`
exactly zero), where `DoubleFloat` takes `√(k² - 4)` of a rounding error
instead of zero and is finite and wrong for most masses (1.5e35 times the
finite part off for 172.5, 9.3e33 for 4.7; not finite for 173 and
80.419002). The binary64 expression route is right there for most masses, the
native and SymJIT routes are not, as on 870387c.

Checks:
- `tests/b0_c0_normal_thresholds.rs`: bubbles in six mass pairs, the top
  triangle at the W b threshold, equal-mass pairs beside a third mass and
  Coulomb triangles, at their thresholds (but the Coulomb ones) and 1e-15,
  1e-12, 1e-9 and 1e-6 away on both sides, on every binary64 route within
  1e-15 of 256 bits. Equal masses next to a vanishing leg keep their binary64
  kernels and stay within 1e-13. Coulomb triangles exactly at their threshold
  (172.5 and 4.7, three labellings) keep the binary64 kernels: the expression
  route within 1e-15 of 1024 bits on all three coefficients. On 870387c four
  of the six tests fail; the sixth failed on this change's first commit,
  847e756, which served `DoubleFloat` there (1.5e35 and 9.3e33 off).
- `native::threshold_tests`: the B0 and C0 point tests keep pseudo-thresholds,
  massless members, points 1e-4 away and masses with a width, and leave a
  Coulomb triangle exactly at its threshold alone in every labelling, but not
  one unit in the last place off it or with a leg off its shell.
- Coulomb triangles exactly at their threshold, bit for bit on every route: 1,000
  equal masses (27 physical, the rest random from 1e-3 to 3e2) and 200 pairs of
  unequal integer masses, three labellings, 18,000 values. All are 870387c's;
  `DoubleFloat` had changed 12,780 of them (2,241 of the 3,000 equal-mass and
  315 of the 600 unequal labellings, on each route). One unit in the last
  place below or above the threshold, and with a leg one unit off its shell,
  the 54,000 values are 847e756's, and so are the 47,500 random values below.
- Bit for bit against 870387c: 47,500 binary64 values of B0, C0 and D0 on
  every route (native with three kernel selections, expressions, SymJIT), at
  random points with legs at, next to and away from thresholds and
  pseudo-thresholds, some masses with a width. Every value outside the window
  is unchanged (17,735 B0 and 14,300 C0 values), and so is every D0 value
  (7,500), whose test is the same.
- TIRust (main 6f470e1 built against this branch): 728 binary64 rank-3 boxes
  with MadGraph's options, seven mass patterns with `s` or a leg at
  `(1 + δ)` times a threshold, `δ` from 0 to ±3e-5, two angles and four
  cyclic labellings, against TIRust at 1024 bits on the same inputs. On
  870387c, 257 of the 680 lanes TIRust serves directly were more than 1e-10
  off, 52 more than 1e-8, the worst 1.4e-7. With this branch none is above
  1e-10, and the worst is 2.0e-12. No lane changes its route or status.
- Full release suite with `generated-evaluators`: 76 binaries, 344 passed,
  4 failed, 8 ignored. The four failures are the pre-existing ones, with
  failure output identical to 870387c's. `clippy` reports 870387c's 18
  warnings for the library and none for the new test; `rustfmt` adds no hunk.
- Cost: binary64 `NativeEvaluator` over the 495 C0 rows of
  `tests/data/ninja_master_rows.txt` (none next to a threshold): 18,393
  retired instructions per call against 18,303 (+0.5 %); over the 1,485 B0
  points of their legs, 1,813 against 1,768 (+2.5 %). A point next to a
  threshold costs a `DoubleFloat` evaluation: 13.6 times the instructions for
  four C0 points (30 µs per call instead of 1.4 µs), 14.3 times for four B0
  points (3.9 µs). The exact Coulomb threshold test runs only for a leg in
  the window.

## Boxes with three massive lines pairwise at their pseudo-thresholds (2026-11-28)

TIRust's replay of MadGraph's traces has 44 such boxes, in 72 calls at the
stress points of `u u~ > z g g` and `u u~ > z z g g`. Two exactly collinear
gluons on a b-quark loop give `p2² = p3² = s23 = 0` with four equal masses. On
4499b48 every route was wrong in every labelling, also at 1024 bits:
- the first of them is `-2.7362e-6 - 2.45e-10 i`;
- `Float` 1024 gave about `1e77` for it;
- binary64 was `3e10` times its size off.

TIRust refused those calls, so MadGraph received none of these values.

The class: three massive propagators whose invariants all sit at their
pseudo-thresholds, `p_jk = (√m_j - √m_k)²`, equal masses at `p_jk = 0` among
them. The fourth line may be massive, massless or complex. The modified
Cayley matrix has a rank-one block and `det Y = 0`:
- the four-mass chart and DNS forms meet double roots at `r = 1` and
  dilogarithms at their branch points;
- the contour box does not support a vanishing channel;
- the three-mass sector does no better.

They now take a closed form, `D0 = κ / (v_1 v_2 v_3) · Δ²[L B0(L; m_o, κ²)]`
(NATIVE_BACKEND.md), on every route.

Worst error over the 24 labellings of the twelve boxes of
`tests/d0_pseudo_threshold_triangles.rs`, 4499b48 → this change, relative to
the value. The binary64 column is the worst of the native hand-written and
generated kernels, the expression backend and SymJIT. On this change
`Float` 256 and 512 and the interpreted `Float` reach the references'
36 digits.

| fourth line, triangle (boxes) | binary64 | `DoubleFloat` | `Float` 256 | `Float` 512 | interpreted `Float` 128 |
|---|---|---|---|---|---|
| massive, equal masses (4: MadGraph's box, the same with equal legs, two more) | 3.2e10 → 6.0e-17 | 3.7e21 → 4.6e-33 | 5.2e39 → 1.1e-36 | inf → 1.1e-36 | inf → 1.1e-36 |
| massless, equal masses (3: a three-mass box, also physical and with a leg on shell) | 1.7e-8 → 7.8e-17 | 1.2e-16 → 1.1e-32 | 1.6 → 2.1e-36 | 1.2 → 2.1e-36 | 0.25 → 2.1e-36 |
| massive, unequal masses (3: Euclidean, physical, all three `L` equal) | inf → 4.3e-17 | inf → 6.3e-33 | inf → 2.9e-36 | inf → 2.9e-36 | inf → 2.9e-36 |
| complex (1: a top quark with its width on a b-quark triangle) | 8.6e-8 → 7.9e-17 | 3.8e-14 → 4.6e-33 | 3.5 → 7.2e-37 | 0.88 → 7.2e-37 | 1.6 → 7.2e-37 |
| all six pairs at their pseudo-thresholds (1) | 1.0 → 3.8e-17 | 1.0 → 3.1e-33 | 1.0 → 8.0e-37 | 1.0 → 8.0e-37 | 1.0 → 8.0e-37 |

- **All six pairs** at their pseudo-thresholds give `F = (Σ_i v_i x_i)² > 0`
  on the simplex: finite, `D0 = 1/(6 √(m_0 m_1 m_2 m_3))` (here 1/180), not a
  Landau singularity.
- **MadGraph's 44 boxes**, in all 24 labellings, against the 1024-bit limit
  (the invariants moved by `±2^-300`), are within:
  - 8.6e-17 in binary64 on every route;
  - 7.2e-33 in `DoubleFloat`;
  - 6.5e-78 at 256 bits, and 2.6e-39 on the interpreted `Float` 128.
- **The physical three-pair box of the review of #31**,
  `[0.537109375, 0.537109375, 116.703125, -21.203125, 0, 59.890625;
  34.375, 26.318359375, 34.375, 13.427734375]`, `mu² = 4`, is such a
  triangle (lines 0, 1 and 2). Every route now gives the 1024-bit limit:
  - within 4.6e-17 in binary64 and 4.3e-78 at 256 bits;
  - the closed form at 60 digits agrees: 4.6195932992657629e-4 +
    8.8916053745010538e-4 i.

  So of the review's references, the limit was right and COLI 2.8 off.

Changes:
- **`native/pseudo_triangle.rs`** decides the class by exact predicates on the
  represented inputs, after a prefilter. It evaluates the bubbles with the
  native `Float` kernels at `bits + 3 log2(scale / gap) + 64` bits and rounds
  once.
- **It serves every route:**
  - `NativeEvaluator` for every carrier, after the soft-box sector;
  - the SymJIT entry points;
  - the binary64 expression route;
  - the interpreted `Float`.

Not changed:
- **Points next to the class**, which no exact test applies to, keep the
  sector code.
- **Also left to the sector code:**
  - a cluster of equal or nearly equal `L` next to a branch point of the
    bubble;
  - a complex fourth line with unequal triangle masses;
  - an infrared-divergent box;
  - the equal-mass vacuum box.
- **The generated code, the SymJIT asset and the expressions are not
  regenerated.**

Checks:
- **`tests/d0_pseudo_threshold_triangles.rs`** (new) checks the twelve boxes
  in all 24 labellings on every route. Tolerances:
  - 1e-15 in binary64;
  - 1e-30 in `DoubleFloat`;
  - 1e-35 in native and interpreted `Float` 128.

  References: the closed form at 130 digits (mpmath, the bubbles by
  quadrature, equal `L` spread by `±1e-35`). They agree with the direct
  integral over the simplex where it converges, and with the 1024-bit limit
  of the sector code (to 20 digits or more). On 4499b48 all three tests fail,
  on every route.
- **Full release suite with `generated-evaluators`:** 73 test binaries, 331
  passed, 4 failed, 8 ignored. That is 4499b48's 328 and the three new tests;
  the four failures are the known ones, with output identical to 4499b48's.
- **Bit for bit against 4499b48**, on native binary64, `DoubleFloat`,
  `Float` 256, the binary64 expression backend and SymJIT:
  - identical on #31's comparison sets, each box in all 24 labellings:
    Ninja's 288 D0 rows, #27's and #30's sets and soft boxes, #31's class and
    its neighbourhood, and 100 random boxes with two, three and four massive
    lines;
  - of MadGraph's 35,315 distinct boxes with a massive pair at its
    pseudo-threshold, only the 44 above change.
- **clippy 1.97.1:** no warning on the changed lines. **rustfmt:** the changed
  lines add no hunks.
- **Cost:** retired instructions per binary64 D0 call (`perf stat`, 12 passes
  minus 2, three repeats).
  - **Native `NativeEvaluator`:**
    - Ninja's 288 rows 103,896 → 104,163 (+0.26 %);
    - the 2,400 random rows 72,982 → 73,186 (+0.28 %);
    - the 44 boxes 21,458 → 2,134,281: three `Float` bubbles at about 192
      bits.
  - **SymJIT:** Ninja's rows +0.02 %, the random rows +0.06 %.
- **After merging ebddea2 (#31):**
  - The twelve boxes keep their errors on every route. MadGraph's 44 boxes
    keep their values bit for bit on native binary64, `DoubleFloat`, `Float`
    256, the expression backend and SymJIT.
  - Every other box of the sets above is bit-identical to ebddea2: of
    MadGraph's 35,315, only the 44 differ from it.
  - On ebddea2 the table's left-hand values are the same, except the complex
    box in binary64 (7.3e-8).
  - Full release suite: 74 test binaries, 334 passed, 4 failed, 8 ignored.
    That is ebddea2's 331 and the three new tests, and the four failures are
    identical to ebddea2's.
  - Native cost against ebddea2: Ninja's rows 103,957 → 104,223 (+0.26 %),
    the random rows 73,030 → 73,235 (+0.28 %).

## Four-mass boxes at a massive pair's pseudo-threshold (2026-11-27)

This follows the review of #30, its last section. At the pseudo-threshold
`p = (√mi - √mj)²` of two massive lines joined by the invariant `p`, their
r-function has the double root `r = 1`. With masses without exact square
roots, `k = (mi + mj - p) / (√mi √mj)` rounds to either side of 2. The root
then splits into `1 ± sqrt(rounding)`, real or on the unit circle.

In `box_four_masses_chart` this left the expression routes wrong in some
labellings: the binary64 expression backend, SymJIT and the interpreted
`Float`. Two slots are affected:
- the `p23` slot (`r24`, which must be real);
- the `p12` slot, whose `r13` the chart takes as real or on the unit circle by
  the sign of `k² - 4`.

`Float` also kept only about half its digits.

Worst error over the 24 labellings on 4499b48 → this change, relative to the
largest coefficient (lanes off by more than 1e-10 in parentheses). The 73
boxes have dyadic inputs and `mu² = 4`, with squared masses `a² m` for dyadic
`a` and `m` not a square. One or two pairs sit at their pseudo-thresholds, on
legs or channels, in the Euclidean and the physical region. Among them is the
review's `[1.0048828125, -52.609375, -2.984375, -35.5, -47.265625, 3.65625;
0.5126953125, 2.953125, 0.5126953125, 2.05078125]`.

| massive lines (boxes) | binary64 expression backend | SymJIT | interpreted `Float` 128 |
|---|---|---|---|
| four (33) | 32 (7) → 1.0e-13 | 32 (4) → 1.9e-13 | 130 (16) → 1.2e-19 |
| three, the massless line's legs off shell (24) | 1.5e-13, unchanged | 1.5e-13, unchanged | 6.5e-20, unchanged |
| two, adjacent or opposite (16) | 4.6e-15, unchanged | 4.8e-15, unchanged | 1.0e-20, unchanged |

- **Native binary64 (hand-written and generated, within 1.9e-13) and
  `DoubleFloat` (within 3.5e-29) keep their accuracy on every class.** Where
  a pair at its pseudo-threshold now takes the chart's `p12` slot with
  `k = 2` exactly, their bits move.
- **Native `Float` is unchanged too.** It evaluates the generated code, which is
  not regenerated (as for #25), and keeps about half its digits: up to 2.4e-17
  at 128 bits, 1.9e-36 at 256, 4.4e-75 at 512 and 2.7e-152 at 1024.
- **The interpreted `Float` comes out within 1.4e-35 on 28 of the 33 four-mass
  boxes.** In some labellings of the other five it keeps about half the digits,
  down to 1.2e-19, as on 4499b48.

Changes:
- **`box_finite_four_masses` forms the chart's six `k` itself
  (`chart_pair`) and passes them as parameters.** Formed again in the chart's
  body, `k24` did not always round as the selection's did.
- **`k` is 2 exactly at a pseudo-threshold and -2 at a threshold**, where the
  pair's Källén function vanishes exactly. -2 puts `r13` on the chart's
  threshold branch.
  - The test is `(mi - mj)² - 2 p (mi + mj) + p²`, whose terms are exact for
    binary64 inputs with short mantissas.
  - Unlike `(mi + mj - p)² - 4 mi mj`, it keeps a tiny `p`: equal masses with
    `p = 2^-114` (`tests/d0_tiny_invariant.rs`).
- **No chart order puts a pair at its pseudo-threshold in the `p23` slot.**
  The DNS fallback keeps the rounded `k`.
- **The `p12` slot takes such a pair.** With `k = 2` exactly, `r13 = 1` is
  both real and on the unit circle, and the chart is right there. In the
  first version of this change the pair was excluded from it as well. Two
  physical boxes from the review of #31 then had no chart order left:
  `[0.4306640625, 0.31640625, -13.5, -7.65625, 118.0, 62.546875;
  0.7119140625, 2.25, 0.87890625, 2.25]` and `[-7.015625, 0.25, 0.25,
  -14.046875, 43.75, 65.28125; 2.25, 1.0, 2.25, 1.0]`, `mu² = 4`, with
  exact-square masses and two adjacent legs at their pseudo-thresholds.
  `box_four_masses_dns` gave a real part about 1 off in 16 of their
  labellings, on native binary64, `DoubleFloat` and the expression routes.
  They are now right on every route in all 24 labellings, to 3.3e-14 in
  binary64.
- **The hand-written `boxes.rs` does the same.**
- **SymJIT's entry points** take four-mass points with a pair at an exact
  pseudo-threshold from the native kernels (`native::pseudo_threshold_d0`).
  The prebuilt asset predates the change.
- **The chart's definition shrinks** from 18.8 MB to 6.3 MB, and the shared
  definitions from 91.6 MB to 79.1 MB in total.

Not changed:
- **The three- and two-mass sectors and the contour box keep the rounded `k`.**
  - In the three- and two-mass sectors, exact `k` written out roughly tripled
    their definitions, past the budget of `tests/expression_construction.rs`.
  - In the contour box, Källén functions set to zero there broke regressions
    of `tests/d0_contour_regressions.rs` (up to 0.14 off) and
    `tests/d0_contour_thresholds.rs` (3.9e-9).
- **The native `Float` route** (above).

Checks:
- **`tests/d0_pseudo_thresholds.rs` (new)** checks eight of the four-mass
  boxes in all 24 labellings: six of the class and the two boxes of the
  review of #31.
  - Routes: native binary64 (hand-written and generated), the binary64
    expression backend, SymJIT, `DoubleFloat` and the interpreted `Float` 128,
    at 1e-12, 1e-26 and 1e-30.
  - On 4499b48 two of its three tests fail, in 64 lanes, up to 126 times
    their size off. With the first version of this change (the `p12` slot
    excluded) all three fail, in the 160 lanes of the review's two boxes, up
    to 0.97 off.
- **References:** the mean of the invariants at their pseudo-thresholds moved
  by `±2^-300` at 1024 bits, against `±2^-200` (within 1e-122 of the value).
  For the review's two boxes `±2^-400`, which agrees with `±2^-300` to
  1e-185. They are the review's values (the limit, COLLIER and a deformed
  contour) and main's.
- **`tests/d0_four_mass_orderings.rs`: images agree to 2e-30 instead of 1e-30.**
  - Its row 16 has a pair exactly at its threshold (`s23 = 4 m` with `m` not a
    square) and one at its pseudo-threshold (`p1 = 0` with equal masses).
  - At 128 bits the expression route now agrees with the 1024-bit value to
    1.2e-30 in every image, and two images agree with image 0 to 1.3e-30.
  - On 4499b48 the images agreed to 1e-30 by the rounding of `k`. The same
    rounding leaves two images 6.4 off in native `Float` at 1024 bits, on both
    revisions.
- **Bit for bit against 4499b48**, on native binary64, `DoubleFloat` and
  `Float` 256: identical on Ninja's 288 D0 rows, on #27's and #30's sets, on
  the soft boxes of #30, and on 100 random finite boxes with two, three and
  four massive lines. Also identical next to the class's pseudo-thresholds.
  All of these were checked in all 24 labellings.
- **SymJIT moves on 130 of Ninja's 288 rows**, by at most 1.7e-14. It now takes
  them from the native kernels: they have equal masses with exact square roots
  and a light-like leg between them.
- **The binary64 expression backend moves on four-mass boxes** by at most
  2.0e-13 off the class.
  - The exception is one random four-mass box (all invariants positive), which
    is labelling-dependent on every route on both revisions, 1024 bits
    included, as #29's boxes.
  - The labellings it gets wrong on the expression backend move.
- **Full release suite** with `generated-evaluators`: 72 test binaries, 331
  passed, 4 failed, 8 ignored. The four failures are the pre-existing ones, with
  output identical to 4499b48's.
- **Cost:** retired instructions per D0 call (`perf stat`, 12 passes minus 2,
  three repeats).
  - **Native binary64:** Ninja's 288 rows 103,896 → 103,957 (+0.06 %), 100
    random finite boxes +0.07 %, the class -0.06 %.
  - **SymJIT row by row:** +3.2 % on Ninja's rows and +5.4 % on the class,
    which now also take the native kernels; +0.01 % on the random boxes.

## Soft three-mass boxes at the pseudo-thresholds of the other massive pairs (2026-11-27)

Review remark 2 of #27. Sector 16 has two more r-functions over massive pairs:
`r23` and `r34`, for a neighbour of the soft line and the opposite line,
joined by a leg. At that pair's pseudo-threshold, for example `p1² = (m0 - m1)²`
with line 2 soft between lines 1 and 3, they have the same double root 1 as
`r24`. `box_three_masses_16` and `soft_box.rs` rounded them:
- `Float` kept only about half its digits, through its significance tracking;
- with all three pairs at their pseudo-thresholds, binary64 did too.

Worst error over the 24 labellings on e2ad346 → this change, relative to the
largest coefficient. The 66 boxes have dyadic inputs and `mu² = 4`, with line
2 soft. Their masses have no exact square roots, except in the last row. 10
boxes were chosen by hand, among them the review's
`[2.5048828125, 40.078125, 17.8125, -28.078125, 4.453125, 46.53125;
22.5439453125, 40.078125, 0, 17.8125]`; the other 56 are random.

| pairs at their pseudo-thresholds | boxes | binary64 (native, SymJIT) | `Float` 128 | `Float` 256 | `Float` 512 | `Float` 1024 | interpreted `Float` 128 |
|---|---|---|---|---|---|---|---|
| a neighbour and the opposite line | 30 | 4.5e-15 → 1.8e-15 | 5.2e-20 → 1.1e-37 | 8.8e-39 → 7.1e-76 | 2.6e-77 → 1.9e-153 | 8.6e-155 → 1.7e-184 | 6.1e-20 → 1.1e-37 |
| both such pairs | 9 | 1.0e-15 → 1.0e-15 | 1.7e-20 → 5.4e-38 | 1.2e-39 → 9.7e-77 | 2.1e-78 → 8.2e-154 | 3.4e-155 → 3.5e-185 | 1.7e-20 → 2.9e-38 |
| one such pair and the neighbours | 9 | 6.9e-16 → 6.2e-16 | 8.8e-20 → 1.7e-38 | unchanged, 3.5e-77 | 4.9e-78 → 7.1e-154 | 2.3e-155 → 9.4e-184 | 2.1e-21 → 1.7e-38 |
| all three pairs | 9 | 7.2e-9 → 4.2e-16 | 3.1e-20 → 1.1e-38 | 6.9e-41 → 3.9e-77 | unchanged, 1.9e-154 | 1.1e-157 → 2.4e-184 | 8.1e-20 → 5.9e-39 |
| one such pair, masses exact squares | 9 | 9.1e-16 → 3.7e-15 | 9.4e-38 → 3.5e-38 | 1.7e-76 → 4.7e-76 | 3.0e-153 → 1.9e-153 | unchanged, 1.0e-184 | 1.6e-37 → 1.4e-37 |

- The binary64 expression backend stays within 2.6e-15, and `DoubleFloat`
  within 3.5e-31, on both revisions.
- In the test's scaling (by 2.5e5), the box with all three pairs at their
  pseudo-thresholds was 0.4 off at 128 bits on e2ad346, in every labelling,
  on the expression routes (the evaluator built from the expressions, and the
  interpreted `Float`).
- With exact squares, `x = 2` is exact and the generated code was right
  already. These boxes now take `soft_box.rs` too, whose binary64 rounding
  differs.

Changes:
- `box_three_masses_16` takes `r = 1` exactly for each of its three pairs,
  with the same rule as for `r24`: the pair's Källén function vanishes
  exactly, and `x` is not negative (`pair_r`).
- `soft_box.rs` does the same. `soft_line` now accepts a soft three-mass box
  with any of the three pairs at its pseudo-threshold; the prefilter is
  unchanged.

Checks:
- `tests/d0_infrared_relabelling.rs` gains four boxes, scaled by 2.5e5:
  - each of the two pairs (the review's box, and lines 3 and 0);
  - lines 0 and 1 together with the neighbours;
  - all three pairs.

  They pass in all 24 labellings on every route. On e2ad346, two of the three
  tests fail, in 240 lanes, all of them in three of the new cases (`Float`
  128 through the generated code, the expressions and the callbacks, and the
  interpreted `Float`).
- References: the mean of the pair's invariant moved by `±2^-300` at 1024
  bits. It agrees with the mean of `±2^-200` to 2.2e-123 of the value. At the
  exact point, `Float` 1024 with the fix agrees with it to 1.4e-183. The
  review's box gives finite -1.9928878658971777e-3 and pole
  -1.4361002508087465e-3, the review's values to their 16 digits.
- COLLIER 1.2.9's COLI, as the mean of the invariant moved by `±1e-7`, agrees
  within 6.3e-15 on the 41 boxes compared whose neighbours are not at their
  pseudo-threshold. On the 16 whose neighbours are too, COLI is itself up to
  6e-7 off, since their double root stays in its input. It stopped with a
  fatal error (-10) on two of the 66 boxes.
- Bit for bit against e2ad346: the 288 D0 rows of
  `tests/data/ninja_master_rows.txt` and 2,880 soft boxes are identical on the
  native binary64, `DoubleFloat`, `Float` 256 and SymJIT routes. The boxes,
  each in all 24 labellings, are:
  - the test's seven cases before #27;
  - the three boxes of finding 1 in #25's review, and two of #26's points;
  - 100 random soft three-mass boxes (a fifth with `s12 = 0`, a tenth with
    `s23 = 0`);
  - the review's box moved by `±2^-20` to `±2^-46`.

  The binary64 expression backend moves by up to 2.4e-16 on 1,608 of the soft
  boxes, as for #27.
- Full release suite with `generated-evaluators`: 71 test binaries, 328
  passed, 4 failed, 8 ignored, the same pre-existing failures as on e2ad346
  with identical output.
- Cost: retired instructions per binary64 `NativeEvaluator` call (`perf stat`,
  12 passes minus 2, three repeats agreeing to one instruction):
  - Ninja's 288 D0 rows: 103,895 → 103,896;
  - 2,688 soft boxes outside the class (the sets above): 16,170 → 16,287
    (+0.7 %), from the two further Källén tests;
  - the class (66 boxes in 24 labellings): 13,492 → 6,234, since it now takes
    the hand-written sector.
- Next to a pseudo-threshold, where no exact test applies, the old behaviour
  remains.

## Soft three-mass boxes at the pseudo-threshold of the soft line's neighbours (2026-11-27)

Review finding 1 of #25: the two massive lines next to the soft line (lines 1
and 3 in the cases below, with line 2 soft) have equal masses, and their
channel vanishes. Then `x24 = (m1² + m3² - s23) / (m1 m3) = 2`, and
`r24 + 1/r24 = x24` has the double root `r24 = 1`. More generally, their
Källén function `(m1² + m3² - s23)² - 4 m1² m3²` vanishes at the
pseudo-threshold `s23 = (m1 - m3)²`. Rounding `x24` split the root into
`1 ± sqrt(rounding)`: a real pair or a complex-conjugate one, depending on the
sign of the rounded discriminant. Sector 16's divided differences
`dd(q24², 1)`, `dd(y1, y2)` and `dd(z1, z2)` then have merging arguments:
- binary64 lost half its digits where `near_difference` refuses the pair,
  for example `y1, y2` on both sides of the unit circle with phase -2;
- `Float` lost all of them through its significance tracking, which cuts the
  precision of the exactly cancelling real parts, and returned round dyadic
  values.

Worst error over the 24 labellings on a4b16f70, relative to the largest
coefficient (points with `mu² = 4`, unscaled entries of
`tests/d0_infrared_relabelling.rs`):

| box | binary64 | `DoubleFloat` | `Float` 128 / 256 / 512 / 1024 | interpreted `Float` 128 |
|---|---|---|---|---|
| equal neighbours, `s23 = 0`, physical | 1.8e-15 | exact | exact / 0.86 / 0.86 / 0.86 | 1.27 |
| the same, Euclidean | 1.1e-15 | 2.2e-16 | exact / 1.21 / 1.21 / exact | 0.37 |
| three equal masses, `s23 = 0` | 8.3e-9 | 7e-17 | exact | exact |
| `m1² = 4 m3²`, `s23 = m3²` | 2.0e-15 | 10.5 | 1.16 / 1.02 / 1.02 / 0.38 | 0.40 |
| equal neighbours, `s12 = s23 = 0` | 2.5e-16 | exact | exact / 0.096 / 0.096 / 0.096 | 0.20 |

Main returned NaN or unrelated values for the first three and the last before
#25, which exchanged their vanishing channels. The fourth has no vanishing
channel and is older than both. Fortran OneLOop 3.6 fails on all of them, and
COLLIER's COLI and DD stop with a fatal error (-10) at the double root.

- `box_three_masses_16` takes `r24 = 1` exactly when that Källén function
  vanishes exactly and `x24` is not negative (the pseudo-threshold, not the
  threshold `x24 = -2`). That is an exact test, as the sector tests are. For
  equal masses and a vanishing channel, both sides are `4 m⁴` with the same
  rounding, since the factors of 2 and 4 are exact. The sector is analytic
  in `x24` there, being symmetric in `r24 ↔ 1/r24`.
- `native/handwritten/soft_box.rs` does the same and now also takes these
  points when no channel vanishes. Its prefilter is exactly one massless line
  and an invariant on the shell of a massive line, which every soft
  three-mass box has in every labelling. The generated code and the SymJIT
  asset still split the root (not regenerated, as for #25).

Checks:
- `tests/d0_infrared_relabelling.rs` gains the five boxes, scaled by 2.5e5 to
  its `mu² = 1e6`. They pass in all 24 labellings on every route: binary64
  within 1e-12, `DoubleFloat` within 1e-26, `Float` at 128 and 256 bits and
  interpreted `Float` within 1e-29. On a4b16f70 all three tests fail, in
  1,140 lanes, all of them in the new cases.
- References: the mean of the channel moved by `±2^-100` at 1024 bits, where
  no exact test applies. `±2^-80` agrees to 2e-62 of the value, and the exact
  point with the fix to 2e-74. COLLIER's COLI, the mean of `±1e-7`, agrees to
  3e-11. The review's references agree to all their digits: its
  Feynman-parameter integral on the Euclidean box (18 digits) and its
  references on the others (16).
- Full release suite with `generated-evaluators`: 70 test binaries, 323
  passed, 4 failed, 8 ignored, the same pre-existing failures with identical
  output. Against a4b16f70, the 288 D0 rows of
  `tests/data/ninja_master_rows.txt` and the seven earlier cases of the test
  in all 24 labellings are bit-identical in binary64, `DoubleFloat`, `Float`
  256 and SymJIT. The binary64 expression backend moves within 1.8e-16 on the
  soft three-mass boxes, where the evaluator orders its arithmetic
  differently around the new branch.
- Cost: binary64 `NativeEvaluator`, 103,741 retired instructions per call on
  the Ninja rows against 103,738 (+0.003 %), and 12,995 against 12,870
  (+1.0 %) on the 168 soft boxes, from the prefilter and the relabelling.
- Next to the pseudo-threshold, where no exact test applies, the old
  behaviour remains. With three equal masses and `s23 = ±2^-40`, binary64 is
  up to 7e-10 off, while `DoubleFloat` and `Float` are exact, as on
  a4b16f70.

## Binary64 D0 next to a two-particle threshold (2026-11-27)

Two boxes of a TIRust seven-point integral with two onia at threshold (two
quark pairs of squared mass `M = 2.78515625` at `P/2` each, every momentum exact
in binary64) sit exactly on the threshold `p² = 4M` of two of their
propagators. Against 256 and 1024 bits:

| box | binary64 (native, expression, SymJIT) | `DoubleFloat` |
|---|---|---|
| `D0(4M, M, -43.02734375, -32.34375, 29.50390625, -57.265625; M, M, 0, 0; mu² = 4)`, generated code | 5.3e-9 on every route | 1.4e-32 |
| `D0(-3.203125, 4M, 4M, 15.859375, -12.875, 53.4375; 1, M, M, 1.47 M; mu² = 4)`, hand-written four masses | 4.0e-9, 3.4e-9, 3.4e-9 | 3.1e-32 |
| the same with the last mass `M` (two thresholds) | 1.7e-8 | 3.2e-32 |

In TIRust these errors reached the result through a denominator identity next
to the other onium's threshold: binary64 lanes of the heptagon up to 6.4e-3 off
at rank 2, through MadGraph's bridge options too.

The sector formulas take the masses' square roots: `k = a / (√m_i √m_j)` with
`a = m_i + m_j - p` (squared masses) and `√(k² - 4)`, or the contour's edge
discriminants. For masses without exact square roots `k` is `-2 (1 ± u)` at the
threshold, and `√(k² - 4)` about `√(8u)` instead of zero. Next to a threshold
the binary64 kernels lose about `u |a| / √|λ|` (`λ = a² - 4 m_i m_j`, the
Källén function), and the three-mass sectors about `u a² / |λ|`. A scan of 659
boxes in 11 mass patterns with one invariant on or next to a threshold (real
masses with exact square roots, relative distances 0 to 5e-5) found binary64 up
to 3.0e-10 off in the two- and four-mass sectors and 2.2e-9 in the three-mass
ones, `DoubleFloat` within 2e-25. At pseudo-thresholds (`a > 0`) binary64 stays
within 2.4e-13: they are not singular on the physical sheet.

The fix: binary64 D0 points with `Re a < 0` and `|λ| < 2^-12 |a|²` for a pair of
massive propagators (an invariant within about 6e-5 of their threshold,
relatively) take the native `DoubleFloat` kernels and are rounded once
(`native::d0_next_to_threshold`). This holds on the native route (both kernel
selections), at the SymJIT entry points (`ScalarEvaluator::evaluate` and
`evaluate_batch`) and on the binary64 expression route. Every other point,
pseudo-thresholds among them (such as equal masses next to a vanishing leg), is
evaluated as before. A root-cause fix would form the r-functions'
discriminants from `λ`, as the contour's edge polynomials already do at a
pseudo-threshold beside a massless line (`tests/d0_contour_thresholds.rs`). The
generated code would then have to be regenerated, which under the current
Symbolica pin changes every family.

Checks:
- `tests/d0_normal_thresholds.rs`: the two boxes at their thresholds and
  1e-15, 1e-12, 1e-9 and 1e-6 away on both sides, the box with two
  thresholds, and two three-mass boxes 3.2e-9 and 4.2e-9 above a channel's
  threshold (binary64 1.5e-11 and 2.2e-9 off before): on every binary64 route
  within 1e-15 of 256 bits. Equal masses next to a vanishing leg keep their
  binary64 kernels and stay within 1e-13. On a4b16f7 three of the four tests
  fail.
- `native::threshold_tests`: the point test keeps pseudo-thresholds, massless
  members, points 1e-4 away and masses with a width.
- Full release suite with `generated-evaluators`: 72 binaries, 328 passed,
  4 failed, 8 ignored. The four failures are the pre-existing ones of the
  entry below, with failure output identical to a4b16f7's.
- Cost: binary64 `NativeEvaluator` over the 288 D0 rows of
  `tests/data/ninja_master_rows.txt` (none of them next to a threshold),
  103,886 retired instructions per call against 103,642 on a4b16f7 (+0.24 %,
  the point test). A point next to a threshold costs a `DoubleFloat`
  evaluation: the two onia boxes take 40 µs per call instead of 3.1 µs.

## Soft three-mass boxes with a light-like channel (2026-11-26)

A unit-power box of a TIRust hexagon (huashengshao/TIRust#81) has line 2
massless and soft between the massive lines 1 and 3 (`p2² = m1²`,
`p3² = m3²`), and its channel to the massive line 0 light-like (`s12 = 0`).
`D0(-1.140625, 2.328125, 24.25, 15.28125, 0, -5.890625; 6, 2.328125, 0, 24.25; mu² = 4)`
had no reliable value on any route:

| route | finite part, 1/eps |
|---|---|
| binary64, `DoubleFloat`; `Float` at 256, 384, 1024 bits | NaN, 0 |
| `Float` at 512 / 640 / 768 / 1536 / 2048 bits | 32 - 1.5i / -1152 - 24i / 512 - 7i / -3072 - 24i / -1024 - 12i; 0 |
| OneLOop 3.6, double / quadruple precision | 0.621 - 0.163i / 1.125 - 0.0915i; 0 |
| the limit `s12 → 0` (512 bits), COLLIER 1.2.9 COLI at `s12 = 0` | -1.0694335719761088e-2, -8.1364262582436461e-3 |

Every labelling with both on-shell pairs on the legs has the vanishing
channel, and d0 exchanges its channels before the mass-sector dispatch, which
puts one pair on a channel. There the sector test (`p1² = m2²` and
`p4² = m4²` in the canonical labelling) fails, and the finite three-mass
formula runs on a soft-divergent box. The relabelling of
`crate::labelling` did not apply, because the input's own labelling holds no
on-shell pair on a channel.

- `box_series` keeps the labelling of a soft three-mass box, and the
  hand-written `hard_kinematics` does too. Sector 16 is regular at a
  vanishing channel, which enters only as `m3 - s12` with a massive `m3`.
- `crate::labelling` relabels into such a box even when one of its channels
  vanishes. Points that put a pair on a channel now reach it from every
  labelling.
- The generated code and the SymJIT asset were not regenerated: under the
  current Symbolica pin the generator's output changes every family.
  `native/handwritten/soft_box.rs` transcribes `box_three_masses_16` for every
  carrier, and the native D0 dispatch and the SymJIT entry points take it for
  these points (NATIVE_BACKEND.md). A full regeneration would make that
  path redundant.

Checks:
- `tests/d0_infrared_relabelling.rs` gains the case, scaled by 1e4 to its
  `mu² = 1e6`. It passes in all 24 labellings on every route: hand-written,
  generated, expression, SymJIT and callbacks in binary64 within 1e-12,
  `DoubleFloat` within 1e-26, `Float` at 128 and 256 bits and interpreted
  `Float` within 1e-29.
- The reference is the mean of `s12 = ±1e-21` at 512 bits (no exchange
  there; the `s12²` term is below 1e-50 of the value). COLLIER's COLI agrees
  to 1e-15. Its DD branch stops with a fatal error (-10) on this box.
- Full release suite with `generated-evaluators`: 71 binaries, 323 passed,
  4 failed, 8 ignored. The four failures are the pre-existing ones
  (`c0_coincident_roots`, two `d0_contour_regressions`,
  `permutation_regressions`' expression and SymJIT test), with output
  identical to the run before this change.
- Cost: binary64 `NativeEvaluator` over the 288 D0 rows of
  `tests/data/ninja_master_rows.txt`, 103,738 retired instructions per call
  against 103,629 on a8a32cc (+0.11 %, the point test), with identical values.

## C0 at a vanishing Källén function on the arbitrary-precision routes (2026-11-07)

`NativeEvaluator<Float>` returned `C0(0, p, p; m, 0, 0) = -5.871` with all 512
bits tracked for `-[(1+a) ln(1+a) - a ln a]/(-p) = -4.928` (`p = -0.2128`,
`m = 0.3607`, `a = -p/m`). At `λ(p1, p2, p3) = 0` the one-mass sector's roots
split by the rounding of its discriminant `b² - 4ac = λ/(|m|² m)`, and its
divided differences are formed from that noise: on main the class was wrong at
128 to 1024 bits in nearly every row and order, mostly with 1 to 9 tracked
bits, in some with all of them (numerica keeps the tracked precision of a
computed factor of exactly `±1` and of `log` next to one). The interpreted
expressions, which NinjaRS's `SymbolicaMasters<Float>` evaluates for its
arbitrary-precision scalar masters, had the same defect (`-4.616` with 256
tracked bits at the same point). Zero-invariant triangles with the massless line
between two masses were wrong by up to 1e154 (on every route), and the massless
triangle at `λ = 0` was NaN in two of its orders. Where the modified Cayley
matrix `Y_ij = m_i + m_j - p_ij` is singular as well (two identical
propagators, `m_i = m_j` with `p_ij = 0`, e.g. `C0(0, p, p; m, m, 0) =
ln(1 - p/m)/p`; rank-two and rank-one `Y`; the soft, collinear and
soft-collinear triangles at `λ = 0`) the arbitrary-precision routes returned 0
(binary64 and double-double too for `C0(0, p, p; m, m, 0)`), values with a few
tracked bits, or (native `Float` at 128 bits, the soft triangle at a
pseudo-threshold) a value wrong by 1e-20 with all bits tracked.

Native `Float` and the expressions now reduce a triangle at `λ = 0` exactly to
bubbles, or, where `Y` is singular, to mass derivatives of bubbles in
dimensional regularisation with the exact pole (`native/gram.rs`,
`triangle::with_gram_reduction`, NATIVE_BACKEND.md), and native `Float`'s
massless triangle (trif0) takes the hand-written kernel of the next section
(the generated direct forms kept up to 60 bits fewer than they tracked next to
light-like legs). Native binary64 and double-double are unchanged. Open:

- Native binary64 and double-double keep their kernels at `λ = 0`: the
  zero-invariant reflections and the massless NaN above, two identical
  propagators with a massless third line (`C0(0, p, p; m, m, 0)` is 0), and
  double-double keeps only binary64 accuracy (about 1e-16) on the one-mass
  rows; `set_gram_reduction(true)` gives 1e-13 and 1e-29 on every row of
  `tests/c0_gram_singular.txt` (validation only; enabling it by default moves
  values only where they were wrong).
- Not reduced, left to the sector code: a singular `Y` where every choice of
  the derivative needs a bubble at its threshold (`λ(p_jk, m_j, m_k) = 0` with
  the double root inside the Feynman interval, e.g. the soft triangle at
  threshold, whose Coulomb singularity is a pole in the velocity), and three
  equal masses at vanishing invariants.
- Next to `λ = 0` (`|λ|/s² = 2^-2k`) the one-mass sector still loses about
  `2k` bits on every arbitrary-precision route. Native `Float` tracked them in
  the survey of lit-olm-ap; the interpreted expressions not always (`k = 100`
  at 128 bits: 69 tracked bits, wrong by 2e-2, as on main): numerica keeps the
  tracked precision of a computed factor of exactly `±1` and of `log` next to
  one, which only numerica can fix. Points from binary64 kinematics stay
  further away (`|λ|/s² ≥ 1e-10` in pyAmpliCol's fixtures).
- Native `Float` trif0 next to nearly equal invariants (relative gap `g`)
  still claims up to about 5 bits beyond numerica's 8-bit slack (the generated
  forms: up to 32; `tests/c0_massless_orders.rs` bounds it by `1/(256 g²)`).
- The generated code and the SymJIT asset were not regenerated; regenerating
  them gives binary64 and double-double the expressions' reduction.

## Massless finite triangle and the argument order (2026-11-06)

C0 with three massless propagators and three nonzero invariants (OneLOop
`trif0`) depended on the argument order next to light-like legs: with two
binary64-rounded light-like legs, double-double and binary64 were off by up
to the whole value in some orders. Fixed in the expression
(`triangle::triangle_finite_massless`) and in a new hand-written binary64 and
double-double kernel (`native::handwritten::triangle::massless`); checked by
`tests/c0_massless_orders.rs` on every route but SymJIT. Open:

- `src/native/generated_c0.rs` and `assets/evaluators/c0.bin` were not
  regenerated: SymJIT, native `Float` and `set_handwritten(false)` keep the
  direct forms of this sector (see NATIVE_BACKEND.md).
- Residual conditioning: at a relative gap `g` between the two largest
  invariants the representation's terms grow like `1/g` and cancel; the
  error is up to a few `1e-15/g` in binary64 and `3e-31/g` in double-double,
  in every order (2.4e-11 at `g = 1e-4`; main's generated code had the same
  in the orders without the small invariant first). An expansion in the gap
  would remove it.
- At exactly `λ = 0` with `p2 = p3` (coincident roots on a winding sheet,
  e.g. `p = (-6, -1.5, -1.5)`) the sector returns NaN on every route, as
  before; the other orders of the same point are right. (Native `Float` and
  the interpreted expressions are right since 2026-11-07, the previous section.)
- C0 at `p = (0, 0, 0)` with one massless propagator (the vacuum triangle,
  `-(ln m1 - ln m3)/(m1 - m3)`) is wrong on every route, as before. (Native
  `Float` and the interpreted expressions are right since 2026-11-07.)

## Adversarial sweeps and the remaining tail (landed 2026-10-21)

`claude/olm-final-3` (3a322d0, the next section) lands on main as it
stands, by the user's decision of 2026-10-21; the tail below is open work,
not a list of accepted exceptions. Its two verifiers (verify-olm-sweep2 and
verify-olm-gates2) ran it on three adversarial sweeps, two of them generated
after the fixes, and on per-row comparisons of the oracle sweeps. Against
09b2c74 each sweep has far fewer wrong and non-finite D0 values, but each
also has rows that 3a322d0 gets wrong where 09b2c74 was right or NaN. The
guarantees of the sections below (NaN where binary64 cannot resolve a
chart, every route taking the same chart, no silent entry outside J and J*,
nothing else worse) were measured on the sets those sections name and hold
there only.

**Sweeps.** All three are weighted to exact and near vanishing Gram
determinants and to collinear, threshold, corner and near-shell boxes, and
all three hold soft boxes in all 24 relabellings. The references are
COLLIER 1.2.9 in quadruple precision: COLI where its DD branch agrees to
1e-13, else COLI where the four 256-bit values of both builds (native and
interpreted) agree to 1e-30 and COLI agrees with them to 1e-13; other rows
have no reference.
- **fs**: the next section's sweep (seed 20261021, 36,840 rows, 36,690
  referenced).
- **ns**: verify-olm-sweep2's generator `gen2.py` (seed 5150721, 42,560
  rows, 41,584 referenced). 4,000 random boxes over the 81 mass patterns
  (widths 1e-14 to 0.7 of Re m²); 5,000 with the Gram determinant solved
  for one invariant (1e-4 to 1e-18 relative, or an exact root); 3,000 with
  dyadic momenta in a plane (Gram determinant exactly 0, lightlike or
  massive legs, masses on the legs' shells, an optional dyadic transverse
  kick of 2^-2 to 2^-30); 2,000 physical 2 → 2 boxes at small angles (sin²θ
  from 1e-2 to 1e-16, and θ = 0 or π); 2,000 each of collinear, threshold
  and pseudo-threshold, and corner boxes (zero legs at massive corners);
  1,500 each with small or zero channels and with near-shell legs and
  complex masses; 450 boxes (10,800 rows) and 240 soft boxes (5,760 rows) in
  all 24 relabellings; 3,000 C0. 10% of the rows are scaled by an exact
  power of two.
- **ns2**: the same generator at half the counts (seed 9081726, 21,280
  rows, 20,845 referenced).

**Counts**, route entries 09b2c74 → 3a322d0, with the definitions of
verify-olm-sweep2's `tools/an2.py` and `tools/classify2.py`:
- *wrong*: a referenced row with an error above 1e-6 or a non-finite value
  (`an2.py`'s bad6);
- *finite and wrong*: the finite part of those, the silently wrong values
  that NinjaRS's non-finite detection cannot catch;
- *non-finite*: the referenced non-finite rows, so that wrong = finite and
  wrong + non-finite;
- *non-finite, all rows*: referenced or not (`an2.py`'s nan_b and nan_c).
  bad6 minus these mixes two row sets and undercounts the finite part (ns hw
  now: 226 instead of 322);
- *healed*: non-finite at 09b2c74, within 1e-6 now;
- *>10x worse*: more than ten times 09b2c74's error and above 1e-12, a
  non-finite value counting as infinitely wrong (in parentheses, the
  non-finite ones);
- *new silent*: finite and wrong by more than 1e-6 where 09b2c74 was within
  1e-6 or non-finite (in parentheses, those outside classes J and J*;
  kappa_1ulp from both builds at 512 bits and COLLIER, `tools/kappa3.py`).

Routes: hw, gen, expr, jit and dd as in the sections below; nat128, int128,
nat256 and int256 are native and interpreted `Float` at 128 and 256 bits.

fs (36,840 rows):

| route | wrong | finite and wrong | non-finite | non-finite, all rows | healed | >10x worse | new silent |
|---|---|---|---|---|---|---|---|
| hw | 3,979 → 236 | 1,400 → 195 | 2,579 → 41 | 2,611 → 54 | 2,545 | 15 (7) | 0 (0) |
| gen | 3,984 → 250 | 1,354 → 187 | 2,630 → 63 | 2,662 → 76 | 2,574 | 15 (7) | 1 (0) |
| expr | 3,955 → 248 | 1,363 → 192 | 2,592 → 56 | 2,623 → 68 | 2,541 | 12 (5) | 1 (0) |
| jit | 3,965 → 239 | 1,397 → 195 | 2,568 → 44 | 2,600 → 57 | 2,531 | 12 (7) | 0 (0) |
| dd | 3,362 → 2 | 1,158 → 1 | 2,204 → 1 | 2,235 → 12 | 2,204 | 1 (1) | 0 (0) |
| nat128 | 3,402 → 2 | 958 → 1 | 2,444 → 1 | 2,476 → 14 | 2,444 | 3 (1) | 0 (0) |
| int128 | 3,400 → 2 | 936 → 1 | 2,464 → 1 | 2,496 → 14 | 2,464 | 1 (1) | 0 (0) |
| nat256 | 3,360 → 1 | 952 → 0 | 2,408 → 1 | 2,441 → 13 | 2,408 | 1 (1) | 0 (0) |
| int256 | 3,360 → 1 | 988 → 0 | 2,372 → 1 | 2,405 → 14 | 2,372 | 1 (1) | 0 (0) |

ns (42,560 rows):

| route | wrong | finite and wrong | non-finite | non-finite, all rows | healed | >10x worse | new silent |
|---|---|---|---|---|---|---|---|
| hw | 5,333 → 627 | 2,062 → 322 | 3,271 → 305 | 3,455 → 401 | 3,038 | 142 (80) | 11 (9) |
| gen | 5,403 → 723 | 2,069 → 325 | 3,334 → 398 | 3,522 → 497 | 3,038 | 172 (108) | 13 (10) |
| expr | 5,429 → 733 | 2,066 → 319 | 3,363 → 414 | 3,551 → 513 | 3,048 | 159 (105) | 13 (9) |
| jit | 5,264 → 746 | 2,076 → 351 | 3,188 → 395 | 3,365 → 497 | 2,885 | 162 (96) | 12 (9) |
| dd | 3,654 → 33 | 1,410 → 4 | 2,244 → 29 | 2,393 → 126 | 2,215 | 1 (0) | 0 (0) |
| nat128 | 4,149 → 280 | 1,529 → 250 | 2,620 → 30 | 2,815 → 126 | 2,524 | 34 (1) | 74 (73) |
| int128 | 4,150 → 304 | 1,520 → 274 | 2,630 → 30 | 2,818 → 126 | 2,534 | 10 (1) | 98 (97) |
| nat256 | 3,911 → 206 | 1,222 → 177 | 2,689 → 29 | 2,876 → 126 | 2,604 | 3 (0) | 57 (57) |
| int256 | 3,913 → 208 | 1,287 → 179 | 2,626 → 29 | 2,809 → 126 | 2,537 | 16 (0) | 60 (60) |

ns2 (21,280 rows):

| route | wrong | finite and wrong | non-finite | non-finite, all rows | healed | >10x worse | new silent |
|---|---|---|---|---|---|---|---|
| hw | 2,711 → 367 | 1,156 → 180 | 1,555 → 187 | 1,640 → 231 | 1,425 | 95 (60) | 3 (3) |
| gen | 2,761 → 388 | 1,112 → 179 | 1,649 → 209 | 1,732 → 253 | 1,501 | 75 (66) | 5 (3) |
| expr | 2,781 → 384 | 1,155 → 177 | 1,626 → 207 | 1,709 → 251 | 1,478 | 73 (63) | 4 (3) |
| jit | 2,692 → 391 | 1,167 → 176 | 1,525 → 215 | 1,606 → 264 | 1,376 | 106 (68) | 2 (2) |
| dd | 1,894 → 34 | 753 → 16 | 1,141 → 18 | 1,220 → 63 | 1,123 | 0 (0) | 0 (0) |
| nat128 | 2,195 → 185 | 818 → 166 | 1,377 → 19 | 1,471 → 64 | 1,343 | 22 (0) | 28 (28) |
| int128 | 2,194 → 186 | 903 → 167 | 1,291 → 19 | 1,379 → 64 | 1,259 | 41 (0) | 27 (27) |
| nat256 | 2,030 → 99 | 659 → 79 | 1,371 → 20 | 1,458 → 65 | 1,308 | 0 (0) | 43 (43) |
| int256 | 2,030 → 99 | 683 → 79 | 1,347 → 20 | 1,435 → 65 | 1,284 | 0 (0) | 43 (43) |

- **Totals.** Over the three sweeps (99,119 referenced rows per route), the
  binary64 routes hw/gen/expr/jit go from 18,377 finite and wrong route
  entries to 2,798 (6.6 times fewer; 6.4 to 6.7 per route), and from 31,076
  non-finite entries (all rows) to 3,162 (9.8 times fewer). DoubleFloat goes
  from 3,321 finite and wrong entries to 21.
- **Most of that is the soft boxes.** The 14,400 referenced soft-box
  relabellings (each sweep's soft family; the relabelling of d880be8) were
  finite and wrong in 11,936 and non-finite in 21,824 binary64 route entries
  at 09b2c74, and none is wrong now on any route. On the other 84,719
  referenced rows per route:
  - binary64 (hw/gen/expr/jit): finite and wrong 6,441 → 2,798 (2.3 times
    fewer), non-finite 8,056 → 2,534 (3.2 times fewer);
  - DoubleFloat: finite and wrong 197 → 21, non-finite 273 → 48;
  - `Float` (native/interpreted): finite and wrong 873/871 → 417/442 at 128
    bits and 413/414 → 256/258 at 256 bits; non-finite 433 to 449 → 50 per
    route.
- **Against 59b96e5**, the previous candidate, on ns and ns2: 25 and 4
  binary64 route entries are more than ten times worse, none newly NaN. 23
  of them are at most three times 09b2c74's error, 59b96e5's gains given
  back (ns 7482 at 1.2e-11 to 3.1e-11 and ns 8083 at 6.9e-6 to
  4.5e-5, as at 09b2c74, against 2e-14 and 3e-8 to 7e-8 at 59b96e5). The
  others are ns 5527 (interpreted 2.3e-10), 8867 (SymJIT 4.0e-8), 20588
  (4.3e-12 to 4.6e-12) and ns2 1613 (SymJIT 1.0e-12), and ns 11857 at 256
  bits (below). 17 binary64 entries are silent against 59b96e5: ns 14935
  interpreted and SymJIT (below), and ns 8083 (4 routes), 8587 (4), 12164
  (hand-written, generated), 20189 (interpreted, SymJIT), ns2 6343
  (interpreted) and 8172 (generated, interpreted), which are no worse than
  09b2c74; 10 of these were NaN at 59b96e5 (ns 8587, 12164, 20189, ns2
  8172).

### The remaining tail

- **New silent binary64 boxes on ns and ns2.** 18 rows of ns (37 route
  entries) and 3 of ns2 (11 entries) are finite and wrong by more than 1e-6
  where 09b2c74 was within 1e-6 or NaN, outside classes J and J*. Each
  reproduces in a fresh single-row process, and 13 of the 18 ns boxes are
  silent in all 24 of their relabellings on at least one route. DoubleFloat
  is within 3e-14 on all 21.
  - 7 ns boxes (5313, 5856, 6303, 7507, 16250, 20047, 22586) and all 3 ns2
    boxes were NaN at 09b2c74 on the silent route and are now finite and
    wrong, by up to 0.358. This is the class of the 26 v1 boxes of the
    2026-10-20 section: NinjaRS rescued them at 09b2c74 and cannot now.
  - 8 ns boxes are more than ten times worse, by up to 5.1e-4.
  - 5 ns boxes cross 1e-6 by less than ten times. Some boxes fall into two
    of these groups on different routes.

  Origin: the first of the builds dbb2217, e72b404, 9f663c5, a5da789,
  9a898ee, 14dd171, 66d84ec, f2adce4, 59b96e5 and 3a322d0 that has the
  entry. Builds before the 9a898ee regeneration have stale generated code
  and SymJIT asset, so their generated and SymJIT entries first appear at
  9a898ee.
  - The second contour (e72b404) and its regeneration (9a898ee): ns 5313,
    5856, 6303, 7507, 11223, 14680, 16250 and 22586. ns2 7571, 7649 and
    9343 were already finite at f2adce4 and are probably of this kind (no
    per-commit builds ran on ns2).
  - 14dd171 and f2adce4: ns 19844.
  - The chart tests of the 59b96e5 round: ns 5420, 7856, 16607, 17226,
    17241, 20047, 21773 and 22195.
  - This round's 356c86e, ecdd288 and 4728b58: ns 14935.

  By entry: e72b404 8, 9a898ee 9, 14dd171 1, f2adce4 1, 59b96e5 16,
  3a322d0 2. Examples (now / 09b2c74, kappa_1ulp in parentheses):
  - **ns 21773** (0RCR, collinear, near-shell, `|Gram|` about 1e-12), in 24
    of 24 relabellings: hand-written and generated 6.92e-5, interpreted
    2.87e-4, SymJIT 5.06e-4 / 4.2e-11 to 6.9e-11 (6.4e-14): `4 1.0
    7.028187065255957e-07 0.0 0.005302184441384347 1.633183661366993
    -174.06094317827635 175.69938044725544 0.0 0.0 0.04290512570476754 0.0
    0.005302184441272015 -2.1268222108600294e-10 1.6331836613681863 0.0`.
  - **ns 7507** (CR0R, Gram determinant solved exactly), in 24 of 24: every
    route 0.357 to 0.358 / NaN (6.0e-5): `4 1.0 186.7538095418956
    0.01695021310312886 0.0 -292.8378454800183 0.2351432365626144
    0.04358616202006642 0.2351432365626144 -1.001675471196281e-12
    0.016950213103128213 0.0 0.0 0.0 0.08879095923422525 0.0`.
  - **ns 6303** (0RCC), where the routes decide differently: hand-written
    8.73e-2 and SymJIT 9.73e-2, generated and interpreted 4.4e-10 / NaN on
    every route (2.2e-12): `4 0.5568416628511574 0.0 133.25721355123596
    133.25721355123596 133.25703827366746 -4.7832653970227776e-09
    -19933864.53703898 0.0 0.0 0.6007759241424445 0.0 133.25721355123596
    -1.5260843810449647e-08 133.25721355123596 -1.5260843810449647e-08`.
  - **ns 14935** (CCC0, collinear, Gram determinant solved exactly):
    interpreted 2.89e-6 / 4.05e-7 and SymJIT 5.95e-6 / 6.77e-7 (4.2e-15).
    59b96e5 had 09b2c74's values, and 3a322d0 brings back f2adce4's
    6.0e-6: `4 1.0 1.1500838214184512e-15 -2.369487656671137e-11
    -0.2556607748249167 0.09128878098416279 -7.380219408034656e-13
    0.09127140052919261 0.09128878098511474 -0.00027842117540001325
    0.09128878098511474 -0.00027842117540001325 0.8876719139258283
    -2.8381702426911448e-14 0.0 0.0`.
  - **ns2 9343** (0RRR, corner): every route 1.5e-5 to 5.7e-5 / NaN
    (f2adce4 3e2 to 2.1e3; 1.5e-16): `4 1.0 0.021324439102008253
    -7.637400764437557e-07 0.0 -0.31679140864312216 -154.3957808427037
    -1.672312005173147e-09 0.0 0.0 0.021324439102008253 0.0
    0.021324439102008253 0.0 0.021324439102008253 0.0`.
- **Silent `Float` rows.** ns has 126 rows (287 entries: nat128 73, int128
  97, nat256 57, int256 60) on 77 distinct boxes. 67 of those boxes have
  dyadic momenta in a plane, so their Gram determinant vanishes exactly; the
  other rows are mostly relabellings of such boxes. ns2 has 69 rows (141
  entries).
  - Of ns's 287 entries, 250 were NaN at 09b2c74, 10 are more than ten
    times worse and 27 cross 1e-6.
  - 244 track 1 to 4 bits, 11 track 5 to 20 and 28 track 21 to 60; the 4
    entries of ns 9210 (below) track 125 to 254. numerica's tracked
    precision flags most of them, but NinjaRS's `SymbolicaMasters` does not
    check it.
  - Binary64 is right at 3a322d0 on most of these rows.
  - By first build (entries): e72b404 82, 9a898ee 86, 14dd171 32, f2adce4
    79, 59b96e5 4, 3a322d0 2, and dbb2217 and a5da789 1 each.
  - In all 24 relabellings of these boxes, 1,103, 1,707, 862 and 910
    entries are silent (nat128, int128, nat256, int256).

  Examples:
  - **ns 9210** (CCC0: three equal complex masses, lightlike `p3`, exactly
    planar) is wrong by 4.46 at 128 and 256 bits, native and interpreted,
    at 125/126 and 253/254 tracked bits, so it is silent under numerica's
    tracking too. 09b2c74 is NaN, f2adce4 gives the same as now, 512 and
    1024 bits are right, and every binary64 route is right at both builds:
    `4 1.0 -285.2138671875 13.123821258544922 0.0 -780.9905891418457
    -340.4909248352051 -104.8216438293457 6.957667603777042
    -4.856459427327334 6.957667603777042 -4.856459427327334
    6.957667603777042 -4.856459427327334 0.0 0.0`.
  - **ns 11924**: 1.9e6 at 256 bits (1 tracked bit) and 5.8e4 to 1.2e5 at
    128 bits / NaN, the same since f2adce4: `4 1.0 33.81325435638428
    -31240.353622436523 34.98277282714844 -35793.02247714996
    -32014.49529361725 -34824.33947753906 33.81325435638428
    -2.3828418255129664e-05 264.13610827557284 -0.02144427586113098 0.0 0.0
    264.13610827557284 -0.02144427586113098`.
  - **ns 11857**, from this round: 7.99e2 (native) and 7.94e2 (interpreted)
    at 256 bits, at 1 to 2 tracked bits / NaN; 59b96e5 was right (2.5e-16),
    as are 128 bits and every binary64 route: `4 0.00390625
    34.35824579000473 -29.8271062374115 0.0 0.5082151293754578
    0.2645418047904968 -88.81898474693298 0.0 0.0 1.97227437591852e-05
    -8.531542965385371e-15 4.155059391982788e-05 0.0 0.5082151293754578
    0.0`.
- **Non-silent regressions**, rows with route entries in parentheses:
  - REG: finite, more than ten times worse, within 1e-6;
  - REG-NaN: non-finite where 09b2c74 was within 1e-6;
  - BOTHBAD: finite and more than ten times worse where 09b2c74 was also
    wrong by more than 1e-6;
  - F: the same at `Float` 128 and 256 bits.

  | sweep | REG | REG-NaN | BOTHBAD | F:REG | F:BOTHBAD |
  |---|---|---|---|---|---|
  | fs | 10 (20) | 2 (5) | 0 | 2 (2) | 0 |
  | ns | 75 (186) | 65 (147) | 2 (2) | 28 (28) | 23 (23) |
  | ns2 | 63 (80) | 21 (41) | 1 (1) | 1 (1) | 33 (34) |

  fs's rows are those of the next section. ns's largest REG entry is
  8.35e-7 and its largest F:REG 5.9e-8; ns2's largest REG is 2.03e-7.

  First builds on ns:
  - REG: 9a898ee 74, dbb2217 46, 14dd171 21, f2adce4 16, 59b96e5 15,
    a5da789 7, 3a322d0 7;
  - REG-NaN: all 147 from the chart tests of the 59b96e5 round;
  - F:REG: 26 first at f2adce4 (after 66d84ec), 1 each at 14dd171 and
    dbb2217;
  - F:BOTHBAD: all 23 at dbb2217.

  Examples (now / 09b2c74):
  - **ns 6273** (59b96e5 round), every route 8.35e-7 / 3.6e-11 to 1.0e-10:
    `4 4194304.0 0.0 51525.63709926937 3163891072.5370736
    0.012322961879810104 3164288313.0604987 -397135.87170897477
    8279958.433742482 0.0 51525.63709926937 -4.363003471207825
    30678043.29808802 -1122.059896503505 8279958.433742482 0.0`.
  - **ns 18263** (59b96e5 round), every route 3.6e-8 to 1.1e-7 / 2.7e-14 to
    4.0e-14: `4 954.2341360765037 5.329036581011877 200.5763636964664 0.0
    5.333225737525935 255359.56520901964 -6.149803574401711e-14
    5.333225737525935 -6.3243865323895084e-09 0.0 0.0 200.55286277477904
    -0.10090954856671604 0.006586013687906813 0.0`.
  - **ns 13231**, a physical 2 → 2 box at sin²θ = 1e-13: NaN on every route
    / 6e-16 to 1.9e-15: `4 1.0 7.698400845381409 21.164391455333107 0.0
    281.31618854147325 514.3399699486017 -208.2194430249316 0.0 0.0
    7.698400845381409 -1.4741450958737954e-09 0.11831516768675966 0.0
    281.31618854147325 0.0`.
  - **ns 7106**: 2.7e-7 to 5.3e-7 / 1.4e-13 to 2.2e-12 (14dd171, f2adce4).
  - **ns 4204**: NaN on every route / 1.3e-7 to 2.5e-7.
  - **ns2 12820 to 12843** (all 24 relabellings of one box, `|Gram|` 1e-18): hand-written
    2.03e-7 / 1.6e-8, NaN at 59b96e5 (this round).
  - **ns 9891** (BOTHBAD): DoubleFloat -3.6e5, 1.97e11 relative, / 1.99. It
    first appears at f2adce4, after 66d84ec (the pin or fdf587a): `4 1.0
    -885.0625 38.89522933959961 -9383.1494140625 -9034.041904449463
    161.2550926208496 -6228.628330230713 0.02100362395958677
    -2.058012039370844e-08 0.048435620427935505 0.0 0.0 0.0
    0.048435620427935505 0.0`.

  Every entry of ns and ns2, with its input, is in verify-olm-sweep2's
  `out/regressions_new_sweeps.tsv` (1,019 entries; the silent rows' inputs
  are in `out/silent64.inputs` and `out/silentF.inputs`). These files are
  in the session's verification scratch, not in the repository.
- **`Float` boxes of the oracle sweeps from the Symbolica pin (F1).**
  verify-olm-gates2 captured every row of `tests/oracle_sweep.py` for seeds
  1 to 8 (93,432 rows) and compared each one against COLLIER quad
  (`osw/rowcmp.py`, `osw/flagclass.py`). On four boxes the `Float` value is
  finite and wrong where 09b2c74 was right or non-finite. f2adce4, 59b96e5
  and 3a322d0 give the same values there, and f2adce4 built with the old
  pin e679e8c1 gives 09b2c74's, so the cause is the pin 9cdc2949 (5cad984,
  f551e9e). None is class J: kappa_1ulp from COLLIER is 1.4e-16 to 1.2e-14,
  or 7.7e-4 on seed 5. numerica tracks only 1 to 10 bits on these values.
  - **Seed 8**, 128 bits, native and interpreted, 8 of 24 relabellings (0,
    2, 9, 10, 15, 16, 18, 19). The finite part is exactly -0 (error 1.0; 10
    and 1 tracked bits) or 2.0e3 - 1.3e2i (error 2.0e4; 1 bit), where
    09b2c74 is within 1.2e-14 at 122 to 127 bits (COLI 9.8815196023e-2;
    kappa 1.4e-16). Binary64 is unchanged (1.5e-12 to 3.8e-12) and 256 bits
    are right: `4 1.0 -0.1695108132588901 0.0 0.0 0.1760945671167822 0.0 0.0
    2.272403422653186 0.0 2.272403422653186 0.0 2.272403422653186 0.0 0.0
    0.0`.
  - **Seed 4**, 128 bits, both routes, 4 relabellings (0, 9, 16, 18): from
    1e-16 at 128 tracked bits to 5e2 and 4e2 at 2 bits (kappa 1.2e-14):
    `4 1.0 -6.315335453952484 0.0 0.0 4.0 4.0 0.0 4.0 0.0 1.3898188895349246
    0.0 4.0 0.0 0.0 0.0`.
  - **Seed 5**, 128 bits, both routes, 4 relabellings: from non-finite (1
    to 2 bits) to 3e2 and 2e2 at 1 bit. Binary64 is right (1e-13) at both
    builds, and 256 bits are wrong at both (2.6e3 → 3.9e3). Its kappa of
    7.7e-4 comes from moving m4's imaginary part, a move both builds
    reject: `4 1.0 -0.2940726816893048 0.0 0.0 0.01993882455366009
    0.026445643272267876 0.0 0.01993882455366009 -6.567951558000682e-06
    0.19813041804948298 0.0 8.540666675875089 0.0 0.0 0.0`.
  - **Seed 3**, native `Float` 256, 4 relabellings: from non-finite to 7e2
    at 1 tracked bit. Native 128 is wrong at both builds (2e2 at 2 bits)
    and interpreted is right (7e-17); kappa 1.6e-16: `4 1.0
    -0.21090409510935626 -2.067110542029904 0.0 0.0 0.0 6750.214847012683
    0.0 0.0 16.912035031070285 -0.3772374630384885 1.0 0.0
    16.912035031070285 -0.3772374630384885`.

  The official sweep scores all of these rows `pass` (binary64 matches a
  stable OneLOop), so its failure lists cannot show them.
- **The seed-6 box on the generated route**, changed in the 59b96e5 round
  (between f2adce4 and 59b96e5): `4 1.0 -0.37294963436220124
  5.260007236270751 0.0 1.5065765403203322 1.5065765403203322
  3.1420157624102223 9.0 0.0 0.0 0.0 3.1420157624102223 0.0
  3.1420157624102223 0.0`. The reference is COLI, 2.3609e-2 + 7.7165e-2i,
  which the 256-bit values match in 12 relabellings.
  - In relabellings 1, 11, 12 and 22 the generated route goes from NaN
    (09b2c74, f2adce4) to wrong by 17 (59b96e5, 3a322d0). Every other route
    of both builds is wrong there too: hand-written 2.6, interpreted 9.3 →
    7.4, SymJIT 4.8 → 7.2, native 256 bits 37 → 68.
  - In relabellings 0, 9, 16 and 18 the generated route goes from 16 to
    6.1e16, and SymJIT from 11 to NaN (N-bbad).
  - kappa_1ulp from COLLIER is 1.91, but only through moving m2's imaginary
    part off zero (a massless line becoming complex); without that move it
    is 5.6e-8. The NaN → 17 entries are therefore J* at best (17 ≤ 19.1),
    and the 6.1e16 entries are more than ten times worse and not J.
- **A seed-5 box of class J**, not listed before: `4 1.0
  -0.11944519774097949 9.663435003899602 1.3773678802155616
  10.071820572857055 4.0 1.3773678802155618 4.0 -0.00048353059955393447 0.0
  0.0 0.0 0.0 1.3773678802155618 0.0`. Hand-written, generated and
  interpreted give 2.33e-12 / 1.2e-13 to 3.4e-13 in 12 relabellings, from
  a5da789 (interpreted) and 9a898ee (hand-written and generated).
  kappa_1ulp is 9.31e-13 (m1's real part; COLLIER and both 512-bit builds
  agree).
- **A seed-7 box at 128 bits (F1, the pin)**: `4 1.0 0.0 1.2363871186155624
  0.24549359199445073 1.8887603623418403 26.02901824828959
  1.8887603623418403 1.8887603623418405 0.0 1.8887603623418405 0.0 0.0 0.0
  0.0 0.0`. The interpreted route goes from 3.4e-12 to 5.0e-11 (36 tracked
  bits) in 8 relabellings, native from 1.1e-11 to 1.0e-11. The box's worst
  relabelling is unchanged (5.02e-11 at 09b2c74), and the old pin gives
  09b2c74's values.
- **Soft boxes of the fs 7225 kind** (a soft pair through a channel), where
  native `Float` 256 goes from NaN to finite and wrong. Every binary64 route
  of both builds is wrong on them, and so is interpreted 256.
  - Seed 1, in 12 relabellings: binary64 wrong by 8 to 13; native 256 NaN
    at 09b2c74 and wrong by 9.7e2 at 3 tracked bits now: `4 1.0 0.0 0.0
    0.01192613990935523 4.833945758195477 0.24486115208314224
    0.012691692998717053 0.24486115208314224 0.0 0.01192613990935523 0.0
    0.0 0.0 0.01192613990935523 0.0`.
  - Seed 8, in 8 relabellings: binary64 wrong by 7 to 19 at both builds;
    native 256 from inf to 1.0e3: `4 1.0 0.0 5.175955216937658
    1.8264179139306436 0.25 2.25 2.9117994088736086 0.0 0.0 1.0 0.0 2.25
    0.0 0.25 0.0`.

### Follow-ups (open work)

1. **`Float` at a rounding-level `K` or Gram determinant.** `Float` takes
   the selected or the second contour without checking its chart. Where a
   contour's `K` or the Gram determinant is at the working precision's
   rounding level, it should return NaN, as 09b2c74 did, or check the chart
   as binary64 does. Rerun ns's planar and all-relabelling families at 128,
   256 and 512 bits.
2. **binary64 where the second contour is unresolved.** The boxes of the
   e72b404 chain (ns 5313, 5856, 6303, 7507, 16250, 22586; ns2 7571, 7649,
   9343) turn 09b2c74's NaN into finite wrong values. binary64 should
   return NaN where the second contour (e72b404) is not resolved. The boxes
   of the 59b96e5 round (ns 5420, 7856, 16607, 17226, 17241, 20047, 21773,
   22195; `|Gram|` 1e-12 to 1e-18 with on-shell or near-shell legs) point
   at the chart tests and the line-product probe; ns 14935 points at
   356c86e, ecdd288 and 4728b58.
3. **A gate for `Float`-only regressions.** The oracle-sweep gate compares
   failure lists, and a row passes where binary64 matches a stable OneLOop
   whatever its 128- and 256-bit values are. It cannot see `Float`-only
   regressions: the four pin boxes passed at both revisions. Add a per-row
   `Float` comparison against the previous main to the done-checklist, as
   verify-olm-gates2's `osw/rowcmp.py` and `osw/flagclass.py` do.
4. **Callers of the `Float` routes should check numerica's tracked
   precision.** Most silent `Float` rows track 1 to 4 bits. NinjaRS's
   `SymbolicaMasters` checks only finiteness, so a 128-bit D0 that tracks
   20 bits passes as a success. Such a check would still miss rows like ns
   9210, which tracks 253 of 256 bits and is wrong by 4.46.
5. **Instruction headroom.** syn-n6-r7 is at +0.444% of the 0.5% gate with
   the gate's driver and at +0.458% with verify-olm-gates2's own driver: a
   headroom of about 0.04% to 0.06%. Further contour work will need
   instructions back on the syn-n6 streams.
6. **The rest of the tail**: the non-silent regressions above, the rows of
   the next section's accepted lists, the seed-6 box and the soft boxes:
   fix them, or accept them row by row.

## The final candidate after the fresh sweep (2026-10-21)

`claude/olm-final-3` (3a322d0, landed on main on 2026-10-21 with the tail of
the section above as open work): the candidate of the next section (59b96e5)
with three contour-box fixes for the silent errors of the second verifier's
fresh sweep, regression tests for them, the C0 SymJIT asset rebuilt, and one
regeneration (`generated_d0.rs` 2,592,725 bytes, the D0 asset 1,558,784
bytes, the C0 asset 85,547 bytes; the definitions take 95,753,728 bytes
against the gate's 100,663,296). fs is that sweep (the verifier's own
generator, seed 20261021, 36,840 rows: 12,000 random boxes over all 81 mass
patterns with widths 1e-14 to 0.7 of the mass and near-shell, threshold,
collinear and corner legs; 2,000 physical 2 -> 2 boxes from real momenta;
3,000 boxes with `|Gram|/max|inv|³` from 1e-4 to an exact root; 1,000
planar boxes with a transverse kick; 420 special and 240 soft boxes in all
24 relabellings; 3,000 C0), rl the 24 relabellings of its 30 finding boxes;
its references are COLLIER 1.2.9 in quadruple precision (COLI where its DD
branch agrees to 1e-13, else where the 256-bit values of both builds agree
to 1e-30 and COLI with them to 1e-13). The other sets, "worse", "silent"
and the routes are as in the next section; new NaN counts every row,
referenced or not (SW: 24 of its 32 per route have no reference).

- **The other chart's K a rounding residue** (`box_complex::tfun_chart`,
  `tfun_checked`). Where the selected contour is flat and the other's chart
  disagrees with it, the other chart was taken as regular. Next to an exact
  vanishing Gram determinant its K is itself a rounding residue: fs 16695
  (0CRR) took it in one `tfun` and was wrong by 5.3e-6 on every binary64
  route in all 24 relabellings; its selected chart is right to 1.4e-9 and
  moves by 1.3e-9 with its line, the other is right to 8e-7 and moves by
  2e-6 with its K at the rounding level. Where the other chart's K is below
  2^-52 of its terms, the selected chart is now kept where K at its
  rounding level moves the other more than 2^10 times as much as the
  selected moves with its line, and must then keep 20 bits under that move
  (NaN otherwise). fs 16695 is back at 09b2c74's 1.0e-7 (hand-written) and
  2.5e-8 (the other routes), and fs 15250 (NaN on every route at 59b96e5)
  at 09b2c74's 6.3e-9 to 6.8e-9.
- **Unscaled line products probed** (`box_complex::products_kept`,
  `tfun_edge_units`). A line product more than 2^10 times `a1` from its
  root no longer drops every product of its chart; it is probed as a
  product that disagrees with its pole (at least 128 units), so the chart
  takes `y - z` where the products move it more under the pole's shift.
  Reflected, fs 15926 (R0CR, `|Gram|` 1e-13) was wrong by 4.9e-6 to 1.4e-5
  and keeps 2.4e-14; fs 15326 goes from 8.0e-6 to 8.6e-13 (hand-written;
  interpreted 2.6e-5 to 2.8e-6), fs 14025 from 6.2e-5 to 8.6e-10 to
  9.4e-10 depending on the route (SymJIT 9.35e-10); v1 8793 and 18833, for
  which the old rule was made, keep 59b96e5's values (09b2c74's).
- **Zero-external orientation** (`box_complex::zero_external_suspicious`,
  `zero_external_state`, `tfun_flat_state`, `vertex::reflection_unresolved`).
  The reflection is skipped where the reflected chart selects a flat contour
  without a regular alternative (in `Float`, which takes the selected
  contour unchecked, any flat contour) and the original chart selects no
  flat contour. fs 15189 (CRR0, `|Gram|` 1e-15, mu² 0.103) was wrong by
  2.9e-2 (hand-written) or NaN reflected, and keeps 9.7e-11 on every route
  in the 12 relabellings that reach the reflection test, as 09b2c74; fs
  15244 is back at 09b2c74's 1.7e-13 to 2.6e-13 (59b96e5 2.1e-12 to
  4.3e-12) and no relabelling of it is worse than 09b2c74; fs 15926 keeps 09b2c74's 6.4e-10 in the 12 relabellings that
  are no longer reflected. At 128 bits fs 15486 (C0CC, exact vanishing Gram
  determinant) kept 20 tracked bits reflected (wrong by 1.2e-6 to 1.9e-5)
  and keeps 64 (3.3e-16, as 09b2c74) in the 12 relabellings that reflect,
  and v1 7952 (F-R1 below) goes from 2.1e-11 at 40 tracked bits to 3.3e-18
  at 73.
- **Symbol order.** The states are formed in place, not as registered
  functions: two new function symbols renumbered every later symbol, and
  the interpreted and SymJIT routes then ordered, and rounded, sums
  elsewhere differently (fs 7795 interpreted 9e-10 to 4.2e-8, SymJIT on four
  relabellings of SW 22062 from 1.5e-16 to 4.6e-10, v1 2601 SymJIT 3.6e-2
  to 1.5).
- **C0 SymJIT asset.** Rebuilt for the first time since PR #9 changed C0's
  real sheet signs (85,547 bytes, `7a7bd442...`; it was 102,902,
  `f8c7109a...`, built before PR #9). It keeps the binary64 SymJIT values
  of the 10,668 C0 rows of the two verifiers' sweeps and the NinjaRS master
  calls (MS 534, NR 4,134, v1 3,000, fs 3,000) and of the 8,890 distinct C0
  rows that the oracle sweeps of seeds 1 to 4 evaluate (and the 4,420 of
  seeds 7 and 8), bit for bit but for the sign of one NaN (fs 34317).
- **Tests**: `tests/data/contour_fresh_sweep.txt` with the five boxes above
  (fs 16695, 15926 and 15250 in all 24 relabellings on every binary64 route;
  fs 15189 in the 12 relabellings that reach the reflection test; fs 15486 in
  binary64 in all 24 and at 128 bits, native and interpreted, in the 12 that
  keep their orientation); each of the three tests fails at 59b96e5.

### Results (2026-10-21)

Rows worse / better / silent / new NaN against 09b2c74, as in the next
section, on the sets of this section (every statement of this section is
measured on them; the adversarial sweeps ns and ns2 are in the section
above):

| set | hw | gen | expr | jit | dd |
|---|---|---|---|---|---|
| fs | 15/4164/0/8 | 15/4163/1/8 | 12/4144/1/6 | 12/4167/0/8 | 1/3364/0/2 |
| rl | 267/72/0/152 | 295/68/24/164 | 219/64/24/124 | 219/60/0/168 | 11/48/0/24 |
| v1 | 5/566/1/5 | 3/586/2/3 | 5/572/1/4 | 10/597/2/6 | 0/105/0/0 |
| CT | 9/673/0/9 | 11/678/0/9 | 11/677/0/9 | 13/676/0/9 | 1/42/0/1 |
| MS | 0/1/0/0 | 0/1/0/0 | 0/3/0/0 | 0/1/0/0 | 0/0/0/0 |
| NR | 0/0/0/0 | 0/0/0/0 | 0/2/0/0 | 0/1/0/0 | 0/0/0/0 |
| g1 | 0/133/0/0 | 1/142/0/0 | 1/150/0/0 | 0/148/0/0 | 0/61/0/0 |
| TM | 2/2133/0/0 | 2/2133/0/0 | 1/2132/0/0 | 1/2119/0/0 | 0/1844/0/0 |
| SW | 8/1420/0/32 | 8/1436/0/32 | 8/1400/0/32 | 8/1400/0/40 | 0/1300/0/24 |
| TD | 0/1096/0/0 | 0/1120/0/0 | 0/1088/0/0 | 0/1084/0/0 | 0/12/0/0 |

(TM better counts with the second verifier's reference rule; the next
section's 2122/2122/2121/2106 used the first verifier's.)

- **Against 59b96e5**: no row of these sets is more than ten times worse
  and above 1e-12, or newly NaN, on any binary64 route, in DoubleFloat or at
  `Float` 128 and 256 bits. Better on fs 7/7/7/7 (hw/gen/expr/jit), rl
  96/96/120/96 and at 128 bits fs 1/1, rl 12/12 and v1 1/1. One silent
  route entry: fs 16941 interpreted, NaN at 59b96e5 and now 5.87e-6, the
  value of 09b2c74 (4.7e-6 to 6.0e-6 on the other routes there), within 10
  kappa_1ulp (1.36e-6; class J), in all 24 relabellings; the other routes
  stay NaN. On the adversarial sweeps ns and ns2, 25 and 4 binary64 route
  entries are more than ten times worse than 59b96e5, 17 entries are silent
  against it (ns 14935 new; the others no worse than 09b2c74, 10 of them NaN
  at 59b96e5) and ns 11857 is wrong at 256 bits (section above).
- **The fresh sweep's findings**: on fs and its relabellings rl, no silent
  route entry outside class J or J* is left. (The adversarial sweeps ns and
  ns2 have 18 and 3 such binary64 boxes and 126 and 69 such `Float` rows;
  section above.) Its three silent boxes are fixed (above; fs 15189 in the
  12 relabellings that 09b2c74 got right). Of its 14 other rows outside the
  accepted classes, fs 15244 and 15250 are fixed; the other 12 rows (25
  binary64 route entries: 20 finite, 5 NaN) are listed below; there were
  45 route entries on 17 rows at 59b96e5. fs 15744 (J*) improves on SymJIT
  (2.2e-7, at 59b96e5 1.6e-6) and keeps 1.55e-6 on the generated and
  interpreted routes.
- **`Float`, rows worse than 09b2c74** (native/interpreted): fs 3/1 at 128
  bits (fs 14026 and 15340 below, and fs 1255, which is NaN where 09b2c74 was
  wrong) and 1/1 at 256 (fs 1255), none finite and wrong by more than 1e-6
  where 09b2c74 was right or non-finite (on fs; not so on ns, ns2 and the
  oracle sweeps' per-row comparison, section above); rl 59/11 at 128 and
  11/11 at 256.
  fs 15486 at 128 bits keeps 1.15e-6 to 1.9e-5 at 20 tracked bits in the 12
  relabellings that put the box into the reflected orientation directly,
  where 09b2c74 was wrong by 3.7e-2 to 1.4e6 at 2 to 11 tracked bits.
- **Routes that still decide differently** (on these sets): in the 12
  relabellings of fs 15189 that put the box into the unreflectable
  orientation directly, the flat contour's line test passes on the
  hand-written route in 8 (2.9e-2) and on the generated route in 4
  (2.8e-2) and fails everywhere else (NaN), where 09b2c74 was wrong by
  3.4e-2 to 0.23 on every route. A 13-bit line test makes those values NaN
  on the hand-written route (and v1 2057, 5112 and 7159, wrong by 1.1e-3 to
  0.15 at 59b96e5), but also makes row 3 of
  `tests/data/contour_unresolved.txt` NaN on the generated and interpreted
  routes (3.7e-14 and 7.3e-14 now). fs 16941: interpreted 5.87e-6 (J), the
  other routes NaN. The adversarial sweeps add more such boxes, among them
  ns 6303 (hand-written 8.7e-2 and SymJIT 9.7e-2, generated and
  interpreted 4.4e-10) and ns 22195 (generated 1.2e-6, the other routes
  5.5e-10), and the seed-6 oracle box (section above).

### Gates (2026-10-21)

- **Full suite** (`cargo test --release --locked --features
  generated-evaluators --no-fail-fast -- --test-threads=1`, with the
  checkout's local root `Cargo.lock`, which is untracked as at 09b2c74):
  267 passed, 0 failed, 9 ignored in 62 test binaries.
- **Oracle sweeps** (seeds 1 to 4, C0 and D0, native, `--generated` and
  `--expression`, 128, 256 and 512 bits): all 36 failure lists equal
  59b96e5's, and differ from 09b2c74's only by the two boxes documented in
  the next section. verify-olm-gates2 reran seeds 1 to 8; the failure lists
  of seeds 7 and 8 (128 and 256 bits) equal 09b2c74's. The gate compares
  failure lists only, and a row passes where binary64 matches a stable
  OneLOop whatever its `Float` values are, so it does not show `Float`-only
  regressions: a per-row comparison found four `Float` boxes from the
  Symbolica pin (section above).
- **Instructions per binary64 D0 call** (perf stat instructions:u, 2001
  minus 1 repetitions, the 22 NinjaRS master streams, against 09b2c74):
  geometric mean -0.303%, at most +0.444% (syn-n6-r7; syn-n6-r5 +0.340%,
  syn-n6-r6 +0.330%), within the 0.5% gate. These figures come from the
  session's scratch driver `zz_d0_percall` (`NativeEvaluator<f64>` over each
  stream's D0 rows, built from each revision); verify-olm-gates'
  `zz_vg_percall` gives the same. verify-olm-gates2's own driver
  `vg2_percall` gives -0.264% and +0.458% (syn-n6-r5 +0.354%, syn-n6-r6
  +0.347%). The kernel is monomorphized into each driver, so the figures
  move by about 0.04% between drivers, and syn-n6-r7's headroom is 0.04% to
  0.06%. The new tests run only where the existing chart tests already
  hold.
- **Definitions** 95,753,728 bytes (gate 100,663,296; headroom 4,909,568);
  `tests/full_expansion.rs`'s budget holds.
- **Regeneration**: a second `generate_native`, `rebuild_evaluators D0` and
  `rebuild_evaluators C0` from the committed sources gives identical SHA-256
  for every asset and generated file; `cargo metadata --locked` passes in
  the three build roots.

### Accepted regressions against 09b2c74 (2026-10-21)

Every class of the next section stays accepted. The fresh sweep adds these
rows (inputs as in `rows/fs.rows`; errors now / 09b2c74 / 59b96e5, which
equals f2adce4 unless given; kappa_1ulp as defined below; none is finite
and wrong by more than 1e-6). They come from commits before 59b96e5, mostly
before f2adce4, that the first verifier's sets did not exercise. The
adversarial sweeps' tail (section above) was not accepted row by row; it
landed as open work:

- **Reflected zero-external charts** (14dd171): fs 1531, every binary64
  route, 6.42e-11 / 1.1e-13 to 2.2e-13 / 6.42e-11 (kappa 1.1e-13), in 12
  relabellings: `4 1.0 281.8956276731394 -70.80559947833059
  0.024785543819142837 0.0 -5.07823123522089 -1.2811539927651582e-08
  281.8956255159561 -8.003183925535893e-06 0.0 0.0 0.024785543819142837 0.0
  0.08416889009264034 -4.526136808732091e-05`; fs 3566, every route, 8.04e-11
  / 2.0e-12 / 8.04e-11 (kappa 9.8e-14, 2.1e-16 without on-shell-breaking
  moves), in 12: `4 1.0 13.17243136110834 0.868149785640474
  2.0820213756049387e-14 0.0 507.626265255123 2.125745649397817e-12
  13.17243136110834 0.0 0.0 0.0 67.18916795391507 -2.7507402731017164e-12
  0.022546450469187566 -1.1750917351676846e-15`. Unreflected they keep
  1.1e-13 and 2.1e-12. The reflection tests hold there (a selected pole
  within 1/3.4e3 and 1/5.9e2 of its size from the corner's vertex), and the
  reflected chart's own vertex test is no worse than the original's, so the
  vertex quantities do not separate these rows from those the reflection
  fixes; vetoing by them undoes 12 rows the reflection improves 10 to 1e3
  times (fs 15728, 14832, 16997) and keeps these.
- **Two-mass sheets** (a5da789): fs 6653, hw/gen/expr, 5.48e-7 / 1.94e-8 /
  5.48e-7 (SymJIT 8.9e-8; kappa 4.6e-8, 11.9 kappa), in all 24:
  `4 1.0 0.0 0.009553960128414992 0.11344809090507872 0.11344809090507897
  0.7741832343245684 0.1888466722914802 0.0 0.0 0.009553960128414992
  -5.059779680935713e-11 0.0 0.0 0.11344809090507872 0.0`; fs 11533,
  interpreted, 1.71e-10 / 1.35e-11 / 1.71e-10 (kappa 1.4e-11, 12.4 kappa;
  the hand-written and generated 7.7e-11 are J), in 12: `4 1.0
  0.15506279215964633 0.2568972092772443 -2.909664211316309e-11
  0.022168254755127226 0.4902406748862591 0.29449095474135034 0.0 0.0
  0.15506279215964633 -1.0087679869580854e-06 0.0 0.0 0.022168254755127226
  0.0`.
- **Vieta line-edge offsets** (dbb2217): fs 10746, hand-written, 5.69e-12 /
  4.8e-13 / 5.69e-12 (f2adce4 3.8e-12; kappa 1.7e-16), in 8: `4 1.0
  297.619542010204 0.352413261575437 1.2575023301933924e-07 0.0
  0.014552824695359588 0.05516351936371848 0.015954861766150564 0.0
  0.352413261575437 0.0 0.04930018064244129 -6.689849933305886e-11
  0.00818647885741143 0.0`; fs 13316 (a physical 2 -> 2 box), hw/gen/expr,
  1.9e-12 / 4.1e-14 to 4.4e-14 / 1.9e-12 (kappa 2.1e-16), in 16: `4 1.0
  62.49314912512144 0.8401490188682588 0.0907637725398564 0.0
  86.57492489348401 -2.498445106837112 0.028691482250267415 0.0
  62.49314912512144 -2.2093188209890053 0.030251225874558578
  -8.026858086222152e-07 0.030251225874558578 -8.026858086222152e-07`; fs
  16627, hand-written, 1.60e-12 / 1.2e-13 / 1.60e-12 (f2adce4 1.41e-12;
  kappa 6.9e-14), in 24: `4 1.0 16.97289510395186 -18.130071000049583
  0.009894566586397417 3.4579339967648344 19.31861875469964
  5.023825017222337 3.457933996764513 -8.283223276663037e-12
  16.973017472593632 -8.452762982897872e-08 6.4299924328639815
  -5.073073133072303e-05 4.015267637589443 0.0`.
- **Route rounding** (regenerations): fs 4668, SymJIT, 3.92e-12 / 3.9e-13 /
  3.92e-12 (f2adce4 4.1e-12; kappa 1.2e-16), in 4: `4 1.0 0.0
  0.007445054013565638 0.0 0.017185642795225723 -0.0720362936036969
  -0.05716382232405437 50.80414335012342 0.0 0.007445054013565638
  -1.9907093696601063e-05 13.305176728220536 -1.8398052009486262e-05
  4.598584079263386 -5.6783041077624115e-09`; fs 14473, generated, 1.77e-12 /
  1.0e-13 / 1.77e-12 (f2adce4 1.72e-12; kappa 1.3e-16), in 8: `4 1.0
  -21.059190935626223 0.0 3.212826502040012e-10 -0.005388485655161519
  0.023710975762189373 -2.3244568484745787e-07 4.673081630052052
  -2.4789513702080443e-07 9.97010965981591 -1.4111835911486574e-05
  0.6967910957518927 0.0 0.0 0.0`; fs 14158, SymJIT, 1.85e-12 / 7.84e-15 /
  1.85e-12 (f2adce4 1.1e-14, so from 59b96e5's regeneration; kappa
  1.0e-16), in 24 on some route: `4 1.0 0.0 -30.54329623783176
  -0.004775170598803929 1.2811282643436634 -1.7388541862237215
  -27.47779900584406 0.13891511859525946 0.0 0.13450611158294978
  -3.1883451577633146e-06 2.0281683293083486 -0.9363637293480552
  2.3140068531658553 -0.0012961339967214824`. The R3 rows of the next
  section are the same class.
- **NaN where 09b2c74 was within 1e-6** (the chart tests of cdb4318, 97efa0f on claude/olm-final-2;
  f2adce4 had 09b2c74's values): fs 14026, generated and interpreted, NaN /
  5.2e-14 (kappa 1.44e-16, also without on-shell-breaking moves; the
  hand-written route keeps 4.9e-14; SymJIT NaN where 09b2c74 was wrong by
  0.98, N-bbad), in all 24: `4 1.0 -5.085267836351783e-13
  53.9782906826277 -172.99009918320144 -1.0049754268051605e-12
  -0.0855449903579419 -3.454085894812672e-12 0.0 0.0 36.19673827634061 0.0
  0.02284707832426455 0.0 0.8773920678951894 -3.389275623047775e-08`; fs
  14323, hw/expr/jit, NaN / 4.0e-7, 9.5e-7, 9.5e-7 (kappa 3.75e-7; the
  generated route's 1.35e-6 at 09b2c74 is N-bbad), in all 24: `4 1.0
  0.16992060055218752 -0.04652908500956608 7.465665692184823
  0.16992060055218752 0.012400486648567587 129.10366892402206
  0.16992060055218752 0.0 0.16992060055218752 0.0 7.465665692184823
  -4.028993948238839e-10 0.0 0.0`. In fs 14323 the other chart's K keeps
  4 digits (not a residue): taking the selected chart there as well (any
  K below 2^-26 of its terms) gives 09b2c74's values but made SymJIT wrong
  by 0.13 on v1 11845. NinjaRS detects such a NaN and rescues the row in
  higher precision (a finite wrong value it cannot detect).
- **`Float` at 128 bits** (F-R1 kind; 256 bits right): fs 14026, native,
  2.45e-8 at 33 tracked bits / 6.6e-11 at 42 / the same (interpreted 5.8e-9
  against 8.8e-10, not ten times), in 24; fs 15340, native, 6.0e-11 at 32
  tracked bits / 5.2e-12 / the same (kappa 1.2e-16), in 24: `4
  464.47260840716086 -1.3219919554631232e-14 -0.0033320115769994514
  -0.005202785845388104 -265.92474425838407 -10.333806188306571
  -255.59405979100657 0.017130019894277274 0.0 0.0 0.0 0.027353075628164823
  -7.463400754425057e-08 5.146807288512516 -0.03522151085733567`.
- **Within 10 kappa_1ulp (J and J*)**: fs 289 hw/gen/expr 6.76e-10 /
  6.3e-11 (kappa 5.0e-10); fs 11533 hand-written and generated 7.7e-11 /
  6.1e-12 (1.4e-11); fs 15780 SymJIT 4.86e-11 / 3.2e-12 (8.0e-11); fs 16941
  interpreted 5.87e-6 / 5.87e-6 / NaN (1.36e-6; silent against 59b96e5); fs
  15744 generated and interpreted 1.55e-6 / 1.2e-7 (J*, 5.2e-7, 1.0e-8
  without on-shell-breaking moves); fs 14323 generated 1.35e-6 at 09b2c74
  and NaN now (N-bbad).
- **NaN where 09b2c74 was wrong by more than 1e-6 (N-bbad)**: fs 1255 (all
  routes, 09b2c74 9.0e2 to 6.0e5), 14026 SymJIT (0.98), 14323 generated
  (1.35e-6), 14923 hw and SymJIT (1.75, 1.2e-2), 15753 (all four routes,
  0.55 to 2.7), 15754 (hw/gen/SymJIT, 11 to 13), 16134 (hw/gen/expr, 9.8e3
  to 7.5e4), 16941 hw/gen/SymJIT (4.7e-6 to 6.0e-6), and fs
  15189 in the 12 relabellings where 09b2c74 was wrong.

On the relabellings of the 30 finding boxes (rl), the same boxes, with the
worst relabelling more than ten times worse than 09b2c74 per route (all
finite and within 1e-6 but the NaN rows): fs 1531 6.42e-11 and 3566
8.04e-11 in 12 on every route; 4668 SymJIT 3.92e-12 in 4; 6653 7.10e-7
(hw/gen/expr) in 24 and 7.94e-7 (SymJIT) in 12, beyond the 5.48e-7 and
8.9e-8 of its own labelling above; 10746 hand-written 5.69e-12 in 8; 11533
interpreted 1.71e-10 in 12 (hand-written and generated 8.2e-11, J, in 24);
13316 1.87e-12 to 1.90e-12 (hand-written and generated in 16, interpreted
in 12); 14158 generated 3.74e-12 and SymJIT 1.85e-12 in 12 each and
hand-written 1.87e-12 in 4, where only SymJIT is listed above; 14473
generated 1.77e-12 in 8; 16627 hand-written 1.60e-12 in 24; 14026
(gen/expr/jit) and 14323 (every route) NaN in 24.

**Soft-box limitations found by the fresh sweep** (the same at 09b2c74 or
NaN where it was wrong): fs 1798 (a soft box whose two on-shell partners
are joined by a zero leg, `p2 = 0` between `m2 = 39.37` and `m3 = 28.37`,
with a complex third mass: `4 1.0 56.77097630775773 0.0 28.37080267809542
0.00379870900697696 0.012896451236664963 39.36912403067149
3.425293625843942 -3.3786226566159404e-08 39.36912403067149 0.0
28.37080267809542 0.0 0.0 0.0`) is NaN in all 24 relabellings on every
route, DoubleFloat and `Float` 512 included (09b2c74: NaN in 12, wrong by
about 150 in 12; COLLIER's COLI gives 1.8500976744e-3 in all 24, its DD
branch fails): `labelling::soft_order` refuses the exchange because the
target labelling would have a zero channel. fs 7225 (`(0, m, m', M)` with
`p1 = m2`, `s12 = p2 = m3`, `p4 = 0`: `4 1.0 0.016797359183989644
0.09530536762169647 133.98200026057233 0.0 0.09530536762169647
48.26591678889862 0.0 0.0 0.016797359183989644 0.0 0.09530536762169647 0.0
236.76399409806788 -0.0001185860571787181`) is wrong by 20 to 7e3 on every
route of both builds, 256 bits included, in all 24 relabellings. fs 68, 753,
9027 and 14233 (soft rows) are wrong in binary64 by 1.3e-4 to 1.0 at
09b2c74 and now, identically; DoubleFloat is right. The oracle sweeps hold
two more boxes of the fs 7225 kind, on which native `Float` 256 goes from
NaN to finite and wrong (section above).

## The final candidate (2026-10-20)

`claude/olm-final-2`, on 09b2c74: the combined candidate of the section
below (f2adce4) and the following changes, with one regeneration
(`generated_d0.rs` 2,474,110 bytes, the D0 asset 1,459,142 bytes; the
definitions take 93,730,882 bytes against the gate's 100,663,296, f2adce4
100,370,779). References are COLLIER 1.2.9 in quadruple precision (COLI and
DD branches, exact decimal inputs), "worse" means more than ten times worse
and above 1e-12, and the routes are hand-written, generated, interpreted,
SymJIT and DoubleFloat (hw/gen/expr/jit/dd).

- **PR #9 and PR #10** of alphal00p/oneloopmaster are folded in with their
  tests: exactly real contour squared norms and real sheet signs at mixed
  `Float` precision (`tests/box_limits.rs`, `tests/mixed_precision_sheet.rs`,
  `box_complex::tests::composite_norms_keep_real_comparisons`), and the
  reclassification of exact infrared box limits after on-shell chart
  exchanges (`tests/d0_one_mass_chart.rs`). PR #9's norm keeps its body as
  an inlined registered function, so that each use holds one copy of its
  operand; written out, it moved 15 ill-conditioned rows of the verifier's
  sweep on the generated and interpreted routes by up to 1.1.
- **Contour charts with the Gram determinant at the rounding level** (the
  regression of f2adce4's zero-external reflection, below): a `K` that rounds
  to zero puts its far pole 2^52 beyond the near one; where the selected
  contour is flat (`2^56 |a1|² < |g|² + |beta h|²`) the other contour's chart
  is evaluated too and taken unless the two agree to 2^-26; the reflection is
  skipped where a reflected conic has a double contour direction; and in
  binary64, where no chart is regular, a chart that does not keep 10 bits
  under a one-unit move of its line (or 13 bits with its `K` at the rounding
  level) returns NaN, which NinjaRS detects and rescues
  ([PRECISION.md](PRECISION.md)). The thresholds are fixed powers of two, so
  that hw, gen, expr, jit and dd take the same chart on binary64 inputs;
  `Float` takes the selected chart. Both statements hold on the sets of this
  section only. The second verifier's fresh sweep found boxes where the
  routes decide differently (fs 15189: 2.9e-2 hand-written in 8
  relabellings and 2.8e-2 generated in 4, NaN elsewhere) and boxes whose
  chart is finite and wrong on every route (fs 16695 and 15926, fixed on
  2026-10-21). The adversarial sweeps of 2026-10-21 (first section) found
  21 boxes outside classes J and J* (28 with them) that binary64 returns
  finite and wrong by more than 1e-6 where 09b2c74 was right or NaN (10 of
  the 21, 15 of the 28, NaN), more boxes where the routes
  decide differently (ns 6303), and `Float` rows that are finite and wrong
  where 09b2c74 was NaN (126 and 69 rows).
- **One- and two-mass sheets** (Denner and Dittmaier's, with a width): the
  one-mass mass-pair complement from the roots' offsets, a small two-mass
  complement from the product in binary64, and in both the root nearer the
  branch cut taken across it, in registered functions
  (`tests/d0_one_mass_width.rs`, `tests/d0_two_mass_width.rs` with
  `tests/data/two_mass_conditioning.txt`).
- **Contour line edges**: no line product at an exactly double real pole
  (four relabellings of a box of the streams' sweep returned 7.6e18 times the
  value); in binary64 a line product that disagrees with its pole's rounded
  offset is probed, and the products are kept only where the poles' offsets
  scale with `a1` and not for a pole within 8 offsets of an end of its edge
  (`tests/data/contour_pole_errors.txt`,
  `tests/data/contour_line_products.txt`; since 2026-10-21 a product that
  `a1` does not account for is probed instead of dropping the chart's
  products, above).
- **Zero-external reflection** only for a line nearer the corner by more
  than 1/128 and a pole that one of the original chart's `tfun` selects with
  an offset from the corner's vertex that the rounding resolves poorly
  (`zero_external_reflects_only_*` in `tests/d0_contour_regressions.rs`).
- **Soft boxes in every labelling.** The D0 expressions, like OneLOop's d0,
  find soft limits on the four external invariants only. Of the 24
  labellings of a soft-divergent box with a massless line whose leg partners
  are on their mass shells, the 16 that put such an on-shell pair on a
  channel (`s12` or `s23`) took the finite formulas: no pole in binary64, a
  wrong value or NaN in DoubleFloat and `Float` (pyAmpliCol's
  e+ e- -> t t~ h box with lines (m, m, 0, m), m = 173). The numerical D0
  entry points now evaluate such a point in the labelling of the same box,
  of the two that exchange the channel pair, whose channels are nonzero and
  hold no such pair (`labelling::soft_order`, with the expressions' own
  exact zero tests); every other point keeps its labelling. Covered:
  `NativeEvaluator` in every carrier (binary64 after its hand-written
  sectors, whose three-mass sector leaves these points to the generated
  code), `ScalarEvaluator` (SymJIT), the Expression backend,
  `PrecisionEvaluator`'s interpreted `Float` and the public masters' numeric
  callbacks. Symbolic uses do not pass an entry point:
  `OneLoopExpressions::d0`, `crate::d0`, `d0_mapped` and evaluators built
  from them, the transparent master definitions inlined through the function
  map, and inspection. **Callers that evaluate the D0 expressions themselves
  must relabel the point with `oneloop::regular_d0_labelling` first**
  (NinjaRS's arbitrary-precision `SymbolicaMasters` does). Six such boxes in
  all 24 labellings on every route (`tests/d0_infrared_relabelling.rs`,
  OneLOop 3.6 quadruple-precision references; COLLIER agrees in all 24) now
  pass everywhere, where 09b2c74 failed 16 (or 8) labellings; on the
  verifier's sweep 32 rows are better on every binary64 route and at `Float`
  128 and 256 bits, on the streams' sweep 344, and none of those sets'
  rows is worse anywhere.
- **Test model** of `d0_two_mass_width`'s 256-bit shell check: it asserts the
  input-cancellation floor (at least `bits - 56` tracked and accurate bits)
  instead of accuracy within 8 bits of the tracked precision, which
  numerica's estimate does not give: against a 1024-bit reference (native
  and interpreted agree to at least 970 bits), 09b2c74 falls 8.23, 9.09,
  9.63 and 7.75 bits short at 128, 192, 256 and 320 bits on row 6 of
  `tests/data/two_mass_shell.txt` (native; 253 tracked and 243.37 accurate
  bits at 256), and at most 5.85 bits on row 0 (the rows' 90-digit
  references cannot measure more than about 299 accurate bits, so the
  16.1 bits at 320 bits quoted earlier were an artifact of the reference).
  The minimum accuracy over the 9 rows, 24 relabellings and both routes is
  unchanged (202.53 bits at 256 against 202.33 at 09b2c74); single
  relabellings lose up to 40.3 bits against 09b2c74 (row 0; 356 of the 1,728
  entries at 128 to 320 bits more than 10 bits), all above the floor and the
  same since f2adce4 ("`Float` keeps the precision it tracks" below).
  `tests/float_exact_products.rs` makes the same 8-bit claim; on its rows the
  claim holds wherever it binds (at most 4.2 bits short), and it is
  unchanged.

### Results

Rows worse / better / silent / new NaN against 09b2c74 (silent: finite and
wrong by more than 1e-6 where 09b2c74 was non-finite or right). v1 is the
verifier's fresh sweep (32,600 rows, seed 777013: every mass pattern, widths
1e-14 to 0.7, corners and vanishing Gram determinants, 400 corner boxes in
all 24 relabellings, 3,000 C0), CT the contour stream's 3,387 scan rows, MS
the 843 distinct NinjaRS master calls, NR the 7,644 calls of NinjaRS's rank
n+2 suite with their mu², g1 12,000 generic rows (seed 424242), TM the
128,462 two-mass rows, SW the 37,642 rows of the oracle sweeps (seeds 1 to
4, all 24 relabellings), TD the tests' rows in their 24 relabellings:

| set | hw | gen | expr | jit | dd |
|---|---|---|---|---|---|
| v1 | 5/566/1/5 | 3/586/2/3 | 5/573/1/4 | 11/597/2/6 | 0/105/0/0 |
| CT | 9/673/0/9 | 11/678/0/9 | 11/677/0/9 | 13/676/0/9 | 1/42/0/1 |
| MS | 0/1/0/0 | 0/1/0/0 | 0/3/0/0 | 0/1/0/0 | 0/0/0/0 |
| NR | 0/0/0/0 | 0/0/0/0 | 0/2/0/0 | 0/1/0/0 | 0/0/0/0 |
| g1 | 0/133/0/0 | 1/142/0/0 | 1/150/0/0 | 0/148/0/0 | 0/61/0/0 |
| TM | 2/2122/0/0 | 2/2122/0/0 | 1/2121/0/0 | 1/2106/0/0 | 0/1844/0/0 |
| SW | 8/1420/0/8 | 8/1436/0/8 | 8/1400/0/8 | 8/1400/0/8 | 0/1300/0/0 |
| TD | 0/1096/0/0 | 0/1120/0/0 | 0/1088/0/0 | 0/1084/0/0 | 0/12/0/0 |

(The TM better counts follow the first verifier's reference rule; with the
second verifier's, COLI where its DD branch agrees to 1e-13 and else where
the 256-bit values agree, they are 2133/2133/2132/2119/1844. New NaN counts
only referenced rows here.) Every one of these 114 worse or silent route
entries is an accepted exception listed below. Against f2adce4: v1 27/33/31/41/0 rows worse, of
which 15/26/26/24 are new NaN (the chart tests return to NaN boxes that
f2adce4 got right but that were NaN or wrong at 09b2c74; the others are
f2adce4's gains given back to 09b2c74's level); CT 0/1/1/0/0; SW 4 on the
interpreted route (the double real pole, now NaN as at 09b2c74); TD 48 per
route (`tests/data/contour_unresolved.txt`, NaN by design); MS, NR, g1 and
TM none. Finite and wrong by more than 1e-6 where f2adce4 was right: v1 395
(generated, SymJIT; J* below) and v1 14736 on the generated route (0.65, the
value of 09b2c74; its hand-written route is NaN, R8 below).

- **Vanishing Gram determinants** (the verifier's finding on f2adce4). Box A
  (`4 1.0 7.83411141296995 0.0 0.05539849041093991 1.2025720308924596e-10
  0.44413758479240445 0.9771700504003817 0.18581901508118223 0.0
  0.05539865304260027 -6.430669304543917e-07 0.05539865304260027
  -6.430669304543917e-07 0.0 0.0`, -25.40966982844103 + 0.884429096461921i):
  f2adce4 O(30) wrong on every binary64 route in all 24 relabellings, now
  within 3.3e-14/3.6e-14/5.1e-14/6.4e-14 (hw/gen/expr/jit) in all 24
  (09b2c74: 12 within 1.39e-13, 12 non-finite). Box B (`4 1.0 0.0
  3.598382043529174 24.453495802712766 24.453495802712766
  -1.255476097339391e-09 502241.0517849417 0.6808521119960873
  -0.02266926845550123 0.02844863278465547 0.0 0.0 0.0 24.453495802712766
  0.0`): f2adce4 4.7e-3 in all 24, now 2.2e-9 (SymJIT 4.9e-9) in all 24
  (09b2c74: 2.2e-9 in 12, non-finite in 12). Both are rows 1 and 2 of
  `tests/data/contour_gram_rounding.txt`. Of the 26 boxes of v1 that 09b2c74
  returned as NaN and f2adce4 as finite values wrong by up to 2.8e2, 11 are
  NaN again, 14 right and one (v1 5151, 4.1e-6) within 10 kappa_1ulp
  (below); 7 boxes that 09b2c74 already got wrong by more than 1e-6 are NaN,
  none that it got right; 23 boxes that f2adce4 got right (NaN or wrong at
  09b2c74) are NaN again. On the 1,649 referenced v1 rows with
  `|Gram|/s³ < 1e-15` (hw/gen/expr/jit): beyond 1e-6 at 09b2c74
  55/56/57/57, f2adce4 61/59/62/64, now 40/40/39/41, every one of them also
  beyond 1e-6 at 09b2c74; non-finite 141/142/138/141, 11/11/11/9, now
  16/18/19/17. The largest errors there are 4.3 (hw), 1.6 (gen) and 9.0
  (expr, jit), on rows 09b2c74 gets as wrong (5.5e2 at 09b2c74 and
  f2adce4).
- **The tests' rows, worst of the 24 relabellings** (hw/gen/expr/jit): the
  vanishing-Gram box of `tests/d0_vanishing_gram.rs` 2.6e-14/1.9e-14/
  3.4e-14/3.0e-14 (09b2c74 3.6e-11); the seven boxes of
  `tests/data/contour_regressions.txt` at most 7.7e-12 (09b2c74 up to 1.3e2);
  the nine of `tests/data/contour_gram_rounding.txt` at most 1.6e-11 but row
  2 (box B); `tests/data/two_mass_conditioning.txt` at most 5.7e-14; 199 of
  the 200 boxes of `tests/data/near_threshold_boxes.txt` within 3.92e-12 and
  line 73 at 3.2e-10/5.6e-11/1.35e-11/2.4e-10.
- **NinjaRS master calls.** Of the 309 distinct D0 calls (MS), 99 (hw), 191
  (gen), 191 (expr), 219 (jit) and 200 (dd) change their bits against
  09b2c74 (f2adce4: 107, 206, 217, 215, 221); the worst errors against
  COLLIER are 1.43e-12, 1.42e-12, 1.29e-12, 5.17e-12 and 4.54e-15 (f2adce4
  1.85e-12, 1.72e-12, 1.83e-12, 5.17e-12; 09b2c74 3.60e-11, 3.59e-11,
  8.89e-12, 3.41e-11). The 534 C0 calls keep their binary64 and DoubleFloat
  bits (worst 8.3e-14, 9.1e-14, 6.9e-14, 6.2e-14). On NR, D0 (3,510 calls)
  worst 7.53e-11, 7.48e-11, 7.51e-11, 2.58e-11 (f2adce4 the same, SymJIT
  2.43e-11; 09b2c74 SymJIT 1.66e-11) and C0 (4,134) unchanged. No call of MS
  or NR is worse than f2adce4 or 09b2c74 on any route. At `Float` 256 bits
  (native/interpreted; errors against the 512-bit value): MS D0 moves on
  308/303 of 309 calls against 09b2c74, by at most 4.5e-71/1.3e-70, and on
  157/160 against f2adce4, by at most 5.3e-72/8.4e-72; the C0 calls equal
  f2adce4's; NR D0 moves on 3,331/3,361 of 3,510 against 09b2c74 (at most
  2.0e-66/1.7e-67, where 09b2c74 was that far off) and 2,552/2,603 against
  f2adce4 (at most 5.3e-69/1.1e-69). No MS or NR call is more than ten times
  worse than f2adce4 at 256 bits (above 1e-70).
- **`Float`, rows worse than 09b2c74 against COLLIER** (native/interpreted):
  v1 3/27 at 128 bits and 0/0 at 256; CT 9/9 at 128 (eight relabellings of an
  on-shell scan point within 10 kappa_1ulp through an on-shell-breaking move,
  and CT 337) and 1/1 at 256 (CT 337); MS none; g1 none at 256 bits; TM
  none at 128 and 256; SW 4/4 at 128 (four relabellings of a box with a mass
  one ulp from an invariant, within 10 kappa_1ulp) and none at 256, where
  1,184 (native) and 1,180 (interpreted) values that 09b2c74 returned
  non-finite are now right (the soft-box relabelling). None is worse than
  f2adce4, and none is finite and wrong by more than 1e-6 where 09b2c74 was
  right or non-finite, on these sets' referenced rows. The rows are listed
  below. The per-row comparison of the oracle sweeps on 2026-10-21 found
  four `Float` boxes, caused by the Symbolica pin, that are finite and wrong
  by more than 1e-6 where 09b2c74 was right or non-finite (first section).
- **Still wrong, as at 09b2c74** (not regressions; the largest binary64
  errors of the sets): v1 6671 (`0CCC` collinear: hand-written 4.3,
  interpreted and SymJIT 9.0, generated right), the C0 v1 30180 (SymJIT 40,
  the other routes NaN), v1 14736 (generated 0.65, SymJIT 0.44) and 9649
  (generated 1.6); the streams' sweep box `4 1.0 0.08938220565009944
  -24.09653762111702 -0.8946129797968647 0.0 0.1941275888116677
  0.08938220565009944 0.6383507753193867 0 0.25 0 0 0 0.6383507753193867 0`
  (SW 22062 and its relabellings, against COLLIER where its COLI and DD
  branches agree, in 16 of 24: every binary64 route wrong by 2.8 to 4.4 times
  the value in 4, SymJIT by 2.5e2 in 4 more where the other routes are NaN;
  DoubleFloat within 1.2e-11), SW 24778 (generated 7.2e6, SymJIT 2.0e7;
  09b2c74 1.2e8 and 2.0e7) and SW 23555 (`4 1.0 0.04370275218626788
  8.017760183204489 -3.3132567693387864 0.04370275218626788
  0.018500872985981687 0 0.04370275218626788 -0.0039588657598020865 0 0 0 0 0
  0`: every route, DoubleFloat and `Float` included, returns a finite part of
  exactly 0, where COLLIER's two branches agree on 496 + 370i).

### Gates

- **Full suite** (`cargo test --release --locked --features
  generated-evaluators --no-fail-fast -- --test-threads=1`, with the
  checkout's local root `Cargo.lock`, untracked as at 09b2c74): 264 passed, 0
  failed, 9 ignored in 62 test binaries (f2adce4: 242 passed and one
  failure, the shell check whose model is corrected above).
- **Oracle sweeps** (`tests/oracle_sweep.py`, seeds 1 to 4, C0 and D0, native,
  `--generated` and `--expression`, the high-precision line at 128, 256 and
  512 bits): the 36 failure lists are 09b2c74's, but for two documented boxes.
  On seed 2, in all nine configurations, 8 relabellings of the complex
  one-mass box `4 1.0 -0.7698139610464303 -1.0396864914415214
  -29.998775868631494 81.22865927661125 8.756308210934074 0.25 0 0 0.25
  -0.018035862285877242 0 0 0 0` fail as `analytic`: OneLOop, the sweep's
  oracle, is wrong there (one-mass boxes with a complex mass, above) and
  COLLIER agrees with the candidate to 6e-16. On seed 3 at 128 bits, 16
  relabellings of `4 1.0 0.25 0.25 1.0 4.653123451185273 2.2370332401120216
  2.25 2.2370332401120216 -0.0013515238817967694 0.25 -0.0010321989957060157 0
  0 1.0 0` move from `analytic` to `binary64` on the three routes: their
  binary64 values keep 8.4e-9 against OneLOop, as at 09b2c74, and their
  128-bit values, off by 1.6e-3 at 09b2c74, are now right. Every other list is
  identical.
- **Instructions per binary64 D0 call** (perf stat instructions:u,
  difference of 2001 and 1 repetitions) on the 22 NinjaRS master streams
  against 09b2c74: geometric mean -0.305%, at most +0.443% (syn-n6-r7;
  syn-n6-r5 +0.336%, syn-n6-r6 +0.329%, the other 19 streams -0.007% to
  -0.770%), within the 0.5% gate on every stream.
- **Definitions** 93,730,882 bytes (gate 100,663,296; headroom 6,932,414);
  the complete D0 expansion fits `tests/full_expansion.rs`'s 10M budget.
- **Regeneration**: a second `generate_native` and `rebuild_evaluators D0`
  from the committed sources gives identical SHA-256 for every asset and
  generated file; `cargo metadata --locked` passes in the three build roots.
  The C0 SymJIT asset is not rebuilt (as in PR #9's own regeneration): from
  the current expressions `rebuild_evaluators C0` gives 85,547 bytes
  (`7a7bd442...`) instead of the committed 102,902 (`f8c7109a...`); the
  binary64 C0 values of the NinjaRS master calls (MS, NR) are bitwise those of
  09b2c74 on every route, SymJIT included. (Rebuilt on 2026-10-21, above.) `src/sheet_exact.rs` still reads
  the debugging switches `ZZ_GEN_LOG` and `ZZ_GEN_DD` (from 3cbe08d).

### Accepted regressions against 09b2c74 (decision of 2026-10-20)

The user accepted the following route entries as documented exceptions. No
other binary64 route entry is more than ten times worse than 09b2c74 and
above 1e-12, and no other finite value is wrong by more than 1e-6 where
09b2c74 was right or non-finite, on the sets above (the first verifier's
sets, the streams' sweep and the tests' rows). The second verifier's fresh
sweep found 45 more binary64 route entries on 17 of its 36,840 rows, 3 of
them silent; after the fixes of the 2026-10-21 section 25 entries on 12 rows
remain, none silent, listed there. The adversarial sweeps of 2026-10-21
found many more, silent ones included (first section). kappa_1ulp is the
largest relative change of D0 when one of the ten real binary64 inputs (the
six invariants and the real and imaginary parts of the four masses; not
mu²) moves by one ulp in either direction, evaluated at 256 bits where
09b2c74 and the candidate agree: a row within 10 kappa_1ulp is justified
(class J), as no algorithm that rounds its inputs once can promise better;
J* rows are within 10 kappa_1ulp only through a move that breaks an exact
input equality (an on-shell or equal-mass relation).

- **Route rounding of the contour chart's arguments (R3)**, the same at
  f2adce4 (errors now / 09b2c74 / f2adce4):
  - v1 19098, SymJIT, 2.89e-12 / 1.38e-13 / 2.89e-12 (kappa 1.6e-15):
    `4 1.0 0.028456754273287505 28.53500714956581 11.340618430715825
    -0.2108511787556433 96.16211930117166 -59.84315524140586
    19.930972340236043 -6.579379864209245e-05 19.930972340236043
    -6.579379864209245e-05 28.53500714956581 -0.42841797262874637
    3.8975973963186417 -8.175209021663547e-12`.
  - v1 19320, interpreted, 1.18e-11 / 1.06e-12 / 1.18e-11 (kappa 4.4e-15):
    `4 1.0 -0.011597221745223632 25.285481364080724 6.585614318476484
    0.030754490595793042 242.05052338832093 -210.8487715706494
    25.285481364080724 -3.4401499278722525e-11 25.285481364080724
    -3.4401499278722525e-11 0.0 0.0 0.030754490595793042 0.0`. The line
    products also lose on the hand-written route here (5.2e-13 against
    4.4e-14 with `y - z`), but no product rule separates this box from the
    vanishing-Gram boxes that need them.
  - CT 2168, SymJIT, 4.54e-12 / 2.55e-13 / 5.32e-12 (kappa 3.8e-16):
    `4 0.01 0.0027763524551391383 0.0013364056189293424 0.05120181816720371
    0.0008105366415512052 0.03220975168078065 0.006587112684859578
    0.027065858857493085 0.0 0.01994971052861607 0.0 0.0035726174395936216
    0.0 0.030735674662001472 0.0`.
  Each loss is reproduced by the route's own rounding of the chart's
  arguments (`ordered` on the hand-written route's chart inputs); a fix
  needs those arguments evaluated identically on every route. The
  candidate's worst binary64 route over 09b2c74's worst route is, at
  3a322d0, 4.51 (v1 19098), 11.05 (v1 19320) and 0.99 (CT 2168); on the R6
  rows below 3.24 (3.25 at 59b96e5), 1.00, 1.00 and 1.52 (CT 38, 43, 48,
  55) and 1.25 (g1 9239).
- **The CT 31-70 scan around a vanishing Gram determinant (R6)**, the same at
  f2adce4: `4 1.0 6.329201971579061 102.98802777639872 3.3205818912242475
  3.320581891224248 13.28232756492699 51.33798400005867 3.343448813357665 0.0
  3.343448813357665 0.0 3.343448813357665 0.0 0.0 0.0` (CT 38) and its
  neighbours in the last digits: CT 38 generated 5.527e-12 / 6.149e-14 /
  5.481e-12 and interpreted 5.850e-12 / 2.712e-13 / 5.809e-12 (at 3a322d0;
  5.56e-12 and 5.83e-12 at 59b96e5); CT 43 generated
  1.26e-11 / 1.15e-12 / 1.26e-11; CT 48 SymJIT 2.58e-11 / 3.02e-13 /
  2.58e-11; CT 55 SymJIT 1.97e-11 / 1.03e-12 / 1.96e-11 (kappa 5.549e-15).
  On the 40 rows of this scan the geometric mean of the error per binary64
  route is 1.1e-11 to 1.3e-11 at 09b2c74 and 9.7e-12 to 1.3e-11 at f2adce4
  and now (also without the `r1` complements), single rows 6e-14 to 6.5e-11:
  09b2c74 had one lucky route on these rows. The error comes from the
  rounding of the three `tfun`'s arguments in `general`, not from `alpha`.
- **g1 9239 (R6)**, generated 2.58e-11 / 1.26e-12 / 2.58e-11 and interpreted
  2.57e-11 / 1.48e-12 / 2.57e-11 (kappa 1.0e-16): `4 1.0 0.0
  -121.2552217479067 -138.88837706189003 -0.2362666283315987
  0.1454848278533424 -0.04327231551251378 0.0 0.0 0.6217945335910897 0.0
  4.0386278704465886 0.0 0.1414204746299639 -9.099246028823919e-07`. In one
  `r1` call, the complements `1 - x` of 14dd171 break an error cancellation
  between the logarithms and the dilogarithm (2.4e-8 with them, 3.5e-12
  without); taking them only where the hand-written kernel does fixes this
  row but makes v1 6738 (to 9.7e-10), 13553 (to 5.7e-8), NR 5532 (to
  1.2e-11) and 8 g1 boxes worse.
- **NaN beats wrong.** NinjaRS detects a non-finite master and rescues it in
  higher precision, but cannot detect a silently wrong one. So a NaN where
  09b2c74 returned a finite value already wrong by more than 1e-6 is
  accepted:
  - N-bbad, 9 entries, where 09b2c74 was wrong by 9.8e-6 to 0.77 (now NaN):
    v1 2057 SymJIT (09b2c74 9.3e-4), v1 3794 hw and SymJIT (1.2e-4,
    3.4e-4), v1 9649 interpreted and SymJIT (0.77, 9.8e-6), v1 18033 on
    all four routes (5.6e-4, 1.4e-3, 6.7e-4, 6.6e-4); the chart tests cannot
    resolve these charts in binary64.
  - R8, 78 binary64 entries where 09b2c74 was wrong by 0.25 to 3.5e2: v1
    10082 (all four routes, 3.5e2), 14736 (hw, 1.1) and 17188 (all four,
    0.92 to 5.8); CT 337 (all five routes; open limitations below) and eight
    relabellings each in CT (rows 344 to 363) and SW (rows 4062 to 4082) of
    the conic singular at a massless corner (0.25 on every binary64 route;
    open limitations below); and at
    `Float` 128 and 256 bits CT 337 (4 entries; 09b2c74 wrong by 81 to
    3.4e2).
- **Within 10 kappa_1ulp (J)**, now / 09b2c74 / kappa_1ulp: v1 333 SymJIT
  1.79e-12 / 1.01e-13 / 7.4e-13; v1 5151 on all four routes 4.14e-6 /
  non-finite / 8.4e-3 (the only finite value wrong by more than 1e-6 where
  09b2c74 was non-finite); v1 16427 SymJIT 2.14e-11 / 1.28e-13 / 7.9e-11;
  v1 18577 SymJIT 1.14e-11 / 2.23e-13 / 1.7e-10; TM 65774 hw and gen
  2.66e-12 / 1.58e-13 / 2.4e-12; TM 103232 hw, gen and expr 5.85e-12 /
  2.92e-13 / 7.7e-12; TM 103983 SymJIT 1.42e-12 / 1.06e-13 / 1.9e-12; and at
  128 bits v1 16793 native 8.75e-11 / 2.31e-12 / 5.1e-7 (4 tracked bits) and SW 36841, 36844,
  36855 and 36858 (four relabellings of `4 1.0 0.0 11.923773121437657
  10.57262939762882 0.04061179735123128 11.923773121437657
  0.04061179735123127 0 0 0 0 11.923773121437659 0 0.04061179735123128
  -6.341526100574037e-06`, a mass one ulp above two invariants) native
  3.29e-12 and interpreted 1.17e-12 / 7.8e-17 / 18.6 (0.51 without
  on-shell-breaking moves; 10 and 9 tracked bits), the same at f2adce4; and
  at 128 bits the box `4 1.0 -8.493998272567758 40.673484401155186
  0.045772794745771575 0.6178812442530255 1.0 1.3123023694541682 1.0 0.0
  1.0 0.0 0.0 0.0 0.04577279474577158 0.0` of the seed-6 oracle sweep (`p3²`
  one ulp below `m4²`, `m3 = 0`) in 8 relabellings, native, generated and
  interpreted, 6.7e-8 and 1.8e-7 / 1.3e-14 and 7.9e-15 against OneLOop in
  quadruple precision (at least 22.4 accurate bits over the 24
  relabellings, 46.1 at 09b2c74), kappa_1ulp 0.94 (the move that puts `p3²`
  onto `m4²`; 7.8e-2 without it), the same at f2adce4, 192 and 256 bits
  unchanged. At `Float` precision the binary64 inputs are exact, so binary64
  conditioning alone does not bound these rows' errors: they are justified
  by that conditioning (the inputs carry binary64's rounding) together with
  numerica's tracked precision, which reports the loss (the tracked bits
  given).
- **Within 10 kappa_1ulp only through an on-shell-breaking move (J*)**, now /
  09b2c74 / kappa_1ulp (without such moves): v1 395 generated 5.72e-6 /
  6.04e-7 / 1.1e-6 (7.8e-8) and SymJIT 3.65e-6 / 3.18e-7 (silent: finite
  and wrong by more than 1e-6 where 09b2c74 was within 1e-6); CT 778
  interpreted 1.11e-12 / 9.58e-14 and SymJIT 1.13e-12 / 6.40e-14 / 1.8e-11
  (6.4e-15); at 128 bits the eight relabellings CT 76, 78, 79, 80, 85, 87, 95
  and 96 of an on-shell scan point, native and interpreted, 3.43e-12 /
  3.4e-15 / 1.8e-11 (6.4e-15), 43 tracked bits (about 38 accurate).
- **`Float` at 128 bits next to a vanishing Gram determinant (F-R1)**, from
  14dd171's expression changes (now / 09b2c74 / f2adce4, tracked bits now):
  v1 7952 native 2.13e-11 / 3.3e-18 / 1.03e-11 and interpreted 1.85e-11 /
  3.3e-18 / 1.85e-11 (40 bits; 09b2c74 76; fixed on 2026-10-21, 3.3e-18 at
  73 bits); v1 12595 interpreted 1.89e-10 /
  1.40e-11 / 2.06e-10 (25 to 39 bits, as at 09b2c74); v1 15453 native
  5.24e-12 / 4.3e-16 / 5.18e-12 and interpreted 2.21e-11 / 4.3e-16 /
  2.19e-11 (38 to 41 bits; 09b2c74 55 to 57). 256 bits are right.
- **The 0RRC collinear box at 128 bits from the Symbolica pin (F1)**: `4 1.0
  50.261921198182165 0.15614357216746133 82.77728497126748
  1.6038370763317959e-13 0.2547782935219607 -12.782604724181319 0.0 0.0
  16.407592918401335 0.0 82.77728497126748 0.0 15.201391682789128
  -0.00022669601519667755` in all 24 relabellings, interpreted, 8.34e-9 /
  2.75e-10 / 8.00e-9 at 30 tracked bits (the old pin e679e8c1 gives
  2.9e-10); the native route is within ten times of 09b2c74 and 256 bits
  are right.

## Contour box near a vanishing Gram determinant (2026-10-19)

Boxes with two nearly parallel external momenta (their invariant next to its
threshold, e.g. two Higgs bosons nearly at rest relative to each other in
gg → HHH) take the contour representation. The NinjaRS gg → HHH box of
`tests/d0_vanishing_gram.rs` lost 3.4e-11 to 3.6e-11 in binary64 (native,
SymJIT) and 7.5e-12 interpreted; it is now within 1.9e-14 to 4.1e-14 on every route.

- **Cause.** Two of the canonical relabelling's three `tfun` have a contour
  direction nearly parallel to their line (`g + beta h` 1.4e-5 of `g`), and
  one pole within 5e-6 to 7e-5 of the root of each line edge; each edge's
  `s3` term rounded `y - z` differently. The offset now comes from Vieta's
  product with the poles' own `a1 = g + beta h` where it cancels by more than
  64 ([PRECISION.md](PRECISION.md)); since the section below, only where `a1`
  itself cancels by more than 64.
- **NaN at an exactly vanishing Gram determinant in binary64.** `K` of one
  contour is `b (g + beta' h)` of the other; where it rounded to zero
  binary64 returned NaN, on every route: the reported box gave NaN in native
  code only, but at 09b2c74 28% to 40% of the 1-ulp perturbations of all six
  invariants of that box gave NaN on every binary64 route (hand-written,
  generated, interpreted and SymJIT). The second contour is used then: none
  of the 3,000 perturbations (1 to 6 ulps, 1e-16 to 1e-9 relative, equal
  `p1², p2², p4²`) is non-finite on any route, all within 1.7e-13.
- **Scan.** `tests/data/near_threshold_boxes.txt` (200 random physical boxes,
  `tests/generate_near_threshold_rows.py`, OneLOop 3.6 quadruple-precision
  references): every binary64 route within 5e-12 on 199 rows (3.2e-12 at
  most; 3.92e-12 in the final candidate, SymJIT), where 34 were beyond it and
  22 beyond 1e-9 before (OneLOop's double
  precision: 32 and 16). On 1,000 more such boxes (seeds 2 to 6) 4 to 6 per
  route remain beyond 1e-11 (at most 3.2e-11), against 110 to 117 before; on
  fresh seeds (101 to 105) up to about 8e-11.
- **Remaining.** Line 73 of the scan keeps 1.3e-11 (interpreted) to
  3.2e-10 (hand-written), as before (OneLOop 5.5e-11; the final candidate
  1.35e-11 to 3.2e-10): a nearly double contour direction in one `tfun` and
  nearly coincident poles next to an edge's end in the others, whose
  quadratic `s3` terms cancel.

## One-mass boxes with a complex mass (2026-10-19)

- **OneLOop's `boxf1` is wrong for a complex mass.** It normalizes the
  roots `X` of its quadratic by the complex `sqrt(m²)` and takes the
  logarithm of a dilogarithm argument `X r34/r13` as `log X + log r34 -
  log r13`. The normalization turns `X` by half the mass's phase, across the
  negative real axis for a root next to it, while the integral is analytic
  there. In `4 1.0 P 14.78 12.26 -18.32 15.39 -17.48 0 0 0 0 0 0 3.018
  -0.302` OneLOop 3.6 (double and quadruple precision) jumps between
  P = -0.06 and -0.05 from -0.0250 - 3.2e-4i to 0.0254 + 1.87i, and gives
  6.11 + 383i at P = -1e-6 for -0.0599 - 8.2e-4i. Of 3000 random one-mass
  boxes (|Im m²| from 1e-3 to 0.5 of Re m²) 131 are wrong by 0.3 to 7 of the
  value, and the same 131 with the widths divided by 1e6: OneLOop's D0 does
  not tend to its real-mass value there.
- **The expressions take Denner and Dittmaier's sheets** for a mass with a
  width (arXiv:1005.2076, eqs. (3.82)-(3.83), stated there for any real
  momenta and complex masses): the unnormalized roots `u = X sqrt(m²)/|sqrt(m²)|`
  and the ratios `Y23/Y02`, `Y13/Y01`, `Y03/m²` each with its principal
  logarithm (`box_integral::complex_mass_sheets`); real masses keep
  OneLOop's sheets and their bits. Where the two roots lie on opposite lips
  of the negative real axis (next to each other near a collinear limit),
  their principal sheets differ and the dilogarithm pairs cancel as
  `1/(X1 - X2)` (1e-16 became 6e-8 in binary64): the second root then takes
  the first one's lip, and the change of its terms, a multiple of `4 pi²`,
  is rounded and added back.
- **Validation** against COLLIER 1.2.9 in quadruple precision (its COLI and
  DD branches agree to 1e-15): all 3000 random boxes and the 24 relabellings
  of the 131 within 8e-13 in binary64 on every route (native, generated,
  interpreted, SymJIT) and 2.5e-15 at 256 bits; 1000 boxes next to a
  collinear limit and to `r13 r24 = r12 r34` at once within 5e-12 (before:
  41 wrong, the others up to 2.4e-7); with |Im m²| of 1e-11 of Re m²,
  2000 boxes within 3e-9 of the real-mass expressions. A direct
  Feynman-parameter integral (primary sectors, contour deformation, nested
  tanh-sinh) reproduces the reproducer at P = -1e-3 to 2e-11 and at
  P = -1e-6 to 1e-9. `tests/d0_one_mass_width.rs` checks 15 rows
  (`tests/data/one_mass_width.txt`, references from the formula at 40
  digits) in every relabelling. Real-mass one-mass boxes and every other
  mass pattern are bitwise unchanged on every route.
- Two-mass boxes with complex masses: see the next section.

## Two-mass boxes with complex masses (2026-10-19)

- **OneLOop's `boxf2` (and `boxf5`, which relabels opposite masses into it)
  is wrong for complex masses**, in the same way as `boxf1`: its roots `X`
  are normalized by the complex `sqrt(m3²)` and `sqrt(m4²)`, which turns them
  against Denner and Dittmaier's `u = X sqrt(m4²)/sqrt(m3²)` across the
  negative real axis. On that sheet the continued dilogarithm of an argument
  next to one (`X r24/r12` = 1.0005 in the reproducer) takes the wrong side
  of its branch point, and the terms are off by `4 pi²`. In
  `4 1.0 0.0462 -4.297 12.27 10.74 -31.21 -13.06 0 0 0 0 0.2161 -0.00173
  1.556 -0.00161` OneLOop 3.6 (both precisions) and these expressions gave
  0.0782 + 0.0831i for -7.16e-4 + 0.0831i (COLLIER quad, Denner and
  Dittmaier's formula in mpmath, and a direct Feynman-parameter integral to
  2e-8). Random sweeps, against COLLIER 1.2.9 in quadruple precision: per
  mass pattern (00MM, 0MM0, MM00, M00M, 0M0M, M0M0) 8 to 18 of 2000 boxes with
  |Im m²| from 1e-3 to 0.5 of Re m² wrong by 0.6 to 17 of the value (0.4% to
  0.9%; masses 0.1 to 20 and invariants of either sign from 0.03 to 30,
  log-uniform; the two-mass verifier's sampling, masses 0.03 to 10 and
  invariants uniform up to 30 or log-uniform from 1e-6 to 50, gave 63 to 83
  of 3000 per pattern, 2.1% to 2.8%, with OneLOop's double and quadruple
  precision wrong in the same rows: the rate depends on the sample); 2 to
  10 of 500 per pattern with one real mass; 3 to 11 of 1000 with the widths
  divided by 1e6; 4 to 10 of 500 next to a collinear limit and to
  `Y02 Y13 = Y01 Y23` (by up to 9e4, and 2 to 10 more lost 1e-8 to 0.1 in
  binary64); 2 of 200 boxes with a real mass on shell (all relabellings).
  OneLOop is wrong in the same rows.
- **The expressions take Denner and Dittmaier's two-mass sheets** whenever a
  mass has a width (eqs. (3.78)-(3.80), stated for general momenta and
  complex masses): `u`, the ratios `Y23/Y02` and `Y13/Y01` and the roots
  `r031 = r14/rotation`, `r032 = 1/(r14 rotation)` of `m4² + Y03 x + m3² x²`,
  each with its principal logarithm, through the same
  `box_integral::complex_mass_sheets` as the one-mass box (including its
  winding correction for roots on opposite lips). Those terms are one
  registered function of the roots, ratios and complements
  (`__olo_box_two_mass_sheets`, `box_integral::two_mass_sheets`), called
  from every two-mass sector: inlined, every occurrence of a root carried
  its whole expression, and the definitions grew from 97 MB to 209 MB (sector
  5 alone 98 MB), past the bounds of `tests/expression_construction.rs`;
  they are now 97.7 MB (+0.4%). With a real `m4²` the
  logarithms of `Y01/Y12` and `Y02/m4²` are differences of those of the
  `-i0` invariants. A real `m4²` on shell with a massless line (`Y01` or
  `Y02` zero) takes the formula with lines 0 and 3 exchanged, as Denner and
  Dittmaier prescribe (the same roots inverted); a real `m3²` on shell
  (`Y13` or `Y23` zero) drops that dilogarithm pair. Real masses keep
  OneLOop's sheets and their bits.
- **Validation** against COLLIER in quadruple precision (COLI and DD
  branches, fed the exact binary64 inputs; where they agree to 1e-10) and
  the formula at 40 digits: after the change no row of any of these sweeps
  is wrong. Binary64 worst cases on the native, generated, interpreted and
  SymJIT routes: 4e-13 for random and one-real-mass boxes, 1e-12 with
  narrow widths, 6e-9 to 1e-8 next to collinear limits (where the old
  expressions lost up to 6e-7 in rows they got right: the new ones are more
  accurate by more than 10 in 140 of those rows and less accurate by more
  than 10 in 5, all below 3e-11); at 256 bits all rows agree with the
  formula to the 18 printed digits. The 24 relabellings of all 255 formerly
  wrong rows agree within 4e-14 (collinear rows 1e-8).
  `tests/d0_two_mass_width.rs` checks 17 rows (`tests/data/two_mass_width.txt`)
  in every relabelling on every binary64 route, in DoubleFloat and at 128
  bits. One-mass, three-mass and four-mass boxes and all real-mass boxes are
  bitwise unchanged on every route (2400 boxes of all 16 patterns, 2000 real
  one-mass, 4800 real two-mass including collinear ones, 2400 real on-shell
  relabellings, the D0 calls of the recorded NinjaRS master streams, and
  9000 complex one-, three- and four-mass boxes), and the native code of the
  other families is byte-identical. D0 oracle sweeps (`tests/oracle_sweep.py`,
  seeds 1-4, native, generated and expression routes) give the same failure
  lists as before. Retired instructions per binary64 D0 call (perf stat,
  difference of 2001 and 1 repetitions) against 09b2c74: the 22 recorded
  NinjaRS master streams within 0.002%; the other figures depend on the
  sample. Real two-mass boxes +0.4% (23,673 to 23,763; 500 random boxes);
  complex two-mass boxes -2.5% to +4.4%: on this stream's 500 random boxes
  per sample -1.2% to -1.5% (00MM), -0.1% to -0.3% (0M0M) and -2.3% to -2.5%
  (00MM with one real mass), on the two-mass verifier's random samples +4.4%
  (00MM, 28,403 to 29,649), +2.7% (0M0M) and +0.3% (one real mass); the
  on-shell boxes with one real mass, in all relabellings, +14% to +24%
  (19,938 to 22,810 on this stream's 500 rows, 17,852 to 22,156 on the
  verifier's).
- **A reference corrected**: the second box of
  `tests/d0_collinear_limits.rs::collinear_limits_at_every_precision`
  (complex `m2²`, real `m3²`, next to a collinear limit) had OneLOop's
  quadruple-precision value, 0.0338 + 0.1177i, which is wrong: COLLIER's two
  branches and the formula give -0.1774 + 0.1177i (to 1e-19), and so do
  these expressions now. Its reference is the formula's value; the
  tolerance is unchanged.
- **NinjaRS**: D0 values of complex two-mass boxes change in their last bits
  (where they were right). Six cases of the rank <= n+1 bitwise fixture
  (`edge-low-rank-n5-r0` to `-r3`, `edge-many-n7-r6`, `-r7`: their `mixed`
  lanes) contain such boxes (44 in all; right before and after, within
  2e-14 of COLLIER), so their bits change once NinjaRS uses this revision.

## Contour-box regressions of the combined change (2026-10-19)

The D0 oracle sweeps (seeds 1 to 4, every row checked against its 256-bit
value) found three contour boxes that the line offsets and second contour
above made worse than 09b2c74. Worst binary64 error over the 24 relabellings
and the hand-written, generated, interpreted and SymJIT routes
(`tests/d0_contour_regressions.rs`, references COLLIER 1.2.9 in quadruple
precision fed the exact binary64 inputs):

| Box | 09b2c74 | line products (9a898ee) | now |
|---|---|---|---|
| three complex masses (`4 1.0 0.0 596.64 -14.72 1.0 9.0 -0.411 ...`) | 2.9e-12 | 3.9e-10 | 2.9e-12 |
| three real masses (`4 1.0 0.01348 0.01433 50.50 -0.4886 ...`) | 5.8e-13 | 1.7e-11 | 5.7e-13 |
| `p4 = 0`, `p1² = s12 = Re m1² = Re m4²`, `s23` one ulp below, `m2 = 0` | 130 times the value | NaN | 7.7e-12 |
| the same with `s23` 1e-9, 1e-4 (relative) below `p1²` | 1.7, 8.1e-6 | 4.3, 2.5e-5 | 2.1e-12, 1.3e-12 |
| relabelled, `p3²` 1e-11, 1e-7 below `s12` | 71, 1.5e-2 | 170, 5.9e-2 | 1.2e-12, 1.2e-12 |

- **The line products only for a line nearly parallel to the contour
  direction.** A pole also lies next to a line edge's root where the conic
  nearly vanishes at the line's intersection with that edge; there `a1` is of
  the size of its terms, the product's polynomial `Q(u) - ratio B(u)`
  cancels at least as much as `y - z` (by 4e5 against 1e4 in the three-mass
  boxes), and the line's term cancels against the conic's term on the same
  edge, whose root lies next to the same pole: both must keep `y - z` from
  the same rounded pole. The products are now taken only where `a1 = g +
  beta h` cancels by more than 64 (`4096 |a1|² < |g|² + |beta h|²`), and not
  on an edge whose intersection with the line lies on the conic to within
  the square root of the rounding (`2^52 |Q - ratio B|²` below the sum of the
  conic coefficients' norms; with the product there the one-ulp box lost
  1e-5 at 128 bits). The first two boxes are back to their 09b2c74 errors
  (the second bitwise on the hand-written route).
- **A pole at a Feynman-parameter corner.** In the third box the line passes
  within an ulp of the corner (1, 0) of `zero_external`'s triangle, where the
  massless `m2` makes the conic vanish: a pole lies within 4e-31 of it, at an
  `x` next to 1 that binary64 resolves only to eps (the line product, exactly
  zero there, gave `log 0`). `zero_external` now takes the reflected labelling
  `(p1, p4, p3, p2, s23, s12; m1, m0, m3, m2)` where `m2` is massless and
  the line passes nearer (1, 0) than (0, 0): the corner is then at the
  origin, where the pole keeps its relative precision. In some relabellings
  the pole then lies next to x = 0 of an edge whose line root is at the other
  end, and `r1`'s dilogarithms take the complements `1 - x` of their
  arguments from the poles (`y/z`, `y/(y - z)`, `(1 - y)/(1 - z)`,
  `(y - 1)/(y - z)`, through `sheet_exact::complement_difference`): from the
  rounded quotient a pole 7e-16 from x = 0 lost 8% of `log(1 - x)` on a
  winding sheet (1.2 times the value in 8 relabellings, at 09b2c74 too). The
  hand-written kernel forms a complement only where its dilogarithm takes
  `log(1 - x)` on a winding sheet or has an `x` that rounds to one.
- **An `a1` at the rounding level.** Where the selected contour's `a1` rounds
  to zero, the products take `2^-52 g` in its place: the offsets are
  proportional to it, and the logarithm of the common factor cancels between
  the line edges; with exact zero offsets each edge took `log 0`. Of 400
  boxes with the Gram determinant at the rounding level (seeds 201, 202 of
  `tests/generate_near_threshold_rows.py`), 112 were beyond 1e-6 on some
  route at 09b2c74 and 5 at 9a898ee (four of them O(1) on one or two
  routes); now 3, at most 5.1e-3 (below; the final candidate's chart tests
  keep that box within 4.8e-13).
- **`K` guard.** A first contour whose `K` vanishes where the second's does
  not is no longer selected when it encloses a pole either (the switch above
  applied only when it encloses none); no such box was observed.
- **Checks** (against 9a898ee and 09b2c74):
  - D0 oracle sweeps, seeds 1 to 4, native, `--generated` and `--expression`
    routes: all 12 failure lists identical to both; OneLOop-unstable rows
    counted as binary64-unstable drop from 364/364/376 (seed 3) to 348 and
    from 404 to 392 (seed 4).
  - Every one of the 37,642 captured sweep rows on the four binary64 routes
    against its 256-bit value: 112 to 156 rows per route improve by more
    than 10 times (most of them three-mass boxes); the only rows worse than at
    9a898ee are the 8 relabellings of one seed-1 box (below), wrong at both
    revisions.
  - The near-threshold scans: `tests/data/near_threshold_boxes.txt` as
    before (line 73 below); seeds 2 to 6: 4 to 7 rows per route beyond 1e-11,
    at most 4.0e-11 (9a898ee: 4 to 6, 3.2e-11; such rows move by 1e-11 under
    1-ulp perturbations on either revision); seeds 101 to 105: 3 to 5, at
    most 4.4e-11 (9a898ee: 7.8e-11).
  - The 309 distinct D0 calls of NinjaRS's master streams: worst 1.9e-12
    hand-written, 1.7e-12 generated, 1.8e-12 interpreted, 5.2e-12 SymJIT
    (9a898ee: 3.6e-12, 3.7e-12, 8.8e-12, 1.7e-11). Their binary64 bits
    change on 117 (hand-written), 202 (generated), 208 (interpreted) and 214
    (SymJIT) of them against 9a898ee.
  - Retired instructions per D0 call on the 22 NinjaRS `*.masters.json`
    streams against 09b2c74: geometric mean -0.12%, at most +0.29%
    (syn-n4-r5), at least -0.63% (9a898ee: +0.21%, +0.47%, -0.06%).
  - Definitions: 100,424,043 bytes (gate 100,663,296).
- **The sweep rows.** At 9a898ee seeds 1 to 4 of `tests/oracle_sweep.py`
  gave the same failure lists as 09b2c74 on every route, but comparing every
  evaluated row (all 24 relabellings) with its 256-bit value, four boxes had
  lost accuracy against 09b2c74: the three contour boxes of the table above
  (rows 1 to 3 of `tests/data/contour_regressions.txt`) and a two-mass box,
  fixed in the next section. At 9a898ee:
  - `4 1.0 0.0 596.6380017856613 -14.719542747253795 1.0 9.0
    -0.41134991169772017 0 0 0.17229848844808035 -0.0042830249130855775 9.0
    -0.48397362776576125 1.0 -0.00011332140135807317` (three complex masses,
    contour box). It lost up to 2.3e-10 hand-written, 1.1e-10 generated,
    3.9e-10 interpreted and 2.4e-10 SymJIT, where 09b2c74 kept 2.9e-12.
    OneLOop is unstable here (its two precisions differ by 1e-10).
  - `4 1.0 0.013477197248422343 0.014331576181943157 50.495439982011966
    -0.4886017458582275 0.014331576181943155 4.0 0 0 1.1039110268637602 0
    0.014331576181943157 0 4.0 0` (three real masses, contour box). It lost
    up to 9.1e-12 hand-written, 1.7e-11 generated and interpreted, and
    5.4e-12 SymJIT, where 09b2c74 kept 5.8e-13.
  - `4 1.0 0.01545852083001525 2.25 -0.32983766127195113 0.0
    0.01545852083001525 0.015458520830015247 0.01545852083001525
    -0.00013458303781508371 0 0 2.25 0 0.01545852083001525
    -0.00013458303781508371` (contour box, several on-shell coincidences). It
    was NaN on every binary64 route, where 09b2c74 was finite but wrong by 44
    to 128 times the value. OneLOop's double precision is off by 55 times.

## Two-mass boxes with both masses at or next to their shells (2026-10-19)

- **The previous section's sheets lost binary64 accuracy where both massive
  lines sit at or next to their shells**: a real mass with an invariant
  (with a massless line) equal to m² or within about 1e-6 of it, and a
  complex mass whose real part is at or next to its shell, or two complex
  such masses. Denner and Dittmaier's mass pairs take the arguments
  `u r031 = X r14` and `u r032 = X/r14`, and their quadratic at a root
  `-1/r03k` of `m4² + Y03 x + m3² x²` is `(Y01 - Y13/r03k)(Y02 - Y23/r03k)`:
  small there, so one argument is next to one. `1 - X r14`, formed from the
  rounded argument, kept only `|1 - X r14|` relative digits, and the
  dilogarithms on wound sheets (which carry `log(1 - x)`) and their divided
  differences lost the rest. The combined candidate's sweep regression
  `4 1.0 -4.400608205605747 3.4425584296359024 0.3420655554270402
  77.52023396188905 0.16951572574727045 0.06566799954955663 0 0
  0.06566799954955661 -0.0002531972626742262 0.34206555542704026 0 0 0`
  (`p3² = m3²` to 1.6e-16, `s23 = Re m2²` to 2e-16) lost 3.3e-11 native,
  6.8e-12 interpreted and 2.8e-11 SymJIT (09b2c74: 1.2e-15); the two-mass
  verifier's row with a real mass next to its shell in two invariants (1e-6
  and 4e-8) 4.8e-9; boxes exactly on shell 4.9e-11. On 4000 random boxes of
  this class (masses 0.1 to 10, adjacent or opposite, one real or none,
  |Im m²|/Re m² from 1e-7 to 0.3, one or two invariants per mass at
  Re m² (1 + d) with d = 0 or 1e-16 to 1e-4) 9a898ee lost more than 1e-8
  in 56 (up to 0.16 of the value), and in 60 of the 3600 relabellings of 150
  more; 09b2c74's sheets (OneLOop's, right on these rows) lost at most
  2e-10.
- **The mass pairs' complements now come from the channels'.** At a root,
  `(1 - X r14)(1 - X/r14) = X² - k14 X + 1` equals
  `(1 - X r34/r13)(1 - X r24/r12) r12 r13/r23` (the quadratic is
  `(r34 X - r13)(r24 X - r12) - r23 (X² - k14 X + 1)`). The caller forms the
  channel complements from the kinematics, as before, and passes
  `r12 r13/r23` (`Y01 Y02/(Y12 m4²)`) as a twelfth argument of
  `__olo_box_two_mass_sheets` (bound to an existing symbol of box_complex's
  definitions, so no symbol is created). A complement below 1/16 is that
  product over the other complement where the other is above 1/4; otherwise
  both are formed directly, as before. Next to `r14 = 1` (the threshold
  `Y03² = 4 m3² m4²`: equal masses with a vanishing invariant between them)
  both complements are small and `r14` is known only to the square root of
  its rounding; the direct forms share that error and it cancels between the
  pairs, which the product does not (two sweep boxes there lost 1e-9 with the
  product; the direct forms keep 5e-16 and 1.6e-12, as before). The mass
  pairs then take `complement_difference` with these complements, as the
  channels do. The
  exchanged formula (a real `m4²` exactly on shell) takes the complements of
  the inverse arguments as `-w/y` with `y = X r34/r13` itself rather than
  `-w/(1 - w)`, which lost `y`'s digits for a small `y`. The one-mass box is
  unchanged.
- **Denner and Dittmaier's two formulas are still chosen on exact zeros.**
  With the complements fixed, choosing the line-exchanged formula by
  conditioning (`|Y01 Y02| m3²` against `|Y13 Y23| m4²`, as the two-mass
  verifier suggested, or without the masses) left the near-shell rows within
  4e-14 either way, but moved 38 rows of the other scans by more than ten
  times (collinear rows up to 7.5e-11 from 2.1e-12; the worst collinear row
  went from 9.6e-9 to 2.8e-9). It is not used.
- **Validation** against COLLIER 1.2.9 in quadruple precision (COLI and DD
  branches with the exact binary64 inputs, taken where they agree to 1e-10)
  on 128,349 rows: the two-mass stream's and the two-mass verifier's scans
  (every complex two-mass pattern, one real mass, narrow widths, shells,
  near shells, collinear limits, equal masses, the 24 relabellings of
  on-shell boxes, and the 3-, 4- and one-mass patterns) and the 7,624
  near-shell rows above. No row is less accurate by more than ten times
  (and 1e-13) on any route (native hand-written and generated, interpreted,
  SymJIT, native and interpreted 256 bits); 1216 rows are more accurate
  (native). No row is off by more than 1e-8 (9a898ee: 116), and the
  near-shell rows are within 1.3e-13 (9a898ee: 0.16). The remaining rows
  beyond 1e-10 are the collinear ones of the open limitations below.
  `tests/d0_two_mass_width.rs` now also checks the 9 boxes of
  `tests/data/two_mass_shell.txt` (the sweep regression, the verifier's row,
  an exactly on-shell box and the worst random boxes by pattern; references
  from the formula in mpmath at 90 digits, which COLLIER's COLI branch
  reproduces to 1e-17) in all 24 relabellings: binary64 routes within 1e-12
  (measured 6.8e-16), DoubleFloat within 1e-15, and native and interpreted
  `Float` at 128 and 256 bits within their tracked precision (they keep at
  least 80 and 208 bits there; the 256-bit check now asserts at least
  `bits - 56` accurate bits, see the open limitations). 9a898ee fails both
  tests (876 failures). Every real-mass and one-mass row, the three- and
  four-mass rows and the NinjaRS master rows are bitwise unchanged on every
  route, including 256 bits: 0-, 1- and 2-mass real rows against 09b2c74,
  complex one-mass rows against bd619ca, all of them against 9a898ee
  (37,642 captured sweep rows and 29,366 curated ones, their complex
  two-mass rows aside). The D0 oracle sweeps
  (`tests/oracle_sweep.py`, seeds 1-4, native, generated and expression
  routes) give the summaries and failure lists of 9a898ee; against its
  captured rows, no row regresses and the 12 relabellings of the sweep
  regression above are back to 4.5e-16. Retired instructions per binary64
  D0 call (perf stat, difference of 2001 and 1 repetitions): the 22 recorded
  NinjaRS master streams within 0.0006% of 9a898ee (against 09b2c74 still
  +0.21% geometric mean, at most +0.471%); complex two-mass boxes +4.5% to
  +4.7% against 9a898ee on the samples of this section (1000 random 00MM and
  0M0M boxes each, 1000 each of 00MR and 0R0M with one real mass, the 4,000
  random near-shell boxes and the 3,600 relabelled on-shell rows above;
  29,535 to 30,858 for 00MM), real two-mass boxes (1000 random) unchanged.
  The
  definitions take 100,349,287 bytes (9a898ee: 100,402,551; the gate of
  `tests/expression_construction.rs` is 100,663,296).
- **NinjaRS**: of the 44 complex two-mass sub-boxes of the six V0 edge cases
  (`edge-low-rank-n5-r0` to `-r3`, `edge-many-n7-r6`, `-r7`), 10 change in
  their last bits on the native route (6 generated, 4 interpreted); they are
  within 7e-15 of COLLIER (1.9e-14 before). The re-bless that 9a898ee needs
  covers them.

## Float products and factors of ±1 (2026-10-19)

The `Float` routes (native code and interpreted expressions, as NinjaRS's
arbitrary-precision masters use them) were wrong on rows where binary64 was
right. In the D0 oracle sweeps (`tests/oracle_sweep.py`, seeds 1 to 4, all 24
relabellings: 37,642 rows, 25,645 of them with OneLOop's two precisions within
1e-9), the following numbers of rows were more than 1e-8 off OneLOop's
quadruple precision while binary64 was within 1e-8:

| Route | 128 bits | 256 bits | 512 bits | 1024 bits |
|---|---|---|---|---|
| native, before | 82 | 62 | 56 | 59 |
| native, now | 12 | 0 | 0 | 5 |
| interpreted, before | 96 | 44 | 68 | 46 |
| interpreted, now | 12 | 0 | 4 | 4 |

The errors ranged from 5e-2 to 4e6 of the value, for example 3.07e4 + 19i
for 8.70 + 5.83i at 256 bits. At 256 bits 09b2c74 and the combined branch
(9a898ee) fail on the same rows.

In the C0 sweeps (A0, B0, dB0 and C0, seeds 1 to 4: 17,555 rows, 17,198
stable) the counts were:

| Route | 128 bits | 256 bits | 512 bits | 1024 bits |
|---|---|---|---|---|
| native, before | 62 | 46 | 33 | 52 |
| native, now | 23 | 7 | 6 | 12 |
| interpreted, before | 62 | 33 | 33 | 39 |
| interpreted, now | 20 | 12 | 8 | 5 |

A0, B0 and dB0 had none before or after.

- **Cause.** Symbolica's numerica gives a `Float` its own precision, and
  values carry different ones: a square root has one bit more than its
  argument, and additions track cancellations. Two of its operations then
  broke identities that binary64 keeps exactly.
  - A product by reference first rounded the more precise factor to the
    other's precision. So `a b` and `b a` could differ in the last bit, and
    `z conj(z)` kept an imaginary residue.
  - Evaluators form `a - b` as `a + (-1) b`, with the `-1` at the working
    precision. The product therefore rounded a `b` that carried more bits.
    For about half of all square roots, `x - |x|` (the sign test of
    `sheet_exact::sign_nonnegative`) and `x - conj(x)` (the imaginary part)
    were then one-bit residues instead of zero.

  Exact sign and zero tests branched on these residues. For example, a tie
  of `|b + d|` and `|b - d|` in `ordered_negative_quadratic_roots` came out
  `-2.8e-76` at 256 bits and swapped the roots of the two-mass box above. In
  other rows they flipped the lip of a logarithm or the sheet of a
  dilogarithm, or let a few-bit value dominate the result.
- **Fix, in Symbolica.** Products and quotients are rounded once, to the
  smaller precision, and a factor of exactly ±1 keeps the other factor
  exact. This is symbolica-dev/symbolica#97. The pin is now `9cdc2949`
  (`e679e8c1` plus that commit), taken from branch `ninjars-pin` of
  alphal00p/symbolica, where NinjaRS takes its Symbolica from too (also
  branch `claude/oneloopmaster-integration-float-products` of
  ValentinHirschi/symbolica). Binary64 is bitwise unchanged on every route
  (hand-written, generated, interpreted, SymJIT): on the 37,642 D0 and
  17,555 A0 to C0 sweep rows. DoubleFloat evaluates its dilogarithm in
  `Float` at 160 bits. It is bitwise unchanged on those rows and on the
  7,645 NinjaRS calls below (62,842 rows in all).
- **Regression test.** `tests/float_exact_products.rs` (`tests/data/float_exact_products.txt`)
  covers 7 D0 and 4 C0 rows from the sweeps in all their relabellings.
  - References: Denner and Dittmaier's two-mass box, or the C0
    Feynman-parameter integral, in mpmath at 40 digits; otherwise COLLIER
    1.2.9 in quadruple precision, fed the exact decimal expansions of the
    inputs.
  - Routes: binary64 (hand-written and generated native, interpreted,
    SymJIT) and DoubleFloat, plus native and interpreted `Float` at 128,
    192, 256, 320 and 512 bits.
  - It fails with the previous pin in 605 checks on every row, and passes
    with the new one.
- **The two-mass threshold `r14 = 1`** is the example above. In `4 1.0
  -7.158359142869336 -0.006328911565103391 0 0 0 0.01281606414601131 0.25
  -4.478335170728946e-05 0 0 0.25 -4.478335170728946e-05 0 0` (equal complex
  masses on opposite lines, a vanishing invariant between them, two more
  vanishing invariants) the native 256-bit route gave 3.072e4 + 19i,
  9.728e3 - 2.307e7i or 1.9456e4 - 4.614e7i, numbers of a few bits, for
  8.6969 + 5.8296i in 12 of the 24 relabellings, with the two-mass sheets
  and before them (09b2c74: 2.8672e4 + 19i and the like), while binary64 on
  every route and the interpreted 256-bit expressions were right (5e-16 and
  7e-17 against COLLIER's COLI branch, whose DD branch stops with error -10,
  and the formula in mpmath). With the pin the native route is right too:
  in all 24 relabellings, at 128, 256 and 512 bits, the native and
  interpreted values agree with COLLIER's COLI branch to the binary64
  rounding of the output.
- **NinjaRS.** Take all 3- and 4-propagator subsets of every lane of the
  rank n+2 suite (cases, controls, identity, scan) and of the final review
  (cases, cases8, cases-eucl, cases-scan, dotcases). That gives 7,645
  distinct C0/D0 calls.
  - With the previous pin, all 8 `Float` lanes (native and interpreted, 128
    to 1024 bits) agree with each other to 1e-8 on every call. None of these
    calls is affected.
  - The fix moves their values by at most 2.9e-32 at 128 bits and 4.7e-71 at
    256 bits relative.
  - NinjaRS pins Symbolica separately (`alphal00p/symbolica`, `e679e8c1`
    when this was written). Its own `Float` masters change only after its pin
    moves to a commit with #97, such as `9cdc2949`.

## The combined candidate (2026-10-20)

The sections above together, with one regeneration: `generated_d0.rs` is
2,794,680 bytes and the D0 asset 2,044,124 bytes (each 9a898ee's size plus
both branches' growth; the other families are unchanged), and the definitions
take 100,370,779 bytes (gate 100,663,296). Against 09b2c74 and against the
heads of the three branches (contour-box regressions, two-mass complements,
Symbolica pin):

- **No interaction.** On the D0 and A0 to C0 sweep rows (seeds 1 to 4), the
  NinjaRS calls (843 distinct master calls and 7,644 calls of the rank n+2
  suite and its review), the contour branch's 3,387 scan rows and the
  two-mass branch's 128,462 rows, every binary64 route (hand-written,
  generated, interpreted, SymJIT) and DoubleFloat give the bits of the
  contour branch wherever the two-mass branch leaves a row unchanged and
  those of the two-mass branch wherever the contour branch does; no row is
  changed by both, and the pin changes no binary64 or DoubleFloat bit.
- **Real 0-, 1- and 2-mass boxes** (18,270 sweep rows and 362 NinjaRS
  calls) are bitwise those of 09b2c74 on every binary64 route and in
  DoubleFloat. Their 256-bit values move only with the pin: 784 (native) and
  816 (interpreted) by at most 1e-30 relative, 16 towards OneLOop's
  quadruple precision, and 24 OneLOop-singular boxes stay non-finite.
- **`Float` routes.** The counts of the pin's section hold on this build:
  of the 25,645 stable D0 sweep rows, 12, 0, 0 and 5 (native) and 12, 0, 4
  and 4 (interpreted) at 128, 256, 512 and 1024 bits; of the 17,198 stable
  A0 to C0 rows, 23, 7, 6 and 12, and 20, 12, 8 and 5.
- **Oracle sweeps** (`tests/oracle_sweep.py`, D0 and A0 to C0, seeds 1 to 4,
  native, generated and expression routes, the high-precision line at 128,
  256 and 512 bits): all 72 failure lists are those of 09b2c74 and of the
  three branches. Seed 2's largest stable binary64 error is 1.09e-9, as at
  09b2c74 (9a898ee: 9.7e-10 native, 8.3e-10 generated and interpreted), on
  a row of that list. Row by row, against OneLOop's quadruple precision or
  the 256-bit value, 112 to 132 D0 rows per binary64 route are more
  accurate than at 09b2c74 by more than ten times, and 8 less: the
  relabellings of the conic singular at a massless corner (below). This
  holds on the oracle-sweep rows only. On the verifier's fresh sweep (32,600
  rows, seed 777013, COLLIER quad references) this candidate had 27 to 33
  rows per binary64 route more than ten times worse than 09b2c74 and above
  1e-12 (47 distinct rows, 14 of them beyond 1e-6), against 519 to 549
  better, and 26 boxes at vanishing Gram determinants where 09b2c74's NaN
  became a finite value wrong by up to 2.8e2; the final candidate (above)
  repairs them.
- **Retired instructions per binary64 D0 call** (perf stat, difference of
  2001 and 1 repetitions) on the 22 NinjaRS master streams against 09b2c74:
  geometric mean -0.12%, at most +0.29% (syn-n4-r5), at least -0.63%. On
  the samples of the two-mass sections and of the two-mass verifier (200 to
  4,000 boxes each): complex two-mass boxes +2.5% to +9.8%, boxes with a
  real mass at or next to its shell +16% to +31%, complex one-mass boxes
  -14% to -15%, real two-mass boxes +0.4%.
- **NinjaRS master calls.** Of the 309 distinct D0 calls, 107 (hand-written),
  206 (generated), 217 (interpreted) and 215 (SymJIT) change their binary64
  bits against 09b2c74, 221 their DoubleFloat bits (by at most 1.4e-31) and
  almost all their 256-bit values (309 native and 303 interpreted, by at most
  3.9e-71 and 1.0e-70, in the verifier's full-precision comparison);
  the worst errors against OneLOop's quadruple precision (COLLIER's
  quadruple precision agrees with it to 4.6e-15) are 1.9e-12, 1.7e-12,
  1.8e-12 and 5.2e-12 (09b2c74: 3.6e-11, 3.6e-11, 8.9e-12, 3.4e-11). The 534 distinct C0 calls
  keep their binary64 and DoubleFloat bits; 510 (native) and 496
  (interpreted) of their 256-bit values move with the pin, by at most 4.5e-72
  and 6.1e-73.
- **Tests.** `cargo test --release --locked --features generated-evaluators
  --no-fail-fast -- --test-threads=1`: 242 passed, 9 ignored and one
  failure, the 256-bit check of the near-shell two-mass boxes (`Float`
  keeps the precision it tracks, below), whose model the final candidate
  corrects.

## Open D0 limitations after these changes (2026-10-19)

Found while validating the sections above together. Unless a bullet
says otherwise, each one is the same at 09b2c74. References are COLLIER 1.2.9
in quadruple precision (COLI and DD branches, fed the exact binary64 inputs)
and the 256-bit expressions, which agree on every row quoted here unless a
bullet says otherwise.

- **Relabelled one-mass boxes next to a collinear limit and to
  `r13 r24 = r12 r34` at once.** Take 1500 complex one-mass rows (727 in
  the generated labelling, 773 relabelled) with `p1²` from 1e-12 to 1e-4,
  `s12` within 1e-8 to 1e-2 of `p2²`, and `s23` within the same range of
  `p4²`. When the small invariant
  lands in the `p2²` or `s12` slot of the one-mass formula, binary64 loses up
  to 3.4e-4 (native, generated and interpreted; SymJIT 1.5e-4). The labelling
  that keeps it in `p1²` stays within 7.6e-11 (SymJIT 9.0e-11). 09b2c74 loses
  the same 3.4e-4 on that box. With a real mass one row is wrong outright:
  `4 1.0 1.3735597590592743 1.3735605975942236 -3.685517126287593
  -3.685509990953621 3.784390017645558e-12 0.6002365033125651 0 0 0 0 0 0
  0.2512196489044931 0.0` gives -2.107 + 79.14i in binary64 on the native
  (hand-written and generated) and interpreted routes, for -5.6547 - 0.5810i.
  SymJIT is within 1.4e-6.
- **A real negative `m²` is not the `-i0` limit.** The domain check accepts
  it, and it takes the real-mass expressions. For `4 1.0 1.5939214530073218
  -2.5916131266951306 0.02997860964984738 -15.99681513243264
  0.06920134388722839 -0.16447700103649665 0 0 -0.08665390287240995 0 0 0 0
  0`, every route gives 1.9204 + 1.9252i. With Im m² from -1e-8 down to
  -1e-20, the complex-mass expressions give 0.9341 + 1.9252i, and COLLIER
  agrees at Im m² = -1.4e-12 (both branches) and with its DD branch at the
  real mass; its COLI branch gives 1.4273 + 0.5241i there. The
  real-mass value is bitwise that of 09b2c74.
- **SymJIT for |Im m²| below about 1e-150 of Re m².** Take 400 one-mass boxes
  with |Im m²|/Re m² from 1e-40 to 1e-300. The native and interpreted routes
  stay within 7.2e-15 of the real-mass value. SymJIT departs from it by more
  than 1e-6 in 9 boxes at 1e-150, in 149 at 1e-154 and in 330 from 1e-170
  down, by up to 37 times the value. 09b2c74's SymJIT does the same (250 from
  1e-170 down). Such widths are not physical.
- **Opposite-mass two-mass boxes next to a collinear limit** (complex 0M0M,
  M0M0) lose up to 1e-8 in binary64. On 500 such boxes per pattern: 0M0M
  6.2e-9 (native, generated) and 9.6e-9 (interpreted, SymJIT); M0M0 2.4e-9
  to 3.3e-9. The adjacent patterns keep 1.7e-10. The previous expressions
  lost up to 6e-7 on the rows they got right. The loss comes from the
  collinear machinery, not from the sheets.
- **Contour box next to a vanishing Gram determinant.** Line 73 of
  `tests/data/near_threshold_boxes.txt` keeps 1.3e-11 (interpreted) to
  3.2e-10 (hand-written; OneLOop's double precision 5.5e-11), as at 09b2c74.
  One `tfun` has a nearly double contour direction; in the others, nearly
  coincident poles sit next to an edge's end, and their quadratic `s3` terms
  (about 5e3 each) cancel to about 3e2. Of 1,000 more such boxes (seeds 2 to
  6 of `tests/generate_near_threshold_rows.py`), 4 to 7 per route remain
  beyond 1e-11, at most 4.0e-11 (09b2c74: 110 to 117 per route), and of
  1,000 on seeds 101 to 105 3 to 5, at most 4.4e-11. Such rows move by
  1e-11 under 1-ulp perturbations of their invariants. One cause is a
  cancellation of about 1000 between the three `tfun`; another, a pole next
  to an integration endpoint, now takes the complements `1 - x` of the `r1`
  dilogarithms' arguments where their sheets wind (section above).
- **Contour box with the Gram determinant at the rounding level.** Where the
  selected contour's `a1 = g + beta h` rounds to zero and the masses are
  equal and complex, the poles are real in binary64 and lose the imaginary
  parts of order `a1 Im m²` that choose their lips: `4 1.0 2.7819050504399936
  2.3889525049365044 2.388952504936503 105.83204530964998 51.91801797559696
  9.555810019746128` with `m² = 2.2406833551152996 - 0.0005207803841710876i`
  four times keeps 5.1e-3 on the hand-written and interpreted routes in every
  relabelling (the generated code and SymJIT 8e-14; 0.34 at 09b2c74).
  Two more of those 400 boxes keep 9.7e-4 and 4.0e-3 on one route. The box is
  the known-failure fixture of `tests/d0_contour_regressions.rs`. **Fixed in
  the final candidate:** the box is row 3 of
  `tests/data/contour_gram_rounding.txt`, within 4.8e-13 (hand-written),
  8.7e-14 (generated), 4.1e-13 (interpreted) and 4.3e-14 (SymJIT) in all 24
  relabellings.
- **A conic singular at a massless corner.** `4 1.0 0.1113435943976259
  108.23851883958666 0.11134359439762591 -0.012515862621692797 9.0 0.0 0 0
  0.11134359439762591 0 9.0 0 0.11134359439762591 0` (`p1²` one ulp below
  `m2² = m4² = p3²`, massless `m1`): in the contour box's labellings the
  conic's value and gradient vanish at the massless corner to within
  rounding. Every binary64 route is wrong in every relabelling, as at
  09b2c74 (then NaN in 8, by 1.4e-2 in 4 and by 0.3 in 12; now NaN in 16 and
  1.4e-2 in 8, so 8 relabellings of the seed-1 sweep went from 0.3 to NaN;
  the same in the final candidate). Known-failure fixture of
  `tests/d0_contour_regressions.rs`. A second box of this kind, CT row 337 of
  the contour stream's scans, `4 1.0 0.01545852083001525 2.25
  -0.32983766127195113 0.0 0.01545852083001525 0.01545852083001525
  0.01545852083001525 -0.00013458303781508371 0 0 2.25 0 0.01545852083001525
  -0.00013458303781508371` (several on-shell coincidences; -26.2653 +
  15893.75i), is NaN
  in 16 of its 24 relabellings, its own included, on every route including
  DoubleFloat and `Float` at 128, 256 and 512 bits, and right in the other 8
  (binary64 within 8.1e-15, DoubleFloat and `Float` exact), the same since
  f2adce4. 09b2c74 was NaN in 8, right in 8 and wrong in 8 (by 3.4 to 46 in
  binary64, SymJIT 3.4 in 4 of them, 31 in DoubleFloat and up to 4e2 at 256
  bits).
- **128 bits next to a corner.** At 128 bits the boxes of
  `tests/d0_contour_regressions.rs` with a pole within `t²` of a corner keep
  `2^-128/t²` of its offset: the relabellings agree only to 1e-16 to 1e-29,
  and the one-ulp box is within 1.2e-11 (native) to 3.8e-11 (interpreted) in
  16 relabellings (20 at 09b2c74). Further from on shell, Float's tracked
  precision of the poles' small components costs the labelling with the
  corner at the origin up to 2.5e-7 at 128 bits (2.4e-7 at 09b2c74; `p3²`
  3e-16 below `s12`), which the reflection now also takes for 8 of the
  relabellings that kept 1e-15 at 128 bits at 09b2c74 (and gave O(1) errors
  in binary64). 256 bits keep 1e-15 (and agree to 1e-30). In the final
  candidate, boxes next to a vanishing Gram determinant lose more at 128 bits
  than at 09b2c74 (14dd171's expressions): v1 7952, 12595 and 15453 of the
  verifier's sweep keep 5.2e-12 to 1.9e-10 at 25 to 41 tracked bits (09b2c74
  3.3e-18 to 1.4e-11); and the 0RRC collinear box `4 1.0 50.261921198182165
  0.15614357216746133 82.77728497126748 1.6038370763317959e-13
  0.2547782935219607 -12.782604724181319 0 0 16.407592918401335 0
  82.77728497126748 0 15.201391682789128 -0.00022669601519667755` keeps
  8.3e-9 on the interpreted route at 128 bits in all 24 relabellings, at 30
  tracked bits, where 09b2c74 kept 2.7e-10 (the Symbolica pin: the old pin
  gives 2.9e-10). 256 bits are right on all of them.
- **`Float` keeps the precision it tracks.** Symbolica's `Float` rounds the
  difference of nearly equal operands to the bits it considers significant
  (as in `tests/permutation_regressions.rs`). Next to a shell an invariant
  and a mass differ in their last binary64 bits: in
  `tests/data/two_mass_shell.txt` the native and interpreted results keep 80
  of 128 bits and 208 of 256 (errors 1.5e-23 and 1e-61), within that tracked
  precision. With the Symbolica pin (products rounded once) six
  relabellings of the first row (the sweep regression) track 216 of 256 bits
  but are accurate to 207.7 (3.0e-63), 8.3 bits below what they track, where
  `complex_two_mass_boxes_next_to_their_shells_match_the_references_at_128_and_256_bits`
  allowed 8: that test failed in 12 checks (both routes; the final candidate
  asserts at least `bits - 56` accurate bits instead, the input-cancellation
  floor that it already used for the tracked precision: the tracked
  precision is not a bound, and 09b2c74 itself falls 8.23 to 9.63 bits short
  of it at 128 to 320 bits on row 6, against a 1024-bit reference; the
  16.1 bits at 320 bits on row 0 quoted earlier came from its 90-digit
  reference). With the previous pin
  the same relabellings tracked 216 bits and kept 208.3. The other
  relabellings track 208 or 209 bits and keep 204 to 205. At 192 bits the
  same six fall 8.4 bits short of what they track (previous pin: at most
  6.5); at 128 and 320 bits every relabelling stays within 5.2 and 7.1 bits
  on both pins. numerica's estimate does not follow the amplification of
  rounding errors after these cancellations. The minimum accuracy did not
  regress: at least 202.5 bits at 256 (202.3 at 09b2c74) and 267.0 at 320
  (266.9); single relabellings lose up to 40.3 bits against 09b2c74 (row 0),
  above the floor and the same since f2adce4.
  `tests/float_exact_products.rs` keeps its 8-bit claim: it binds on two of
  its rows (128 and 192 bits) and holds there with at most 4.2 bits between
  tracked and accurate bits; elsewhere its tolerances govern.
- **`Float` rows that the numerica fix leaves wrong** (Float products and
  factors of ±1, above). These are D0 sweep rows where OneLOop is stable and
  binary64 is right. Most other sign and zero tests on cancelled values
  still branch on rounding residues. The difference is that these residues
  come from expressions that are equal only analytically.
  - `4 1.0 0.0 12.25 12.25 -0.04070524207988602 -0.6390609176495762 0 0 0
    2.25 -0.0003109069463992361 4.0 0 2.25 -0.0003109069463992361`: in the 12
    of its 24 relabellings where OneLOop's two precisions agree, both
    `Float` routes give 8.0 + 8.5i at 128 bits (4 tracked bits) and
    8.0 + 8.25i at 192 bits for 8.238 + 8.283i; in the other 12 (OneLOop's
    precisions differ by 6.6e-9) they are off by 6 to 19 times the value
    at both precisions. From 256 bits up all 24 are right. Binary64 loses
    7.8e-12 in the first 12 and 3.5e-9 in the others, as at 09b2c74.
  - `4 1.0 0.01230693334712481 0 0 0 0 2.5453032460105445 0 0 0.06371291035718132
    0 0.06371291035718132 0 4.0 0`, in 4 relabellings: off by 7.0e3
    (interpreted, 192 bits), by 1.0 relative (interpreted, 512 bits) and by
    5.6e4 and 1.1e5 (native and interpreted, 1024 bits).
  - `4 1.0 -1.3135178794812885 4.616075471676815 1.939351244333556 0.0
    -0.37504160373662826 0.04613395493643435 0.011533488734108588 0
    0.011533488734108588 0 2.25 0 0.011533488734108588 0`, one relabelling:
    native 1024 bits off by 6.4.
  - Unrelated to precision: 96 OneLOop-unstable D0 sweep rows have high-precision
    routes that disagree with each other. These are degenerate (on-shell, IR or
    threshold) boxes where binary64 and OneLOop fail too, and some grow with the
    precision. For example, `4 1.0 0.0 5.1835752237236346 2.314559146961827
    0.054988940641060316 3.083060962167901 -7.793554644603385 0 0
    3.083060962167901 0 3.083060962167901 0 0.054988940641060316 0` gives
    -1.6e9 at 128 bits and 4.0e13 at 4096 bits.

## Open C0 limitations (2026-10-19)

The C0 oracle sweeps cover A0, B0, dB0 and C0, seeds 1 to 4, 17,555 rows.
- **Equal masses with on-shell invariants and one vanishing invariant.** Of
  the eight route and precision pairs (native and interpreted, 128 to 1024
  bits), three triangles are wrong on all eight and a fourth on four, by
  0.07 to 1.5 relative. Binary64 is right to 1.5e-15, and so is OneLOop.
  The four triangles are:
  - `3 1.0 4.0 4.0 0.0 4.0 0 4.0 0 4.0 0`: -0.1406 + 0.0039i at 256 bits
    (4 tracked bits) for -0.15115;
  - `3 1.0 0.0 3.2461522396961473 3.2461522396961473` with three masses
    3.2461522396961473;
  - `3 1.0 2.25 2.25 0.0 0.19617369498967158 0 2.25 0 0.19617369498967158 0`;
  - `3 1.0 28.40228792397598 28.40228792397598 0.0` with three masses
    28.40228792397598 - 0.10470706900097601i.

  The roots of the quadratic are analytically real but formed in complex
  arithmetic. For example, the product of `0.25 + 0.433i` and `0.5 - 0.866i`
  keeps an imaginary residue of 2e-78 at 256 bits, and sign tests branch
  on it.
- **Two-mass rows at single precisions.** Five more triangles are wrong on
  one to three of the eight pairs, by 1e-7 to 0.19 relative.
- **Interpreted `Float`, C0 at vanishing invariants.** At 112, 128 and 224
  bits, `3 1.0 0 0 0 9.0 -0.1667104301703281 21.592408834323358 0 0 0` and its
  rotations kept 14 to 19 tracked bits and were wrong by 5.3e-3 to 1.2e-2.
  Fixed 2026-11-07 (the expressions' Gram reduction, top of this page);
  `interpreted_float_at_vanishing_invariants` (formerly the ignored
  `open_interpreted_float_defect`) in `tests/float_exact_products.rs` checks
  it.
- **Every route, binary64 included, with the masses reflected.** The same
  triangle with the massless line between the complex and the real mass is
  wrong even though, with vanishing invariants, the value cannot depend on
  the order of the masses. For `3 1.0 0 0 0 9.0 -0.1667104301703281 0 0
  21.592408834323358 0`:

  | Evaluator | Value |
  |---|---|
  | hand-written and generated native | -2.94e-5 + 1.49e-3i |
  | interpreted | 0.0191 - 2.2e-6i |
  | SymJIT | -0.0239 + 2.5e-4i |
  | DoubleFloat | -0.234 - 0.512i |
  | OneLOop quadruple precision | -0.2859 - 0.1114i |
  | correct (mpmath Feynman-parameter integral, 40 digits) | -0.069489 - 5.509e-4i |

  OneLOop's two precisions disagree on this row, so the sweep counts it
  as unstable.

## Rank-four bubble tensors (2026-10-18)

`NativeTensorEvaluator` has a fourth family, `TensorIntegral::B1111`
(`[B0, B1, B11, B111, B1111]`, for numerator rank `n+2`), on every numeric
type, with a binary64 specialization; see
[NATIVE_BACKEND.md](NATIVE_BACKEND.md#rank-four-b1111). `B11` and `B111` are
bitwise unchanged on every route, including Ninja's recorded bubble calls.

- **OneLOop's `B1111` is wrong in every mass-swap branch.** OneLOop 3.6 and 3.4
  negate `B0' + 4B1' + 6B11' + 4B111' + B1111'` when they reconstruct
  `B1111(p; m0, m1)` from the swapped masses: at `p² = 0` with `|m1| >= |m0|`,
  and at `p² != 0` with `|m1| < |m0|` (massless or not). The native family and
  the exact `b1111` use the plus sign; OneLOop (and Ninja's `avholo`) must not
  serve as a `B1111` reference. `tests/native_tensor_b1111.rs` checks the swap
  identity `B_n = (-1)^n sum_k C(n,k) B_k'` in every branch.
- **The exact `b1111` loses digits at small momenta in fixed precision.** Its
  Passarino-Veltman form divides by `2p²` per rank above one: binary64 errors
  are 4e-6 at `p²/m² = 2^-8` and 0.6 at `2^-12`, DoubleFloat 4e-10 at `2^-16`
  and 2.9 at `2^-24`; `Float` needs about `4 log2(m²/p²)` extra bits.
- **Recommendation:** fixed-precision carriers (`f64`, `DoubleFloat`) take
  the bubble tensors `B1`-`B1111` from `NativeTensorEvaluator`, which keeps
  `B1111` within 2e-15 of `max_k |B_k|` in binary64 on the `2^-4..2^-24`
  ladder, and within 1e-14 down to `p² = 1e-300`.

## Current development status (2026-09-08)

Direct generic Rust evaluation is now the default for the five scalar masters.
Their Symbolica hooks use that native backend exclusively for `Complex<f64>`,
`Complex<DoubleFloat>`, and arbitrary-precision `Complex<Float>`. Manual calls
also retain explicit `symjit` and `expression` backends. Transparent native
FunctionMap definitions remain available and take precedence over bare hooks.
All master Symbols include the squared renormalization scale as their final
numeric argument.

Initialization eagerly registers the Symbols and prepares both sets of
binary64 backends: native Rust workspaces and embedded portable SymJIT
evaluators. Precision-specific Float workspaces are created on request. Python
supports decimal-digit `prec` requests, exact Decimal/large-integer conversion,
DecimalComplex inputs/outputs, and batching. The former approximately 900-bit
cap in the scalar-master Li2 path has been removed; precision-provenance fixes
also cover roots, phases, powers, zero arithmetic, and Float norms. A working
precision request is not a guarantee that every requested digit survives
cancellation or singular conditioning.

See [NATIVE_BACKEND.md](NATIVE_BACKEND.md), [PRECISION.md](PRECISION.md),
[ARBITRARY_PRECISION_AUDIT.md](ARBITRARY_PRECISION_AUDIT.md), and the
[master-Symbol audit](MASTER_SYMBOL_AUDIT.md) for implementation and audit scope.

Completed checks from this pass:

- Final standalone Python suite: **27 tests passed**, 83.755 seconds.
- Community adapter **compile-only check passed**, 25.13 seconds. Runtime
  validation inside the community host is still pending.
- Focused tests against real Symbolica: **11 primitive tests passed** in
  0.08 seconds and **3 simple-sector tests passed** in 0.06 seconds.
- The independent ArbPrec audit records a separate **5/5** fresh-Numerica
  precision-provenance gate, including 512/3456-bit controls.

The final rebuilt release suite passes **114 Rust tests**, with six ignored
entries. The explicit native binary64 diagnostic still fails on 14 finite
B0/dB0 coefficients. The matched mixed-input native/Fortran ratios are
0.85/0.84/1.08/1.22/1.51 for A0/B0/dB0/C0/D0 at batch 1024; the largest sector
miss at that batch size is timelike D0 at 3.80×. See the [current release audit](NATIVE_RELEASE_AUDIT.md) and
[matched performance report](performance/2026-09-08-native/README.md), which also
separate bare hooks, Python and manually selected SymJIT. These passing checks
do not establish global parity, guaranteed accuracy or publication readiness.

## Preserved SymJIT-default verified snapshot (2026-09-08)

The following measurements belong to the earlier SymJIT-default implementation,
before the direct Rust default and current arbitrary-precision changes.
"Current" and "default" within this preserved section describe that historical
snapshot. They do not replace the final native-default gates listed above.

The current manifest uses patched Symbolica dev `fb845d34`, with portable O2
evaluator/batch APIs and a separate PyO3 adapter. The release Rust suite passes
57 tests (four ignored test entries, including a startup subprocess helper).
The expanded 342-point / 1,026-output
audit passes at 256 bits, but fixed binary64 still fails on 14 small-momentum B0/dB0
finite coefficients. Passing the default suite is not a full-parity certificate.
Both Python adapter build modes compile. The standalone release extension passes
all 11 tests on CPython 3.13.12 in the original fresh-worker mode (19.740 s): seven
API tests and four stdlib benchmark-harness tests. The unchanged separate
two-worker regression also passes. Integrated community-host runtime validation
remains pending. Thirteen unique focused engine tests pass on the new pin,
including exact-constant JIT evaluation, portable complex/nested callback
restoration, and native special-function registration.
The published SymJIT backend required nine further generic fixes: direct power
registration, complex callback lane packing, nested SIMD fallback, exact complex
IF truth, principal square-root lips, negative integer powers, known-real
absolute-value registers, strict complex-arithmetic contractions, and zero-input
SIMD transposition. Twelve dependency regressions and the expanded eight-case
SIMD probe pass. Integrated
scalar-family strict-v3 caches have been generated and are enabled by default;
their restored scalar outputs pass all three Laurent coefficients for every
row of the 293-row acceptance and 31-row benchmark tables. The release suite
also checks mixed SIMD batches, portable restoration, clone lifetimes, malformed
cache dimensions, and constant-only zero-input batching. The bare-Symbol outer
JIT route, with no native FunctionMap, passes all 293 acceptance rows in canonical
tag order and five further tag orders on per-family controls, before/after
portable restoration and through scalar/mixed/repeated/tail layouts.
All five assets have
been regenerated and validated with the current patched dependencies; their
hashes are recorded in `assets/evaluators/README.md`.

The completed performance survey uses matched 4,097-point, seven-repetition
workloads against unchanged Fortran compiled with `-O2 -fno-fast-math`. Python
uses batches of 1,024 plus a one-row tail; Rust and Symbol routes are measured
separately. The requested 1.5× target is **not met across all workloads**.
See [the per-family report](performance/2026-09-08/README.md) for raw data,
correctness gates, conversion overhead and shared-host limitations.

A subsequent generic Symbolica binary64 Li2 specialization removes MPFR work
from finite order-2 evaluator callbacks; it does not change arbitrary-precision
or other-order evaluation. Three state-free tests pass, including 1,324
comparisons (662 selected inputs at 128/256 reference bits), with maximum
observed `|error|/(1+|Li2|) = 4.15e-16`, plus explicit endpoint/cut and tiny-width
checks. Twelve focused engine tests and the additional native special-function
registration test also pass with this source. These are sampled numerical and
integration checks, not exhaustive precision guarantees. Integral timings are
measured independently in the performance survey. The complete dependency delta
and reproduction details are recorded
in [patches/README.md](patches/README.md).

Both manifests now disable Symbolica's default features and explicitly retain
`tracing_max_level_info`, `integer-gmp`, `float-mpfr`, `native_code_generation`,
and `bincode`, excluding its optional `faster_alloc` global mimalloc allocator
(since 2026-12-03 the three backend features belong to the `native` Cargo
feature; see the top of this page).
The sequential-thread Python crash was in mimalloc during PyO3 string extraction,
before cache cloning or evaluator construction. The system-allocator rebuild
passes the unchanged reproduction and full API suite; no mathematical change or
new initializing-thread lifetime rule is involved. An embedding host must audit
Cargo's unified features, since another dependency can re-enable `faster_alloc`.

The repeated-root real-box limit has been repaired and its formerly ignored
128/256-bit regression now passes on the current engine. A native vacuum
triangle sheet correction and broader permutation regression now pass on the
new pin: 324 evaluations across six orders, three real-sign sets, three widths,
three scales, and 128/256 bits. Analytic symmetry takes precedence over
inconsistent exceptional-point reference values; see
[VACUUM_SYMMETRY_AUDIT.md](VACUUM_SYMMETRY_AUDIT.md). The historical descriptions
below are historical; the separately completed current-engine checks above and
the dated audits take precedence. The width-1e-30 box check at 128 bits asserts
finiteness only; its analytic target comparison is at 256 bits.

## Preserved prior-engine audit baseline

The expression crate is independent of the unchanged Fortran wrapper and
standalone numerical Rust port. Symbolica is its only direct dependency.
It is not yet registered as a community Python extension.

The requested public master Symbols and dedicated Symbolica `EvaluationInfo`
hooks are now implemented, with native tagged map definitions in parallel.
All three interface tests pass, including all 879 acceptance coefficients through
both hooks and native maps. The three-mass box NaN exposed by an earlier run is
repaired. See [MASTER_SYMBOL_AUDIT.md](MASTER_SYMBOL_AUDIT.md).

**Global scalar parity is not established.** The expanded audit originally found
44 fixed-f64 disagreements. The repaired expressions now match all 342 accepted
Fortran points / 1,026 coefficients at 256 bits. The final fixed-f64 rerun retains
14 failures (six B0 and eight dB0 finite small-momentum coefficients); all sampled
A0/C0/D0 and pole coefficients pass. Focused regressions also pass
99 bubble points at 256/384 bits, 20 triangle points at f64/256/384, and 63 box
points at f64/128. Fixed-f64 cancellation, additional exact boundaries and
legacy-output versus analytic-value distinctions remain explicit audit items.
At that prior baseline, the exact repeated-root box
`p=[0,0,0,0,4,-3]`, `m=[1,1,1,1]` had an incorrect imaginary part at 128/256 bits.
The negative-mass vacuum triangle also had a native continuation error alongside
inconsistent original-Fortran mass permutations. The current repairs and
independent analytic targets are described above and in the dated audits.
The dated follow-up in `SCALAR_PARITY_AUDIT.md` takes precedence over the
preserved older acceptance results below.

## Current expression coverage

- A0 and tadpole tensors through rank four.
- B0, dB0 and bubble tensor coefficients through rank four (the longitudinal
  `B1`-`B1111` also as native `NativeTensorEvaluator` families).
- C0 and D0 dispatch for every mass mask, including the existing infrared sectors.
- The negative-Källén C0 representation and the all-zero-momentum massive
  triangle limit.
- Exact finite two-mass box boundary branches (including vanishing r12/r13),
  and the equal-mass, zero-external-momentum box `1/(6(m²)²)`.
- Continued root/log/Li2 definitions shared through a native FunctionMap.
  Scalar-master hooks now use the direct generic Rust transcription; the
  transparent expression bodies and explicit manual evaluator backends remain
  available in parallel. No Fortran runtime is used by these master hooks.

C0/D0 return compact mapped series; OneLoopExpressions shares one cached definition
map across an amplitude. Cyclic mass sectors reuse canonical definitions.
The implementation is split into two-point, triangle, triangle-continuation,
box, shared-definition and sheet-arithmetic modules.

## Preserved prior-engine checks and fixture provenance

The prior-engine 2026-09-08 default rerun passed **44 tests** (30 unit tests and
14 integration tests), including all 879 Fortran acceptance coefficients through
both master hooks and native maps as well as the direct-expression route.
Four diagnostics were ignored by default; the then-separate repeated-root
box diagnostic failed before the current repair. The expanded 342-point audit is
also opt-in and passes at 256 bits. `AUDIT.md` retains the earlier 31-test baseline.
Tests arrange their own stack without an external RUST_MIN_STACK setting.
Symbolica can emit normalization
warnings while constructing singular expressions in inactive native if branches;
the evaluated active coefficients are required to remain finite by the tests.

The checked-in Fortran suite contains 293 points / **879 Laurent coefficients**:
4 A0, 13 B0, 12 dB0, 125 C0, and 139 D0 points. It includes 48 points with nonzero
Laurent poles, every C0/D0 mass mask, scales between 1e-4 and 1e4, Euclidean and
selected timelike/scattering invariants, complex masses, cyclic permutations and
finite zero-boundary regressions. The comparison rejects NaN/infinity and applies
2e-10 + 2e-8*|reference| **after mass-dimension normalization**. The original
acceptance/hook checks use mu² as their characteristic squared scale. The expanded
audit, portable/batched tests and benchmarks instead use the largest absolute
kinematic input component, excluding mu², with the appropriate integral mass
dimension. That latter convention prevents independent scale changes from
relaxing the tolerance and small, dimensionful box values from
passing with large relative errors. The test enforces fixture inventory, row
shape, valid integral kinds, and mass-mask/pole coverage.

Regeneration with tests/generate_fixtures.py reproduced the checked-in table
byte-for-byte. Oracle provenance:

- OneLOopBridge revision: 402bf0d70bfa2a9d8ae66b8251cc4395b7b5ab99.
- Test driver: `tests/support/oracle.f90`, linked to the unchanged original library.
- Oracle executable SHA-256:
  5c4fee3ec2a2742fe92da699a2ed2f0e5954ef765e1d98b0c449157bb8863667.
- Original library archive SHA-256:
  8b429a58d6e9404608d447d3a7e0a542fc74ed2adb545cc71d35ebeafb8c854b.
- Fixed random seed 0x5EED; inputs and expected coefficients are stored in the table.
- Ordinary tests do not require Fortran, Python or the numerical Rust port.

Additional tests cover the existing A/B/tensor/IR references, isolated continuation
regressions, mixed C0+D0 expressions sharing one map, and 324 low-level sheet
products/quotients (with mandatory inventory checks). Those auxiliary sheet references come from the numerical Rust
transcription. Its truncated dilogarithm series has about 8e-8 error in selected
unit-circle cases: auxiliary Li2 comparisons therefore allow 2e-7, while raw
values/sheet indices/logs remain strict. Independently, the native results are
compared against 128-bit evaluation with a 2e-12 bound. This does **not** relax
the independent Fortran integral tolerance.

## Fixes and native evaluation

The wrong reciprocal root convention and expanded real/imaginary projections
could select an incorrect continuation sheet. Projections and sign selection
now use explicit native function definitions with single evaluated arguments.
This preserves their exact meaning without a floating tolerance.

For the preserved prior-engine baseline only, the sibling Symbolica dev checkout
was based on `0b57776bf911faeea7e28ea133706fb03740ffeb` and contained the following
local fixes. The current `fb845d34` dependency and its additional repairs are
described in the current-work section above and in `patches/README.md`.

1. External-function index remapping when constants are lifted from a non-inlined
   evaluator.
2. Native absolute values on the real axis, avoiding a square/square-root round trip.
3. Polylogarithm convergence near the unit circle, including avoiding premature
   termination at the zeta function's structural zeros, and exact endpoint/
   real-axis predicates that do not round arbitrary-precision inputs to f64.
4. Reuse of repeated non-inlined definitions before recursive compilation,
   retaining captures, tags and lifted constants. This prevents exponential
   recompilation of the compact native dependency graph.

These are native Symbolica changes, not replacement numerical integral helpers.
The manifest's local paths must be replaced with an agreed upstream revision or
maintained patch before distribution. The changes are supplied in
patches/symbolica-dev.patch for review.

Large generic evaluator builds need an adequate stack. Tests arrange a 128 MiB
thread for the complete symbolic workload; see README.md for application and
restricted-license threading constraints. There is no hidden worker thread in
the library, no custom adaptive-precision gate, and no new CI.

## What these checks do not establish

Passing the sampled cases is not proof of global Fortran equivalence. In particular,
arbitrary Gram/Cayley degeneracies, all threshold/real-axis limits, arbitrary
negative-real-part masses, and the complete timelike/complex kinematic domain
are not exhaustively covered.

The new one-mass C0 quadratic-degeneration formula includes the regular
coincident limit: at squared invariants `[-4,-1,-1]` and squared masses
`[0,0,1]` it simplifies to `-ln(2)`, instead of the former zero guard. The original
Fortran reports an error and returns zero at this point, so this is an independent
analytic check rather than a successful-Fortran parity fixture. It passes at
f64/256/384, with the last two compared against native `Float::log(2)` to an
absolute error below 1e-60. Generic
degeneracies in other sectors still require separate analytic validation.

The fully scaleless derivative dB0(0,0,0) is undefined in Fortran and excluded
from finite-value fixtures. Direct construction marks it indeterminate; generic
evaluation returns a nonfinite value rather than a spurious zero.

The historical expanded-table checks at 256 bits and focused 128/256/384-bit
checks remain sampled evidence, not a global stability proof. The current pass
adds 512/3456-bit precision-provenance controls and Python arbitrary-precision
checks; their scope and provenance are recorded in
[ARBITRARY_PRECISION_AUDIT.md](ARBITRARY_PRECISION_AUDIT.md) and
[PRECISION.md](PRECISION.md). The former approximately 900-bit threshold cap in
the master-reachable Li2 implementation has been removed. Neither that repair
nor requesting `prec=1000` certifies 1,000 accurate digits for all kinematics.
Independent tensor fixtures and broader higher-precision D0/threshold sweeps
remain useful release work. The final rebuilt Rust and measured performance
results are recorded in [NATIVE_RELEASE_AUDIT.md](NATIVE_RELEASE_AUDIT.md).

The native map now includes the boxc T/T1/T13/planar reductions, contour residues
and exact infinitesimal directions. Their presence does not establish every
kinematic limit: repeated-root thresholds and general Gram/Cayley degeneracies
remain explicit audit items. Higher tensor triangles/boxes and higher Laurent
orders are not promised by this API.

Community integration, dependency/version alignment, final packaging metadata and
the licensing permission being handled by the project owner remain release work.
See COMMUNITY_INTEGRATION.md for the inspected Spenso-style adapter plan.
