# Direct Rust backend

This lane adds ahead-of-time Rust functions for the same scalar masters. It is
separate from the existing native-expression/SymJIT backend. Direct Rust is now
the manual default and the sole numerical backend of bare master-Symbol hooks.
Manual `backend="symjit"` and `backend="expression"` remain available; native
compilation is not a promise of a speedup for every input or batch.

## One formula source

`examples/generate_native.rs` exports the exact repaired expressions and their
non-inlined definitions, then emits generic Rust functions under `src/native/`.
Generated functions use ordinary arithmetic, named locals, function calls and
lazy Rust `if` blocks. There is no instruction interpreter, expression builder,
function-map lookup, or JIT compiler in a warmed native scalar evaluation,
with one exception: some D0 points with
[two purely imaginary squared masses](#d0-with-two-purely-imaginary-squared-masses-nativeimaginary_massesrs).

The generator tracks branch-local definitions and live outputs explicitly. It
shares repeated arithmetic and identical lazy conditional results only where
the earlier result dominates the later use. Conditional bodies are not hoisted
or evaluated speculatively. Large branches are factored into ordinary Rust
functions; there are no per-point hash tables or runtime expression caches.
Executable generator regressions cover captures, tuple ordering, branch-local
aliasing and an inactive division by zero.

Small exact sectors are written directly in [simple.rs](src/native/simple.rs):
scaleless cases, massless one/two-scale triangles, and the all-on-shell massless
box. They retain separate continued logarithms. For example, with
`L_s = log((-s-i0)/mu_squared)`, the normalized one-scale massless triangle is
`[L_s²/(2s), -L_s/s, 1/s]`; the massless on-shell box is
`[(2 L_s L_t - pi²)/(s t), -2(L_s+L_t)/(s t), 4/(s t)]`.
Exact zero dispatch is used, not a small-parameter cutoff. With an on-shell
tolerance set ([off by default](README.md#on-shell-tolerance)), the entry
points first move invariants within a relative tolerance of an infrared-
singular value onto it, and evaluate the point as given if the moved point
has no finite value.

## Hand-written binary64 sector kernels

For `f64`, the dominant massive sectors use hand-written kernels in
[`src/native/handwritten/`](src/native/handwritten/) instead of the generated
code: the three-mass triangle (`triangle.rs`'s `trif3` representation, nonzero
momenta with a nonnegative Källén function), and for three or four massive
propagators the contour box of `box_complex.rs` (OneLOop `boxc`) and the
four-mass Denner-Nierste-Scharf box (`boxf4`), with the same channel exchange
and contour selection as `box_series`. Each is a branch-for-branch transcription
of the expressions: the same exact zero tests (`x - |x|` sign tests included),
infinitesimal directions, root labels and continued sheets (`sheet.rs` mirrors
`sheet_exact.rs`). They evaluate one sector dispatch per call and never an
inactive branch, which makes them two to five times faster than the generated
code. Like the expression, the triangle takes the quadratic root that would
cancel in `(b ± d)/(2a)` from the product of the roots (OneLOop's `solabc`), so
that an exact zero produced by roundoff cannot reach a logarithm. Every other sector,
and every sector for `DoubleFloat` and `Float` (whose tracked precision follows
the expression's own grouping), uses the generated code. Regenerating the
expressions does not update these kernels: an expression change in these
sectors must be transcribed as well (as were the continuation fixes checked by
`tests/permutation_regressions.rs`: exact r-function roots at zero momenta and
thresholds, the roots, chart choice and root lips of `trif3`, the root lips of
`boxf4` (and its Denner-Dittmaier chart of `tests/d0_four_mass_orderings.rs`:
the relabelling that puts an invariant below its pseudo-threshold in the `p23`
slot, principal `x r13` and the explicit `eta(x, r13) Log R` term), and the
contour box's double-root split and real residue logarithms;
and the conditioning fixes of `tests/c0_coincident_roots.rs` and
`tests/d0_tiny_invariant.rs`: the term-wise dilogarithm divided difference of
`sheet_exact::near_difference`, `log(x)/(1-x)` next to one through
`log_one_plus_body`, and the contour box's exact coefficient sums; the
contour representation for every real-mass three-mass box it supports, of
`tests/d0_real_mass_orderings.rs`; and the contour box's Källén
discriminants, massless-end roots, exact line sums, expansion about
beta = 1 and far-root `r1` of `tests/d0_contour_thresholds.rs`; and the line
edges' pole offsets from Vieta's product of `tests/d0_vanishing_gram.rs`, the
product formed only where an offset cancels; and of
`tests/d0_contour_regressions.rs`, the product only for a line parallel to
the contour direction, the zero-external labelling with a massless corner at
the origin unless its chart has a double contour direction, the dilogarithms'
complements from the poles, formed only where a dilogarithm takes
`log(1 - x)` on a winding sheet or has an `x` that rounds to one, a far pole
2^52 beyond the near one where `K` rounds to zero, the other contour's chart
where the selected one's `a1` keeps fewer than 24 bits, and the tests that
return NaN where no chart is regular and the one used moves under its line's
or its `K`'s rounding, evaluated in a cold path only there and where `K`
rounds to zero).
`tests/native_handwritten.rs` checks them
against the generated expressions at 256 bits on randomized kinematics and on
every distinct C0/D0 call of the recorded Ninja benchmark streams
(`tests/data/ninja_master_rows.txt`); `src/native/handwritten/box_contour.rs`
checks each contour-box definition against its registered expression. Timings:
[performance/2026-10-17-claude-c0d0](performance/2026-10-17-claude-c0d0/README.md).

The massless finite triangle (sector 0 with three nonzero invariants, OneLOop
`trif0`) has a hand-written kernel too, for binary64, `DoubleFloat` and `Float`
(`triangle::massless`, the default wherever the hand-written kernels run and,
alone of the hand-written kernels, for `Float`). It
transcribes `triangle::triangle_finite_massless` with the conditioning fixes
of `tests/c0_massless_orders.rs`, which next to light-like legs and next to
nearly equal invariants made the value depend on the argument order: both
roots from Vieta's product, the dilogarithms' complements `1 + p X` from the
kinematics, the Källén function and the sums `b`, `u`, `v` with the small
invariant last (`massless_kallen`, `ordered_sum`), and the offset of the
roots' quotient from their gap `d/a`. Its residual error grows like `1/g` at a
relative gap `g` between the two largest invariants (a few `1e-15/g` in
binary64), as the generated code's did in the other orders.
`generated_c0.rs` and the prebuilt SymJIT asset `assets/evaluators/c0.bin`
were NOT regenerated with this expression (under the current Symbolica pin
the generator's output changes every C0 sector), contrary to
`assets/evaluators/README.md`'s rule to commit them together: until the next
full regeneration, `EvaluationBackend::SymJit` (binary64) and
`set_handwritten(false)` still run the direct forms of sector 0. Next to
light-like legs those are off by up to the whole value in binary64, SymJIT
included; native `Float` ran them too until lit-olm-ap, and there they kept up
to 60 bits fewer than they tracked in the orders with a light-like leg first
(at 64 bits up to the whole value with every bit tracked), so native `Float`
takes the hand-written kernel since. Its residual next to nearly equal
invariants is about `1/g²` at 128 and 256 bits (28 bits at `g = 1e-4`), as in
the interpreted expressions, and the tracked precision sees most of it (up to
9 bits beyond numerica's 8-bit slack in `tests/c0_massless_orders.rs`, at most
`1/(256 g²)`; the generated direct forms missed 36 to 40 bits there). The interpreted expressions
(`EvaluationBackend::Expression`, binary64 and `Float`) and evaluators built
from the expressions at run time have the fix.

## C0 at a vanishing Källén function (`native/gram.rs`)

Where the Källén function `λ(p1, p2, p3)` of a triangle's invariants (a
multiple of the Gram determinant) vanishes, the roots of every sector's
quadratic coincide. The one-mass sector forms its discriminant
`b² - 4ac = λ/(|m|² m)` from rounded coefficients (the two- and three-mass
sectors take it from `λ`), so there its roots split by rounding noise and its
dilogarithm divided differences are formed from that noise. Binary64 and
`DoubleFloat` stay near their precision through the near-coincidence
expansion of `sheet_exact::near_difference` (`DoubleFloat` keeps only binary64
accuracy, about 1e-16), but native `Float`, whose wider precision keeps the
direct differences, was wrong by up to the whole value at every precision:
`C0(0, p, p; m, 0, 0)` with `p = -0.2128`, `m = 0.3607` gave -5.871 with all
512 bits tracked for -4.928 (numerica keeps the tracked precision of a
computed factor of exactly `±1`, here a `log(r)/(1 - r)` of two noisy roots,
and of `log` next to one). Zero-invariant two-mass triangles were wrong by up
to 1e154 in the orders with the massless line between the two masses (on
every route), and the massless triangle was NaN in two of its six orders.
Where the modified Cayley matrix below is singular as well (two identical
propagators, rank-one `Y`, the infrared-divergent triangles at `λ = 0`) the
arbitrary-precision routes returned 0, a few tracked bits, or at 128 bits a
value wrong by 1e-20 with every bit tracked.

Native `Float` therefore reduces such a triangle exactly to bubbles. With the
modified Cayley matrix `Y_ij = m_i + m_j - p_ij`, any `b` with `Y b = e` gives
`C0 = -Σ_i b_i B0^(i) + (N - d - 1) (Σ_i b_i) C0^(d+2)` (`B0^(i)` without
propagator `i`), and `Σ_i b_i = e^T Y^-1 e` is proportional to the Gram
determinant, so at `λ = 0` the triangle is `-Σ_i b_i B0^(i)`, in every mass
sector and argument order. Three cases are reduced, decided by exact
predicates on the represented inputs (`NativeFloat::exact_rational`, so not by
a rounded `det Y`):

- `det Y ≠ 0`: `b = adj(Y) e / det Y` (an infrared-divergent triangle has
  `det Y = 0`, so this case never meets a scaleless bubble);
- three vanishing invariants with at most one massless line:
  `b = (e_a - e_c)/(m_a - m_c)` for the two masses that differ most;
- `det Y = 0` at a nonzero invariant: `Y` has a null vector `v` with
  `Σ_i v_i = 0` (proportional to `e × Y_r` for every row not proportional to
  `e`), `x^T Y x` is constant along `v` on the simplex, and integrating along
  `v` gives `C0 = Σ_{i≠k} w_i ∂B0^(i)/∂m_k` with exact weights
  `w_i = -v_i/v_k`. For two identical propagators (`m_i = m_j`,
  `p_ij = 0`) this is the familiar `C0 = ∂B0(p; m_k, m_i)/∂m_i`. The mass
  derivatives are taken in dimensional regularisation in exactly decided
  cases: by parts from `B0` and the masses' logarithms where the bubble's
  Källén function is nonzero, and from their one-dimensional Feynman
  integrals at an on-shell soft point, a pseudo-threshold, with a massless
  derivative line and where scaleless; their exact residues give the pole,
  which vanishes exactly unless the triangle is infrared divergent (soft,
  collinear, or both). A bubble at its threshold (the derivative diverges)
  is left to the sector code.

The Cayley-matrix algebra (entries, cofactor sums, `e × Y_r`, `Y v`) is one
helper generic over the ring (`src/cayley.rs`), shared by the exact
predicates (numerica's `Complex<Rational>`), the floating values and the
expressions. Binary64 and `DoubleFloat` keep their kernels; they reach their
precision with `set_gram_reduction(true)` (validation). Next to
`λ = 0` the one-mass sector code still loses about `log2(s²/|λ|)` bits (native
`Float` tracks them; the interpreted expressions not always, STATUS.md).

The expressions take the same reduction (`triangle::with_gram_reduction` in
`triangle_series`), decided by exact zero tests in the evaluator's own
arithmetic like the sectors' Gram tests: `Y` is singular where
`Y (e × Y_r) = 0` for a row with `e × Y_r ≠ 0`, products of sums of the
inputs that are exact for binary64 kinematics where a rounded `det Y` is not,
and the pole is kept only where an exact soft or collinear predicate holds. At
three vanishing invariants they weight the bubbles symmetrically,
`b_i = (3 m_i - Σ m)/(3 Σ m² - (Σ m)²)`, whose denominator is
`Σ_{i<j} (m_i - m_j)²`; where that vanishes at distinct complex masses they
take `b = (e_a - e_c)/(m_a - m_c)` for the first pair of distinct masses. The
bubbles are calls of the registered B0 master, so the shared definitions gain
no function or symbol: registering new ones moved an interpreted D0 at 128
bits by 1e-30 (its evaluator's instruction order follows the definitions).
This serves the interpreted expressions (`EvaluationBackend::Expression`, in
binary64 and `Float`) and every evaluator built from them at run time, among
them NinjaRS's `SymbolicaMasters<Float>` (its arbitrary-precision scalar
masters). The generated code and the SymJIT asset were not regenerated:
regenerating them would give binary64 and `DoubleFloat` the reduction too.
`tests/c0_gram_singular.rs` checks both routes against closed forms,
mpmath Feynman-parameter integrals and, for a singular `Y`, a one-dimensional
integral along its null vector, finite parts and poles, in every order
(native `Float` at 128 to 1024 bits, the expressions at 128, 190 and 256).

This keeps the expression implementation as the mathematical source. The older
dependency-free numerical port is not copied into production: its finite-width
regulators and then-unrepaired sectors would undo repairs already made here.
The original Fortran wrapper and that separate numerical port remain untouched.

Exact rational constants, pi and fixed-argument dilogarithms are described in
generated initialization data and converted once at working precision.
Symbolica's export passes the constants a shared body uses as arguments,
through every enclosing body; the emitter reads a helper parameter that is the
same constant at every call from the context instead, and leaves it out of the
helper's signature. The Symbolica instruction export includes symbolic
constant metadata: its numeric zero placeholders must never be mistaken for
exact zeros by another backend.

## C0 at small external momenta (`native/small_momentum_c0.rs`)

When every external invariant is small against the squared masses, the
general C0 expression cancels like `max(m²)/|p²|`: binary64 kept 5.7e-5
relative for masses `(0, m, m)` at `|p²| = 1.2e-12 m²` and 1.5e-3 for
`(m, m, m)`, two light masses lost `log10(max m²/|p²|)` digits (2.7e-2 for
squared masses a few 1e-12 of the third at `ρ ≈ 0.035`), nearly equal masses lose
`m²/|m1² − m2²|` even at zero invariants, and `(0, m, m)` at `p² = 0`
returned 0 in binary64 and DoubleFloat instead of `−1/m²`. The binary64 and
DoubleFloat evaluators therefore take the momentum series
`C0 = −Σ_n ∫ dA Qⁿ / Dⁿ⁺¹` (`D = Σ x_i m_i²`, `Q = Σ_{i<j} x_i x_j s_ij` over
the Feynman-parameter triangle) wherever

- at most one propagator is massless, the others have `Re m² > 0`, and the
  invariants are real;
- `ρ = Σ |s_ij| / (Re m_i² + Re m_j²) ≤ 1/16` (then `|Q| ≤ ρ |D|`) and twelve
  orders reach the precision (binary64 `ρ ≲ 1/24`, DoubleFloat `ρ ≲ 1/415`);
- a grouping of the masses needs at most 256 shells per expansion and 32768
  terms of work (only distinct masses at high orders exceed them: binary64
  from `ρ ≈ 1e-3`, DoubleFloat from `ρ ≈ 1e-7`).

Each monomial of `Qⁿ` integrates (Hermite–Genocchi) to a confluent divided
difference of `z^{n+1} ln z` over the squared masses. All nonzero masses are
first expanded as one cluster about the largest, which cannot cancel against
a residue. Otherwise masses within a factor 2 of each other (1.5 in
DoubleFloat) form a cluster and the others residues: at binary64's twelfth
order, residues of masses 1.5 times apart each exceed the result 10² to 10⁴
times. A cluster's length follows the binomial tail bound of the review of
#21, with only `ρⁿ` of the tolerance at order `n` where no far mass within a
factor 8 can cancel against the cluster's part. Each cluster is evaluated in
units of its centre, and the tables of an order are as long as the
multiplicities of its monomials with nonzero invariants require. Where a
nonzero squared mass is more than `2^40` times lighter than the largest, each
cluster also takes the invariants in units of its centre, and a far mass at
least `2^16` times heavier in units of its distance: terms of size `ρⁿ`
underflowed there before (squared masses below 1e-24 of the largest lost up
to 2e-6 relative in binary64 and 2e-15 in DoubleFloat, third review of #21).
Other points are evaluated exactly as before. Where a cluster's centre is below
`2^-960` of the largest, the rescaled evaluation forms a far mass's factors
from `d/t` rather than `1/d`, and in DoubleFloat the centre takes its
logarithm as `ln(c 2^-e) + e ln 2`: below about `2^-969`, the double-double
low word of `1/d` is subnormal, and the double-double logarithm (xprec) loses
about `2^-1074 / c` absolute. In DoubleFloat, the modulus of a complex number whose parts are both
subnormal is taken in units of `2^-600`: the double-double modulus divides
one part by the other, which is NaN below about `2^-1024`, and two nearly
equal complex squared masses whose difference is that small were not expanded
together (up to 1e201 off, review of #23). Before, DoubleFloat lost up to
8e-17 relative below 1e-292 of the largest, and a centre below `2^-1023`
declined (fourth review of #21); on 8,000 random points with squared masses
1e-280 to 1e-308 of the largest and 5,760 nearly equal pairs, served values
now stay within 1.5e-15 and 1.8e-31 where the inputs are normal in units of
the largest. A squared mass below about `2^-1024` of the largest still
declines, and a squared mass or invariant that is subnormal in units of the
largest keeps only its remaining bits, which limits DoubleFloat to about
1e-19 relative, and to binary64 precision for inputs deep in the subnormals.

Outside the domain, and for `Float`, the general expression is evaluated,
bit for bit as before, with one exception: where the general kernels return
NaN or infinity, the evaluator sets invariants within `2^-30` of the largest
argument to zero and evaluates again, and that retry can lie inside the
domain and take the series (24 of 29,975 binary64 values in the third
review's random points outside the domain, none for the worse).
`NativeEvaluator::set_small_momentum(false)` restores the general expression
everywhere. `c0_small_momentum` evaluates the series alone (`None` outside its
domain), next to `b0_momentum_shift`. Against 1024 bits, the tests
(`tests/small_momentum_c0.rs`) find served values within 1.3e-15 in binary64
and 2.3e-31 in DoubleFloat. On 2 million random points of 41 mass classes
(those of the three reviews, the thresholds and squared masses down to 1e-34
of the largest) they stay within 6.1e-15 and 1.5e-30, and points the work
budget declines keep the general expression's 1e-10 (1e-9 with two squared
masses below 1e-12 of the third) and 1.4e-24. Outside the domain the cost is
the general expression's; inside, most binary64 calls take 2 to 15 µs (the
general expression 1 to 2 µs), and distinct masses at the highest orders up
to about 115 µs in binary64 (180 times the general expression) and 1.5 ms in
DoubleFloat (35 to 100 times). Rescaled points cost up to about 40 % more in
binary64 (a few µs, where the setup weighs on a 3 µs call) and 20 % in
DoubleFloat.

## Soft three-mass boxes with a light-like channel (`native/handwritten/soft_box.rs`)

A box with one massless line soft between two massive lines on its legs is
OneLOop's sector 16 (`box_three_masses_ir` → `box_three_masses_16`). Its
channel through the soft line and the opposite massive line can vanish, for
example where the process has a light-like leg there. Every labelling with
both on-shell pairs on the legs then has that vanishing channel, and OneLOop's
d0 (also 3.6 in Fortran) exchanges the channels of such a labelling before
the mass-sector dispatch. Either exchange moves one on-shell pair onto a
channel, where the finite three-mass formula applies and misses the pole. Every
route returned NaN or an unrelated finite value, with zero poles, depending on
the precision (huashengshao/TIRust#81).

`box_series` now keeps the labelling of a soft three-mass box instead of
exchanging it. Sector 16 stays regular at a vanishing channel, since it enters
only as `m3 - s12` with a massive `m3`. `crate::labelling` takes such a box as a
relabelling target even when a channel vanishes, and the hand-written
`hard_kinematics` keeps it too.

`generated_d0.rs` and `assets/evaluators/d0.bin` were not regenerated: under
the current Symbolica pin the generator's output changes every family, as for
the C0 changes above. Instead, the native D0 dispatch and the SymJIT entry
points (`ScalarEvaluator::evaluate` and `evaluate_batch`) send these points to
`soft_box.rs`:
- a transcription of `box_three_masses_16`, branch for branch, generic over
  `NativeFloat` (binary64, `DoubleFloat`, `Float`), with the sheets of `Sheet`
  and the divided difference `dd`;
- in the labelling `crate::labelling` selects;
- after a test of exactly one massless line and an invariant on the shell of
  a massive line, which leaves every other point at once.

The interpreted expressions and evaluators built from them at run time carry
the fix in `box_series` itself. `tests/d0_infrared_relabelling.rs` checks the
case in all 24 labellings on every route against the limit `s12 → 0` at 512
bits, which COLLIER's COLI confirms.

### The pseudo-thresholds of the massive pairs

When the soft line's two massive neighbours sit at their pseudo-threshold,
`x24 = 2` and `r24 = 1` is a double root. This happens, for example, with
equal masses and a light-like channel between them, or more generally where
their Källén function vanishes. Rounding splits the root into
`1 ± sqrt(rounding)`, and the merging divided differences of sector 16 lose
half their digits in binary64 and all of them in `Float`, which tracks
significance. Both `box_three_masses_16` and `soft_box.rs` take `r24 = 1`
exactly when the Källén function vanishes exactly and `x24` is not negative.
`soft_box.rs` takes these points also when no channel vanishes, so its
prefilter no longer asks for a vanishing invariant.

Sector 16's other two massive pairs, a neighbour of the soft line and the
opposite line, have the same double root `r23 = 1` or `r34 = 1` at their
pseudo-thresholds (for example `p1² = (m0 - m1)²` with line 2 soft). There
`Float` kept only about half its digits, and binary64 did too with all three
pairs at their pseudo-thresholds. The rule applies to every pair now
(`pair_r` in `box_three_masses_16`, the same closure in `soft_box.rs`), and
`soft_line` accepts a soft three-mass box with any of its three pairs at the
pseudo-threshold.

## Binary64 D0 next to a two-particle threshold (`native::d0_next_to_threshold`)

The D0 sector formulas take the masses' square roots: the r-functions of
`k = (m_i + m_j - p) / (√m_i √m_j)` (squared masses) and `√(k² - 4)`, and the
contour's edge discriminants. Next to a threshold `p = (√m_i + √m_j)²` of two
massive propagators, binary64 loses about `u |a| / √|λ|` there, with
`a = m_i + m_j - p` and `λ = a² - 4 m_i m_j`, and the three-mass sectors about
`u a² / |λ|`. At a threshold of masses without exact square roots, `√(k² - 4)`
comes out near `√(8u)` instead of zero: two onia at threshold (squared quark
mass 2.78515625, every momentum exact) had boxes 4e-9 to 1.7e-8 off on every
binary64 route. `DoubleFloat` is exact there (to 3e-32).

Binary64 points with `Re a < 0` and `|λ| < 2^-12 |a|²` for one of the six pairs
(the legs and the channels with the propagators they join) are therefore
evaluated by the native `DoubleFloat` kernels and rounded once:
- on the native route, with the evaluator's own kernel selection;
- at the SymJIT entry points (`ScalarEvaluator::evaluate` and
  `evaluate_batch`, next to the soft-box repair);
- on the binary64 expression route.

Where `DoubleFloat` is not finite, the binary64 kernels and their repair
decide. Every other point is evaluated as before, pseudo-thresholds
(`Re a > 0`, among them equal masses at a vanishing leg) included, since they
are not singular on the physical sheet. The test costs about 240 retired
instructions per binary64 D0 call (+0.24 % on the recorded Ninja streams). A
point it takes costs a `DoubleFloat` evaluation, about 13 times a binary64
one. `tests/d0_normal_thresholds.rs` checks the onia boxes, their
neighbourhoods and two three-mass boxes next to a channel threshold on every
binary64 route against 256 bits (within 1e-15).

## Binary64 B0 and C0 next to a two-particle threshold (`native::b0_next_to_threshold`, `native::c0_next_to_threshold`)

The bubble and triangle kernels take the same square roots. The generated
code takes `√λ` of a Källén function formed in binary64; the hand-written
three-mass triangle takes the r-functions of `k` with `√(k² - 4)`. Next to the
threshold of a leg's two massive propagators binary64 therefore loses about
`u |a| / √|λ|` on every route:
- B0 up to 3.2e-8 at the threshold of a W and a b quark, and 4e-9 one part in
  1e15 from a top pair's;
- C0 up to 2.9e-7 at the W b threshold of a top triangle,
  `C0(m_t², (m_W + m_b)², m_t²; m_t², m_W², m_b²)`.

A triangle with a massless propagator between two legs on the shell of their
massive neighbours loses about `u a² / |λ|` instead, from the Coulomb
singularity of its finite part: up to 3.6e-2 one part in 1e15 from the
threshold, 3e-11 at 1e-6. `DoubleFloat` is exact at all these points (to
2e-25).

Binary64 B0 and C0 points with a leg in D0's window (`Re a < 0` and
`|λ| < 2^-12 |a|²`) therefore take the native `DoubleFloat` kernels, rounded
once, on the same three routes as D0 (at the SymJIT entry points after the
prebuilt code). With the same window, a box next to a threshold and the
triangles and bubbles it pinches to switch together. TIRust's tensor
reduction combines them: with only D0 in double-double, the box tensors next
to a threshold kept the lower-point masters' error. Where `DoubleFloat` is not
finite, the binary64 kernels decide, as before.

A Coulomb triangle exactly at its threshold (the third propagator exactly
massless, the other two legs exactly on shell, and `λ` formed in
`DoubleFloat` exactly zero: `native::c0_coulomb_at_threshold`) keeps the
binary64 kernels too. Its finite part is finite there (`1/m²` at `μ² = m²` for
equal masses), but the `DoubleFloat` kernels take `√(k² - 4)` of a rounding
error instead of zero and are finite and wrong for most masses: at
`C0(4 m², m², m²; m², m², 0)` 1.5e35 times the finite part off for `m = 172.5`,
9.3e33 for 4.7. For 173 and 80.419002 they are not finite. The binary64
expression route is right there for most masses; the native and SymJIT
routes are not, as before. The test costs about 45
retired instructions per binary64 B0 call and 90 per C0 call. A point it
takes costs a `DoubleFloat` evaluation, about 14 times a binary64 one in
retired instructions. `tests/b0_c0_normal_thresholds.rs`
checks bubbles, three triangle classes and their neighbourhoods on every
binary64 route against 256 bits (within 1e-15), and the Coulomb triangle
exactly at its threshold on the expression route against 1024 bits.

## Binary64 B0, C0 and D0 with a light propagator beside heavy ones (`native::light_mass_regulated`)

Where a propagator of small squared mass `m_l` meets an invariant on the shell
of the other propagator it joins, the point becomes a soft or collinear
singularity as `m_l` goes to zero, and the integral depends on `m_l` through
its logarithms. The binary64 kernels lose up to about `20 u S / |m_l|` there on
every route, with `S` the largest modulus among the invariants and squared
masses, although the values are well conditioned in their inputs: one unit in
the last place of any input moved the electron boxes below by at most 2.1e-12.
In scans with light masses from the electron's to the b quark's beside tops,
Ws, Zs and Higgs bosons, binary64 was off by up to (native route, and the
worst other route):
- with an electron line, D0 0.65 (1.3 on the expression route), C0 4.2e-5
  (3.3e-4), B0 2.1e-10;
- with a muon line, D0 1.6e-8 (3.7e-8), C0 1.8e-9 (1.8e-4);
- with a charm quark at `|m_l| = 2.9e-6 S`, D0 8.5e-9.

A box whose light propagator has both legs on the shells of its neighbours (a
soft line) loses more, roughly as `(S / |m_l|)^1.5`: 8.6e-9 for a b quark
beside Zs at `|m_l| = 1.1e-6 S`, 5e-12 at `1.7e-4 S`. With two opposite soft
lines it loses up to about `u (S / |m_l|)² / 4`: 2e-7 for tau leptons beside
Ws at `1.1e-5 S`, 9e-10 for b quarks beside Zs at `1.7e-4 S`.

These points therefore take the native `DoubleFloat` kernels, rounded once,
on every binary64 route, as next to a two-particle threshold:
- B0, C0 and D0 with `0 < |m_l| < 2^-16 S` and an invariant `p` between that
  propagator and one of squared mass `m_j` with `|p - m_j| < 2^-16 S`
  (`native::regulated_by_light_mass`);
- D0 with a soft line, its legs within `2^-16 S` of the shells, and
  `|m_l| < 2^-11 S`, or two soft lines with `|m_1| |m_2| < 2^-16 S²`
  (`native::d0_soft_light_lines`).

A Coulomb triangle exactly at its threshold keeps the binary64 kernels here
too. On the native route, a C0 point in the domain of the momentum series
(`ρ ≤ 1/16`, `small_momentum_c0`) is left to the series and the general
expression, as before; the SymJIT and expression routes, which have no
series, take it. A box with fewer than two non-zero invariants keeps the
binary64 kernels, and so does a box whose `DoubleFloat` value is exactly
zero, as where it is not finite: there `DoubleFloat` is wrong for part of
the masses where binary64 is right (the review of #35: vacuum boxes such as
`D0(0, 0, 0, 0, 0, 0; m_μ², 0, 0, m_H²)`, -0.0021166 instead of -0.0832440;
a single leg between the two massive lines of a box with two massless ones;
boxes with an exactly vanishing channel, exactly zero).

`DoubleFloat` is within 4e-21 at the points of these scans, except where two
electron lines are opposite soft lines beside tops: there it is still up to
1e-8 off, and `Float` at 128 bits within 2e-14. At higher energies
(`S / m_e²` about 1e15) the review of #35 finds it up to 2.6e-3 off, also
with one electron line, never worse than binary64.

The SymJIT and expression routes also take B0 and C0 points where the light
propagator meets an invariant on its own shell, `|p - m_l| < 2^-16 S`
(`native::light_mass_on_generated_routes`). Their generated code lost up to
2.6e-5 there for B0 (`B0(m_e²; m_t², m_e²)`), 2.0e-3 for C0 with an electron
line and 1.6e2 with a muon line (SymJIT), while the native kernels were within
2.3e-12. Boxes kept 3.2e-11 there on every route. The native kernels are not
always right there: `C0(m_t², 0, m_t²; m_W², m_e², m_t²)` is wrong by a
factor 3e5 on the native route (the review of #35), where the expression
route moves from 2.5e-16 to the `DoubleFloat` value, 1.1e-10 off.

At the other points of the same scans the native route was within 1.0e-10.
Just outside the test the review finds up to 1.7e-6 (C0 with both legs
2.5e-5 off the shells, a light mass of `5.6e-10 S`) and 7.2e-7 (D0 with two
soft lines 2e-5 off, `1.8e-10 S`), as before; from about `1e-6 S` on, below
1.5e-9.
The test costs about 160 retired instructions per binary64 B0 call, 230 per
C0 call and 740 per D0 call. A point it takes costs a `DoubleFloat`
evaluation, 7 to 13 times a binary64 one in retired instructions.
`tests/light_mass_singularities.rs` checks the worst points of the scans on
every binary64 route against 1024 bits (within 1e-15 on all three
coefficients), and the degenerate boxes that keep binary64.

## Four-mass boxes at a massive pair's pseudo-threshold (`box_integral::chart_pair`)

At the pseudo-threshold `p = (√m_i - √m_j)²` of two massive propagators,
`λ = 0` and `k = 2`, and the r-function has the double root `r = 1`. With
masses without exact square roots, `k` rounds to either side of 2, depending
on the labelling, and the root splits into `1 ± sqrt(rounding)`, real or on
the unit circle. In `box_four_masses_chart` that pair is wrong in the `p23`
slot (`r24` must be real) and in the `p12` slot (`r13` is taken as real or on
the unit circle by the sign of `k² - 4`). The expression routes (the binary64
expression backend, SymJIT and the interpreted `Float`) returned values up to
130 times their size off in some labellings. So did a pair exactly at its
threshold (`k = -2`), whose rounded `k13` missed the chart's threshold branch.

`box_finite_four_masses` therefore forms the chart's six `k` itself, with
`chart_pair`, and passes them as parameters. Formed again in the chart's body,
`k24` did not always round as the selection's did.
- **`k` is exact at the boundaries:** 2 at a pseudo-threshold and -2 at a
  threshold, where the Källén function vanishes exactly. It is tested as
  `(m_i - m_j)² - 2 p (m_i + m_j) + p²`, whose terms are exact for binary64
  inputs with short mantissas and which keeps a tiny `p`.
- **No chart order puts a pair at its pseudo-threshold in the `p23` slot.**
  The `p12` slot takes it: with `k = 2` exactly, `r13 = 1` is both real and
  on the unit circle. Excluded from it too, two physical boxes with
  exact-square masses and two adjacent legs at their pseudo-thresholds had no
  chart order left, and `box_four_masses_dns` was about 1 off in 16 of their
  labellings.
- **The DNS fallback keeps the rounded `k`.**
- **The hand-written `boxes.rs` does the same.**

SymJIT's prebuilt asset predates the change. Its entry points take four-mass
points with a pair at an exact pseudo-threshold from the native kernels
(`native::pseudo_threshold_d0`, after the soft-box, pseudo-threshold-triangle
and threshold repairs).

Not changed:
- **The native `Float` route** evaluates the generated code, which is not
  regenerated (as above), and keeps about half its digits at these points.
- **The three- and two-mass sectors** keep the rounded `k` too, and lose half
  the digits in `Float`. Exact `k` written out there would roughly triple
  their definitions, past the size budget of `tests/expression_construction.rs`.
- **The contour box** keeps its Källén functions. Zero at an exact
  pseudo-threshold, they recovered `Float`'s digits on its boxes, but broke
  regressions of `tests/d0_contour_regressions.rs` (up to 0.14 off) and
  `tests/d0_contour_thresholds.rs` (3.9e-9).

`tests/d0_pseudo_thresholds.rs` checks eight four-mass boxes in all 24
labellings on the binary64 routes, `DoubleFloat` and the interpreted `Float`,
the two boxes above among them.

## D0 with two purely imaginary squared masses (`native/imaginary_masses.rs`)

The contour box forms `(√mi + √mj)²` of an edge as `mi + mj + 2 √(mi mj)`. For
two purely imaginary squared masses `mi mj` lies on the negative real axis, and
`√mi √mj` is its root at `-i`; the principal root at `+i` exchanged the sum of
the roots with their difference. Equal masses gave `0/0`, close ones lost twice
the bits of their distance. `box_complex::kallen` and its copy in
`handwritten/box_contour.rs` now take the root at `-i` there. Off the axis, and
for a squared mass with a negative real part, they compute what they did: real
masses of opposite sign have a negative product too, with the root at `+i`
(`tests/box_limits.rs`). All other places of the crate take the roots of the
masses one by one, or a root whose sign does not matter (C0).

Not corrected: with a negative real part, however small, the principal root can
still be the wrong one. Two masses `-1e-20 - i` give NaN on every route, and
close ones lose bits, as before. Unstable particles have no such part.

`generated_d0.rs` and `assets/evaluators/d0.bin` keep the old root: under the
current Symbolica pin the generator's output changes nearly every family. Points
with such a pair of masses therefore take their value elsewhere
(`has_imaginary_pair`: the product of the pair is within `2^-200` of the
negative real axis, relatively; the margin covers an underflow in the asset):
- **Native evaluators**, where the D0 dispatch would enter the generated code
  (`NativeEvaluator::family_values`): the interpreted expressions, prepared per
  thread and precision on first use (`expression_d0`). `f64` and `DoubleFloat`
  need this only for sectors without a hand-written kernel, `Float` for every
  such point. This first use needs the calling-thread stack of the expression
  route ([README](README.md#stack-and-precision)).
- **SymJIT entry points**: the value of the asset is replaced by the native
  kernels', or by the interpreted expressions' in builds without them, as for
  the other repairs (`evaluators::soft_boxes`).

Everything that calls D0 passes one of the two. When both files are regenerated
the switch can go; a unit test then fails to say so.
`tests/d0_imaginary_masses.rs` checks the ways to call D0 with the generated
kernels, `tests/box_limits.rs` three boxes also without them. Boxes with two
massless lines were right before; they pass the switch too and change by
rounding only.

## Boxes with a pseudo-threshold triangle (`native/pseudo_triangle.rs`)

Three massive propagators `j` (masses `m_j = v_j²`, real and positive) whose
three invariants all sit at their pseudo-thresholds, `p_jk = (v_j - v_k)²`,
give the modified Cayley matrix the rank-one block `Y_jk = 2 v_j v_k`. Equal
masses at `p_jk = 0` are among them: two exactly collinear massless legs
between equal-mass lines (MadGraph's stress points of `u u~ > z g g` and
`u u~ > z z g g`, on a b-quark loop). `det Y = 0`, and every finite form of the
sector code divides by a power of it:
- the four-mass chart and DNS forms meet double roots at `r = 1`, and
  dilogarithms at their branch points;
- the contour box does not support a vanishing channel;
- the generated code and the expressions follow the same forms.

So these boxes were wrong on every route, also at 1024 bits (up to 1e77).

They are evaluated in closed form. With `o` the fourth propagator (mass
`m_o`: real, complex or zero), the projective weights
`x_o + Σ_j (v_j/κ) x_j = 1` (Cheng-Wu, any `κ > 0`) and `z_j = v_j x_j / κ`,
the Feynman-parameter denominator becomes `A(t) - t (1 - t) L(y)` on the
triangle `z = (1 - t) y`. Here `A(t) = t m_o + (1 - t) κ²`, and `L` is linear
with the values `L_j = (v_j - κ) (m_o / v_j - κ) + (κ / v_j) p_oj`.
Hermite-Genocchi turns the triangle integral into a second divided
difference, and the `t` integral of each term is a bubble:

`D0 = κ / (v_1 v_2 v_3) · Δ²[L B0(L; m_o, κ²)](L_1, L_2, L_3)`

The bubble is taken in its finite part: its constant and linear terms in `L`,
the pole and `ln μ²` among them, drop out. `κ = max v_j`, so for equal masses
`L_j = p_oj` and `D0 = Δ²[p B0(p; m_o, m)] / m`. With all six pairs at their
pseudo-thresholds, `F = (Σ_i v_i x_i)²` and `D0 = 1/(6 v_0 v_1 v_2 v_3)`. This
is finite, not a Landau singularity: `F > 0` on the simplex.

The case is decided by exact predicates on the represented inputs
(`NativeFloat::exact_rational`), after a prefilter:
- three real positive masses;
- `0 <= p <= max(a, b)` for each pair;
- a rounded Källén function within `2^-40 (a + b + p)²`.

The divided difference cancels by `(scale / gap)²` where two `L_j` are close:
MadGraph's three `p_oj` agree to 1e-7. So the bubbles are evaluated by the
native `Float` B0 kernels at `bits + 3 log2(scale / gap) + 64` bits. Numerica
tracks the cancellation of each gap and that of the difference as lost
precision, three times the gap's bits in all. The result is rounded once to
the carrier: binary64, `DoubleFloat` or `Float`.

`L_j` closer than `2^-(bits + 16)` of the scale (equal ones among them) are
spread symmetrically about their mean to that distance. The divided difference
is symmetric, so this changes it in second order, by `2^-(2 bits + 32)`.

Left to the sector code:
- a cluster within `2^-(bits/2 + 8)` of a branch point of the bubble,
  `(√m_o ± κ)²`, where the difference is not smooth;
- complex `L_j` (a complex `m_o` with unequal triangle masses), since B0
  takes real invariants;
- an infrared-divergent box (a massless `m_o` between two on-shell legs);
- the equal-mass vacuum box, which it evaluates exactly.

The closed form serves every route:
- `NativeEvaluator` for every carrier, after the soft-box sector;
- the SymJIT entry points, after the soft-box repair and before the threshold
  repairs;
- the binary64 expression route;
- the interpreted `Float` (`PrecisionEvaluator` with the expression backend).

The generated code, the SymJIT asset and the expressions are unchanged.

Cost:
- the prefilter costs about 270 retired instructions per binary64 D0 call
  (+0.26 % on Ninja's rows);
- a box it takes costs three `Float` bubbles at about 192 bits in binary64,
  about 2.1 million instructions.

`tests/d0_pseudo_threshold_triangles.rs` checks twelve such boxes in all 24
labellings on every route against the closed form at 130 digits (mpmath). They
cover:
- distinct and equal `L`;
- massive, massless and complex `o`;
- equal and unequal masses;
- the Euclidean and the physical region;
- all six pairs.

## Four-mass boxes far above their masses

`boxf4` and its chart take the roots of `a x² - b x + c`. Far above the masses
one root is smaller than the other, by up to a factor of order `(s/m²)²` with
one leg off shell. Both formulas (`box_four_masses_dns`,
`box_four_masses_chart`) formed it as `(b ∓ sqrt(b² - 4ac))/(2a)` and lost that
factor at every precision. `triangle::conditioned_negative_quadratic_roots` and
the kernels' `quadratic_roots` take the smaller root from the product `c/a`
instead, with the labels and hence the lips as before. The largest relative
errors at the points of `tests/d0_four_mass_high_energy.rs` (four equal masses,
an invariant below zero; all of them take the chart):

| `s/m²` | 1e3 | 1e4 | 1e5 | 1e8 | 1e10 | 1e12 | 1e15 | after, all |
|---|---|---|---|---|---|---|---|---|
| one leg off shell, binary64 | 9e-12 | 3e-11 | 6e-17 | 7e-17 | 5e-15 | 3e-11 | 5e-5 | 2e-15 |
| the same, `DoubleFloat` | 1e-27 | 2e-27 | 7e-25 | 1e-18 | 5e-15 | 3e-11 | 5e-5 | 4e-31 |
| four legs of about `2e-4 s`, binary64 | 4e-13 | 5e-10 | 5e-11 | 4e-11 | 6e-11 | | | 1e-15 |
| the same, `DoubleFloat` | 3e-29 | 3e-26 | 2e-27 | 8e-27 | 7e-27 | | | 2e-31 |

With one leg off shell binary64 takes the double-double kernels from
`s = 2^16 m²` on (`native::light_mass_regulated`): right to rounding up to 1e9,
and off again above, where double-double had lost its additional digits too.
The interpreted expression at a fixed number of bits lost as many units and has
the fix as well. `generated_d0.rs` and `assets/evaluators/d0.bin` were not
regenerated, for the reason given above: `set_handwritten(false)`,
`EvaluationBackend::SymJit` and native `Float` keep the direct root until the
next full regeneration.

The contour box, which runs when all four legs or both channels are
nonnegative, is not changed. It loses about `s t/(m² |M - s - t|)`, one power
of `s/m²`: at `s/m² = 1e8` up to 2e6 units in the kernels and 2e8 in the
expression at 106 bits. Two other places form a small root directly and lose
one power of `s/m²` as well: C0 with one massive line
(`triangle_finite_one_mass`, up to 4e6 units of `DoubleFloat` at 1e8) and B0 at
order epsilon (`epsilon.rs`, up to 1e7 units of binary64 at 1e8).

## Numeric domains

The generated functions are generic over `NativeFloat`, implemented for `f64`,
Symbolica `DoubleFloat`, and arbitrary-precision `Float`. The core still has only
Symbolica as a direct dependency. Complex masses use `Complex<T>`.

The native primitives preserve exact complex zero tests and principal square-root
and logarithm lips. For binary64 off the axes and inside `[2^-500, 2^500]`, complex
reciprocals use one division and norms `sqrt(x²+y²)` (within a few ulps; tested
against 256 bits); axes, non-finite values and extreme scales keep the scaled
algorithms. They avoid converting arbitrary-precision predicates through
f64. Dilogarithms call the same state-free native Symbolica numerical kernels:
binary64 calls `symbolica::transcendental::dilog_complex_f64` directly (a
Bernoulli-series kernel with Symbolica's lips and signed zeros, Symbolica PR89),
without the registered-callback lookup or MPFR. Its normwise relative error is at
most 1.2e-15 (about 10 units of 2^-53, reached next to Re z = 1/2 where the
reflection cancels; 99.86% of points within 4 units) on a 200,745-point review
grid against mpmath, where the previous MPFR route was correctly rounded. DoubleFloat's
dilogarithm uses a precision-preserving MPFR conversion of both
compensated components, while ordinary generated arithmetic remains DoubleFloat.
This is not a runtime scalar-master evaluator callback.

## Tensor coefficients

[`tensor.rs`](src/native/tensor.rs) is a hand-written generic port of OneLOop's
bubble tensor routines (`bub0`-`bub1111`, `bnlog`, `solabc`) and `tadpn`, exposed
as `NativeTensorEvaluator<T>` with `TensorIntegral::{An, B11, B111, B1111}`. It is not
generated from the symbolic expressions: their Passarino-Veltman forms cancel
like `(m²/p²)^rank` at small momenta, while OneLOop's root-pair representation
with the logarithmic `bnlog` series stays accurate there. It keeps OneLOop's
mass ordering and reconstruction, replaces its `10*EPSN` degeneracy tolerances by
exact zero tests and its `IEPS` regulator by explicit lips, and shares
`log(1-1/x)` between ranks. A massless propagator's unit root `x = 1` is formed
exactly (`(p²-m²)/p²` is divided, not scaled by `1/p²`). `f64` evaluators run
a binary64 specialization of the same algorithm
([`tensor/binary64.rs`](src/native/tensor/binary64.rs)): real kinematics in
real arithmetic, one `bnlog` (`2 Re`) for the complex-conjugate roots of real
masses below threshold, and the `bnlog` series by Estrin's scheme on a fixed
8, 16 or 24 coefficients instead of Horner's rule; `DoubleFloat` and `Float`
keep the generic code. `tests/native_tensor_binary64.rs` compares it with the
generic binary64 code and 320 bits on 8,000 random rows over every sector, with
the symbolic `b0`-`b1111`/`an` expressions at 256 bits, and with OneLOop on every
bubble/tadpole call of Ninja's recorded streams. Besides OneLOop's
values and Ninja's B111 formulas, `tests/native_tensor.rs` checks all five
bubble coefficients against direct Feynman-parameter integrals (728 rows,
`tests/generate_tensor_feynman_fixtures.py`, mpmath): 320-bit results agree
to 3e-27. Validation and timings are in
[the 2026-10-17 report](performance/2026-10-17-claude/README.md).

### Rank four (`B1111`)

`TensorIntegral::B1111` returns `[B0, B1, B11, B111, B1111]` for reductions with
numerator rank `n+2`, with `B1111 = 1/(5 eps) - int_0^1 x^4 log(D(x)/mu²) dx`.
It is `bub1111` with one deliberate difference: after the mass swap (taken for
`p² = 0` with `|m1| >= |m0|`, and for `p² != 0` with `|m1| < |m0|`, including the
massless branch) the result is `B_n = (-1)^n sum_k C(n,k) B_k'`, i.e.
`B1111 = B0' + 4 B1' + 6 B11' + 4 B111' + B1111'`. OneLOop 3.6 and 3.4 negate
this sum in all three swap branches (`avh_olo.f90` of OneLOop-3.6 in
MadGraph5_aMC@NLO's CutTools, lines 3400, 3424 and 3439; `avh_olo_bub.h90` of
OneLOop-3.4 in IREGI, lines 89, 115 and 132), so their `B1111` has the wrong
sign wherever the swap is taken, not only at zero momentum (e.g. the corrected
`B1111(0; 2, 5) = -0.2998475029970859`, where OneLOop returns `+0.2998...`).
Neither OneLOop nor a library built on it (such as Ninja's `avholo`) is a valid
`B1111` reference;
the tests use Feynman-parameter integrals, the exact `b1111` expression and the
swap identity instead.

At 53 bits rank four needs 9 series coefficients at `|y|_1 = 0.01` and 17 at
`0.2`, one more than the binary64 tables hold. Rank four therefore keeps the 8,
16 and 24 coefficients with its own radii, `0.0085` and `0.17` (8 and 16
coefficients reach `0.0090` and `0.1736`; all 24 reach `0.534`), checked by
`Binary64::new`. The rank-four length is chosen apart from the others only in
the `B1111` instantiation (a compile-time condition), so ranks zero to three are
evaluated exactly as before: `B11` and `B111` are bitwise unchanged, and the
first four coefficients of `B1111` are bitwise those of `B111` on every route
(binary64 kernels, generic binary64 code, `DoubleFloat`, `Float`).

`tests/native_tensor_b1111.rs` checks every route against the exact
`b0`-`b1111` expressions (2,576 rows; 320 bits, or 1280/5120 where the
Passarino-Veltman form cancels beyond 320; Float(256) within 2e-61, DoubleFloat
2e-29, binary64 within 5e-14 or the generic code's own accuracy), against the
Feynman-parameter integrals per sector, on a dyadic ladder `p² = ±2^-4..2^-24`,
and the swap identity in every branch and both mass orders (binary64 4.4e-15,
DoubleFloat 8e-26 at `|p²| = 1e300` where its logarithm keeps about 90 bits,
320 bits 1.5e-83, relative to the size of the terms). Binary64 errors of
`B1111` are measured relative to the largest coefficient of the row: the swap
reconstruction cancels to a value up to about ten times smaller than its terms.

The exact `b1111` expression is a Passarino-Veltman recursion that divides by
`2p²` at each rank above one and has no small-momentum branch. In fixed
precision it loses about `4 log10(m²/p²)` digits: in binary64 at masses
`(1, 1.5)` its relative error is 4e-6 at `p² = 2^-8`, 0.6 at `2^-12` and 1e15
at `2^-24` (also the `1/eps` coefficient, which it obtains through the same
recursion); in `DoubleFloat` it is 4e-10 at `2^-16` and 2.9 at `2^-24`
(masses of order one). The native family keeps
2e-15 relative to `max_k |B_k|` over the whole ladder. Fixed-precision callers
(`f64`, `DoubleFloat`, binary64 fast paths) should take bubble tensors from
`NativeTensorEvaluator`; `Float` can use either at a working precision that
covers the cancellation.

## Verification and performance gates

The completed gates compare all three Laurent coefficients independently:

- Original acceptance fixtures for all five families, scalar and mixed batches
  including partial tails; explicit diagnostics for known fixed-f64 failures.
- DoubleFloat against original controls and higher-precision primitives.
- Genuine complex C0/D0 at 1000 digits against higher-precision expression
  evaluation, plus independent analytic limits and tiny-width controls.
- Public Symbol hooks, Python Decimal boundaries, and explicit manual SymJIT
  evaluation checked as separate routes.
- Matched warmed Rust/native, Rust/SymJIT, hook, batched Python, and unchanged
  Fortran measurements using the existing survey protocol. The target remains
  at most 1.5 times Fortran; measured misses must be reported explicitly.

The prior binary64 report remains a historical measurement of the SymJIT
implementation at its recorded commit. It is not evidence for this new backend.

The final release suite passes **114 Rust tests**; the standalone extension
passes **27 Python tests**. The expanded 342-point table passes at native Float
256 bits, while the explicit binary64 diagnostic retains 14 B0/dB0 failures.
See the [release audit](NATIVE_RELEASE_AUDIT.md),
[precision audit](ARBITRARY_PRECISION_AUDIT.md), and
[matched timing report](performance/2026-09-08-native/README.md) for the full
inventory, retained failures and per-workload performance limits.

### Baseline correctness checks (2026-09-08)

The first generated implementation passed the 293-point acceptance set for
all five families with `f64` (scalar and mixed batches 1/3/4/5/31/256/1024) and
`DoubleFloat`. A separate test passed genuine complex inputs in all five
families at 3456 working bits against 1120-decimal-digit expression evaluation,
requiring relative error below `1e-1000` independently for real and imaginary
components. These are sampled checks, not exhaustive analytic-region coverage.

The unoptimized test times were 0.76 seconds, 2.44 seconds and 152.32 seconds
respectively, including the tests' different setup costs. They are **not**
matched Fortran performance measurements. The final factored implementation's
matched measurements are recorded separately in the report linked above.
