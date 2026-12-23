//! Ahead-of-time generic Rust implementations of the native master expressions.
//!
//! The generated functions contain ordinary arithmetic and structured Rust
//! branches. They neither build nor execute a Symbolica/SymJIT evaluator.
#[cfg(feature = "rust-codegen")]
pub mod batch;
#[cfg_attr(not(feature = "generated-evaluators"), allow(dead_code))]
pub mod primitives;
mod dilog;
pub mod double_double;
mod imaginary_masses;
mod small_momentum;
mod small_momentum_c0;
#[cfg(feature = "native")]
pub(crate) use imaginary_masses::imaginary_mass_d0;
pub use small_momentum::b0_momentum_shift;
pub use small_momentum_c0::c0_small_momentum;
mod tensor;
pub use tensor::{NativeTensorEvaluator, TensorIntegral};
#[cfg(feature = "generated-evaluators")]
mod simple;
#[cfg(feature = "generated-evaluators")]
mod handwritten;
#[cfg(feature = "generated-evaluators")]
mod gram;
#[cfg(feature = "generated-evaluators")]
mod pseudo_triangle;
// The emitter has its own stable formatting and mechanically named SSA locals.
#[rustfmt::skip]
#[allow(clippy::all)]
#[cfg(feature = "generated-evaluators")]
mod generated_a0;
#[rustfmt::skip]
#[allow(clippy::all)]
#[cfg(feature = "generated-evaluators")]
mod generated_b0;
#[rustfmt::skip]
#[allow(clippy::all)]
#[cfg(feature = "generated-evaluators")]
mod generated_db0;
#[rustfmt::skip]
#[allow(clippy::all)]
#[cfg(feature = "generated-evaluators")]
mod generated_c0;
#[rustfmt::skip]
#[allow(clippy::all)]
#[cfg(feature = "generated-evaluators")]
mod generated_d0;
#[rustfmt::skip]
#[allow(clippy::all)]
#[cfg(feature = "generated-evaluators")]
mod generated_constants;

use crate::ScalarIntegral;
pub use primitives::NativeFloat;
use primitives::*;
#[cfg(any(feature = "generated-evaluators", feature = "rust-codegen"))]
mod constants;
#[cfg(any(feature = "generated-evaluators", feature = "rust-codegen"))]
pub use constants::{ConstantContext, ConstantSpec};

#[cfg(not(feature = "generated-evaluators"))]
mod disabled;
#[cfg(not(feature = "generated-evaluators"))]
pub use disabled::NativeEvaluator;

#[derive(Clone)]
#[cfg(feature = "generated-evaluators")]
struct Context<T: NativeFloat> {
    constants: ConstantContext<T>,
    simple: simple::Constants<T>,
    hand: handwritten::Constants<T>,
}

#[cfg(feature = "generated-evaluators")]
impl<T: NativeFloat> Context<T> {
    fn new(bits: u32) -> Result<Self, String> {
        let prototype = T::zero_at(bits);
        let constants = ConstantContext::new(generated_constants::CONSTANTS, bits)?;
        Ok(Self {
            constants,
            simple: simple::Constants::new(&prototype),
            hand: handwritten::Constants::new(&prototype),
        })
    }

    #[inline(always)]
    fn constant(&self, index: usize) -> &C<T> {
        self.constants.constant(index)
    }
}

/// A reusable direct Rust scalar master implementation.
///
/// `T` may be `f64`, Symbolica's `DoubleFloat`, or arbitrary-precision `Float`.
/// Inputs use the usual squared quantities and have `mu_squared` last; outputs
/// are `[finite, simple pole, double pole]`. This backend uses no runtime
/// evaluator or JIT, but for D0 points with two purely imaginary squared masses
/// that no hand-written kernel covers (all of them in `Float`): those take the
/// interpreted expressions, built on first use on the calling thread's stack.
/// Constants are prepared once at construction.
#[derive(Clone)]
#[cfg(feature = "generated-evaluators")]
pub struct NativeEvaluator<T: NativeFloat> {
    family: ScalarIntegral,
    poles: crate::PoleSelection,
    bits: u32,
    context: Context<T>,
    arguments: Vec<C<T>>,
    /// Whether the hand-written C0 and D0 sector kernels run.
    handwritten: [bool; 2],
    /// Whether C0's massless sector (OneLOop trif0) takes its hand-written
    /// kernel where `handwritten[0]` is off (the `Float` default).
    massless_c0: bool,
    /// Whether a C0 at a vanishing Källén function is reduced to bubbles
    /// (`gram.rs`; the `Float` default).
    gram_c0: bool,
    /// Whether the hand-written C0 also takes three massive propagators with a
    /// negative Källén function (opt-in, see `set_handwritten_negative_kallen_c0`).
    negative_kallen_c0: bool,
    /// Relative accuracy target of the small-momentum B0 series (2^-(bits+4)).
    tolerance: T,
    small_momentum: bool,
    /// Binary64 B0, C0 and D0: the double-double evaluator of this family for
    /// the points next to a two-particle threshold or at a singularity that a
    /// light mass regulates ([`takes_double_double`]), built on first use.
    threshold_wide: Option<Box<NativeEvaluator<symbolica::domains::float::DoubleFloat>>>,
    /// `Float` C0 and D0: the evaluators at raised precisions (bits) of the
    /// C0 points with small external invariants (`wide_c0_values`) and of the
    /// points next to a mass shell (`near_shell_values`), built on first use.
    wide: Vec<(u32, Box<NativeEvaluator<T>>)>,
}

/// `Float` C0 at small external invariants (`NativeEvaluator::wide_c0_values`):
/// the momentum series runs with this many more bits than the working
/// precision, and to `2^-(bits + 4 + WIDE_SERIES_BITS)` relative (its residues
/// lose a few units of their precision).
#[cfg(feature = "generated-evaluators")]
const WIDE_SERIES_BITS: u32 = 16;
/// The highest order of the `Float` series: in `Float` its orders cost more
/// than the general expression at a raised precision (at 256 bits, with up to
/// twelve orders, the series cost 1.15 times the general expression at
/// `ρ = 1e-30`, 3.0 times at `1e-16` and 9.7 times at `1e-8`).
#[cfg(feature = "generated-evaluators")]
const WIDE_SERIES_ORDERS: usize = 4;
/// Where the series declines (more orders, or more shells than its limit),
/// the general expression runs with
/// `WIDE_LOSS_FACTOR log2(1/ρ) + WIDE_MARGIN_BITS` more bits: it loses up to
/// about `2.5 log2(1/ρ)` bits there, whatever the precision (two light-like
/// legs, or one massless propagator and two equal masses).
#[cfg(feature = "generated-evaluators")]
const WIDE_LOSS_FACTOR: f64 = 3.0;
#[cfg(feature = "generated-evaluators")]
const WIDE_MARGIN_BITS: u32 = 16;

#[cfg(feature = "generated-evaluators")]
impl<T: NativeFloat> NativeEvaluator<T> {
    /// Construct at the numeric type's default working precision.
    pub fn new(family: ScalarIntegral) -> Result<Self, String> {
        Self::with_binary_precision(family, T::DEFAULT_BITS)
    }

    /// Construct with an explicit bit count. Fixed-precision types require
    /// their native bit count; use `Float` for arbitrary working precision.
    pub fn with_binary_precision(family: ScalarIntegral, bits: u32) -> Result<Self, String> {
        if bits == 0 {
            return Err("binary precision must be positive".into());
        }
        if let Some(fixed) = T::FIXED_BITS
            && bits != fixed
        {
            return Err(format!(
                "this numeric type has fixed precision {fixed} bits"
            ));
        }
        Ok(Self {
            family,
            poles: crate::PoleSelection::BOTH,
            bits,
            context: Context::new(bits)?,
            arguments: (0..family.arity())
                .map(|_| C::new(T::zero_at(bits), T::zero_at(bits)))
                .collect(),
            // Binary64 and double-double use the hand-written sector kernels.
            // `Float` keeps the generated expression code: its exact-zero tests
            // and precision bookkeeping follow the expression's own grouping.
            // Two exceptions for `Float`, whose generated code is wrong there
            // with every bit tracked: C0 at a vanishing Källén function is
            // reduced to bubbles (`gram.rs`), and the massless triangle (trif0)
            // takes the hand-written transcription of the current expression
            // (the generated direct forms depend on the argument order next to
            // light-like legs). Binary64 and double-double keep their kernels.
            handwritten: [T::FIXED_BITS.is_some(); 2],
            massless_c0: T::FIXED_BITS.is_none(),
            gram_c0: T::FIXED_BITS.is_none(),
            negative_kallen_c0: false,
            tolerance: {
                let half = T::zero_at(bits).one() / T::zero_at(bits).from_i64(2);
                (0..bits + 4).fold(T::zero_at(bits).one(), |acc, _| acc * &half)
            },
            small_momentum: true,
            threshold_wide: None,
            wide: Vec::new(),
        })
    }

    /// Select the hand-written sector kernels (the binary64 and double-double
    /// default) or the generated expression code for every sector (also for
    /// `Float`'s massless triangle). For validation only.
    #[doc(hidden)]
    pub fn set_handwritten(&mut self, enabled: bool) {
        self.handwritten = [enabled; 2];
        self.massless_c0 = enabled;
    }

    /// Reduce C0 at a vanishing Källén function of its invariants to bubbles
    /// (the `Float` default) or evaluate it with the sector code (the binary64
    /// and double-double default). For validation only.
    #[doc(hidden)]
    pub fn set_gram_reduction(&mut self, enabled: bool) {
        self.gram_c0 = enabled;
    }

    /// Opt into the hand-written 't Hooft--Veltman C0 for three massive
    /// propagators with a negative Källén function (off by default; it applies
    /// wherever the hand-written C0 kernel runs). By default that sector uses
    /// the generated expression code. In binary64 the two differ by up to
    /// 2.0e-12 relative (80,000 points; against 128 bits the hand-written path
    /// is 2.8e-12 in the worst class, the generated code 1.2e-12), and the
    /// hand-written path is about 1.9x faster.
    pub fn set_handwritten_negative_kallen_c0(&mut self, enabled: bool) {
        self.negative_kallen_c0 = enabled;
    }

    /// Integral family represented by this implementation.
    pub fn family(&self) -> ScalarIntegral {
        self.family
    }

    /// Working precision in bits (not decimal digits).
    pub fn binary_precision(&self) -> u32 {
        self.bits
    }

    /// Use the small-momentum B0 and C0 representations (the default) or the
    /// general expressions everywhere. For validation only.
    #[doc(hidden)]
    pub fn set_small_momentum(&mut self, enabled: bool) {
        self.small_momentum = enabled;
    }

    /// Retain the chosen UV/IR poles, leaving the finite result unchanged.
    pub fn with_pole_selection(mut self, selection: crate::PoleSelection) -> Self {
        self.set_pole_selection(selection);
        self
    }

    /// Change pole selection for subsequent calls on this evaluator.
    pub fn set_pole_selection(&mut self, selection: crate::PoleSelection) {
        self.poles = selection;
    }

    pub fn pole_selection(&self) -> crate::PoleSelection {
        self.poles
    }

    /// Evaluate one point. Shape/domain errors leave output unchanged.
    pub fn evaluate(&mut self, input: &[C<T>], output: &mut [C<T>]) -> Result<(), String> {
        self.validate_shape(input.len(), output.len(), 1)?;
        self.validate_point(input)?;
        self.evaluate_row(input, output);
        Ok(())
    }

    /// Evaluate flat row-major points. Validate every row before writing any
    /// output; empty batches are valid. No hidden worker threads are spawned.
    pub fn evaluate_batch(
        &mut self,
        input: &[C<T>],
        output: &mut [C<T>],
        rows: usize,
    ) -> Result<(), String> {
        self.validate_shape(input.len(), output.len(), rows)?;
        for point in input.chunks_exact(self.family.arity()) {
            self.validate_point(point)?;
        }
        for (point, result) in input
            .chunks_exact(self.family.arity())
            .zip(output.chunks_exact_mut(3))
        {
            self.evaluate_row(point, result);
        }
        Ok(())
    }

    fn evaluate_row(&mut self, input: &[C<T>], output: &mut [C<T>]) {
        // Near-singular invariants onto their infrared-singular values
        // (`crate::onshell`); no copy for almost every point.
        let family = self.family;
        crate::onshell::evaluate_snapped(family, input, output, |point, values| {
            self.evaluate_point(point, values)
        });
    }

    fn evaluate_point(&mut self, input: &[C<T>], output: &mut [C<T>]) {
        let threshold = self
            .threshold_values(input)
            .or_else(|| self.wide_c0_values(input))
            .or_else(|| self.near_shell_values(input));
        let input = if T::FIXED_BITS.is_some() {
            input
        } else {
            for (working, value) in self.arguments.iter_mut().zip(input) {
                working.re = value.re.at_precision(self.bits);
                working.im = value.im.at_precision(self.bits);
            }
            &self.arguments
        };
        let mut values = match threshold {
            Some(values) => values,
            None => self.family_values(input),
        };
        // A finite C0/D0 point whose kernels return NaN or infinity: invariants
        // within 2^-30 of the largest argument are taken as exactly zero and
        // the point is evaluated again (e.g. binary64 D0 with two opposite
        // legs at p^2 ~ 1e-10 against m^2 = 3e4 and s ~ 1e6: both binary64
        // kernels give NaN; the zero-invariant value agrees with 256 bits to
        // 1e-15). The change is below 2^-30 of the scale.
        let invariants = match self.family {
            ScalarIntegral::C0 => 3,
            ScalarIntegral::D0 => 6,
            _ => 0,
        };
        if invariants > 0 && values.iter().any(|z| !(z.re.is_finite() && z.im.is_finite())) {
            let size = |z: &C<T>| z.re.clone() * &z.re + z.im.clone() * &z.im;
            let mut scale = size(&input[0]);
            for z in input.iter().skip(1) {
                let value = size(z);
                if value > scale {
                    scale = value;
                }
            }
            let limit = scale * &input[0].re.from_rational(&(1, 1u64 << 60).into());
            let mut snapped = input.to_vec();
            let mut changed = false;
            for z in snapped.iter_mut().take(invariants) {
                if truth(z) && size(z) <= limit {
                    *z = C::new(z.re.zero(), z.re.zero());
                    changed = true;
                }
            }
            if changed {
                let retry = self
                    .near_shell_values(&snapped)
                    .unwrap_or_else(|| self.family_values(&snapped));
                if retry.iter().all(|z| z.re.is_finite() && z.im.is_finite()) {
                    values = retry;
                }
            }
        }
        // All finite terms have been calculated before separating the poles.
        if self.poles != crate::PoleSelection::BOTH
            && values.iter().all(|z| z.re.is_finite() && z.im.is_finite())
        {
            self.poles
                .apply(crate::PoleCoefficient::Scalar(self.family), &mut values)
                .expect("scalar pole coefficients have no unsupported ranks");
        }
        for (out, value) in output.iter_mut().zip(values) {
            *out = value;
        }
    }

    /// A binary64 B0, C0 or D0 point next to a two-particle threshold or at a
    /// singularity that a light mass regulates ([`takes_double_double`]): the
    /// double-double kernels' values, rounded once. `None` for every other
    /// point, and where double-double is not finite (the binary64 kernels and
    /// their repair then decide).
    fn threshold_values(&mut self, input: &[C<T>]) -> Option<[C<T>; 3]> {
        use core::any::Any;
        use symbolica::domains::float::DoubleFloat;
        if T::FIXED_BITS != Some(53) {
            return None;
        }
        let point: &[C<f64>] = match self.family {
            ScalarIntegral::B0 => {
                let point: &[C<T>; 4] = input.try_into().ok()?;
                (point as &dyn Any).downcast_ref::<[C<f64>; 4]>()?
            }
            ScalarIntegral::C0 => {
                let point: &[C<T>; 7] = input.try_into().ok()?;
                (point as &dyn Any).downcast_ref::<[C<f64>; 7]>()?
            }
            ScalarIntegral::D0 => {
                let point: &[C<T>; 11] = input.try_into().ok()?;
                (point as &dyn Any).downcast_ref::<[C<f64>; 11]>()?
            }
            _ => return None,
        };
        if !takes_double_double(self.family, point) {
            return None;
        }
        if self.threshold_wide.is_none() {
            let wide = NativeEvaluator::<DoubleFloat>::new(self.family).ok()?;
            self.threshold_wide = Some(Box::new(wide));
        }
        let wide = self.threshold_wide.as_mut()?;
        // The same kernels as this evaluator's (see the setters).
        wide.handwritten = self.handwritten;
        wide.massless_c0 = self.massless_c0;
        wide.gram_c0 = self.gram_c0;
        wide.negative_kallen_c0 = self.negative_kallen_c0;
        wide.small_momentum = self.small_momentum;
        let rounded = wide_values(wide, point)?;
        (&rounded as &dyn Any).downcast_ref::<[C<T>; 3]>().cloned()
    }

    /// A `Float` C0 point with small external invariants, `0 < ρ ≤ 1/16` in
    /// the series' domain (`small_momentum_c0::momentum_ratio`): the general
    /// expression loses about `2 log2(1/ρ)` bits there whatever the working
    /// precision (112 bits of 256 at `ρ ≈ 2e-17`), so evaluate
    /// - the momentum series with [`WIDE_SERIES_BITS`] more bits, where it
    ///   reaches its tolerance by order [`WIDE_SERIES_ORDERS`] (about
    ///   `log2(1/ρ) ≥ (bits + 23) / 5`) within its shell limit;
    /// - otherwise the evaluator's kernels with `3 log2(1/ρ) + 16` more bits:
    ///   below about `0.6 (bits + 23) + 16` where only the order limit stops
    ///   the series, more where its shell limit does (a mass cluster at a
    ///   high precision, such as `(7724.8, 10186, 8667)` at 512 bits),
    ///
    /// each at that precision rounded up to a multiple of 64 bits, so that the
    /// value depends on the point alone, and rounded once to the working
    /// precision. The wide evaluators take this evaluator's kernel settings on
    /// every call. `None` for every other point and where the wide value is
    /// not finite (the evaluator's kernels and their repair then decide).
    fn wide_c0_values(&mut self, input: &[C<T>]) -> Option<[C<T>; 3]> {
        if self.family != ScalarIntegral::C0 || T::FIXED_BITS.is_some() || !self.small_momentum {
            return None;
        }
        let bits = self.bits;
        let point: Vec<C<T>> = input
            .iter()
            .map(|z| C::new(z.re.at_precision(bits), z.im.at_precision(bits)))
            .collect();
        let rho = small_momentum_c0::momentum_ratio(&point)?;
        let sixteenth = rho.one() / rho.from_i64(16);
        // NaN or above 1/16: none.
        let beyond = rho
            .partial_cmp(&sixteenth)
            .is_none_or(|order| order.is_gt());
        if rho.is_zero() || beyond {
            return None;
        }
        let widen = |point: &[C<T>], wide: u32| -> Vec<C<T>> {
            point
                .iter()
                .map(|z| C::new(z.re.at_precision(wide), z.im.at_precision(wide)))
                .collect()
        };
        let round = |values: [C<T>; 3]| -> Option<[C<T>; 3]> {
            values
                .iter()
                .all(|z| z.re.is_finite() && z.im.is_finite())
                .then(|| values.map(|z| C::new(z.re.at_precision(bits), z.im.at_precision(bits))))
        };
        let up = |extra: u32| (bits + extra).div_ceil(64) * 64;
        // The series first.
        let wide = up(WIDE_SERIES_BITS);
        let wide_point = widen(&point, wide);
        let half = T::zero_at(wide).one() / T::zero_at(wide).from_i64(2);
        let tolerance =
            (0..bits + 4 + WIDE_SERIES_BITS).fold(T::zero_at(wide).one(), |acc, _| acc * &half);
        if let Some(finite) = small_momentum_c0::series(&wide_point, &tolerance, WIDE_SERIES_ORDERS)
        {
            let mut values = simple::zeros(&wide_point[0].re);
            values[0] = finite;
            if let Some(values) = round(values) {
                return Some(values);
            }
        }
        // The general expression with its loss covered: log2(1/ρ) from ln ρ
        // (finite where ρ itself is below binary64's range).
        let log_rho = log(&C::new(rho.clone(), rho.zero())).re.to_f64();
        let lost = -log_rho / core::f64::consts::LN_2;
        if !lost.is_finite() {
            return None;
        }
        // Not capped: where the series declines a smaller `ρ` (its shell
        // limit), the loss grows with `log2(1/ρ)` whatever the precision.
        let extra =
            u32::try_from((WIDE_LOSS_FACTOR * lost).ceil() as u64 + u64::from(WIDE_MARGIN_BITS))
                .ok()?;
        let wide = bits.checked_add(extra)?.checked_next_multiple_of(64)?;
        // The kernels alone: no pole selection and no repair at that precision.
        round(
            self.wide_evaluator(wide)?
                .family_values(&widen(&point, wide)),
        )
    }

    /// A `Float` C0 or D0 point with an invariant next to the shell of a
    /// massive line it joins to a massless one (`crate::near_shell`): the
    /// kernels' values with that many more bits, at the same arguments (but for
    /// one invariant far below the last bit in `resolved_shell`), rounded
    /// once. The result has fewer than the working precision's bits only where
    /// the raised precision does not cover the loss either, and says so. A value
    /// that is not finite is returned as it is: the kernels at the working
    /// precision could only replace it by a wrong one. `None` for every other
    /// point.
    fn near_shell_values(&mut self, input: &[C<T>]) -> Option<[C<T>; 3]> {
        if T::FIXED_BITS.is_some() {
            return None;
        }
        use crate::near_shell::{lifted, raised_point, rounded};
        let bits = self.bits;
        let point = lifted(input, bits);
        // The on-shell tolerance and the repair only move invariants of lines
        // without a width, or onto zero, so they do not bring a new refusal.
        let (wide, point) = raised_point(self.family, &point, bits)
            .expect("the width was validated with the point")?;
        let values = self.wide_evaluator(wide)?.family_values(&point);
        Some(values.map(|z| rounded(&z, bits)))
    }

    /// The evaluator of this family at the raised precision `bits`, with this
    /// evaluator's kernel settings, built on first use.
    fn wide_evaluator(&mut self, bits: u32) -> Option<&NativeEvaluator<T>> {
        let index = match self
            .wide
            .iter()
            .position(|(precision, _)| *precision == bits)
        {
            Some(index) => index,
            None => {
                let evaluator =
                    NativeEvaluator::<T>::with_binary_precision(self.family, bits).ok()?;
                self.wide.push((bits, Box::new(evaluator)));
                self.wide.len() - 1
            }
        };
        let evaluator = &mut self.wide[index].1;
        // The same kernels as this evaluator's (see the setters).
        evaluator.handwritten = self.handwritten;
        evaluator.massless_c0 = self.massless_c0;
        evaluator.gram_c0 = self.gram_c0;
        evaluator.negative_kallen_c0 = self.negative_kallen_c0;
        evaluator.small_momentum = self.small_momentum;
        Some(evaluator)
    }

    /// The family's kernels for one point (no repair).
    fn family_values(&self, input: &[C<T>]) -> [C<T>; 3] {
        match self.family {
        ScalarIntegral::A0 if !truth(&input[0]) => {
            let mut values = simple::zeros(&input[0].re);
            values[1] = input[0].clone();
            values
        }
        ScalarIntegral::A0 => generated_a0::evaluate(input, &self.context),
        ScalarIntegral::B0 => self.b0_values(input),
        ScalarIntegral::DB0 => generated_db0::evaluate(input, &self.context),
        ScalarIntegral::C0 => self
            .small_momentum_c0(input)
            .or_else(|| {
                self.gram_c0
                    .then(|| gram::c0(input, |bubble| self.b0_values(bubble)))
                    .flatten()
            })
            .or_else(|| simple::massless_triangle(input, &self.context.simple))
            .or_else(|| {
                if self.handwritten[0] {
                    handwritten::c0(input, &self.context.hand, self.negative_kallen_c0)
                } else if self.massless_c0 {
                    handwritten::massless_c0(input, &self.context.hand)
                } else {
                    None
                }
            })
            .unwrap_or_else(|| generated_c0::evaluate(input, &self.context)),
        // The hand-written sectors leave a soft line's on-shell pair on
        // a channel to the generated code, which evaluates the labelling
        // with both on the legs (crate::labelling). A soft three-mass box
        // with a vanishing channel, which the generated code would exchange
        // into the finite formula, or with one of its massive pairs at its
        // pseudo-threshold, takes the infrared sector directly
        // (handwritten::soft_box).
        ScalarIntegral::D0 => handwritten::soft_box::d0_any_labelling(input, &self.context.hand)
            .or_else(|| pseudo_triangle::d0(input, self.bits))
            .or_else(|| simple::massless_onshell_box(input, &self.context.simple))
            .or_else(|| {
                self.handwritten[1]
                    .then(|| handwritten::d0(input, &self.context.hand))
                    .flatten()
            })
            .unwrap_or_else(|| {
                let relabelled: Option<[C<T>; 11]> = crate::labelling::soft_order(input)
                    .map(|order| core::array::from_fn(|k| input[order[k]].clone()));
                let input = relabelled.as_ref().map_or(input, |point| &point[..]);
                // Two purely imaginary squared masses: the generated code takes
                // the wrong root of their product (`imaginary_masses`).
                imaginary_masses::has_imaginary_pair(input)
                    .then(|| imaginary_masses::expression_d0(input, self.bits))
                    .flatten()
                    .unwrap_or_else(|| generated_d0::evaluate(input, &self.context))
            }),
    }
    }

    /// B0 `[finite, pole, double pole]` of `[p², m1², m2², mu²]`.
    fn b0_values(&self, input: &[C<T>]) -> [C<T>; 3] {
        if input[..3].iter().all(|z| !truth(z)) {
            return simple::zeros(&input[0].re);
        }
        self.small_momentum_b0(input)
            .unwrap_or_else(|| generated_b0::evaluate(input, &self.context))
    }

    fn validate_shape(&self, inputs: usize, outputs: usize, rows: usize) -> Result<(), String> {
        let expected_inputs = rows
            .checked_mul(self.family.arity())
            .ok_or("input size overflow")?;
        let expected_outputs = rows.checked_mul(3).ok_or("output size overflow")?;
        if inputs != expected_inputs || outputs != expected_outputs {
            return Err(format!(
                "expected {expected_inputs} inputs and {expected_outputs} outputs for {rows} rows; received {inputs} and {outputs}"
            ));
        }
        Ok(())
    }

    /// C0 for small external invariants (binary64 and double-double): the
    /// general expression cancels like `max(m²)/|p²|` there, so evaluate the
    /// cancellation-free momentum series of `small_momentum_c0` (finite part;
    /// the integral has no poles in its domain). `Float` takes such points at
    /// a raised precision before its kernels (`wide_c0_values`): its working
    /// precision alone does not absorb the loss, which does not depend on it.
    fn small_momentum_c0(&self, input: &[C<T>]) -> Option<[C<T>; 3]> {
        if !self.small_momentum || T::FIXED_BITS.is_none() {
            return None;
        }
        let finite = small_momentum_c0::c0_small_momentum(input, &self.tolerance)?;
        let mut values = simple::zeros(&input[0].re);
        values[0] = finite;
        Some(values)
    }

    /// B0 for `0 < |p²| <= max(m²)/16`: the general expression cancels like
    /// `max(m²)/p²` there, so evaluate it at `p² = 0` exactly and add the
    /// cancellation-free momentum shift of `small_momentum`.
    fn small_momentum_b0(&self, input: &[C<T>]) -> Option<[C<T>; 3]> {
        if !self.small_momentum || !truth(&input[0]) {
            return None;
        }
        let shift = small_momentum::b0_momentum_shift(&input[0], &input[1], &input[2], &self.tolerance)?;
        let zero = C::new(input[0].re.zero(), input[0].re.zero());
        let at_zero = [zero, input[1].clone(), input[2].clone(), input[3].clone()];
        let mut values = generated_b0::evaluate(&at_zero, &self.context);
        values[0] = add(&values[0], &shift);
        Some(values)
    }

    fn validate_point(&self, input: &[C<T>]) -> Result<(), String> {
        validate_point(self.family, input)?;
        crate::near_shell::validate(self.family, input, self.bits)
    }
}

/// A binary64 D0 point that is a soft three-mass box with a vanishing channel
/// or one of its massive pairs at its pseudo-threshold
/// (`handwritten::soft_box`), for the SymJIT entry points, whose prebuilt
/// asset predates both; `None` for every other point.
#[cfg(all(feature = "generated-evaluators", feature = "native"))]
pub(crate) fn soft_box_d0(point: &[C<f64>]) -> Option<[C<f64>; 3]> {
    if !handwritten::soft_box::candidate(point) {
        return None;
    }
    handwritten::soft_box::d0_any_labelling(point, &handwritten::Constants::new(&0.0))
}

/// Whether the binary64 invariant `p` is next to the two-particle threshold
/// `p = (√m_i + √m_j)²` of the two massive propagators it joins: with
/// `a = m_i + m_j - p` (squared masses), `Re a < 0` and the Källén function
/// `λ = a² - 4 m_i m_j` below `2^-12 |a|²` (`p` within about 6e-5 of the
/// threshold, relatively).
///
/// The kernels take the masses' square roots (`k = a / (√m_i √m_j)` and
/// `√(k² - 4)`, or the contour's edge discriminants), or `√λ` itself, so next
/// to a threshold binary64 loses about `2^-53 |a| / √|λ|`, and up to
/// `2^-53 a² / |λ|` in some sectors; at a threshold of masses without exact
/// square roots `√(k² - 4)` is `√(2^-53)` instead of zero. Pseudo-thresholds
/// (`Re a > 0`, among them equal masses at `p = 0`) are not singular on the
/// physical sheet, and binary64 keeps them.
#[cfg(feature = "generated-evaluators")]
fn pair_next_to_threshold(p: C<f64>, mi: C<f64>, mj: C<f64>) -> bool {
    let zero = |z: C<f64>| z.re == 0.0 && z.im == 0.0;
    if zero(mi) || zero(mj) {
        return false;
    }
    let (are, aim) = (mi.re + mj.re - p.re, mi.im + mj.im - p.im);
    if are >= 0.0 {
        return false;
    }
    let (mre, mim) = (mi.re * mj.re - mi.im * mj.im, mi.re * mj.im + mi.im * mj.re);
    let (lre, lim) = (are * are - aim * aim - 4.0 * mre, 2.0 * are * aim - 4.0 * mim);
    let a2 = are * are + aim * aim;
    // |λ|² < 2^-24 |a|⁴
    lre * lre + lim * lim < a2 * a2 * (1.0 / 16_777_216.0)
}

/// Whether a binary64 D0 point has an invariant next to the two-particle
/// threshold of the two massive propagators it joins
/// ([`pair_next_to_threshold`]). The pairs are the legs `p1..p4` and the
/// channels `s12, s23` with the propagators they join.
///
/// Two onia at threshold (two quark pairs of mass² 2.78515625 at P/2 each,
/// exact in binary64) had boxes 5.3e-9 and 4.0e-9 off at their exact
/// thresholds, 5e-10 one part in 1e15 off them, 2e-11 at 1e-12; the
/// three-mass sectors lose about `2^-53 a² / |λ|`. Double-double is exact
/// there (to 3e-32). Binary64 keeps pseudo-thresholds within 2.4e-13 in the
/// same scan.
#[cfg(feature = "generated-evaluators")]
fn d0_next_to_threshold(point: &[C<f64>; 11]) -> bool {
    // (invariant, propagator i, propagator j)
    const PAIRS: [(usize, usize, usize); 6] =
        [(0, 0, 1), (1, 1, 2), (2, 2, 3), (3, 3, 0), (4, 0, 2), (5, 1, 3)];
    PAIRS
        .iter()
        .any(|&(k, i, j)| pair_next_to_threshold(point[k], point[6 + i], point[6 + j]))
}

/// Whether a binary64 C0 point has a leg next to the two-particle threshold
/// of the two massive propagators it joins ([`pair_next_to_threshold`]): the
/// leg `p_k` joins the propagators `k` and `k + 1` (mod 3).
///
/// Binary64 loses about `2^-53 |a| / √|λ|` there on every route, up to 2.9e-7
/// at the threshold of a W and a b quark (`C0(m_t², (m_W + m_b)², m_t²;
/// m_t², m_W², m_b²)`), and about `2^-53 a² / |λ|` where a massless
/// propagator joins two legs on the shell of their massive neighbours (the
/// Coulomb singularity of the finite part: up to 3.6e-2 off one part in 1e15
/// from the threshold). Double-double is exact there (to 2e-25), but not at
/// such a triangle's threshold itself ([`c0_coulomb_at_threshold`]), which
/// keeps the binary64 kernels.
#[cfg(feature = "generated-evaluators")]
fn c0_next_to_threshold(point: &[C<f64>; 7]) -> bool {
    // (leg, propagator i, propagator j)
    const PAIRS: [(usize, usize, usize); 3] = [(0, 0, 1), (1, 1, 2), (2, 2, 0)];
    PAIRS.iter().any(|&(k, i, j)| {
        pair_next_to_threshold(point[k], point[3 + i], point[3 + j])
            && !c0_coulomb_at_threshold(point, k)
    })
}

/// Whether the C0 leg `p_k`, which joins the propagators `k` and `k + 1`
/// (mod 3), is a Coulomb triangle's leg exactly at its threshold: the third
/// propagator exactly massless, the other two legs exactly on the shell of
/// their massive neighbours, and the leg's Källén function `λ`, formed in
/// `DoubleFloat`, exactly zero.
///
/// The finite part is finite there (`1/m²` at `μ² = m²` for equal masses,
/// with the pole `-1/(2 m²)`), but the `DoubleFloat` kernels take `√(k² - 4)`
/// of a rounding error instead of zero: for most masses they are finite and
/// wrong, by up to 3e35 times the finite part (1.5e35 for 172.5, 9.3e33 for
/// 4.7), and for the others not finite (173, 80.419002). Such a leg keeps the
/// binary64 kernels, whose expression route is right there for most masses.
#[cfg(feature = "generated-evaluators")]
fn c0_coulomb_at_threshold(point: &[C<f64>; 7], k: usize) -> bool {
    use symbolica::domains::float::DoubleFloat;
    let (i, j, third) = (k, (k + 1) % 3, (k + 2) % 3);
    let (mi, mj) = (point[3 + i], point[3 + j]);
    let same = |a: C<f64>, b: C<f64>| a.re == b.re && a.im == b.im;
    // The leg p_j joins the propagators j and third, the leg p_third joins
    // third and i.
    if !same(point[3 + third], C::new(0.0, 0.0)) || !same(point[j], mj) || !same(point[third], mi) {
        return false;
    }
    let d = DoubleFloat::from;
    let (are, aim) = (
        d(mi.re) + d(mj.re) - d(point[k].re),
        d(mi.im) + d(mj.im) - d(point[k].im),
    );
    let (mre, mim) = (
        d(mi.re) * d(mj.re) - d(mi.im) * d(mj.im),
        d(mi.re) * d(mj.im) + d(mi.im) * d(mj.re),
    );
    let lre = are * are - aim * aim - d(4.0) * mre;
    let lim = d(2.0) * are * aim - d(4.0) * mim;
    lre == d(0.0) && lim == d(0.0)
}

/// Whether a binary64 B0 point `[p², m1², m2², μ²]` is next to the threshold
/// of its two massive propagators ([`pair_next_to_threshold`]).
///
/// The generated code takes `√λ` of `λ` formed in binary64 and loses about
/// `2^-53 |a| / √|λ|` there on every route: up to 3.2e-8 at the threshold of
/// a W and a b quark, 4e-9 one part in 1e15 from a top pair's. Double-double is
/// exact there (to 3e-31).
#[cfg(feature = "generated-evaluators")]
fn b0_next_to_threshold(point: &[C<f64>; 4]) -> bool {
    pair_next_to_threshold(point[0], point[1], point[2])
}

/// Whether a binary64 point of `family` is next to a two-particle threshold
/// ([`b0_next_to_threshold`], [`c0_next_to_threshold`],
/// [`d0_next_to_threshold`]); `false` for the other families.
#[cfg(feature = "generated-evaluators")]
fn next_to_threshold(family: ScalarIntegral, point: &[C<f64>]) -> bool {
    match family {
        ScalarIntegral::B0 => point.try_into().is_ok_and(b0_next_to_threshold),
        ScalarIntegral::C0 => point.try_into().is_ok_and(c0_next_to_threshold),
        ScalarIntegral::D0 => point.try_into().is_ok_and(d0_next_to_threshold),
        _ => false,
    }
}

/// Whether the binary64 invariant `p`, which joins propagators of squared
/// masses `ml` and `mj`, is on the shell of `mj` next to a light `ml`:
/// `0 < |ml| < 2^-16 S` and `|p - mj| < 2^-16 S`, with `scale2 = S²` the
/// largest squared modulus of the point's invariants and masses. With
/// `own_shell`, `p` may be on the shell of `ml` instead.
#[cfg(feature = "generated-evaluators")]
fn light_line_on_shell(p: C<f64>, ml: C<f64>, mj: C<f64>, scale2: f64, own_shell: bool) -> bool {
    let size2 = |re: f64, im: f64| re * re + im * im;
    // (2^-16)²
    let limit2 = scale2 * (1.0 / 4_294_967_296.0);
    let light = size2(ml.re, ml.im);
    light != 0.0
        && light < limit2
        && (size2(p.re - mj.re, p.im - mj.im) < limit2
            || own_shell && size2(p.re - ml.re, p.im - ml.im) < limit2)
}

/// Whether a binary64 point with `invariants` invariants, then its squared
/// masses and `μ²`, has an invariant on the shell of one of the two
/// propagators it joins while the other is light ([`light_line_on_shell`],
/// with `own_shell` on the light one's shell too). `pairs` lists (invariant,
/// propagator i, propagator j).
///
/// As the light mass goes to zero such a point becomes a soft or collinear
/// singularity, and the integral depends on the light mass through its
/// logarithms. There the binary64 kernels lose up to about
/// `20 · 2^-53 S / |m_l|` on every route, although the value is well
/// conditioned in its inputs. With light masses from the electron's to the b
/// quark's beside tops, Ws, Zs and Higgs bosons, before this test:
/// - with an electron line, D0 up to 0.65 off on the native route (1.3 on the
///   expression route), C0 4.2e-5 (3.3e-4), B0 2.1e-10;
/// - with a muon line, D0 1.6e-8 (3.7e-8), C0 1.8e-9 (1.8e-4);
/// - with a charm quark at `|m_l| = 2.9e-6 S`, D0 8.5e-9.
///
/// One unit in the last place of any input moved the electron boxes by at
/// most 2.1e-12. Double-double is within 4e-21 at the points of these scans
/// but one, where binary64 is 0.65 off and double-double 7.3e-10; at higher
/// energies (`S / m_e²` about 1e15) the review of #35 finds it up to 2.6e-3
/// off, never worse than binary64. At the other points of the same scans the
/// native route was within 1.0e-10.
#[cfg(feature = "generated-evaluators")]
fn regulated_by_light_mass(
    point: &[C<f64>],
    invariants: usize,
    pairs: &[(usize, usize, usize)],
    own_shell: bool,
) -> bool {
    let Some(arguments) = point.len().checked_sub(1) else {
        return false;
    };
    let scale2 = point[..arguments]
        .iter()
        .map(|z| z.re * z.re + z.im * z.im)
        .fold(0.0, f64::max);
    if !scale2.is_finite() {
        return false;
    }
    pairs.iter().any(|&(k, i, j)| {
        let (p, mi, mj) = (point[k], point[invariants + i], point[invariants + j]);
        light_line_on_shell(p, mi, mj, scale2, own_shell)
            || light_line_on_shell(p, mj, mi, scale2, own_shell)
    })
}

/// Whether a binary64 point of `family` is at a soft or collinear singularity
/// that a light mass regulates ([`regulated_by_light_mass`]): for B0 its leg,
/// for C0 its legs and for D0 its legs and channels, with the propagators
/// they join, as in [`next_to_threshold`]. A Coulomb triangle exactly at its
/// threshold ([`c0_coulomb_at_threshold`]) and a box with fewer than two
/// non-zero invariants are left out; `false` for the other families.
#[cfg(feature = "generated-evaluators")]
fn light_mass_regulated(family: ScalarIntegral, point: &[C<f64>]) -> bool {
    light_lines(family, point, false)
}

/// [`light_mass_regulated`], or for B0 and C0 a light propagator next to an
/// invariant on its own shell, for the SymJIT and expression entry points.
///
/// The generated code of those routes loses there too, while the native
/// kernels do not: with an electron line beside a heavy one B0 was up to
/// 2.6e-5 off (`B0(m_e²; m_t², m_e²)`) and C0 2.0e-3, with a muon line B0
/// 7.2e-10 and C0 1.6e2 (SymJIT), the native route within 2.3e-12. Boxes kept
/// 3.2e-11 there on every route. The native route is not always right there:
/// `C0(m_t², 0, m_t²; m_W², m_e², m_t²)` is wrong by a factor 3e5 on it (the
/// review of #35), where the expression route moves from 2.5e-16 to the
/// double-double value, 1.1e-10 off.
#[cfg(feature = "generated-evaluators")]
fn light_mass_on_generated_routes(family: ScalarIntegral, point: &[C<f64>]) -> bool {
    match family {
        ScalarIntegral::B0 | ScalarIntegral::C0 => light_lines(family, point, true),
        _ => light_mass_regulated(family, point),
    }
}

/// [`light_mass_regulated`] (`own_shell` false) or
/// [`light_mass_on_generated_routes`] (true).
#[cfg(feature = "generated-evaluators")]
fn light_lines(family: ScalarIntegral, point: &[C<f64>], own_shell: bool) -> bool {
    match family {
        ScalarIntegral::B0 => {
            point.len() == 4 && regulated_by_light_mass(point, 1, &[(0, 0, 1)], own_shell)
        }
        ScalarIntegral::C0 => {
            let Ok(triangle) = <&[C<f64>; 7]>::try_from(point) else {
                return false;
            };
            regulated_by_light_mass(point, 3, &[(0, 0, 1), (1, 1, 2), (2, 2, 0)], own_shell)
                && !(0..3).any(|k| c0_coulomb_at_threshold(triangle, k))
        }
        ScalarIntegral::D0 => {
            // (invariant, propagator i, propagator j), as in d0_next_to_threshold.
            const PAIRS: [(usize, usize, usize); 6] = [
                (0, 0, 1),
                (1, 1, 2),
                (2, 2, 3),
                (3, 3, 0),
                (4, 0, 2),
                (5, 1, 3),
            ];
            let Ok(point) = <&[C<f64>; 11]>::try_from(point) else {
                return false;
            };
            // A box with fewer than two non-zero invariants keeps the binary64
            // kernels: double-double is finite and wrong at part of them where
            // binary64 is right (vacuum boxes, 314 of 1,139 in the review of
            // #35, and a single leg between the two massive lines of a box
            // with two massless ones, 120 of 250).
            let nonzero = point[..6]
                .iter()
                .filter(|z| z.re != 0.0 || z.im != 0.0)
                .count();
            nonzero >= 2
                && (regulated_by_light_mass(point, 6, &PAIRS, own_shell)
                    || d0_soft_light_lines(point))
        }
        _ => false,
    }
}

/// Whether a binary64 D0 point has a light propagator whose two legs are on
/// the shells of its two neighbours, within `2^-16 S`: a soft singularity as
/// its mass goes to zero. One such propagator counts for
/// `0 < |m_l| < 2^-11 S`, two for `|m_1| |m_2| < 2^-16 S²`.
///
/// These boxes lose more than the other light-mass points, so the test of
/// [`regulated_by_light_mass`] is not enough. With one such propagator
/// binary64 lost roughly as `(S / |m_l|)^1.5`: 8.6e-9 for a b quark beside
/// Zs at `|m_l| = 1.1e-6 S`, 1.8e-10 at `1.1e-5 S`, 5e-12 at `1.7e-4 S`. With
/// two opposite ones it lost up to about `2^-55 (S / |m_l|)²`: 2e-7 for tau
/// leptons beside Ws at `1.1e-5 S`, 9e-10 for b quarks beside Zs at
/// `1.7e-4 S`. Double-double is within 3e-16 there down to muons beside tops;
/// with two electron lines beside tops it is still up to 1e-8 off.
#[cfg(feature = "generated-evaluators")]
fn d0_soft_light_lines(point: &[C<f64>; 11]) -> bool {
    let size2 = |z: C<f64>| z.re * z.re + z.im * z.im;
    let scale2 = point[..10].iter().map(|&z| size2(z)).fold(0.0, f64::max);
    if !scale2.is_finite() {
        return false;
    }
    // (2^-16 S)²
    let shell2 = scale2 * (1.0 / 4_294_967_296.0);
    let on_shell = |leg: usize, line: usize| {
        let (p, m) = (point[leg], point[6 + line]);
        size2(C::new(p.re - m.re, p.im - m.im)) < shell2
    };
    // The leg l joins the propagators l and l + 1, the leg l + 3 joins
    // l + 3 and l (mod 4).
    let (mut lines, mut count) = ([0.0; 4], 0);
    for l in 0..4 {
        let light = size2(point[6 + l]);
        if light != 0.0 && on_shell(l, (l + 1) % 4) && on_shell((l + 3) % 4, (l + 3) % 4) {
            lines[count] = light;
            count += 1;
        }
    }
    let soft = &lines[..count];
    // |m_l|² < 2^-22 S², or |m_1|² |m_2|² < 2^-32 S⁴
    soft.iter()
        .any(|&light| light < scale2 * (1.0 / 4_194_304.0))
        || soft
            .iter()
            .enumerate()
            .any(|(i, &a)| soft[i + 1..].iter().any(|&b| a * b < shell2 * scale2))
}

/// Whether a binary64 point of `family` takes the double-double kernels on the
/// native route: next to a two-particle threshold ([`next_to_threshold`]), or
/// at a singularity that a light mass regulates ([`light_mass_regulated`]).
/// A C0 point in the domain of the momentum series, `ρ ≤ 1/16`
/// (`small_momentum_c0::momentum_ratio`), is left to the evaluator's kernels,
/// the series or the general expression, whichever its setting takes (a light
/// line next to a leg on the shell of a heavy one makes `ρ` about 1).
#[cfg(feature = "generated-evaluators")]
fn takes_double_double(family: ScalarIntegral, point: &[C<f64>]) -> bool {
    let series = || small_momentum_c0::momentum_ratio(point).is_some_and(|rho| rho <= 1.0 / 16.0);
    next_to_threshold(family, point)
        || light_mass_regulated(family, point) && !(family == ScalarIntegral::C0 && series())
}

/// The double-double kernels' values at a binary64 point, rounded once;
/// `None` where they are not finite, and for a D0 that is exactly zero: a few
/// boxes with an exactly vanishing channel come out as zero in double-double
/// (seven in 120,000 in the review of #35, e.g.
/// `D0(m_μ², m_μ², m_t², m_t²; 0, -2.8e-7; m_τ², m_μ², m_t², m_t²)`, which is
/// 2.49e-8), where the binary64 kernels are right.
#[cfg(feature = "generated-evaluators")]
fn wide_values(
    wide: &NativeEvaluator<symbolica::domains::float::DoubleFloat>,
    point: &[C<f64>],
) -> Option<[C<f64>; 3]> {
    use symbolica::domains::float::{DoubleFloat, RealLike};
    let lifted: Vec<C<DoubleFloat>> =
        point.iter().map(|z| C::new(DoubleFloat::from(z.re), DoubleFloat::from(z.im))).collect();
    let rounded = wide.family_values(&lifted).map(|z| C::new(z.re.to_f64(), z.im.to_f64()));
    let zero =
        wide.family == ScalarIntegral::D0 && rounded.iter().all(|z| z.re == 0.0 && z.im == 0.0);
    (!zero && rounded.iter().all(|z| z.re.is_finite() && z.im.is_finite())).then_some(rounded)
}

/// A binary64 B0, C0 or D0 point next to a two-particle threshold or at a
/// singularity that a light mass regulates, or with a light B0 or C0
/// propagator next to an invariant on its own shell
/// ([`light_mass_on_generated_routes`]), for the SymJIT and expression entry
/// points, which have no momentum series: the native double-double kernels'
/// values, rounded once. `None` for every other point.
#[cfg(feature = "generated-evaluators")]
pub(crate) fn threshold_rounded(family: ScalarIntegral, point: &[C<f64>]) -> Option<[C<f64>; 3]> {
    use std::cell::RefCell;
    use symbolica::domains::float::DoubleFloat;
    thread_local! {
        /// The double-double B0, C0 and D0 evaluators.
        static WIDE: RefCell<[Option<NativeEvaluator<DoubleFloat>>; 3]> =
            const { RefCell::new([None, None, None]) };
    }
    let index = match family {
        ScalarIntegral::B0 => 0,
        ScalarIntegral::C0 => 1,
        ScalarIntegral::D0 => 2,
        _ => return None,
    };
    if !(next_to_threshold(family, point) || light_mass_on_generated_routes(family, point)) {
        return None;
    }
    WIDE.with(|cell| {
        let mut wide = cell.borrow_mut();
        let wide = &mut wide[index];
        if wide.is_none() {
            *wide = Some(NativeEvaluator::new(family).ok()?);
        }
        wide_values(wide.as_ref()?, point)
    })
}

/// A binary64 D0 point with three massive propagators pairwise at their
/// pseudo-thresholds (`pseudo_triangle`), for the SymJIT and expression entry
/// points: the native closed form's value. `None` for every other point.
#[cfg(feature = "generated-evaluators")]
pub(crate) fn pseudo_triangle_d0(point: &[C<f64>]) -> Option<[C<f64>; 3]> {
    pseudo_triangle::d0(point, 53)
}

/// [pseudo_triangle_d0] for the interpreted `Float` at `bits`.
#[cfg(feature = "generated-evaluators")]
pub(crate) fn pseudo_triangle_d0_float(
    point: &[C<symbolica::domains::float::Float>],
    bits: u32,
) -> Option<[C<symbolica::domains::float::Float>; 3]> {
    pseudo_triangle::d0(point, bits)
}

/// Whether a binary64 D0 point has four real masses and a massive pair at its
/// pseudo-threshold: an invariant `p` between lines `i` and `j` with
/// `(m_i - m_j)² - 2 p (m_i + m_j) + p² = 0` exactly and `m_i + m_j - p` not
/// negative (squared masses), the test of `box_integral::pair_thresholds`.
#[cfg(all(feature = "generated-evaluators", feature = "native"))]
fn d0_four_masses_at_pseudo_threshold(point: &[C<f64>; 11]) -> bool {
    // (invariant, propagator i, propagator j), as in d0_next_to_threshold.
    const PAIRS: [(usize, usize, usize); 6] = [
        (0, 0, 1),
        (1, 1, 2),
        (2, 2, 3),
        (3, 3, 0),
        (4, 0, 2),
        (5, 1, 3),
    ];
    if point[6..10].iter().any(|m| m.im != 0.0 || m.re == 0.0) {
        return false;
    }
    PAIRS.iter().any(|&(k, i, j)| {
        let (mi, mj, p) = (point[6 + i].re, point[6 + j].re, point[k]);
        let (difference, sum) = (mi - mj, mi + mj);
        let kallen = difference * difference - 2.0 * p.re * sum + p.re * p.re;
        p.im == 0.0 && kallen == 0.0 && sum - p.re >= 0.0
    })
}

/// A binary64 D0 point with four real masses and a massive pair at its
/// pseudo-threshold ([`d0_four_masses_at_pseudo_threshold`]), for the SymJIT
/// entry points: the native kernels' values. The prebuilt asset predates
/// `box_integral::chart_pair`: the rounding of the pair's `k` decided whether
/// it takes the four-mass chart's `p23` or `p12` slot, and some labellings
/// came out wrong. `None` for every other point.
#[cfg(all(feature = "generated-evaluators", feature = "native"))]
pub(crate) fn pseudo_threshold_d0(point: &[C<f64>]) -> Option<[C<f64>; 3]> {
    use std::cell::RefCell;
    thread_local! {
        static NATIVE: RefCell<Option<NativeEvaluator<f64>>> = const { RefCell::new(None) };
    }
    let point: &[C<f64>; 11] = point.try_into().ok()?;
    if !d0_four_masses_at_pseudo_threshold(point) {
        return None;
    }
    NATIVE.with(|cell| {
        let mut native = cell.borrow_mut();
        if native.is_none() {
            *native = Some(NativeEvaluator::new(ScalarIntegral::D0).ok()?);
        }
        let values = native.as_ref()?.family_values(point);
        values
            .iter()
            .all(|z| z.re.is_finite() && z.im.is_finite())
            .then_some(values)
    })
}

/// Shared domain contract for the explicit manual backends. Call only after
/// checking shape, so every point has the family's complete argument list.
pub(crate) fn validate_point<T: NativeFloat>(
    family: ScalarIntegral,
    input: &[C<T>],
) -> Result<(), String> {
    if input.iter().any(|z| !z.re.is_finite() || !z.im.is_finite()) {
        return Err("all input components must be finite".into());
    }
    let momenta = match family {
        ScalarIntegral::A0 => 0,
        ScalarIntegral::B0 | ScalarIntegral::DB0 => 1,
        ScalarIntegral::C0 => 3,
        ScalarIntegral::D0 => 6,
    };
    if input[..momenta].iter().any(|z| !z.im.is_zero()) {
        return Err("external squared invariants must be real".into());
    }
    if input[momenta..input.len() - 1]
        .iter()
        .any(|z| z.im > z.im.zero())
    {
        return Err("squared masses require nonpositive imaginary parts".into());
    }
    let mu = &input[input.len() - 1];
    if !mu.im.is_zero() || mu.re <= mu.re.zero() {
        return Err("mu_squared must be positive and real".into());
    }
    Ok(())
}

#[cfg(all(test, feature = "generated-evaluators"))]
mod complex_mass_tests {
    use super::double_double;
    use crate::{NativeEvaluator, ScalarIntegral};
    use symbolica::domains::float::{Complex, DoubleFloat};

    fn bits(z: &Complex<DoubleFloat>) -> [u64; 4] {
        let (re, im) = (z.re.into_inner(), z.im.into_inner());
        [re.hi().to_bits(), re.lo().to_bits(), im.hi().to_bits(), im.lo().to_bits()]
    }

    /// Masters with complex squared masses (m^2 - i m Gamma, as in the
    /// complex-mass scheme) and with real ones, through the generated
    /// double-double expressions: the fast paths must not change a bit.
    #[test]
    fn complex_mass_masters_are_bitwise_the_full_kernel() {
        let real = |x: f64| Complex::new(DoubleFloat::from(x), DoubleFloat::from(0.0));
        // (mass, width): top, W, Z, Higgs-like, massless and stable.
        let masses = [(1.73, 0.0135), (0.804, 0.0209), (0.912, 0.0250), (1.25, 0.004), (0.0, 0.0), (1.73, 0.0)];
        let squared = |(m, w): (f64, f64)| Complex::new(DoubleFloat::from(m * m), DoubleFloat::from(-m * w));
        let invariant = |k: usize| {
            // Deterministic invariants in [-12, 12], some on thresholds.
            let x = ((k as u64 * 2_654_435_761) % 10_007) as f64 / 10_007.0;
            if k % 7 == 0 { 0.0 } else { 24.0 * x - 12.0 }
        };
        let mut evaluated = 0;
        for (family, momenta, propagators) in [(ScalarIntegral::D0, 6, 4), (ScalarIntegral::C0, 3, 3), (ScalarIntegral::B0, 1, 2)] {
            let mut evaluator = NativeEvaluator::<DoubleFloat>::new(family).expect("double-double evaluator");
            for point in 0..24 {
                let mut input: Vec<_> = (0..momenta).map(|i| real(invariant(point * 11 + i + 1))).collect();
                input.extend((0..propagators).map(|i| squared(masses[(point + 3 * i) % masses.len()])));
                input.push(real(1.0));
                let mut output = vec![real(0.0); 3];
                let mut full = output.clone();
                if evaluator.evaluate(&input, &mut output).is_err() {
                    continue;
                }
                double_double::FULL_KERNEL.with(|f| f.set(true));
                let result = evaluator.evaluate(&input, &mut full);
                double_double::FULL_KERNEL.with(|f| f.set(false));
                result.expect("same domain");
                for (fast, full) in output.iter().zip(&full) {
                    assert_eq!(bits(fast), bits(full), "{family:?} point {point}");
                }
                evaluated += 1;
            }
        }
        assert!(evaluated >= 60, "{evaluated}");
    }
}

#[cfg(all(test, feature = "generated-evaluators"))]
mod threshold_tests {
    use super::{
        b0_next_to_threshold, c0_next_to_threshold, d0_next_to_threshold,
        light_mass_on_generated_routes, light_mass_regulated,
    };
    use crate::ScalarIntegral;
    use symbolica::domains::float::Complex;

    /// B0 `[p², m1², m2², μ²]` and the C0 legs, which join the propagators
    /// (1, 2), (2, 3) and (3, 1); as for D0, not pseudo-thresholds, a massless
    /// member, a point 1e-4 away or a mass with a width.
    #[test]
    fn b0_c0_normal_thresholds_of_massive_pairs() {
        const M: f64 = 2.78515625;
        let b0 = |p: f64, m1: f64, m2: f64| [p, m1, m2, 4.0].map(|x| Complex::new(x, 0.0));
        assert!(b0_next_to_threshold(&b0(4.0 * M, M, M)));
        assert!(b0_next_to_threshold(&b0(9.0 * (1.0 - 1e-9), 4.0, 1.0)));
        assert!(!b0_next_to_threshold(&b0(4.0 * M * (1.0 + 1e-4), M, M)));
        assert!(!b0_next_to_threshold(&b0(0.0, M, M)));
        assert!(!b0_next_to_threshold(&b0(1.0, 4.0, 1.0)));
        assert!(!b0_next_to_threshold(&b0(M, M, 0.0)));
        let mut wide = b0(4.0 * M, M, M);
        wide[2].im = -0.1;
        assert!(!b0_next_to_threshold(&wide));
        let c0 = |p: [f64; 3], m: [f64; 3]| {
            [p[0], p[1], p[2], m[0], m[1], m[2], 4.0].map(|x| Complex::new(x, 0.0))
        };
        assert!(c0_next_to_threshold(&c0([4.0 * M, -3.0, 7.5], [M, M, 1.0])));
        let near = 4.0 * M * (1.0 + 1e-9);
        assert!(c0_next_to_threshold(&c0([-3.0, near, 7.5], [1.0, M, M])));
        assert!(c0_next_to_threshold(&c0([-3.0, 7.5, 9.0], [4.0, 1.0, 1.0])));
        let away = 4.0 * M * (1.0 - 1e-4);
        assert!(!c0_next_to_threshold(&c0([away, -3.0, 7.5], [M, M, 1.0])));
        assert!(!c0_next_to_threshold(&c0([0.0, -3.0, 7.5], [M, M, 1.0])));
        let unpaired = c0([4.0 * M, -3.0, 7.5], [M, 1.0, M]);
        assert!(!c0_next_to_threshold(&unpaired));
        assert!(!c0_next_to_threshold(&c0([M, -3.0, 7.5], [M, 0.0, 1.0])));
        let mut wide = c0([4.0 * M, -3.0, 7.5], [M, M, 1.0]);
        wide[4].im = -0.1;
        assert!(!c0_next_to_threshold(&wide));
        // A Coulomb triangle exactly at its threshold keeps binary64, in every
        // labelling; one unit in the last place off it, or with a leg off its
        // shell, it is in the window.
        for m in [M, 172.5 * 172.5, 4.7 * 4.7] {
            for k in 0..3 {
                let mut p = [m; 3];
                let mut masses = [m; 3];
                p[k] = 4.0 * m;
                masses[(k + 2) % 3] = 0.0;
                assert!(!c0_next_to_threshold(&c0(p, masses)), "{m} {k}");
                let mut off = p;
                off[k] = f64::from_bits((4.0 * m).to_bits() - 1);
                assert!(c0_next_to_threshold(&c0(off, masses)), "{m} {k}");
                let mut shell = p;
                shell[(k + 1) % 3] = m * (1.0 + 1e-15);
                assert!(c0_next_to_threshold(&c0(shell, masses)), "{m} {k}");
            }
        }
    }

    fn point(values: [f64; 11]) -> [Complex<f64>; 11] {
        values.map(|x| Complex::new(x, 0.0))
    }

    /// Normal thresholds of two massive propagators only: not their
    /// pseudo-thresholds (equal masses at a vanishing leg), a massless member,
    /// a point 1e-4 away or a mass with a width.
    #[test]
    fn normal_thresholds_of_massive_pairs() {
        const M: f64 = 2.78515625;
        let rest = [-43.0, -32.0, 29.5, -57.25];
        let leg = |p1: f64, [m1, m2, m3, m4]: [f64; 4]| {
            point([p1, M, rest[0], rest[1], rest[2], rest[3], m1, m2, m3, m4, 4.0])
        };
        assert!(d0_next_to_threshold(&leg(4.0 * M, [M, M, 0.0, 0.0])));
        assert!(d0_next_to_threshold(&leg(4.0 * M * (1.0 - 1e-9), [M, M, 0.0, 0.0])));
        assert!(!d0_next_to_threshold(&leg(4.0 * M * (1.0 + 1e-4), [M, M, 0.0, 0.0])));
        assert!(!d0_next_to_threshold(&leg(0.0, [M, M, 0.0, 0.0])));
        assert!(!d0_next_to_threshold(&leg(4.0 * M, [M, 0.0, M, 0.0])));
        // The channel s12 joins propagators 1 and 3.
        let channel = point([1.0, 2.0, 3.0, 5.0, 4.0 * M, -7.0, M, 0.0, M, 0.0, 4.0]);
        assert!(d0_next_to_threshold(&channel));
        let mut wide = leg(4.0 * M, [M, M, 0.0, 0.0]);
        wide[7].im = -0.1;
        assert!(!d0_next_to_threshold(&wide));
    }

    /// A light propagator next to an invariant on the shell of the other line
    /// it joins: an electron beside tops on the heavy line's shell, two
    /// electron lines with a massless or light leg between them, a D0
    /// channel, a muon in a C0, an electron in a B0, and a b quark at a scale
    /// 1e4 times larger. Not the b quark at the first scale, a leg off the
    /// shell, a massless line, the leg on the light line's shell when the
    /// other line is heavy, a mass with a width, or no hierarchy at all. A
    /// light line with both legs on the shells of its neighbours counts from a
    /// smaller hierarchy.
    #[test]
    fn light_lines_on_the_shell_of_their_neighbours() {
        let (me, mmu, mb) = (0.000511f64.powi(2), 0.10566f64.powi(2), 4.7f64.powi(2));
        let (mt, mz) = (173.0f64.powi(2), 91.188f64.powi(2));
        let d0 = |values: [f64; 11]| light_mass_regulated(ScalarIntegral::D0, &point(values));
        // The leg p1 joins the propagators 1 and 2, p4 joins 4 and 1.
        assert!(d0([mt, mt, mt, mt, 6.3e5, -625.0, me, mt, mt, mt, mt]));
        assert!(d0([mt, 1e4, 0.0, 2e4, 3e5, -1e3, me, mt, mt, mt, mt]));
        assert!(d0([0.0, 0.0, mt, 2709.4, -5e3, -6e5, me, me, mt, mt, mt]));
        assert!(d0([me, 1e4, mt, 2e4, 3e5, -1e3, me, me, mt, mt, mt]));
        // The channel s12 joins the propagators 1 and 3.
        assert!(d0([1e3, 2e3, 3e3, 4e3, mt, -1e3, me, mt, mt, mz, mt]));
        assert!(d0([mt, 1e4, 0.0, 2e4, 3e9, -1e3, mb, mt, mt, mt, mt]));
        let off = mt * (1.0 + 1e-3);
        assert!(!d0([off, 1e4, 0.0, 2e4, 3e5, -1e3, me, mt, mt, mt, mt]));
        let unshelled = [
            1343.1, 1635.6, mz, 8646.9, 2.5e5, -2.3e5, me, mz, mz, mz, mt,
        ];
        assert!(!d0(unshelled));
        assert!(!d0([mt, 1e4, 0.0, 2e4, 3e5, -1e3, mb, mt, mt, mt, mt]));
        assert!(!d0([mt, 1e4, 0.0, 2e4, 3e5, -1e3, 0.0, mt, mt, mt, mt]));
        assert!(!d0([me, 1e4, 0.0, 2e4, 3e5, -1e3, me, mt, mt, mt, mt]));
        let mut wide = point([mt, 1e4, 0.0, 2e4, 3e5, -1e3, me, mt, mt, mt, mt]);
        wide[7].im = -173.0 * 1.4;
        assert!(!light_mass_regulated(ScalarIntegral::D0, &wide));
        // A box needs two non-zero invariants: not a vacuum box or a single
        // leg, but the same box with a second one.
        let mh = 125.0f64.powi(2);
        assert!(!d0([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, mmu, 0.0, 0.0, mh, mz]));
        assert!(!d0([-5e3, 0.0, 0.0, 0.0, 0.0, 0.0, me, mt, 0.0, 0.0, mt]));
        assert!(d0([-5e3, 0.0, 0.0, 0.0, 1e3, 0.0, me, mt, 0.0, 0.0, mt]));
        let c0 = |values: [f64; 7]| {
            light_mass_regulated(ScalarIntegral::C0, &values.map(|x| Complex::new(x, 0.0)))
        };
        assert!(c0([mmu, 0.0, mmu, mz, mmu, mmu, mt]));
        assert!(c0([0.0, me, 0.0, mz, me, me, mt]));
        assert!(!c0([mmu, 0.0, mmu, mmu, mmu, mmu, mt]));
        let b0 = |values: [f64; 4]| {
            light_mass_regulated(ScalarIntegral::B0, &values.map(|x| Complex::new(x, 0.0)))
        };
        assert!(b0([mt, mt, me, mt]));
        assert!(b0([mt, me, mt, mt]));
        assert!(!b0([mt, mt, mb, mt]));
        assert!(!b0([0.0, mt, me, mt]));
        // The SymJIT and expression routes also take a light line next to an
        // invariant on its own shell, for B0 and C0.
        let generated = |family: ScalarIntegral, values: &[f64]| {
            let point: Vec<_> = values.iter().map(|&x| Complex::new(x, 0.0)).collect();
            light_mass_on_generated_routes(family, &point)
        };
        assert!(!b0([me, mt, me, mt]));
        assert!(generated(ScalarIntegral::B0, &[me, mt, me, mt]));
        let light_shell = [0.0, me, 0.0, mz, 15625.0, me, mt];
        assert!(!c0(light_shell));
        assert!(generated(ScalarIntegral::C0, &light_shell));
        assert!(generated(ScalarIntegral::B0, &[mt, mt, me, mt]));
        assert!(!generated(ScalarIntegral::B0, &[mb, mt, mb, mt]));
        let own = [me, 1e4, 0.0, 2e4, 3e5, -1e3, me, mt, mt, mt, mt];
        assert!(!generated(ScalarIntegral::D0, &own));
        // A b quark line with both legs on the W shells (a soft line): one
        // counts at a scale of 1.3e5, two opposite ones at 1e4, one alone not.
        let mw = 80.419002f64.powi(2);
        assert!(!d0([mw, 3e3, mw, 5e3, 1.3e5, -4e4, mb, mw, mw, mw, mt]));
        assert!(d0([mw, mw, mw, mw, 1.3e5, -4e4, mb, mw, mw, mw, mt]));
        assert!(d0([mw, mw, mw, mw, 1e4, -3e3, mb, mw, mb, mw, mt]));
        assert!(!d0([mw, mw, mw, mw, 1e4, -3e3, mb, mw, mw, mw, mt]));
    }
}
