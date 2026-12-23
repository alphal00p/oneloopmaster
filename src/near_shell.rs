//! `Float` C0 and D0 with an invariant next to a mass shell: the raised
//! working precision.
//!
//! A massless line `i` and a massive line `k` enter the box and triangle
//! formulas through `m_k² - p_ik²`, with `m_k²` complex where the line has a
//! width. `Float` tracks precision, and with `δ` the relative size of that
//! difference (of its larger part) the formulas lose the bits of `δ` in one of
//! two ways:
//!
//! - `p_ik²` a last bit away from `Re m_k²`: the difference itself keeps one
//!   to three bits;
//! - `p_ik² = Re m_k²` and a small width: the difference is exact, but the
//!   width is lost in sums with terms of ordinary size.
//!
//! The logarithm of the difference is large and cancels between groups of
//! terms that round it differently, so the integral, which is continuous there
//! or grows like a logarithm, came out wrong by up to several times its value. The
//! precision that is missing is known before the evaluation: the arguments are
//! lifted exactly (no argument changes) to a precision higher by
//! `2 log2(1/δ)`, the integral is evaluated there and rounded once. The
//! fixed-precision types are not covered: they have no higher precision here.
//!
//! One kind of box needs more: a massless line whose three partners all have
//! `p_ik² = Re m_k²` exactly, two or three of them with a width. Quantities
//! whose sign selects a sheet of the contour box then vanish identically, the
//! rounding decides, and a few in a hundred values are wrong, at any precision
//! and any width. There one of the invariants is moved off `Re m_k²` by far less
//! than the last bit of the result ([`resolved_shell`]). No other argument is
//! ever changed.
use crate::{NativeFloat, ScalarIntegral};
use symbolica::domains::float::Complex;

/// The formulas lose up to `2 log2(1/δ)` bits: once for a massless line with
/// one shell nearby, twice where another of its shells is met exactly, next to
/// a soft divergence (measured from `δ = 2^-6` to `2^-50`).
const LOSS_FACTOR: u32 = 2;
/// Bits on top of that, for the other roundings of an ordinary point.
const MARGIN_BITS: u32 = 16;
/// The largest `log2(1/δ)` that is evaluated at every working precision.
///
/// A real difference is never below the last bit of the arguments, but a width
/// has no such bound: `Float` holds `2^-1000000` at 53 bits, and covering it
/// would take two million bits. The limit covers every width that binary64
/// can hold (`2^-1074`) next to every mass it can hold (below `2^1024`), and
/// costs at most `2 · 2112 + 16` more bits (about a second for a native box).
/// Beyond it (and beyond the last bit, where the working precision has more
/// than 2112) the working precision alone may not keep a single correct bit.
/// It often does where only one line is on its shell, but that is not known
/// before the evaluation: the point is refused.
const LARGEST_LOSS: u32 = 2112;

/// `(invariant, line, line)` of the legs, and for D0 the channels.
const TRIANGLE: [(usize, usize, usize); 3] = [(0, 0, 1), (1, 1, 2), (2, 2, 0)];
const BOX: [(usize, usize, usize); 6] = [
    (0, 0, 1),
    (1, 1, 2),
    (2, 2, 3),
    (3, 3, 0),
    (4, 0, 2),
    (5, 1, 3),
];

/// Bits below the last bit of the result at which [`resolved_shell`] moves an
/// invariant.
const SHIFT_BITS: u32 = 8;

/// The precision at which to evaluate a `Float` C0 or D0 point given at
/// `bits`: `bits + 2 log2(1/δ) + 16`, rounded up to a multiple of 64 so that few
/// evaluators serve all points. `δ` is the smallest
/// `max(|Re m_k² - p_ik²|, |Im m_k²|) / max(|Re m_k²|, |Im m_k²|, |p_ik²|)`
/// over the pairs of a massless and a massive line that are not exactly on
/// shell (`p_ik² = m_k²` and no width: the formulas have exact limits there and
/// lose nothing). `None` (the working precision) for `δ >= 1/16`, for the other
/// families and for the fixed-precision types.
///
/// `point` must be rounded to `bits` already: an offset below the last bit of
/// the working precision does not exist here, rounding the arguments has put
/// it on `Re m_k²`. A real offset then has `δ >= 2^-(bits + 1)`; a width may be
/// smaller at any precision, and is an error where `log2(1/δ)` exceeds both
/// [`LARGEST_LOSS`] and `bits + 2`.
fn raised_precision<T: NativeFloat>(
    family: ScalarIntegral,
    point: &[Complex<T>],
    bits: u32,
) -> Result<Option<Raised>, String> {
    let (pairs, invariants): (&[_], usize) = match family {
        ScalarIntegral::C0 => (&TRIANGLE, 3),
        ScalarIntegral::D0 => (&BOX, 6),
        _ => return Ok(None),
    };
    if T::FIXED_BITS.is_some() || point.len() != family.arity() {
        return Ok(None);
    }
    let massless = |line: usize| {
        let mass = &point[invariants + line];
        mass.re.is_fully_zero() && mass.im.is_fully_zero()
    };
    let larger = |a: T, b: T| if b > a { b } else { a };
    let mut smallest: Option<T> = None;
    for &(slot, i, j) in pairs {
        let line = match (massless(i), massless(j)) {
            (true, false) => j,
            (false, true) => i,
            _ => continue,
        };
        let (p, mass) = (&point[slot].re, &point[invariants + line]);
        let difference = mass.re.clone() - p;
        if difference.is_fully_zero() && mass.im.is_fully_zero() {
            continue;
        }
        let distance = larger(difference.norm(), mass.im.norm());
        let size = larger(larger(mass.re.norm(), mass.im.norm()), p.norm());
        // δ >= 1/16 for almost every pair.
        if distance.clone() * &distance.from_i64(16) >= size {
            continue;
        }
        let ratio = distance / &size;
        if smallest.as_ref().is_none_or(|least| ratio < *least) {
            smallest = Some(ratio);
        }
    }
    let Some(smallest) = smallest else {
        return Ok(None);
    };
    // The logarithm in T: δ itself may be below binary64's range.
    let lost = (-smallest.log().to_f64() / core::f64::consts::LN_2).ceil();
    let limit = LARGEST_LOSS.max(bits.saturating_add(2));
    // Also false for a NaN.
    if lost <= f64::from(limit) {
        let extra = (lost as u32).checked_mul(LOSS_FACTOR);
        if let Some(bits) = extra
            .and_then(|extra| bits.checked_add(extra))
            .and_then(|raised| raised.checked_add(MARGIN_BITS))
            .and_then(|raised| raised.checked_next_multiple_of(64))
        {
            return Ok(Some(Raised {
                bits,
                lost: lost as u32,
            }));
        }
    }
    Err(format!(
        "the width of a squared mass on its shell next to a massless line is about 2^-{lost} of it; \
         at {bits} bits this is supported down to 2^-{limit}"
    ))
}

/// The raised working precision, and `log2(1/δ)` rounded up.
struct Raised {
    bits: u32,
    lost: u32,
}

/// A raised working precision with the point to evaluate there.
type Lifted<T> = (u32, Vec<Complex<T>>);

/// The precision at which to evaluate `point` (rounded to `bits` already) and
/// the point there: see [`raised_precision`] and [`resolved_shell`]. `None` for
/// the working precision, an error for a width beyond the limit. (Callers leave
/// the fixed-precision types out.)
pub(crate) fn raised_point<T: NativeFloat>(
    family: ScalarIntegral,
    point: &[Complex<T>],
    bits: u32,
) -> Result<Option<Lifted<T>>, String> {
    let raised = raised_precision(family, point, bits)?;
    // Without a raised precision δ >= 1/16.
    let lost = raised.as_ref().map_or(4, |raised| raised.lost);
    Ok(resolved_shell(family, point, bits, lost)
        .or_else(|| raised.map(|raised| (raised.bits, lifted(point, raised.bits)))))
}

/// A box with a massless line whose three partners all have `p² = Re m²`
/// exactly, at least two of them with a width (of any size): the first
/// invariant of a line with a width is moved by `η m²`, `η = 2^-(lost + bits + 8)`
/// with `lost = log2(1/δ)`. The signs that select the sheets are then those of
/// quantities of order `η`, which `2 log2(1/η)` more bits resolve (tested, not
/// proven).
///
/// Neither the side nor the choice of the line matters. With the massless line
/// 0, the Feynman denominator is `x0 L + Q`, `L = Σ x_k (m_k² - p_0k²)`, and `Q`
/// does not depend on the `p_0k²`. The moved invariant changes only the real
/// part of the coefficient `-i w_k` of `x_k` in `L`, with `w_k > 0`, so the
/// imaginary part of the denominator stays negative inside the simplex and no
/// singularity is crossed. The integral is analytic in that invariant on the
/// scale of `w_k`: the value changes by about `2^-(bits + 8)` of itself.
///
/// A partner that is off its shell by much less than the widths, but not
/// exactly on it, is not such a box: [`raised_precision`] then follows the
/// widths alone, and the small offsets can cost most of the bits (tracked in
/// the result to within about 9 bits).
fn resolved_shell<T: NativeFloat>(
    family: ScalarIntegral,
    point: &[Complex<T>],
    bits: u32,
    lost: u32,
) -> Option<Lifted<T>> {
    if family != ScalarIntegral::D0 {
        return None;
    }
    let masses = &point[6..10];
    let slot = (0..4).find_map(|line| {
        let mass = &masses[line];
        if !(mass.re.is_fully_zero() && mass.im.is_fully_zero()) {
            return None;
        }
        let mut wide = None;
        let mut count = 0;
        for &(slot, i, j) in &BOX {
            let partner = match line {
                _ if line == i => &masses[j],
                _ if line == j => &masses[i],
                _ => continue,
            };
            if partner.re.is_fully_zero() || !(partner.re.clone() - &point[slot].re).is_fully_zero()
            {
                return None;
            }
            if !partner.im.is_fully_zero() {
                count += 1;
                wide = wide.or(Some(slot));
            }
        }
        wide.filter(|_| count >= 2)
    })?;
    let shift = lost.checked_add(bits)?.checked_add(SHIFT_BITS)?;
    let wide = shift
        .checked_mul(LOSS_FACTOR)?
        .checked_add(bits)?
        .checked_add(MARGIN_BITS)?
        .checked_next_multiple_of(64)?;
    let mut point = lifted(point, wide);
    let invariant = &mut point[slot].re;
    let half = invariant.one() / invariant.from_i64(2);
    let eta = (0..shift).fold(invariant.one(), |power, _| power * &half);
    *invariant = invariant.clone() + invariant.clone() * &eta;
    Some((wide, point))
}

/// The points that [`raised_precision`] refuses, for the validation of an
/// input that is not rounded to `bits` yet.
pub(crate) fn validate<T: NativeFloat>(
    family: ScalarIntegral,
    input: &[Complex<T>],
    bits: u32,
) -> Result<(), String> {
    if T::FIXED_BITS.is_some() || !matches!(family, ScalarIntegral::C0 | ScalarIntegral::D0) {
        return Ok(());
    }
    raised_precision(family, &lifted(input, bits), bits).map(|_| ())
}

/// `point` with every component at `bits`.
pub(crate) fn lifted<T: NativeFloat>(point: &[Complex<T>], bits: u32) -> Vec<Complex<T>> {
    point
        .iter()
        .map(|z| Complex::new(z.re.at_precision(bits), z.im.at_precision(bits)))
        .collect()
}

/// `value` rounded to `bits`, or as it is where fewer bits are left of it: the
/// tracked precision is never raised.
pub(crate) fn rounded<T: NativeFloat>(value: &Complex<T>, bits: u32) -> Complex<T> {
    let round = |x: &T| {
        if x.get_precision() > bits {
            x.at_precision(bits)
        } else {
            x.clone()
        }
    };
    Complex::new(round(&value.re), round(&value.im))
}
