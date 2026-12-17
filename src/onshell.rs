//! Tolerance-based on-shell and light-like classification of input points.
//!
//! The expressions decide "on shell" (`p² = m²`) and "light-like" (`p² = 0`)
//! by exact zero tests on the input values. That is the right decision for
//! exact inputs, but an invariant computed in floating point from external
//! momenta is rarely exactly on shell: one ulp away, a point whose exact
//! limit is infrared divergent is evaluated as the off-shell integral it
//! literally is. That value is continuous in `δ = p²/m² - 1`, but its infrared
//! poles are replaced by `log δ` terms, so the result changes by O(10-1000)
//! without any warning (a C0 with an on-shell massive leg next to a massless
//! propagator, for example, loses its double pole).
//!
//! With an on-shell tolerance set ([`set_onshell_tolerance`], off by default),
//! every numerical entry point of this crate moves an invariant that is
//! within a relative tolerance of such a singular value onto it exactly,
//! before the exact tests run. Only invariants whose exact value makes the
//! integral infrared divergent are moved; everywhere else the integral is
//! continuous and the input is left unchanged, bit for bit:
//!
//! - **C0 and D0, soft.** A massless line `i` with (at least) two partner
//!   lines `k` whose invariants `(q_i - q_k)²` are within the tolerance of
//!   `m_k²` (real), or of zero for a massless `k`: those invariants are set
//!   to `m_k²` (or zero). For D0 the partners range over all three other
//!   lines, channels included, since the box is the same in every labelling.
//! - **C0 and D0, collinear.** An invariant between two massless lines that
//!   is within the tolerance of zero is set to zero.
//! - **dB0, on shell.** `p²` within the tolerance of `m²` where the other
//!   line is massless (the infrared-divergent derivative) is set to `m²`.
//! - **B0 and the bubble tensor coefficients, scaleless.** `p²` within the
//!   tolerance of zero with both lines massless is set to zero. (dB0 there is
//!   `-1/p²`, with no finite value at zero: it is left as given.)
//!
//! "Within the tolerance" is relative, with one tolerance for each kind of
//! target ([`OnShellTolerance`]): `|p² - m²| <= on_shell * max(|p²|, |m²|)`
//! for a massive target, and `|p²| <= light_like * S` for the target zero,
//! with `S` the largest modulus among the point's invariants and squared
//! masses (C0, D0). The two-point functions have no other kinematic scale;
//! there `S` is `mu²`. Masses are never moved: a massless line is an exact
//! zero, and a complex mass (a width) regulates the soft region, so it is
//! never a target.
//!
//! Where the integral has no finite Laurent coefficients at the singular
//! point itself (for example a soft box whose channel between two massless
//! lines also vanishes), the entry points evaluate the point as given: a
//! non-finite value at the moved point falls back to the input's value.
//!
//! The tolerances are process wide. The default is
//! [`OnShellTolerance::EXACT`], the exact classification: every input is the
//! point it literally is, as this crate's references and approach-to-the-limit
//! tests assume. Callers whose invariants are computed in binary64 from
//! external momenta set [`OnShellTolerance::RECOMMENDED`] once.
//! [`snap_onshell`] applies the same rule to a point by hand, for callers that
//! evaluate the symbolic expressions numerically.
use crate::{NativeFloat, ScalarIntegral};
use std::sync::atomic::{AtomicU64, Ordering};
use symbolica::domains::float::Complex;

/// Relative tolerances of the on-shell classification (see the module notes).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OnShellTolerance {
    /// `p²` next to a real squared mass: `|p² - m²| <= on_shell max(|p²|, |m²|)`.
    pub on_shell: f64,
    /// `p²` next to zero: `|p²| <= light_like S`, `S` the point's largest
    /// invariant or squared mass (`mu²` for B0 and dB0).
    pub light_like: f64,
}

impl OnShellTolerance {
    /// `on_shell = 1e-10`, `light_like = 1e-13`, for invariants computed in
    /// binary64 from external momenta.
    ///
    /// Binary64 rounding leaves an on-shell invariant a few ulps from its mass;
    /// computed as `E² - |p|²` for a particle of energy `E` it is off by about
    /// `(E/m)² 1e-16` relative, so `1e-10` covers boosts up to `E/m ~ 1000`.
    /// A light-like invariant computed the same way is off by about `1e-16 E²`,
    /// at most about `1e-15 S`; `1e-13` keeps two orders of margin and leaves
    /// deliberately small invariants (from `5e-12 S` in this crate's own
    /// regression rows) as given. The tolerances are relative to the
    /// invariants, not to the working precision: at higher precision, pass
    /// tolerances matched to how the invariants were computed.
    pub const RECOMMENDED: Self = Self {
        on_shell: 1e-10,
        light_like: 1e-13,
    };
    /// The exact classification, and the default: every input is evaluated as
    /// given.
    pub const EXACT: Self = Self {
        on_shell: 0.0,
        light_like: 0.0,
    };
    /// The largest accepted tolerance. Beyond it, distinct kinematic points
    /// would be merged.
    pub const MAX: f64 = 1e-3;

    /// Whether both tolerances are zero.
    pub fn is_exact(self) -> bool {
        self.on_shell == 0.0 && self.light_like == 0.0
    }

    fn validate(self) -> Result<Self, String> {
        for (name, value) in [("on_shell", self.on_shell), ("light_like", self.light_like)] {
            if !value.is_finite() || !(0.0..=Self::MAX).contains(&value) {
                return Err(format!(
                    "{name} tolerance must be finite and in [0, {:e}], got {value:e}",
                    Self::MAX
                ));
            }
        }
        Ok(self)
    }
}

impl Default for OnShellTolerance {
    /// [`OnShellTolerance::EXACT`].
    fn default() -> Self {
        Self::EXACT
    }
}

static ON_SHELL: AtomicU64 = AtomicU64::new(OnShellTolerance::EXACT.on_shell.to_bits());
static LIGHT_LIKE: AtomicU64 = AtomicU64::new(OnShellTolerance::EXACT.light_like.to_bits());

/// The current process-wide tolerances (see the module notes).
pub fn onshell_tolerance() -> OnShellTolerance {
    OnShellTolerance {
        on_shell: f64::from_bits(ON_SHELL.load(Ordering::Relaxed)),
        light_like: f64::from_bits(LIGHT_LIKE.load(Ordering::Relaxed)),
    }
}

/// Set the process-wide tolerances and return the previous ones. Each must
/// be finite and in `[0, OnShellTolerance::MAX]`;
/// [`OnShellTolerance::RECOMMENDED`] suits invariants computed in binary64,
/// and [`OnShellTolerance::EXACT`] (the default) restores the exact
/// classification. Change it between evaluations, not while other threads
/// evaluate.
pub fn set_onshell_tolerance(tolerance: OnShellTolerance) -> Result<OnShellTolerance, String> {
    let tolerance = tolerance.validate()?;
    let previous = onshell_tolerance();
    ON_SHELL.store(tolerance.on_shell.to_bits(), Ordering::Relaxed);
    LIGHT_LIKE.store(tolerance.light_like.to_bits(), Ordering::Relaxed);
    Ok(previous)
}

/// Move the near-singular invariants of one point (the arguments of `family`,
/// `mu²` last) onto their singular values with the current tolerances.
/// Returns whether any value changed. Points of another length are left
/// unchanged.
pub fn snap_onshell<T: NativeFloat>(family: ScalarIntegral, point: &mut [Complex<T>]) -> bool {
    snap_onshell_with_tolerance(family, point, onshell_tolerance())
}

/// [`snap_onshell`] with explicit tolerances ([`OnShellTolerance::EXACT`]:
/// no change).
pub fn snap_onshell_with_tolerance<T: NativeFloat>(
    family: ScalarIntegral,
    point: &mut [Complex<T>],
    tolerance: OnShellTolerance,
) -> bool {
    let mut changed = false;
    if !tolerance.is_exact() && point.len() == family.arity() {
        for (slot, target) in targets(family, point, tolerance).into_iter().flatten() {
            let value = target_value(point, slot, target);
            if point[slot] != value {
                point[slot] = value;
                changed = true;
            }
        }
    }
    changed
}

/// A copy of `point` with the current tolerances applied, or `None` when no
/// value changes (the common case, without allocation).
pub(crate) fn snapped<T: NativeFloat>(
    family: ScalarIntegral,
    point: &[Complex<T>],
) -> Option<Vec<Complex<T>>> {
    let tolerance = onshell_tolerance();
    if tolerance.is_exact() || point.len() != family.arity() {
        return None;
    }
    let found = targets(family, point, tolerance);
    if found
        .iter()
        .flatten()
        .all(|&(slot, target)| point[slot] == target_value(point, slot, target))
    {
        return None;
    }
    let mut copy = point.to_vec();
    snap_onshell_with_tolerance(family, &mut copy, tolerance);
    Some(copy)
}

/// Evaluate one point through `evaluate` at its moved point; where nothing
/// moves, or where the moved point's value is not finite, at the point as
/// given.
pub(crate) fn evaluate_snapped<T: NativeFloat>(
    family: ScalarIntegral,
    point: &[Complex<T>],
    output: &mut [Complex<T>],
    mut evaluate: impl FnMut(&[Complex<T>], &mut [Complex<T>]),
) {
    match snapped(family, point) {
        Some(moved) => {
            evaluate(&moved, output);
            if !finite(output) {
                evaluate(point, output);
            }
        }
        None => evaluate(point, output),
    }
}

/// Flat row-major rows with the current tolerances applied, and the indices
/// of the rows that moved; `None` when no row moves.
pub(crate) fn snapped_rows<T: NativeFloat>(
    family: ScalarIntegral,
    rows: &[Complex<T>],
) -> Option<(Vec<Complex<T>>, Vec<usize>)> {
    let arity = family.arity();
    if onshell_tolerance().is_exact() || !rows.len().is_multiple_of(arity) {
        return None;
    }
    let mut copy: Option<(Vec<Complex<T>>, Vec<usize>)> = None;
    for (index, row) in rows.chunks_exact(arity).enumerate() {
        if let Some(row) = snapped(family, row) {
            let (values, moved) = copy.get_or_insert_with(|| (rows.to_vec(), Vec::new()));
            values[index * arity..(index + 1) * arity].clone_from_slice(&row);
            moved.push(index);
        }
    }
    copy
}

/// Whether every value is finite.
pub(crate) fn finite<T: NativeFloat>(values: &[Complex<T>]) -> bool {
    values.iter().all(|z| z.re.is_finite() && z.im.is_finite())
}

/// The value an invariant is moved to: zero, or the real squared mass at
/// argument index `mass`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Target {
    Zero,
    Mass(usize),
}

fn target_value<T: NativeFloat>(point: &[Complex<T>], slot: usize, target: Target) -> Complex<T> {
    let zero = point[slot].re.zero();
    match target {
        Target::Zero => Complex::new(zero.clone(), zero),
        Target::Mass(index) => Complex::new(point[index].re.clone(), zero),
    }
}

/// At most six invariants change (D0); unused entries are `None`.
type Targets = [Option<(usize, Target)>; 6];

fn targets<T: NativeFloat>(
    family: ScalarIntegral,
    point: &[Complex<T>],
    tolerance: OnShellTolerance,
) -> Targets {
    let mut found: Targets = [None; 6];
    match family {
        ScalarIntegral::A0 => {}
        ScalarIntegral::B0 | ScalarIntegral::DB0 => {
            let (p, m0, m1, mu) = (&point[0], &point[1], &point[2], &point[3]);
            if !p.im.is_zero() {
                return found;
            }
            if is_zero(m0) && is_zero(m1) {
                // B0 scaleless at p² = 0; mu² is the only scale.
                if family == ScalarIntegral::B0
                    && near_zero(&p.re, &mu.re.norm(), tolerance.light_like)
                {
                    found[0] = Some((0, Target::Zero));
                }
            } else if family == ScalarIntegral::DB0 {
                // The derivative's infrared pole: p² = m² next to a massless line.
                for (massless, massive, index) in [(m0, m1, 2), (m1, m0, 1)] {
                    if is_zero(massless) && near_mass(&p.re, massive, tolerance.on_shell) {
                        found[0] = Some((0, Target::Mass(index)));
                    }
                }
            }
        }
        ScalarIntegral::C0 => lines::<T, 3>(point, &C0_SLOTS, 3, tolerance, &mut found),
        ScalarIntegral::D0 => lines::<T, 4>(point, &D0_SLOTS, 6, tolerance, &mut found),
    }
    found
}

/// Argument slot of `(q_i - q_k)²` for every pair of lines `i < k`: C0
/// `[p1², p2², p3²]` with `p1` between lines 0 and 1, `p2` between 1 and 2,
/// `p3` between 2 and 0.
const C0_SLOTS: [(usize, usize, usize); 3] = [(0, 1, 0), (1, 2, 1), (0, 2, 2)];
/// D0 `[p1², p2², p3², p4², s12, s23]` (the slots of `labelling::SLOT`).
const D0_SLOTS: [(usize, usize, usize); 6] = [
    (0, 1, 0),
    (1, 2, 1),
    (2, 3, 2),
    (0, 3, 3),
    (0, 2, 4),
    (1, 3, 5),
];

fn lines<T: NativeFloat, const N: usize>(
    point: &[Complex<T>],
    slots: &[(usize, usize, usize)],
    masses: usize,
    tolerance: OnShellTolerance,
    found: &mut Targets,
) {
    let mass = |i: usize| &point[masses + i];
    let massless: [bool; N] = core::array::from_fn(|i| is_zero(mass(i)));
    if !massless.iter().any(|&m| m) {
        return;
    }
    // The point's scale: the largest modulus among invariants and masses.
    let mut scale = point[0].re.zero();
    for value in &point[..masses + N] {
        for part in [value.re.norm(), value.im.norm()] {
            if part > scale {
                scale = part;
            }
        }
    }
    // near[slot]: the target of the invariant, seen from a massless end.
    let near = |i: usize, k: usize, slot: usize| -> Option<Target> {
        let s = &point[slot];
        if !massless[i] || !s.im.is_zero() {
            return None;
        }
        if massless[k] {
            near_zero(&s.re, &scale, tolerance.light_like).then_some(Target::Zero)
        } else {
            near_mass(&s.re, mass(k), tolerance.on_shell).then_some(Target::Mass(masses + k))
        }
    };
    let mut add = |slot: usize, target: Target| {
        if !found.iter().flatten().any(|&(s, _)| s == slot) {
            let free = found.iter_mut().find(|entry| entry.is_none());
            *free.expect("at most six invariants") = Some((slot, target));
        }
    };
    // Collinear: an invariant between two massless lines, near zero.
    for &(i, k, slot) in slots {
        if massless[i] && massless[k] && near(i, k, slot).is_some() {
            add(slot, Target::Zero);
        }
    }
    // Soft: a massless line with at least two partners on (or near) shell.
    for i in (0..N).filter(|&i| massless[i]) {
        let partners = slots.iter().filter_map(|&(a, b, slot)| {
            let k = if a == i {
                b
            } else if b == i {
                a
            } else {
                return None;
            };
            near(i, k, slot).map(|target| (slot, target))
        });
        let mut list: [Option<(usize, Target)>; 3] = [None; 3];
        let mut count = 0;
        for entry in partners {
            list[count] = Some(entry);
            count += 1;
        }
        if count >= 2 {
            for (slot, target) in list.into_iter().flatten() {
                add(slot, target);
            }
        }
    }
}

fn is_zero<T: NativeFloat>(z: &Complex<T>) -> bool {
    z.re.is_fully_zero() && z.im.is_fully_zero()
}

/// `|x| <= tolerance * scale`, decided on the ratio so that no product or
/// conversion can overflow or underflow.
fn near_zero<T: NativeFloat>(x: &T, scale: &T, tolerance: f64) -> bool {
    if x.is_fully_zero() {
        return true;
    }
    if tolerance == 0.0 || scale.is_fully_zero() || !scale.is_finite() {
        return false;
    }
    (x.norm() / scale).to_f64() <= tolerance
}

/// `|x - m²| <= tolerance * max(|x|, |m²|)` for a real, nonzero `m²`.
fn near_mass<T: NativeFloat>(x: &T, mass: &Complex<T>, tolerance: f64) -> bool {
    if !mass.im.is_zero() || mass.re.is_fully_zero() {
        return false;
    }
    let difference = (x.clone() - &mass.re).norm();
    if difference.is_fully_zero() {
        return true;
    }
    if tolerance == 0.0 {
        return false;
    }
    let (a, b) = (x.norm(), mass.re.norm());
    let size = if a > b { a } else { b };
    (difference / &size).to_f64() <= tolerance
}
