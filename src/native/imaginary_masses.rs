//! D0 with two or more purely imaginary squared masses.
//!
//! The Källén function of the contour box takes `√mi √mj` as the root of
//! `mi mj`. For two purely imaginary masses that product lies exactly on the
//! negative real axis, where the root wanted is the one at `-i`
//! (`box_complex::kallen`). The generated D0 kernel (`generated_d0.rs`) and the
//! prebuilt SymJIT asset (`assets/evaluators/d0.bin`) predate the correction
//! and take the root at `+i`, so these points do not take their values: the
//! native evaluator takes the hand-written kernels where they cover the point,
//! and the interpreted expressions elsewhere.
#![cfg(any(feature = "native", feature = "generated-evaluators"))]
use super::primitives::{C, NativeFloat, mul};
use crate::{ScalarIntegral, masters};
use core::any::{Any, TypeId};
use std::{cell::RefCell, collections::BTreeMap};
use symbolica::{
    domains::{
        float::{Complex, DoubleFloat, Float},
        rational::Rational,
    },
    evaluate::{EvaluationDomain, ExpressionEvaluator},
};

/// Whether two of the four squared masses have a product on the negative real
/// axis, or within `2^-200` of it relative to its size: two purely imaginary
/// masses, or two whose real parts are that small. Squared masses with a
/// negative real part do not count. `point` holds the D0 arguments.
///
/// The root itself changes only on the axis. The margin is for the SymJIT
/// asset, which squares the imaginary part of the product and returned NaN
/// where the square underflows (below 1e-154). The corrected kernels are right
/// on both sides of the margin, and so are the others outside it.
#[inline]
pub(crate) fn has_imaginary_pair<T: NativeFloat>(point: &[C<T>]) -> bool {
    let masses = &point[6..10];
    if masses.iter().filter(|m| !m.im.is_fully_zero()).count() < 2 {
        return false;
    }
    let counts = |m: &C<T>| !m.im.is_fully_zero() && m.re >= m.re.zero();
    masses.iter().enumerate().any(|(i, a)| {
        counts(a)
            && masses[i + 1..].iter().any(|b| {
                if !counts(b) {
                    return false;
                }
                let product = mul(a, b);
                product.re < product.re.zero() && {
                    let step = product.re.from_i64(1 << 50);
                    let imaginary = (0..4).fold(product.im.norm(), |size, _| size * &step);
                    imaginary <= -product.re
                }
            })
    })
}

/// The interpreted D0 expressions at `bits`, `[finite, pole, double pole]`,
/// prepared per thread and precision on first use. `None` for a numeric type
/// that Symbolica's evaluator does not support.
pub(crate) fn expression_d0<T: NativeFloat>(point: &[C<T>], bits: u32) -> Option<[C<T>; 3]> {
    interpreted::<T, f64>(point, bits)
        .or_else(|| interpreted::<T, DoubleFloat>(point, bits))
        .or_else(|| interpreted::<T, Float>(point, bits))
}

/// [`expression_d0`] where `T` is the supported type `S`.
fn interpreted<T: NativeFloat, S: NativeFloat>(point: &[C<T>], bits: u32) -> Option<[C<T>; 3]>
where
    Complex<S>: EvaluationDomain,
{
    thread_local! {
        static PREPARED: RefCell<BTreeMap<(TypeId, u32), Box<dyn Any>>> =
            const { RefCell::new(BTreeMap::new()) };
    }
    let mut point: [C<T>; 11] = point.to_vec().try_into().ok()?;
    let point: &mut [C<S>; 11] = (&mut point as &mut dyn Any).downcast_mut()?;
    crate::labelling::regular_d0_labelling(point);
    // Symbolica's state is not entered while the cache is borrowed.
    let exact = masters::exact_evaluator(ScalarIntegral::D0);
    let mut output: [C<S>; 3] =
        core::array::from_fn(|_| C::new(S::zero_at(bits), S::zero_at(bits)));
    PREPARED.with(|prepared| {
        prepared
            .borrow_mut()
            .entry((TypeId::of::<S>(), bits))
            .or_insert_with(|| {
                let prototype = S::zero_at(bits);
                let coefficient = |z: &Complex<Rational>| {
                    C::new(
                        prototype.from_rational(&z.re),
                        prototype.from_rational(&z.im),
                    )
                };
                Box::new(exact.clone().map_coeff_with_prec(&coefficient, bits))
            })
            .downcast_mut::<ExpressionEvaluator<C<S>>>()
            .expect("the evaluator of this type and precision")
            .evaluate(point, &mut output);
    });
    (&output as &dyn Any).downcast_ref::<[C<T>; 3]>().cloned()
}

/// The values of a binary64 D0 point with two purely imaginary squared masses
/// for the SymJIT entry points; `None` for every other point.
#[cfg(feature = "native")]
pub(crate) fn imaginary_mass_d0(point: &[C<f64>]) -> Option<[C<f64>; 3]> {
    if !has_imaginary_pair(point) {
        return None;
    }
    #[cfg(feature = "generated-evaluators")]
    {
        thread_local! {
            static NATIVE: RefCell<Option<crate::NativeEvaluator<f64>>> = const { RefCell::new(None) };
        }
        NATIVE.with(|cell| {
            let mut native = cell.borrow_mut();
            if native.is_none() {
                *native = Some(crate::NativeEvaluator::new(ScalarIntegral::D0).ok()?);
            }
            Some(native.as_ref()?.family_values(point))
        })
    }
    #[cfg(not(feature = "generated-evaluators"))]
    expression_d0(point, 53)
}

#[cfg(all(test, feature = "generated-evaluators"))]
mod tests {
    use super::super::{Context, generated_d0};
    use super::*;

    type C64 = Complex<f64>;

    fn point(masses: [(f64, f64); 4]) -> Vec<C64> {
        let mut point: Vec<_> = [-1.0, -2.0, -3.0, -1.25, -8.0, -1.5]
            .map(|x| C64::new(x, 0.0))
            .into();
        point.extend(masses.map(|(re, im)| C64::new(re, im)));
        point.push(C64::new(1.0, 0.0));
        point
    }

    fn lifted<T: NativeFloat>(point: &[C64], bits: u32) -> Vec<C<T>> {
        let prototype = T::zero_at(bits);
        let lift = |x: f64| {
            // The sign of a zero is kept.
            if x == 0.0 && x.is_sign_negative() {
                -prototype.clone()
            } else {
                prototype.from_rational(&x.exact_rational().unwrap())
            }
        };
        point
            .iter()
            .map(|z| C::new(lift(z.re), lift(z.im)))
            .collect()
    }

    /// The condition of the switch, in every pair of slots and number type.
    #[test]
    fn imaginary_pairs_are_found() {
        let one = (1.0, 0.0);
        let found = |masses: [(f64, f64); 4]| {
            let point = point(masses);
            let double = has_imaginary_pair(&lifted::<DoubleFloat>(&point, 106));
            assert_eq!(has_imaginary_pair(&point), double, "{masses:?}");
            double
        };
        for i in 0..4 {
            for j in 0..i {
                let pair = |a, b| {
                    let mut masses = [one; 4];
                    (masses[i], masses[j]) = (a, b);
                    masses
                };
                assert!(found(pair((0.0, -1.0), (0.0, -1.0))));
                assert!(found(pair((-0.0, -1.0), (0.0, -2.0))));
                assert!(found(pair((0.0, -1e-9), (0.0, -1e9))));
                assert!(found(pair((5e-324, -0.25), (5e-324, -0.25))));
                assert!(found(pair((1e-62, -1.0), (0.0, -1.0))));
                assert!(!found(pair((1e-59, -1.0), (0.0, -1.0))));
                assert!(!found(pair((0.0, -1.0), (1.0, -1.0))));
                assert!(!found(pair((0.0, -1.0), (0.0, 0.0))));
                assert!(!found(pair((0.0, -1.0), (0.0, -0.0))));
                assert!(!found(pair((1.0, -1.0), (2.0, -1e-3))));
                // Real, or nearly real, squared masses of opposite sign.
                assert!(!found(pair((-1.0, 0.0), (2.0, 0.0))));
                assert!(!found(pair((-1.0, -1e-8), (2.0, -2e-8))));
                for bits in [53, 256] {
                    let float = |masses| has_imaginary_pair(&lifted::<Float>(&point(masses), bits));
                    assert!(float(pair((0.0, -1.0), (-0.0, -2.0))));
                    assert!(float(pair((1e-62, -1.0), (0.0, -1.0))));
                    assert!(!float(pair((1e-59, -1.0), (0.0, -1.0))));
                }
            }
        }
        assert!(!found([one; 4]));
        assert!(!found([(0.0, -1.0), one, (0.0, 0.0), one]));
    }

    /// The generated kernel is still wrong for equal imaginary masses (NaN).
    /// The finite values that `tests/d0_imaginary_masses.rs` finds on every
    /// route therefore do not come from it. Should this test fail, the kernel
    /// was regenerated from the corrected expressions, and the switch can go.
    #[test]
    fn the_generated_kernel_does_not_know_imaginary_pairs() {
        crate::tests::large_stack(|| {
            fn check<T: NativeFloat>(point: &[C64], bits: u32) {
                let context = Context::<T>::new(bits).unwrap();
                let [finite, ..] = generated_d0::evaluate(&lifted::<T>(point, bits), &context);
                assert!(
                    !(finite.re.is_finite() && finite.im.is_finite()),
                    "{finite:?}"
                );
            }
            let point = point([(0.0, -1.0), (1.0, 0.0), (0.0, -1.0), (2.0, 0.0)]);
            check::<f64>(&point, 53);
            check::<DoubleFloat>(&point, 106);
            check::<Float>(&point, 113);
        });
    }
}
