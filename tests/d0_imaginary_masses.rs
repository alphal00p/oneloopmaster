#![cfg(feature = "generated-evaluators")]
//! Boxes with two or more purely imaginary squared masses.
//!
//! The contour box forms `(√mi + √mj)²` of each edge from `√(mi mj)`. For two
//! purely imaginary masses the product is exactly real and negative, and the
//! principal root has the wrong sign: the sum of the roots was exchanged with
//! their difference, lost by cancellation for close masses and zero for equal
//! ones, which gave NaN. The generated kernel and the prebuilt SymJIT asset
//! still have that root; no way of calling D0 may take its value from them
//! at these points. The values are of the Feynman parameter integral over
//! the simplex (Gauss-Legendre in three dimensions, without this crate).
use oneloop::{
    EvaluationBackend, NativeEvaluator, NativeFloat, PrecisionEvaluator, ScalarIntegral,
    evaluate_batch_with_backend, evaluate_with_backend,
};
use symbolica::{
    domains::float::{Complex, DoubleFloat, Float, RealLike},
    evaluate::{EvaluationDomain, ExpressionEvaluator},
    prelude::*,
};

const INVARIANTS: [f64; 6] = [-1.0, -2.0, -3.0, -1.25, -8.0, -1.5];

/// `(name, squared masses, value)`.
type Known = (&'static str, [(f64, f64); 4], [f64; 2]);
const KNOWN: [Known; 6] = [
    (
        "opposite",
        [(0.0, -1.0), (1.0, 0.0), (0.0, -1.0), (2.0, 0.0)],
        [0.0453270535307787, 0.0382700248887507],
    ),
    (
        "adjacent, negative zero",
        [(-0.0, -1.0), (0.0, -1.0), (1.0, 0.0), (2.0, 0.0)],
        [0.0328951382712007, 0.0448596833435491],
    ),
    (
        "four equal",
        [(0.0, -1.0); 4],
        [-0.0329455971876076, 0.0885799920949043],
    ),
    (
        "four, two equal",
        [(0.0, -1.0), (0.0, -2.0), (0.0, -1.0), (0.0, -3.0)],
        [-0.0247456526534444, 0.0332306095540358],
    ),
    (
        "nearly equal",
        [
            (0.0, -1.0),
            (1.0, 0.0),
            (0.0, -1.000_000_953_674_316_4),
            (2.0, 0.0),
        ],
        [0.0453270391214211, 0.0382700292783227],
    ),
    (
        "far apart",
        [
            (0.0, -0.000_976_562_5),
            (1.0, 0.0),
            (0.0, -64.0),
            (2.0, 0.0),
        ],
        [0.00108667517938, 0.00697534686613],
    ),
];

fn point(masses: [(f64, f64); 4]) -> Vec<Complex<f64>> {
    let mut point: Vec<_> = INVARIANTS.map(|x| Complex::new(x, 0.0)).into();
    point.extend(masses.map(|(re, im)| Complex::new(re, im)));
    point.push(Complex::new(1.0, 0.0));
    point
}

fn check(name: &str, route: &str, value: Complex<f64>, [re, im]: [f64; 2], tolerance: f64) {
    let error = (value.re - re).hypot(value.im - im) / re.hypot(im);
    assert!(
        error < tolerance,
        "{name}, {route}: {value:?}, {error:e} off"
    );
}

fn native<T: NativeFloat>(point: &[Complex<f64>], bits: u32, lift: impl Fn(f64) -> T) -> [T; 2] {
    let mut evaluator =
        NativeEvaluator::<T>::with_binary_precision(ScalarIntegral::D0, bits).unwrap();
    let point: Vec<_> = point
        .iter()
        .map(|z| Complex::new(lift(z.re), lift(z.im)))
        .collect();
    let mut out: [Complex<T>; 3] = core::array::from_fn(|_| Complex::new(lift(0.0), lift(0.0)));
    evaluator.evaluate(&point, &mut out).unwrap();
    let [finite, ..] = out;
    [finite.re, finite.im]
}

fn on_stack(test: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new()
        .stack_size(128 * 1024 * 1024)
        .spawn(test)
        .unwrap()
        .join()
        .unwrap();
}

/// The bare public master in the numeric type `T`, without a function map:
/// Symbolica evaluates it through the master's callbacks.
fn callbacks<T: NativeFloat>(bits: u32) -> ExpressionEvaluator<Complex<T>>
where
    Complex<T>: EvaluationDomain,
{
    let prototype = T::zero_at(bits);
    let parameters: Vec<_> = (0..11)
        .map(|i| symbol!(format!("d0_imaginary_masses::x{i}")).to_atom())
        .collect();
    let calls = [0, -1, -2].map(|tag| {
        let mut arguments = vec![Atom::num(tag)];
        arguments.extend_from_slice(&parameters);
        oneloop::D0().call(&arguments)
    });
    Atom::evaluator_multiple(&calls, &parameters)
        .direct_translation(true)
        .build()
        .unwrap()
        .map_coeff_with_prec(
            &|z| {
                Complex::new(
                    prototype.from_rational(&z.re),
                    prototype.from_rational(&z.im),
                )
            },
            bits,
        )
}

fn rounded<T: NativeFloat>(z: &Complex<T>) -> Complex<f64> {
    Complex::new(z.re.to_f64(), z.im.to_f64())
}

/// Label, D0 arguments and finite part.
type Case = (String, Vec<Complex<f64>>, [f64; 2]);

/// Every route in the numeric type `T`: the evaluator with and without the
/// hand-written kernels, single points and batches, and the callbacks.
fn check_type<T: NativeFloat>(bits: u32, cases: &[Case])
where
    Complex<T>: EvaluationDomain,
{
    let zero = Complex::new(T::zero_at(bits), T::zero_at(bits));
    let lift = |x: f64| {
        let value = T::zero_at(bits).from_rational(&x.exact_rational().unwrap());
        if x == 0.0 && x.is_sign_negative() {
            -value
        } else {
            value
        }
    };
    let points: Vec<Vec<_>> = cases
        .iter()
        .map(|(_, point, _)| {
            point
                .iter()
                .map(|z| Complex::new(lift(z.re), lift(z.im)))
                .collect()
        })
        .collect();
    let mut hook = callbacks::<T>(bits);
    for handwritten in [true, false] {
        let mut evaluator =
            NativeEvaluator::<T>::with_binary_precision(ScalarIntegral::D0, bits).unwrap();
        if !handwritten {
            evaluator.set_handwritten(false);
        }
        let route = format!("{bits} bits, hand-written kernels {handwritten}");
        let mut batch = vec![zero.clone(); 3 * points.len()];
        evaluator
            .evaluate_batch(&points.concat(), &mut batch, points.len())
            .unwrap();
        for ((name, _, known), (point, row)) in cases.iter().zip(points.iter().zip(batch.chunks(3)))
        {
            let mut out = vec![zero.clone(); 3];
            evaluator.evaluate(point, &mut out).unwrap();
            check(name, &route, rounded(&out[0]), *known, 1e-11);
            check(
                name,
                &format!("{route}, batch"),
                rounded(&row[0]),
                *known,
                1e-11,
            );
            assert!(
                rounded(&out[1]) == Complex::new(0.0, 0.0),
                "{name}, {route}"
            );
        }
    }
    for ((name, _, known), point) in cases.iter().zip(&points) {
        let mut out = vec![zero.clone(); 3];
        hook.evaluate(point, &mut out);
        check(
            name,
            &format!("{bits} bits, callback"),
            rounded(&out[0]),
            *known,
            1e-11,
        );
    }
}

/// The known boxes, and the first with a massless line in every labelling.
fn cases() -> Vec<Case> {
    // Slot of the invariant between the lines i and j.
    const SLOT: [[usize; 4]; 4] = [[6, 0, 4, 3], [0, 6, 1, 5], [4, 1, 6, 2], [3, 5, 2, 6]];
    let mut cases = vec![];
    for (name, masses, known) in KNOWN {
        let given = point(masses);
        for code in 0..256usize {
            let order: [usize; 4] = std::array::from_fn(|k| (code >> (2 * k)) & 3);
            if (0..4).any(|k| order[..k].contains(&order[k])) {
                continue;
            }
            let mut image = given.clone();
            for i in 0..4 {
                image[6 + i] = given[6 + order[i]];
                for j in 0..i {
                    image[SLOT[i][j]] = given[SLOT[order[i]][order[j]]];
                }
            }
            cases.push((format!("{name}, lines {order:?}"), image, known));
        }
    }
    cases
}

#[test]
fn every_way_to_call_d0_matches_the_feynman_integral() {
    on_stack(|| {
        let cases = cases();
        assert_eq!(cases.len(), 24 * KNOWN.len());
        check_type::<f64>(53, &cases);
        check_type::<DoubleFloat>(106, &cases);
        for bits in [53, 113, 256] {
            check_type::<Float>(bits, &cases[..24]);
        }
        // The shared binary64 evaluators, single points and batches.
        let points: Vec<_> = cases
            .iter()
            .flat_map(|(_, point, _)| point.clone())
            .collect();
        for backend in [
            EvaluationBackend::Native,
            EvaluationBackend::SymJit,
            EvaluationBackend::Expression,
        ] {
            if !backend.is_available() {
                continue;
            }
            let mut batch = vec![Complex::new(0.0, 0.0); 3 * cases.len()];
            evaluate_batch_with_backend(
                ScalarIntegral::D0,
                &points,
                &mut batch,
                cases.len(),
                backend,
            )
            .unwrap();
            for ((name, point, known), row) in cases.iter().zip(batch.chunks(3)) {
                let mut out = [Complex::new(0.0, 0.0); 3];
                evaluate_with_backend(ScalarIntegral::D0, point, &mut out, backend).unwrap();
                check(name, backend.name(), out[0], *known, 1e-11);
                check(
                    name,
                    &format!("{}, batch", backend.name()),
                    row[0],
                    *known,
                    1e-11,
                );
            }
        }
        // The stored SymJIT evaluators: embedded, cached, written and read back.
        #[cfg(feature = "native")]
        {
            use oneloop::ScalarEvaluator;
            let embedded = ScalarEvaluator::prebuilt(ScalarIntegral::D0).unwrap();
            let bytes = embedded.to_bytes().unwrap();
            let cached = ScalarEvaluator::cached(ScalarIntegral::D0).unwrap();
            let restored = ScalarEvaluator::from_bytes(ScalarIntegral::D0, &bytes).unwrap();
            for (route, mut evaluator) in [
                ("embedded", embedded),
                ("cached", cached),
                ("restored", restored),
            ] {
                let mut batch = vec![Complex::new(0.0, 0.0); 3 * cases.len()];
                evaluator
                    .evaluate_batch(&points, &mut batch, cases.len())
                    .unwrap();
                for ((name, point, known), row) in cases.iter().zip(batch.chunks(3)) {
                    let mut out = [Complex::new(0.0, 0.0); 3];
                    evaluator.evaluate(point, &mut out).unwrap();
                    check(name, route, out[0], *known, 1e-11);
                    check(name, &format!("{route}, batch"), row[0], *known, 1e-11);
                }
            }
        }
    });
}

/// A complete call with a floating-point argument is evaluated while Symbolica
/// normalizes it: the interpreted expressions are then prepared inside that
/// hook. Run alone, this is their first use.
#[test]
fn a_numeric_call_folds_to_the_value() {
    on_stack(|| {
        let (name, masses, known) = KNOWN[0];
        let mut arguments = vec![Atom::num(0)];
        arguments.extend(point(masses).iter().map(|z| {
            Atom::num(Complex::new(
                Float::with_val(113, z.re),
                Float::with_val(113, z.im),
            ))
        }));
        let folded = oneloop::D0().call(&arguments);
        let value = Complex::<Float>::try_from(folded.as_view()).expect("a number");
        check(name, "normalized call", rounded(&value), known, 1e-11);
    });
}

/// On both sides of the switch (`2^-200`): real parts that are exactly zero,
/// that are lost in the product of the masses or in its square, and that are
/// kept, in every number type.
#[test]
fn tiny_real_parts_join_smoothly() {
    on_stack(|| {
        let known = KNOWN[0].2;
        for tiny in [
            0.0, -0.0, 5e-324, 1e-300, 1e-160, 1e-140, 1e-62, 1e-59, 1e-30, 1e-17,
        ] {
            for both in [true, false] {
                let other = if both { tiny } else { 0.0 };
                for width in [1.0, 0.25] {
                    let name = format!("real part {tiny:e}, {other:e}, width {width}");
                    // D0 scales like 1/m^4.
                    let scale = Complex::new(width, 0.0);
                    let mut point = point([(tiny, -1.0), (1.0, 0.0), (other, -1.0), (2.0, 0.0)]);
                    for z in &mut point {
                        *z = Complex::new(z.re * scale.re, z.im * scale.re);
                    }
                    let expected = known.map(|x| x / (width * width));
                    let [re, im] = native::<f64>(&point, 53, |x| x);
                    check(&name, "binary64", Complex::new(re, im), expected, 1e-13);
                    let [re, im] = native::<DoubleFloat>(&point, 106, DoubleFloat::from);
                    let value = Complex::new(re.to_f64(), im.to_f64());
                    check(&name, "DoubleFloat", value, expected, 1e-13);
                    let [re, im] = native::<Float>(&point, 113, |x| Float::with_val(113, x));
                    let value = Complex::new(re.to_f64(), im.to_f64());
                    check(&name, "Float", value, expected, 1e-13);
                    for backend in [EvaluationBackend::Expression, EvaluationBackend::SymJit] {
                        if !backend.is_available() {
                            continue;
                        }
                        let mut out = [Complex::new(0.0, 0.0); 3];
                        evaluate_with_backend(ScalarIntegral::D0, &point, &mut out, backend)
                            .unwrap();
                        check(&name, backend.name(), out[0], expected, 1e-13);
                    }
                }
            }
        }
    });
}

/// No bits are lost to the pair of imaginary masses, whatever their distance:
/// a real part of `2^-1500` gives the same value, and the tracked precision
/// says so.
#[test]
fn imaginary_masses_keep_the_float_precision() {
    on_stack(|| {
        for bits in [53, 113, 256] {
            for backend in [EvaluationBackend::Native, EvaluationBackend::Expression] {
                let mut evaluator = PrecisionEvaluator::with_binary_precision_and_backend(
                    ScalarIntegral::D0,
                    bits,
                    backend,
                )
                .unwrap();
                for exponent in [0, 10, 20, 40, 52] {
                    let name = format!("{} at {bits} bits, 2^-{exponent}", backend.name());
                    let second = if exponent == 0 {
                        -1.0
                    } else {
                        -1.0 - 2f64.powi(-exponent)
                    };
                    let given = point([(0.0, -1.0), (1.0, 0.0), (0.0, second), (2.0, 0.0)]);
                    let exact: Vec<_> = given
                        .iter()
                        .map(|z| {
                            Complex::new(Float::with_val(bits, z.re), Float::with_val(bits, z.im))
                        })
                        .collect();
                    let mut tilted = exact.clone();
                    for line in [6, 8] {
                        let half = Float::with_val(bits, 0.5);
                        tilted[line].re =
                            (0..1500).fold(Float::with_val(bits, 1.0), |power, _| power * &half);
                    }
                    let mut values = [&exact, &tilted].map(|point| {
                        let mut out = vec![Complex::new(Float::new(bits), Float::new(bits)); 3];
                        evaluator.evaluate(point, &mut out).unwrap();
                        out.swap_remove(0)
                    });
                    assert!(values[0].re.prec() + 12 >= bits, "{name}: {values:?}");
                    for z in &mut values {
                        z.re.set_prec(bits);
                        z.im.set_prec(bits);
                    }
                    let [value, expected] = values;
                    let error = (value.re - &expected.re)
                        .to_f64()
                        .hypot((value.im - &expected.im).to_f64());
                    // The value is 0.06; twelve bits are ordinary.
                    assert!(
                        error < 0.06 * 2f64.powi(12 - bits as i32),
                        "{name}: {error:e}"
                    );
                }
            }
        }
    });
}
