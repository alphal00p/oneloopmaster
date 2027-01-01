//! Four equal real masses at invariants far above the squared mass.
//!
//! Outside the contour box's timelike configurations such a box sums
//! dilogarithms at the roots of `a x² - b x + c` (OneLOop's boxf4 or its chart,
//! which all boxes here take). One root is smaller than the other by up to a
//! factor of order `(s/m²)²`, and lost that factor at every precision when it
//! was formed as `(b ∓ sqrt(b² - 4ac))/(2a)`. It now comes from Vieta's product
//! (`triangle::conditioned_negative_quadratic_roots`).
//!
//! In binary64 the boxes with one leg off shell take the double-double kernels
//! as soon as an invariant exceeds `2^16 m²` (`native::light_mass_regulated`).
//! They were off by up to 3e-11 below that and, through double-double, by up to
//! 5e-5 at `1e15 m²`. The boxes with four legs off shell stay in binary64 and
//! were off by up to 5e-10.
#![cfg(feature = "generated-evaluators")]
use oneloop::{EvaluationBackend, NativeEvaluator, PrecisionEvaluator, ScalarIntegral};
use symbolica::domains::float::{Complex, DoubleFloat, Float, RealLike};

type F = Complex<Float>;

const BITS: u32 = 400;

/// The routes with the bound on their error, in units of `2^-53` or `2^-106` of
/// the value.
const ROUTES: [(&str, f64); 3] = [
    ("binary64", 200.),
    ("DoubleFloat", 200.),
    ("expression at 106 bits", 1000.),
];

/// `s`, `t` and the four legs. One spacelike leg, or four of about `2e-4 s`.
const ONE_LEG: [[f64; 6]; 4] = [
    [1., -0.3712345, -0.2212347, 0., 0., 0.],
    [-0.6123451, 0.8512343, -0.1523457, 0., 0., 0.],
    [-0.4312349, -0.5123453, -1., 0., 0., 0.],
    [-0.9123457, -0.2512341, -0.0312343, 0., 0., 0.],
];
#[rustfmt::skip]
const FOUR_LEGS: [[f64; 6]; 4] = [
    [1., -0.3712345, -1.2341234e-4, -2.3456789e-4, 1.1234321e-4, 2.8765432e-4],
    [-0.6123451, 0.8512343, -2.1234567e-4, 1.4567891e-4, -1.7654321e-4, 2.4681357e-4],
    [-0.4312349, -0.5123453, -1.3579123e-4, -2.6543217e-4, -1.8765431e-4, -2.2345671e-4],
    [-0.9123457, -0.2512341, 1.6543219e-4, -1.9876543e-4, 2.7531246e-4, -1.1357924e-4],
];

/// `[p1..p4, s12, s23, m1..m4, mu²]` in units of `m² = mu² = 1`, with the legs
/// in their four cyclic places: one leg for `s` from 10² to 10¹⁵, four legs up
/// to 10¹⁰.
fn rows() -> Vec<[f64; 11]> {
    let mut rows = Vec::new();
    for (sets, exponents) in [(ONE_LEG, 2..=15), (FOUR_LEGS, 2..=10)] {
        for exponent in exponents {
            // Not round numbers: every invariant uses its 53 bits.
            let size = 10f64.powi(exponent) * 1.2345678901234567;
            for [s, t, legs @ ..] in sets {
                for place in 0..4 {
                    let mut args = [0., 0., 0., 0., s * size, t * size, 1., 1., 1., 1., 1.];
                    for (i, leg) in legs.into_iter().enumerate() {
                        args[(i + place) % 4] = leg * size;
                    }
                    rows.push(args);
                }
            }
        }
    }
    rows
}

fn float(bits: u32, x: f64) -> F {
    Complex::new(Float::with_val(bits, x), Float::new(bits))
}

/// |value - reference|/|reference| in units of `2^-bits`.
fn units(value: F, reference: &F, bits: i32) -> f64 {
    let norm = |z: &F| z.re.to_f64().hypot(z.im.to_f64());
    let difference = Complex::new(value.re - &reference.re, value.im - &reference.im);
    norm(&difference) / norm(reference) * 2f64.powi(bits)
}

fn check() {
    let expression = |bits| {
        PrecisionEvaluator::with_binary_precision_and_backend(
            ScalarIntegral::D0,
            bits,
            EvaluationBackend::Expression,
        )
        .unwrap()
    };
    let (mut precise, mut narrow) = (expression(BITS), expression(106));
    let mut double = NativeEvaluator::<f64>::new(ScalarIntegral::D0).unwrap();
    let mut wide = NativeEvaluator::<DoubleFloat>::new(ScalarIntegral::D0).unwrap();
    let mut worst = [0f64; 3];
    let mut failures = Vec::new();
    for args in rows() {
        let mut reference = [(); 3].map(|_| float(BITS, 0.));
        precise
            .evaluate(&args.map(|x| float(BITS, x)), &mut reference)
            .unwrap();

        let mut output = [Complex::new(f64::NAN, f64::NAN); 3];
        double
            .evaluate(&args.map(|x| Complex::new(x, 0.)), &mut output)
            .unwrap();
        let exact = |x: f64| Float::with_val(BITS, x);
        let binary64 = Complex::new(exact(output[0].re), exact(output[0].im));

        let mut output = [Complex::new(DoubleFloat::from(0.), DoubleFloat::from(0.)); 3];
        wide.evaluate(
            &args.map(|x| Complex::new(DoubleFloat::from(x), DoubleFloat::from(0.))),
            &mut output,
        )
        .unwrap();
        let exact = |x: DoubleFloat| {
            let x = x.into_inner();
            Float::with_val(BITS, x.hi()) + Float::with_val(BITS, x.lo())
        };
        let double_double = Complex::new(exact(output[0].re), exact(output[0].im));

        let mut output = [(); 3].map(|_| float(106, 0.));
        narrow
            .evaluate(&args.map(|x| float(106, x)), &mut output)
            .unwrap();
        let [interpreted, ..] = output;

        for (k, (value, bits)) in [(binary64, 53), (double_double, 106), (interpreted, 106)]
            .into_iter()
            .enumerate()
        {
            let (route, bound) = ROUTES[k];
            let error = units(value, &reference[0], bits);
            worst[k] = worst[k].max(error);
            if error.is_nan() || error > bound {
                failures.push(format!("{route}: {error:.1e} units at {args:?}"));
            }
        }
    }
    eprintln!("largest errors in units of the last place: {worst:.1?}");
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn equal_mass_boxes_keep_their_digits_far_above_the_mass() {
    std::thread::Builder::new()
        .stack_size(256 * 1024 * 1024)
        .spawn(check)
        .unwrap()
        .join()
        .unwrap();
}
