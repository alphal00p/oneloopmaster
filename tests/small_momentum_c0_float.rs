#![cfg(feature = "generated-evaluators")]
//! Small-momentum C0 in `Float`: the general expression loses about
//! `2 log2(1/ρ)` bits at small external invariants, `ρ = Σ |s_ij| / (Re m_i² +
//! Re m_j²)`, whatever the working precision (up to `2.5 log2(1/ρ)` with one
//! massless propagator and two equal masses). On main the native `Float`
//! evaluator kept it there: C0 with two light-like legs and a third invariant
//! of 3.4e-13 against squared masses near 1e4 (`ρ ≈ 2e-17`) lost 112 bits at
//! every precision from 128 to 1024, and TIRust's 256-bit tier served rank-3
//! and rank-4 triangles on it up to 1.5e3 off (huashengshao/TIRust#65).
//!
//! For `0 < ρ ≤ 1/16` in the series' domain the evaluator now takes the
//! momentum series at 16 more bits where four orders reach its tolerance, and
//! otherwise the general expression with `3 log2(1/ρ) + 16` more bits. Against
//! the general expression at 4096 bits (`set_small_momentum(false)`, which
//! keeps at least 3,700 bits there), every point must keep all but a few bits
//! of 128, 256, 512 and 1024.
use oneloop::{NativeEvaluator, ScalarIntegral};
use symbolica::domains::float::{Complex, Float, Real, RealLike};

const REFERENCE_BITS: u32 = 4096;
/// Bits of the working precision a point may lose (rounding of the inputs and
/// of the result).
const LOST_BITS: f64 = 8.0;

type Point = [(f64, f64); 7];

fn evaluator(bits: u32, small_momentum: bool) -> NativeEvaluator<Float> {
    let mut evaluator =
        NativeEvaluator::<Float>::with_binary_precision(ScalarIntegral::C0, bits).unwrap();
    evaluator.set_handwritten_negative_kallen_c0(true);
    evaluator.set_small_momentum(small_momentum);
    evaluator
}

fn evaluate(evaluator: &mut NativeEvaluator<Float>, point: &Point) -> Complex<Float> {
    let bits = evaluator.binary_precision();
    let input: Vec<Complex<Float>> = point
        .iter()
        .map(|&(re, im)| Complex::new(Float::with_val(bits, re), Float::with_val(bits, im)))
        .collect();
    let mut output = vec![Complex::new(Float::new(bits), Float::new(bits)); 3];
    evaluator.evaluate(&input, &mut output).unwrap();
    output[0].clone()
}

/// `log2(|value − reference| / |reference|) + bits`: the bits of `bits` lost
/// (negative infinity for an exact value).
fn lost(value: &Complex<Float>, reference: &Complex<Float>, bits: u32) -> f64 {
    let re = value.re.clone() - &reference.re;
    let im = value.im.clone() - &reference.im;
    let error = (re.clone() * &re + im.clone() * &im).sqrt();
    let size = (reference.re.clone() * &reference.re + reference.im.clone() * &reference.im).sqrt();
    let ratio = error / &size;
    if ratio == Float::with_val(64, 0.0) {
        return f64::NEG_INFINITY;
    }
    let value = ratio.log().to_f64() / std::f64::consts::LN_2 + f64::from(bits);
    if value.is_nan() { f64::INFINITY } else { value }
}

/// Squared masses near 8000: distinct, equal, two equal, one massless (with
/// distinct or equal others), complex and spread over nine orders.
fn mass_sets() -> Vec<(&'static str, [(f64, f64); 3])> {
    let m = 8000.0;
    vec![
        (
            "distinct",
            [(0.9656 * m, 0.0), (1.27325 * m, 0.0), (1.083375 * m, 0.0)],
        ),
        ("equal", [(m, 0.0), (m, 0.0), (m, 0.0)]),
        ("two equal", [(m, 0.0), (m, 0.0), (2.5 * m, 0.0)]),
        ("one massless", [(0.0, 0.0), (m, 0.0), (1.7 * m, 0.0)]),
        ("massless and equal", [(0.0, 0.0), (m, 0.0), (m, 0.0)]),
        (
            "complex",
            [(m, -0.04 * m), (1.3 * m, -0.02 * m), (0.7 * m, 0.0)],
        ),
        ("spread", [(1e-6 * m, 0.0), (m, 0.0), (1e3 * m, 0.0)]),
    ]
}

/// Invariants `(p1², p2², p3²)` in units of `s`: one, two or three nonzero,
/// of either sign.
const SHAPES: [[f64; 3]; 6] = [
    [0.0, 0.0, 1.0],
    [1.0, 0.0, 0.0],
    [1.0, 0.5, -1.0 / 3.0],
    [0.0, 1.0, 1.0],
    [1.0, 1.0, 1.0],
    [-1.0, 2.0, 1.0],
];

/// The point of `masses` and `shape` at series parameter `rho`.
fn point(masses: &[(f64, f64); 3], shape: &[f64; 3], rho: f64) -> Point {
    let pairs = [(0usize, 1usize), (1, 2), (0, 2)];
    let unit: f64 = pairs
        .iter()
        .zip(shape)
        .map(|(&(i, j), &c)| c.abs() / (masses[i].0 + masses[j].0))
        .sum();
    let s = rho / unit;
    [
        (shape[0] * s, 0.0),
        (shape[1] * s, 0.0),
        (shape[2] * s, 0.0),
        masses[0],
        masses[1],
        masses[2],
        (8000.0, 0.0),
    ]
}

#[test]
fn small_momentum_c0_keeps_the_float_precision() {
    let rhos = [
        1.0 / 20.0,
        1e-2,
        1e-3,
        1e-4,
        1e-6,
        1e-8,
        1e-10,
        1e-12,
        1e-16,
        1e-20,
        1e-30,
        1e-40,
        1e-60,
    ];
    let precisions = [128u32, 256, 512, 1024];
    let mut reference_evaluator = evaluator(REFERENCE_BITS, false);
    let mut evaluators: Vec<NativeEvaluator<Float>> = precisions
        .iter()
        .map(|&bits| evaluator(bits, true))
        .collect();
    let mut worst = f64::NEG_INFINITY;
    for (name, masses) in mass_sets() {
        for shape in &SHAPES {
            for &rho in &rhos {
                let point = point(&masses, shape, rho);
                let reference = evaluate(&mut reference_evaluator, &point);
                for evaluator in &mut evaluators {
                    let bits = evaluator.binary_precision();
                    let lost = lost(&evaluate(evaluator, &point), &reference, bits);
                    worst = worst.max(lost);
                    assert!(
                        lost <= LOST_BITS,
                        "{name} masses, invariants {shape:?} at rho {rho:e}: {lost:.1} of {bits} bits lost"
                    );
                }
            }
        }
    }
    println!("worst: {worst:.1} bits lost");
}

/// TIRust's points (huashengshao/TIRust#65): two light-like legs, the third
/// invariant 3.4e-13 or 1.0e-10, heavy masses. Main lost 112 and 97 bits.
#[test]
fn light_like_legs_against_heavy_masses() {
    let points: [Point; 2] = [
        [
            (0.0, 0.0),
            (0.0, 0.0),
            (f64::from_bits(0xbd58000000000000), 0.0),
            (f64::from_bits(0x40be2d1fe456191f), 0.0),
            (f64::from_bits(0x40c3e524baa1d41b), 0.0),
            (f64::from_bits(0x40c0ede134ff4eba), 0.0),
            (f64::from_bits(0x40b93cc89cb252cf), 0.0),
        ],
        [
            (0.0, 0.0),
            (0.0, 0.0),
            (f64::from_bits(0x3ddc940000000000), 0.0),
            (f64::from_bits(0x40c29d91f4195764), 0.0),
            (f64::from_bits(0x40c245fae5813f0e), 0.0),
            (f64::from_bits(0x40c0e5911fcf8534), 0.0),
            (f64::from_bits(0x40c03d96d59b5282), 0.0),
        ],
    ];
    for point in &points {
        let reference = evaluate(&mut evaluator(REFERENCE_BITS, false), point);
        for bits in [128u32, 256, 512, 1024] {
            let lost = lost(
                &evaluate(&mut evaluator(bits, true), point),
                &reference,
                bits,
            );
            assert!(
                lost <= LOST_BITS,
                "{point:?}: {lost:.1} of {bits} bits lost"
            );
        }
    }
}

/// `point` with its propagators in the order `order`: `p1²` sits between the
/// first two masses, `p2²` between the last two, `p3²` between the first and
/// the last.
fn relabel(point: &Point, order: [usize; 3]) -> Point {
    let invariant = |i: usize, j: usize| match (i.min(j), i.max(j)) {
        (0, 1) => point[0],
        (1, 2) => point[1],
        _ => point[2],
    };
    [
        invariant(order[0], order[1]),
        invariant(order[1], order[2]),
        invariant(order[0], order[2]),
        point[3 + order[0]],
        point[3 + order[1]],
        point[3 + order[2]],
        point[6],
    ]
}

/// Where the series declines through its shell limit (three masses in one
/// cluster, at a high precision), the general expression takes every `ρ`, and
/// its loss keeps growing with `log2(1/ρ)`. With the extra precision capped
/// at twice the working precision, `C0(1.79108e-246, 0, 0; 7724.8, 10186,
/// 8667)` was exactly 0 at 512 bits, and `C0(0, 0, 2e-156; 8000, 17600,
/// 12000)` −7.8e84 at 256 bits for −4.1e-5 (review of #33).
#[test]
fn masses_where_the_series_declines_at_every_rho() {
    let clusters: [([f64; 3], f64); 2] = [
        ([7724.8, 10186.0, 8667.0], 1.79108e-246),
        ([8000.0, 12000.0, 17600.0], 2e-156),
    ];
    let orders = [
        [0usize, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let mut reference_evaluator = evaluator(REFERENCE_BITS, false);
    let mut evaluators: Vec<NativeEvaluator<Float>> = [128u32, 256, 512, 1024]
        .iter()
        .map(|&bits| evaluator(bits, true))
        .collect();
    for (masses, invariant) in clusters {
        for scale in [1e100, 1e40, 1.0, 1e-40] {
            let point: Point = [
                (invariant * scale, 0.0),
                (0.0, 0.0),
                (0.0, 0.0),
                (masses[0], 0.0),
                (masses[1], 0.0),
                (masses[2], 0.0),
                (8000.0, 0.0),
            ];
            for order in orders {
                let point = relabel(&point, order);
                let reference = evaluate(&mut reference_evaluator, &point);
                for evaluator in &mut evaluators {
                    let bits = evaluator.binary_precision();
                    let lost = lost(&evaluate(evaluator, &point), &reference, bits);
                    assert!(
                        lost <= LOST_BITS,
                        "{point:?}: {lost:.1} of {bits} bits lost"
                    );
                }
            }
        }
    }
}

/// The precision a point takes depends on the point alone: its value does not
/// change with the points evaluated before it.
#[test]
fn values_do_not_depend_on_the_order_of_evaluation() {
    let (_, masses) = mass_sets()[0];
    let points: Vec<Point> = [1e-3, 1e-8, 1e-12, 1e-40, 1e-6]
        .iter()
        .map(|&rho| point(&masses, &SHAPES[2], rho))
        .collect();
    for bits in [128u32, 256] {
        let fresh: Vec<Complex<Float>> = points
            .iter()
            .map(|p| evaluate(&mut evaluator(bits, true), p))
            .collect();
        let mut shared = evaluator(bits, true);
        for order in [[0usize, 1, 2, 3, 4], [4, 3, 2, 1, 0], [2, 0, 4, 1, 3]] {
            for &k in &order {
                let value = evaluate(&mut shared, &points[k]);
                assert!(
                    value.re == fresh[k].re && value.im == fresh[k].im,
                    "{bits} bits, point {k} after {order:?}"
                );
            }
        }
    }
}
