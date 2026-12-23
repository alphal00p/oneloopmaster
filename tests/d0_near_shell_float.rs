#![cfg(feature = "generated-evaluators")]
//! `Float` boxes and triangles with an invariant next to a mass shell.
//!
//! A massless line `i` and a massive line `k` enter through `m_k² - p_ik²`.
//! `Float` tracks precision, so that difference keeps one to three bits where
//! `p_ik²` is a last bit away from `m_k²`. In a finite box its large logarithm
//! cancels between two groups of terms that rounded it differently, and the box
//! came out wrong by up to several times its value, with a tracked precision
//! of one bit, at every working precision. The evaluators now take such points
//! at a precision raised by the bits the difference loses
//! (`src/near_shell.rs`), at the same arguments. The same holds where `p_ik²`
//! is `Re m_k²` and the line has a small width. A massless line with three such
//! partners needs one invariant moved as well, far below the last bit.
//!
//! The boxes are continuous at the shell: a last bit moves them by less than
//! `bits 2^(4 - bits)`. `KNOWN` holds values exactly on the shell from a
//! one-dimensional integral over logarithms and arctangents (tanh-sinh, without
//! a dilogarithm and without this crate). The other tests compare with this
//! crate at eight times the working precision, at the same arguments.
use oneloop::{EvaluationBackend, NativeEvaluator, PrecisionEvaluator, ScalarIntegral};
use symbolica::domains::float::{Complex, Float, Real, RealLike};

type C = Complex<Float>;

/// Squared real invariants `[p1², p2², p3², p4², s12, s23]`, the squared masses
/// and the slot of the shell leg with the massive line it belongs to.
type Known = ([f64; 6], [f64; 4], (usize, usize), [&'static str; 2]);
const KNOWN: [Known; 9] = [
    // Two adjacent massless lines.
    (
        [-9.0, -0.75, -2.25, 2.0, -3.0, -1.25],
        [0.0, 0.0, 1.0, 2.0],
        (3, 3),
        ["1.174578156755452553623212e-1", "0"],
    ),
    (
        [-12.0, -4.0, -1.0, 1.25, -0.375, -6.5],
        [0.0, 0.0, 1.25, 1.25],
        (3, 3),
        ["1.165663601901379659140476e-1", "0"],
    ),
    (
        [-10.0, -0.125, 0.5, 0.75, -2.0, -0.25],
        [0.0, 0.0, 3.0, 0.75],
        (3, 3),
        ["1.483485282935438368356751e-1", "0"],
    ),
    // One massless line: a leg, the other leg, a channel, above thresholds.
    (
        [-9.0, 2.0, -2.25, 1.5, -3.0, -1.25],
        [3.0, 2.0, 0.0, 1.0],
        (1, 1),
        ["9.213204292217277712864844e-2", "0"],
    ),
    (
        [-5.5, -0.75, 1.0, 0.25, -3.0, -4.25],
        [1.5, 2.5, 0.0, 1.0],
        (2, 3),
        ["1.353833527875513729506213e-1", "0"],
    ),
    (
        [-7.0, -1.75, -3.5, 0.5, 3.0, -6.25],
        [3.0, 2.0, 0.0, 1.25],
        (4, 0),
        ["7.594422012217801953556026e-2", "0"],
    ),
    (
        [9.0, 2.0, -2.25, 1.5, 12.0, -1.25],
        [3.0, 2.0, 0.0, 1.0],
        (1, 1),
        [
            "-1.136701313557363667462262e-1",
            "1.847524192239348722016649e-1",
        ],
    ),
    // Two opposite massless lines.
    (
        [-9.0, -0.75, -2.25, 1.5, -3.0, -1.25],
        [0.0, 2.0, 0.0, 1.5],
        (3, 3),
        ["1.274524241994588631315940e-1", "0"],
    ),
    // One massless line: a last bit off at 192 bits, a wrong branch before.
    (
        [5.15625, 12.265625, 4.34375, 17.1875, 14.796875, 11.078125],
        [4.890625, 4.390625, 0.0, 4.34375],
        (2, 3),
        ["-9.028896572657715797274609e-2", "0"],
    ),
];

const PRECISIONS: [u32; 6] = [53, 64, 86, 128, 192, 256];
/// Bits of the working precision a point may lose.
const LOST_BITS: f64 = 8.0;

fn on_stack(test: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new()
        .stack_size(128 * 1024 * 1024)
        .spawn(test)
        .unwrap()
        .join()
        .unwrap();
}

fn evaluator(family: ScalarIntegral, bits: u32) -> NativeEvaluator<Float> {
    NativeEvaluator::with_binary_precision(family, bits).unwrap()
}

fn evaluate(evaluator: &mut NativeEvaluator<Float>, point: &[C]) -> Vec<C> {
    let bits = evaluator.binary_precision();
    let mut out = vec![Complex::new(Float::new(bits), Float::new(bits)); 3];
    evaluator.evaluate(point, &mut out).unwrap();
    out
}

fn real(bits: u32, value: f64) -> C {
    Complex::new(Float::with_val(bits, value), Float::new(bits))
}

/// `value (1 + sign 2^-exponent)` at `bits`.
fn beside(bits: u32, value: f64, sign: f64, exponent: u32) -> Float {
    let value = Float::with_val(bits, value);
    let offset = value.clone() * Float::with_val(bits, sign * 2f64.powi(-(exponent as i32)));
    value + &offset
}

fn modulus(z: &C) -> Float {
    (z.re.clone() * &z.re + z.im.clone() * &z.im).sqrt()
}

/// `log2(|value - reference| / |reference|) + bits`: the bits of `bits` lost.
fn lost(value: &C, reference: &C, bits: u32) -> f64 {
    let full = |x: &Float| {
        let mut x = x.clone();
        x.set_prec(reference.re.prec().max(reference.im.prec()));
        x
    };
    let difference = Complex::new(
        full(&value.re) - &reference.re,
        full(&value.im) - &reference.im,
    );
    let ratio = modulus(&difference) / &modulus(reference);
    if ratio == Float::new(64) {
        return f64::NEG_INFINITY;
    }
    let lost = ratio.log().to_f64() / std::f64::consts::LN_2 + f64::from(bits);
    if lost.is_nan() { f64::INFINITY } else { lost }
}

/// Every labelling of the box: the invariant and mass slots of the
/// propagators in the order `order`.
fn relabelled(point: &[C], order: [usize; 4]) -> Vec<C> {
    const SLOT: [[usize; 4]; 4] = [[9, 0, 4, 3], [0, 9, 1, 5], [4, 1, 9, 2], [3, 5, 2, 9]];
    [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)]
        .iter()
        .map(|&(i, j)| SLOT[order[i]][order[j]])
        .chain(order.iter().map(|&line| 6 + line))
        .chain([10])
        .map(|slot| point[slot].clone())
        .collect()
}

fn orders() -> Vec<[usize; 4]> {
    let mut orders = Vec::new();
    for a in 0..4 {
        for b in (0..4).filter(|&b| b != a) {
            for c in (0..4).filter(|&c| c != a && c != b) {
                orders.push([a, b, c, 6 - a - b - c]);
            }
        }
    }
    orders
}

fn known_point(known: &Known, bits: u32, shell: Float) -> Vec<C> {
    let (p, m, (slot, _), _) = known;
    let mut point: Vec<C> = p.iter().chain(m).map(|&x| real(bits, x)).collect();
    point.push(real(bits, 1.0));
    point[*slot].re = shell;
    point
}

/// The point at `raised` bits: the same numbers.
fn lifted(point: &[C], raised: u32) -> Vec<C> {
    point
        .iter()
        .map(|z| {
            let mut z = z.clone();
            z.re.set_prec(raised);
            z.im.set_prec(raised);
            z
        })
        .collect()
}

/// A last bit off the shell, on both sides, and exactly on it, against values
/// that do not come from this crate. Without the raised precision the native
/// and interpreted boxes are wrong by up to several times their value.
#[test]
fn boxes_a_last_bit_off_the_shell_keep_their_value() {
    on_stack(|| {
        for known in &KNOWN {
            let mass = known.1[known.2.1];
            for bits in PRECISIONS {
                let mut evaluator = evaluator(ScalarIntegral::D0, bits);
                let parse = |text: &str| Float::parse(text, Some(256)).unwrap();
                let expected = Complex::new(parse(known.3[0]), parse(known.3[1]));
                // The reference has 25 digits, and the offset moves the box.
                let limit = 2f64
                    .powi(-76)
                    .max(f64::from(bits) * 2f64.powi(4 - bits as i32));
                for sign in [-1.0, 1.0, 0.0] {
                    let point = known_point(known, bits, beside(bits, mass, sign, bits - 1));
                    assert_eq!(point[known.2.0].re == point[6 + known.2.1].re, sign == 0.0);
                    let value = &evaluate(&mut evaluator, &point)[0];
                    let error = 2f64.powf(lost(value, &expected, bits) - f64::from(bits));
                    assert!(
                        error < limit,
                        "{known:?} at {bits} bits, sign {sign}: {value:?} is {error:e} off"
                    );
                    assert!(
                        value.re.prec() + 12 >= bits && value.re.prec() <= bits + 8,
                        "{known:?} at {bits} bits, sign {sign}: {} bits",
                        value.re.prec()
                    );
                }
            }
        }
    });
}

/// Offsets from `2^-5` to the last bit, both signs, all 24 labellings, real
/// masses and widths on the lines beside the shell line, and a width far below
/// the last bit on the shell line itself: against eight times the bits.
#[test]
fn boxes_near_a_shell_keep_the_float_precision_in_every_labelling() {
    on_stack(|| {
        let mut worst = f64::NEG_INFINITY;
        for (index, known) in KNOWN.iter().enumerate() {
            let (slot, line) = known.2;
            for bits in [64, 128, 256] {
                let mut evaluator = evaluator(ScalarIntegral::D0, bits);
                let mut reference = self::evaluator(ScalarIntegral::D0, 8 * bits);
                for (k, exponent) in [5, 20, bits / 2, bits - 8, bits - 1]
                    .into_iter()
                    .enumerate()
                {
                    for sign in [-1.0, 1.0] {
                        let shell = beside(bits, known.1[line], sign, exponent);
                        let mut point = known_point(known, bits, shell);
                        let widths = (index + k) % 3;
                        for other in (0..4).filter(|&other| known.1[other] != 0.0) {
                            let width = match (widths, other == line) {
                                (0, _) | (1, true) => continue,
                                (_, true) => 2f64.powi(-(2 * bits as i32)),
                                (_, false) => 0.0625 * known.1[other],
                            };
                            point[6 + other].im = Float::with_val(bits, -width);
                        }
                        let expected = &evaluate(&mut reference, &lifted(&point, 8 * bits))[0];
                        // All 24 labellings at 128 bits for the smaller
                        // offsets, five of them elsewhere.
                        let step = if bits == 128 && exponent >= bits / 2 {
                            1
                        } else {
                            5
                        };
                        for order in orders().into_iter().step_by(step) {
                            let point = relabelled(&point, order);
                            let value = &evaluate(&mut evaluator, &point)[0];
                            let lost = lost(value, expected, bits);
                            worst = worst.max(lost);
                            assert!(
                                lost <= LOST_BITS,
                                "{known:?} at {bits} bits, {sign} 2^-{exponent} off in {slot}, \
                                 widths {widths}, {order:?}: {lost:.1} bits lost"
                            );
                        }
                    }
                }
            }
        }
        println!("worst: {worst:.1} bits lost");
    });
}

/// The interpreted expressions take the same points at the same precision.
#[test]
fn interpreted_boxes_near_a_shell_keep_the_float_precision() {
    on_stack(|| {
        let bits = 128;
        let mut interpreted = PrecisionEvaluator::with_binary_precision_and_backend(
            ScalarIntegral::D0,
            bits,
            EvaluationBackend::Expression,
        )
        .unwrap();
        let mut reference = evaluator(ScalarIntegral::D0, 8 * bits);
        for known in &KNOWN {
            for (sign, exponent) in [(-1.0, 127), (1.0, 127), (1.0, 40)] {
                let shell = beside(bits, known.1[known.2.1], sign, exponent);
                let point = known_point(known, bits, shell);
                let expected = &evaluate(&mut reference, &lifted(&point, 8 * bits))[0];
                let mut value = vec![Complex::new(Float::new(bits), Float::new(bits)); 3];
                interpreted.evaluate(&point, &mut value).unwrap();
                let lost = lost(&value[0], expected, bits);
                assert!(
                    lost <= LOST_BITS,
                    "{known:?}, {sign} 2^-{exponent} off: {lost:.1} bits lost"
                );
            }
        }
    });
}

/// The arguments of a triangle and its legs near a shell, each with the
/// argument slot of its mass.
type Triangle = ([f64; 7], &'static [(usize, usize)]);

/// Triangles `[p1², p2², p3², m1², m2², m3², mu²]` with a massless line and a
/// leg next to the shell of its neighbour, one or two such legs: next to a
/// soft or collinear divergence the triangle grows like the logarithm of the
/// offset, whose bits are the ones that were lost.
#[test]
fn triangles_near_a_shell_keep_the_float_precision() {
    let triangles: [Triangle; 4] = [
        ([2.0, -3.5, -1.25, 0.0, 2.0, 1.5, 1.0], &[(0, 4)]),
        ([2.0, -3.5, -1.25, 0.0, 2.0, 0.0, 1.0], &[(0, 4)]),
        ([2.0, -3.5, 1.5, 0.0, 2.0, 1.5, 1.0], &[(0, 4), (2, 5)]),
        ([-0.75, 3.0, 11.0, 1.0, 0.0, 3.0, 1.0], &[(1, 5)]),
    ];
    on_stack(move || {
        for (values, shells) in triangles {
            for bits in PRECISIONS {
                let mut evaluator = evaluator(ScalarIntegral::C0, bits);
                let mut reference = self::evaluator(ScalarIntegral::C0, 8 * bits);
                for exponent in [5, 20, bits / 2, bits - 1] {
                    for sign in [-1.0, 1.0] {
                        let mut point: Vec<C> = values.iter().map(|&x| real(bits, x)).collect();
                        for &(slot, mass) in shells {
                            point[slot].re = beside(bits, values[mass], sign, exponent);
                        }
                        let expected = &evaluate(&mut reference, &lifted(&point, 8 * bits))[0];
                        let lost = lost(&evaluate(&mut evaluator, &point)[0], expected, bits);
                        assert!(
                            lost <= LOST_BITS,
                            "{values:?} at {bits} bits, {sign} 2^-{exponent} off: {lost:.1} bits lost"
                        );
                    }
                }
            }
        }
    });
}

/// A massless line with one shell met exactly and a second one nearby, next to
/// a soft divergence: the formulas lose the bits of the offset twice.
#[test]
fn boxes_near_a_soft_limit_keep_the_float_precision() {
    // The invariants, the squared masses and the slot of the leg nearby.
    let boxes: [([f64; 6], [f64; 4], usize); 4] = [
        (
            [7.34375, 13.4375, 18.25, -9.296875, 5.125, -1.890625],
            [0.0, 7.34375, 5.125, 1.171875],
            0,
        ),
        (
            [13.8125, 7.3125, -8.796875, -20.21875, 1.296875, 6.953125],
            [1.296875, 7.3125, 0.0, 1.0625],
            4,
        ),
        (
            [4.390625, 4.203125, 15.171875, 15.515625, 25.875, 9.625],
            [4.390625, 0.0, 4.203125, 3.703125],
            1,
        ),
        ([5.0, 3.0, -2.0, -3.5, -7.0, -4.0], [5.0, 0.0, 3.0, 1.5], 1),
    ];
    on_stack(move || {
        for (p, m, slot) in boxes {
            for bits in PRECISIONS {
                let mut evaluator = evaluator(ScalarIntegral::D0, bits);
                let mut reference = self::evaluator(ScalarIntegral::D0, 8 * bits);
                for exponent in [5, 20, bits / 2, bits - 13, bits - 1] {
                    for sign in [-1.0, 1.0] {
                        let mut point: Vec<C> =
                            p.iter().chain(&m).map(|&x| real(bits, x)).collect();
                        point.push(real(bits, 1.0));
                        point[slot].re = beside(bits, p[slot], sign, exponent);
                        let expected = &evaluate(&mut reference, &lifted(&point, 8 * bits))[0];
                        let lost = lost(&evaluate(&mut evaluator, &point)[0], expected, bits);
                        assert!(
                            lost <= LOST_BITS,
                            "{p:?} {m:?} at {bits} bits, {sign} 2^-{exponent} off: {lost:.1} bits lost"
                        );
                    }
                }
            }
        }
    });
}

/// `D0(1.75, -1.25, -7, 3.25, s12, -5.5; 0, m2², 2.5, m4²)` with both massive
/// neighbours of the massless line at `p² = Re m²` and `Im m² = -2^-width`
/// (`-relative Re m²` with `scaled`).
fn width_box(bits: u32, s12: Float, width: u32, scaled: bool) -> Vec<C> {
    let mut point: Vec<C> = [
        1.75, -1.25, -7.0, 3.25, 0.0, -5.5, 0.0, 1.75, 2.5, 3.25, 1.0,
    ]
    .map(|x| real(bits, x))
    .into();
    point[4].re = s12;
    let half = Float::with_val(bits, 0.5);
    let width = (0..width).fold(Float::with_val(bits, 1.0), |power, _| power * &half);
    for line in [7, 9] {
        let scale = if scaled {
            point[line].re.clone()
        } else {
            Float::with_val(bits, 1.0)
        };
        point[line].im = -(scale * &width);
        point[line].im.set_prec(bits);
    }
    point
}

/// Both routes of a D0 at `bits`.
fn routes(bits: u32) -> [PrecisionEvaluator; 2] {
    [EvaluationBackend::Native, EvaluationBackend::Expression].map(|backend| {
        PrecisionEvaluator::with_binary_precision_and_backend(ScalarIntegral::D0, bits, backend)
            .unwrap()
    })
}

fn on_route(evaluator: &mut PrecisionEvaluator, point: &[C]) -> Result<Vec<C>, String> {
    let bits = evaluator.binary_precision();
    let mut out = vec![Complex::new(Float::new(bits), Float::new(bits)); 3];
    evaluator.evaluate(point, &mut out).map(|()| out)
}

/// The bits a value reports of its larger part.
fn reported(value: &C) -> u32 {
    if value.re.norm() > value.im.norm() {
        value.re.prec()
    } else {
        value.im.prec()
    }
}

/// `p² = Re m²` exactly and a small width: the difference `m² - p²` is exact
/// and as small as the width, which may be far below the last bit of the real
/// part. Widths `2^-20` to `2^-200` on both lines, alone and with the third
/// massive line `2^-6` off its shell, which alone would set too low a
/// precision. The first values are of a two-dimensional integral computed
/// without this crate, to 12 digits.
#[test]
fn boxes_with_a_small_width_on_the_shell_keep_the_float_precision() {
    let independent = [
        (20, 0.0, [7.98087830160705e-1, 8.70846481673023e-2]),
        (40, 0.0, [1.56664802977000e0, 8.70847919469277e-2]),
        (40, 6.0, [-1.81965409922760e2, 1.22615386946080e1]),
    ];
    on_stack(move || {
        for bits in [53, 113, 256] {
            let mut routes = routes(bits);
            let mut reference = evaluator(ScalarIntegral::D0, 1024);
            for offset in [0.0, 6.0] {
                let s12 = if offset == 0.0 {
                    Float::with_val(bits, -3.0)
                } else {
                    beside(bits, 2.5, 1.0, 6)
                };
                for width in [10, 20, 40, 112, 200] {
                    let point = width_box(bits, s12.clone(), width, false);
                    let expected = &evaluate(&mut reference, &lifted(&point, 1024))[0];
                    for route in &mut routes {
                        let value = &on_route(route, &point).unwrap()[0];
                        let lost = lost(value, expected, bits);
                        let name = format!(
                            "{:?} at {bits} bits, width 2^-{width}, offset {offset}",
                            route.backend()
                        );
                        assert!(lost <= LOST_BITS, "{name}: {lost:.1} bits lost");
                        assert!(
                            f64::from(reported(value).min(bits)) <= f64::from(bits) - lost + 5.5,
                            "{name}: {} bits reported, {lost:.1} lost",
                            reported(value)
                        );
                        for (_, _, [re, im]) in independent
                            .iter()
                            .filter(|known| (known.0, known.1) == (width, offset))
                        {
                            let error = (value.re.to_f64() - re).hypot(value.im.to_f64() - im);
                            assert!(
                                error < 1e-12 * f64::hypot(*re, *im),
                                "{name}: {error:e} off"
                            );
                        }
                    }
                }
            }
        }
    });
}

/// Squared invariants, squared masses `(Re, -Im / Re)` and an independent value.
type OnThreeShells = ([f64; 6], [(f64, f64); 4], Option<[f64; 2]>);

/// A massless line with all three partners at `p² = Re m²` exactly, two or
/// three of them with a width: signs that select a sheet vanish there, and
/// without a resolution of them a few in a hundred values are wrong, at any
/// precision (the fourth box at 53 bits by `2^-14` with every bit reported, the
/// first at 156, the second and third at 128, the last at 144 bits). The values are of the same
/// independent integral, to 12 digits.
#[test]
fn boxes_with_a_line_on_three_shells_keep_the_float_precision() {
    const BOXES: [OnThreeShells; 5] = [
        (
            [
                1.59375,
                -22.4296875,
                -4.65625,
                6.1796875,
                5.171875,
                -19.4921875,
            ],
            [
                (0.0, 0.0),
                (1.59375, 0.001953125),
                (5.171875, 0.001953125),
                (6.1796875, 0.0),
            ],
            Some([-8.38334143610e-3, 21.5807564708842]),
        ),
        (
            [4.5, -8.59375, -18.4140625, 4.90625, 5.5234375, -3.8828125],
            [
                (0.0, 0.0),
                (4.5, 0.0078125),
                (5.5234375, 0.0),
                (4.90625, 0.0078125),
            ],
            Some([-9.46930879987e-3, 3.68338145881214]),
        ),
        (
            [4.3125, 2.84375, -13.046875, 5.734375, 5.1328125, -10.796875],
            [
                (0.0, 0.0),
                (4.3125, 0.000244140625),
                (5.1328125, 0.000244140625),
                (5.734375, 0.000244140625),
            ],
            Some([-1.21217131136e-2, 62.4599315184409]),
        ),
        (
            [22.4609375, -1.0, 1.421875, 7.609375, -14.8046875, 3.578125],
            [
                (7.609375, 0.0),
                (3.578125, 0.0009765625),
                (1.421875, 0.0009765625),
                (0.0, 0.0),
            ],
            None,
        ),
        // Widths of 1/16, where the precision is not raised otherwise.
        (
            [1.125, -16.03125, -18.3359375, 7.3984375, 4.375, 17.203125],
            [
                (0.0, 0.0),
                (1.125, 0.0625),
                (4.375, 0.0625),
                (7.3984375, 0.0),
            ],
            None,
        ),
    ];
    on_stack(|| {
        let points = BOXES.map(|(invariants, masses, independent)| {
            let mut point: Vec<C> = invariants.iter().map(|x| real(53, *x)).collect();
            point.extend(masses.iter().map(|(re, width)| {
                Complex::new(Float::with_val(53, *re), Float::with_val(53, -re * width))
            }));
            point.push(real(53, 1.0));
            (point, independent)
        });
        let mut reference = evaluator(ScalarIntegral::D0, 1024);
        let expected = points
            .each_ref()
            .map(|(point, _)| evaluate(&mut reference, &lifted(point, 1024))[0].clone());
        for bits in [53, 100, 128, 144, 156, 192] {
            for route in &mut routes(bits) {
                for (index, ((point, independent), expected)) in
                    points.iter().zip(&expected).enumerate()
                {
                    let value = &on_route(route, &lifted(point, bits)).unwrap()[0];
                    let lost = lost(value, expected, bits);
                    let name = format!("{:?} at {bits} bits, box {index}", route.backend());
                    assert!(lost <= LOST_BITS, "{name}: {lost:.1} bits lost");
                    if let Some([re, im]) = independent {
                        let error = (value.re.to_f64() - re).hypot(value.im.to_f64() - im);
                        assert!(
                            error < 1e-12 * f64::hypot(*re, *im),
                            "{name}: {error:e} off"
                        );
                    }
                }
            }
        }
    });
}

/// The width limit of the raised precision, `2^-2112` of the squared mass: on
/// the near side the box follows its logarithm in the width, `A + B log w`, to
/// all bits; on the far side the point is refused, and nothing is written.
#[test]
fn widths_beyond_the_limit_are_refused() {
    on_stack(|| {
        let bits = 113;
        let s12 = || Float::with_val(bits, -3.0);
        let mut native = evaluator(ScalarIntegral::D0, bits);
        let mut at = |width: u32| evaluate(&mut native, &width_box(bits, s12(), width, true));
        let (near, far) = (at(300)[0].clone(), at(700)[0].clone());
        // A + B log w through 2^-300 and 2^-700, at 2^-2100.
        let line = |a: &Float, b: &Float| {
            let step = (b.clone() - a) / &Float::with_val(bits, 400.0);
            a.clone() + step * &Float::with_val(bits, 1800.0)
        };
        let expected = Complex::new(line(&near.re, &far.re), line(&near.im, &far.im));
        for mut route in routes(bits) {
            let point = width_box(bits, s12(), 2100, true);
            let value = &on_route(&mut route, &point).unwrap()[0];
            let lost = lost(value, &expected, bits);
            assert!(lost <= LOST_BITS, "{:?}: {lost:.1} bits", route.backend());

            // A batch with one refused row leaves the output unchanged too.
            let good = width_box(bits, s12(), 40, true);
            let refused = width_box(bits, s12(), 2120, true);
            let marker = vec![real(bits, 7.0); 6];
            let mut output = marker.clone();
            let error = route
                .evaluate_batch(&[good, refused.clone()].concat(), &mut output, 2)
                .unwrap_err();
            assert!(error.contains("width"), "{error}");
            assert!(output == marker);
            assert!(on_route(&mut route, &refused).is_err());
            assert!(native.evaluate(&refused, &mut output[..3]).is_err());
            assert!(output == marker);
        }
    });
}

/// No offset and no width is the exact on-shell integral, here with its
/// infrared pole. It differs from the box with a small width only through the
/// soft region, where the third propagator is `s12 - m3²`: by the same
/// difference of the soft triangle, up to terms of the size of the width.
#[test]
fn no_offset_and_no_width_is_the_on_shell_box() {
    on_stack(|| {
        let bits = 113;
        let small = width_box(bits, Float::with_val(bits, -3.0), 100, false);
        let mut exact = small.clone();
        for line in [7, 9] {
            exact[line].im = Float::new(bits);
        }
        let triangle =
            |p: &[C]| -> Vec<C> { [0, 5, 3, 6, 7, 9, 10].map(|slot| p[slot].clone()).into() };
        let mut boxes = evaluator(ScalarIntegral::D0, bits);
        let mut triangles = evaluator(ScalarIntegral::C0, bits);
        let (d_exact, d_small) = (evaluate(&mut boxes, &exact), evaluate(&mut boxes, &small));
        let (c_exact, c_small) = (
            evaluate(&mut triangles, &triangle(&exact)),
            evaluate(&mut triangles, &triangle(&small)),
        );
        let propagator = Float::with_val(bits, -5.5);
        for order in 0..2 {
            let part = |z: &[C]| (z[order].re.clone(), z[order].im.clone());
            let ((a, b), (c, d)) = (part(&d_exact), part(&d_small));
            let ((e, f), (g, h)) = (part(&c_exact), part(&c_small));
            let difference = Complex::new(a - &c, b - &d);
            let expected = Complex::new((e - &g) / &propagator, (f - &h) / &propagator);
            assert!(modulus(&difference) > Float::with_val(bits, 1e-3));
            // The width moves the box by about 100 · 2^-100.
            let error = lost(&difference, &expected, 0);
            assert!(error < -88.0, "order {order}: 2^{error:.0}");
        }
    });
}

/// The rule of the box also holds for the triangle: one or two legs on
/// `Re m²` with a width, and a width next to a leg with a real offset.
#[test]
fn triangles_with_a_small_width_on_the_shell_keep_the_float_precision() {
    on_stack(|| {
        for bits in [53, 113, 256] {
            let mut evaluator = evaluator(ScalarIntegral::C0, bits);
            let mut reference = self::evaluator(ScalarIntegral::C0, 1024);
            for width in [20, 40, 112, 200] {
                for (offset, both) in [(None, false), (None, true), (Some(6), true)] {
                    let half = |n: i32| Float::with_val(bits, 2f64.powi(-n));
                    let mut point: Vec<C> = [2.75, -1.5, 1.25, 0.0, 2.75, 1.25, 1.0]
                        .map(|x| real(bits, x))
                        .into();
                    point[4].im = -half(width);
                    if both {
                        point[5].im = -half(width);
                    }
                    if let Some(exponent) = offset {
                        point[0].re = beside(bits, 2.75, 1.0, exponent);
                    }
                    let expected = &evaluate(&mut reference, &lifted(&point, 1024))[0];
                    let lost = lost(&evaluate(&mut evaluator, &point)[0], expected, bits);
                    assert!(
                        lost <= LOST_BITS,
                        "{bits} bits, width 2^-{width}, {offset:?} {both}: {lost:.1} bits lost"
                    );
                }
            }
        }
    });
}
