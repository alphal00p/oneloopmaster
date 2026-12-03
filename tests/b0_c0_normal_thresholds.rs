//! Binary64 B0 and C0 next to the two-particle threshold of two massive
//! propagators.
//!
//! The kernels take the square root of the Källén function, formed in
//! binary64, or the masses' square roots (the r-functions of
//! `k = (m_i + m_j - p) / (√m_i √m_j)`, squared masses, with `√(k² - 4)`). Next
//! to a threshold `p = (√m_i + √m_j)²` binary64 lost about `2^-53 |a| / √|λ|`
//! (`a = m_i + m_j - p`, `λ = a² - 4 m_i m_j`) on every route, and about
//! `2^-53 a² / |λ|` where a massless propagator of a triangle joins two legs on
//! the shell of their massive neighbours (the Coulomb singularity of the finite
//! part). Such points are now evaluated by the double-double kernels and
//! rounded once (`b0_next_to_threshold` and `c0_next_to_threshold` in
//! `src/native/mod.rs`), with the window of D0 (`tests/d0_normal_thresholds.rs`).
//!
//! References: native code in `Float` at 256 bits on the same binary64 inputs.
#![cfg(feature = "generated-evaluators")]
use oneloop::{EvaluationBackend, NativeEvaluator, ScalarIntegral, evaluate_with_backend};
use symbolica::domains::float::{Complex, Float, RealLike};

type C = Complex<f64>;

const BITS: u32 = 256;

/// Squared masses, as binary64 products of MadGraph's masses.
const MT: f64 = 173.0 * 173.0;
const MW: f64 = 80.419002 * 80.419002;
const MZ: f64 = 91.188 * 91.188;
const MB: f64 = 4.7 * 4.7;

fn on_stack(test: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new()
        .stack_size(128 * 1024 * 1024)
        .spawn(test)
        .unwrap()
        .join()
        .unwrap();
}

/// The worst relative error of the finite part over every binary64 route
/// (native code with the hand-written sectors, with C0's negative-Källén
/// kernel too, and with the generated code alone; expressions; SymJIT), per
/// point.
fn binary64_errors(family: ScalarIntegral, points: &[Vec<f64>]) -> Vec<(f64, Vec<f64>)> {
    let mut precise = NativeEvaluator::<Float>::with_binary_precision(family, BITS).unwrap();
    let mut native = [(true, false), (true, true), (false, false)].map(|(handwritten, kallen)| {
        let mut evaluator = NativeEvaluator::<f64>::new(family).unwrap();
        evaluator.set_handwritten(handwritten);
        evaluator.set_handwritten_negative_kallen_c0(kallen);
        evaluator
    });
    points
        .iter()
        .map(|point| {
            let high: Vec<Complex<Float>> = point
                .iter()
                .map(|&x| Complex::new(Float::with_val(BITS, x), Float::new(BITS)))
                .collect();
            let mut out = vec![Complex::new(Float::new(BITS), Float::new(BITS)); 3];
            precise.evaluate(&high, &mut out).unwrap();
            let exact = C::new(out[0].re.to_f64(), out[0].im.to_f64());
            let input: Vec<C> = point.iter().map(|&x| C::new(x, 0.0)).collect();
            let mut values: Vec<C> = native
                .iter_mut()
                .map(|evaluator| {
                    let mut output = vec![C::new(f64::NAN, f64::NAN); 3];
                    evaluator.evaluate(&input, &mut output).unwrap();
                    output[0]
                })
                .collect();
            for backend in [EvaluationBackend::Expression, EvaluationBackend::SymJit]
                .into_iter()
                .filter(|backend| backend.is_available())
            {
                let mut output = [C::new(f64::NAN, f64::NAN); 3];
                evaluate_with_backend(family, &input, &mut output, backend).unwrap();
                values.push(output[0]);
            }
            let worst = values
                .iter()
                .map(|value| {
                    (value.re - exact.re).hypot(value.im - exact.im) / exact.re.hypot(exact.im)
                })
                .fold(0.0, |worst: f64, error| {
                    if error.is_nan() {
                        f64::INFINITY
                    } else {
                        worst.max(error)
                    }
                });
            (worst, point.clone())
        })
        .collect()
}

fn check(family: ScalarIntegral, points: &[Vec<f64>], tolerance: f64) {
    let failures: Vec<_> = binary64_errors(family, points)
        .into_iter()
        .filter(|(error, _)| error.is_nan() || *error > tolerance)
        .collect();
    assert!(failures.is_empty(), "{failures:#?}");
}

/// `point` with the invariant `slot` at `(1 + r)` times its value, for
/// r = ±1e-15, ±1e-12, ±1e-9, ±1e-6, and the point itself unless `away`.
fn neighbourhood(point: &[f64], slot: usize, away: bool) -> Vec<Vec<f64>> {
    let mut points = if away { vec![] } else { vec![point.to_vec()] };
    for r in [1e-15, 1e-12, 1e-9, 1e-6] {
        for sign in [1.0, -1.0] {
            let mut moved = point.to_vec();
            moved[slot] = point[slot] * (1.0 + sign * r);
            points.push(moved);
        }
    }
    points
}

/// The threshold `(√m_i + √m_j)²` in binary64.
fn threshold(mi: f64, mj: f64) -> f64 {
    (mi.sqrt() + mj.sqrt()).powi(2)
}

/// Bubbles at and next to their threshold: binary64 was up to 3.2e-8 off at
/// the threshold of a W and a b quark, 1.2e-8 at a top and a Z's, and 4e-9
/// one part in 1e15 from a top pair's (`p² = 4 m_t²` itself is exact there).
/// Now within 1e-15.
#[test]
fn bubbles_at_their_threshold_in_binary64() {
    on_stack(|| {
        let mut points = Vec::new();
        for (m1, m2) in [(MT, MT), (MW, MW), (MT, MW), (MW, MB), (MB, MB), (MT, MZ)] {
            points.extend(neighbourhood(
                &[threshold(m1, m2), m1, m2, m1.max(m2)],
                0,
                false,
            ));
        }
        check(ScalarIntegral::B0, &points, 1e-15);
    });
}

/// A top-quark triangle with the leg between its W and b propagators at their
/// threshold, `C0(m_t², (m_W + m_b)², m_t²; m_t², m_W², m_b²)`: binary64 was
/// 2.9e-7 off on every route at the threshold, 1.8e-7 one part in 1e15 from
/// it, 4e-9 at 1e-12 and 1e-10 at 1e-9. Now within 1e-15.
#[test]
fn top_triangle_at_the_w_b_threshold_in_binary64() {
    on_stack(|| {
        let point = [MT, threshold(MW, MB), MT, MT, MW, MB, MT];
        check(ScalarIntegral::C0, &neighbourhood(&point, 1, false), 1e-15);
    });
}

/// Equal-mass pairs at their threshold `4 m²`, beside a third mass: tops
/// with a W, Ws with a Z, and b quarks with a Z (spacelike and timelike other
/// legs). Binary64 was up to 6.1e-9 off at the threshold and next to it. Now
/// within 1e-15.
#[test]
fn equal_mass_pairs_at_their_threshold_in_binary64() {
    on_stack(|| {
        let mut points = Vec::new();
        for (m, third) in [(MT, MW), (MW, MZ), (MB, MZ)] {
            let scale = m.max(third);
            for (x, y) in [(-0.3, 1.7), (2.9, -4.1), (1.0, 1.0)] {
                let point = [4.0 * m, x * scale, y * scale, m, m, third, scale];
                points.extend(neighbourhood(&point, 0, false));
            }
        }
        check(ScalarIntegral::C0, &points, 1e-15);
    });
}

/// A massless propagator between two legs on the shell of their massive
/// neighbours, with the third leg next to the threshold of those masses:
/// `C0(4 m² (1 + r), m², m²; m², m², 0)`, the Coulomb singularity of the
/// finite part. Binary64 was up to 3.6e-2 off one part in 1e15 from the
/// threshold, 3.1e-5 at 1e-12 and 3e-11 at 1e-6 (about `2^-53 a² / |λ|`). Now
/// within 1e-15. The threshold itself keeps the binary64 kernels
/// (`coulomb_triangles_exactly_at_their_threshold_keep_binary64`).
#[test]
fn coulomb_triangles_next_to_their_threshold_in_binary64() {
    on_stack(|| {
        let mut points = Vec::new();
        for m in [MT, MW] {
            points.extend(neighbourhood(&[4.0 * m, m, m, m, m, 0.0, m], 0, true));
        }
        check(ScalarIntegral::C0, &points, 1e-15);
    });
}

/// A Coulomb triangle exactly at its threshold, `C0(4 m², m², m²; m², m², 0)`
/// with `4 m²` exact in binary64, in its three labellings: the binary64
/// kernels decide (`native::c0_coulomb_at_threshold`). The `DoubleFloat`
/// kernels take `√(k² - 4)` of a rounding error there instead of zero, and for
/// these masses are finite and wrong: 1.5e35 times the finite part off for
/// 172.5 and 9.3e33 for 4.7, the pole off too. With them every binary64 route
/// was that far off; the expression route is within 1e-15 of 1024 bits again,
/// as on 870387c. The native and SymJIT routes are not right there, as on
/// 870387c, and are not checked. (173 and 80.419002 do not show the problem:
/// `DoubleFloat` is not finite for them.)
#[test]
fn coulomb_triangles_exactly_at_their_threshold_keep_binary64() {
    on_stack(|| {
        let family = ScalarIntegral::C0;
        let bits = 1024;
        let mut precise = NativeEvaluator::<Float>::with_binary_precision(family, bits).unwrap();
        let mut failures = Vec::new();
        for mass in [172.5f64, 4.7] {
            let m = mass * mass;
            for point in [
                [4.0 * m, m, m, m, m, 0.0, m],
                [m, 4.0 * m, m, 0.0, m, m, m],
                [m, m, 4.0 * m, m, 0.0, m, m],
            ] {
                let high: Vec<Complex<Float>> = point
                    .iter()
                    .map(|&x| Complex::new(Float::with_val(bits, x), Float::new(bits)))
                    .collect();
                let mut exact = vec![Complex::new(Float::new(bits), Float::new(bits)); 3];
                precise.evaluate(&high, &mut exact).unwrap();
                let exact: Vec<C> = exact
                    .iter()
                    .map(|z| C::new(z.re.to_f64(), z.im.to_f64()))
                    .collect();
                let input: Vec<C> = point.iter().map(|&x| C::new(x, 0.0)).collect();
                let mut output = [C::new(f64::NAN, f64::NAN); 3];
                evaluate_with_backend(family, &input, &mut output, EvaluationBackend::Expression)
                    .unwrap();
                let scale = exact.iter().map(|z| z.re.hypot(z.im)).fold(0.0, f64::max);
                let error = output
                    .iter()
                    .zip(&exact)
                    .map(|(value, exact)| (value.re - exact.re).hypot(value.im - exact.im) / scale)
                    .fold(0.0, |worst: f64, error| {
                        if error.is_nan() {
                            f64::INFINITY
                        } else {
                            worst.max(error)
                        }
                    });
                if error > 1e-15 {
                    failures.push((mass, point, error, output));
                }
            }
        }
        assert!(failures.is_empty(), "{failures:#?}");
    });
}

/// Pseudo-thresholds are not singular on the physical sheet: equal masses
/// next to a vanishing leg keep the binary64 kernels and stay within 1e-13.
#[test]
fn equal_masses_at_a_vanishing_leg_in_binary64() {
    on_stack(|| {
        let point = [1e-9 * MT, -0.3 * MT, 1.7 * MT, MT, MT, MW, MT];
        let mut points = neighbourhood(&point, 0, false);
        points.push(vec![0.0, -0.3 * MT, 1.7 * MT, MT, MT, MW, MT]);
        check(ScalarIntegral::C0, &points, 1e-13);
    });
}
