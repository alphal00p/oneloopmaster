//! Binary64 B0, C0 and D0 with a light propagator beside heavy ones.
//!
//! Where a light propagator meets an invariant on the shell of the other line
//! it joins, the point becomes a soft or collinear singularity as the light
//! mass goes to zero, and the integral depends on the light mass through its
//! logarithms. The binary64 kernels lost up to about `20 · 2^-53 S / |m_l|`
//! there (`S` the largest argument) on every route, although the values are
//! well conditioned in their inputs: a box with an electron line beside tops,
//! Ws or Zs and its legs on their shells up to 0.65 off. The generated code of
//! the SymJIT and expression routes also lost where a light B0 or C0 line
//! meets an invariant on its own shell, and boxes with a light line whose two
//! legs are on the shells of its neighbours lost from smaller hierarchies on.
//! Such points are now evaluated by the double-double kernels and rounded once
//! (`light_mass_regulated`, `d0_soft_light_lines` and
//! `light_mass_on_generated_routes` in `src/native/mod.rs`).
//!
//! The points are the worst of random scans with light masses from the
//! electron's to the b quark's beside tops, Ws, Zs and Higgs bosons. Boxes with
//! two electron lines opposite and all legs on the heavy shells are left out:
//! there double-double is still up to 1e-8 off. Boxes with fewer than two
//! non-zero invariants, and boxes that double-double makes exactly zero, keep
//! the binary64 kernels (`degenerate_boxes_keep_binary64`).
//!
//! References: native code in `Float` at 1024 bits on the same binary64
//! inputs, all three coefficients.
#![cfg(feature = "generated-evaluators")]
use oneloop::{EvaluationBackend, NativeEvaluator, ScalarIntegral, evaluate_with_backend};
use symbolica::domains::float::{Complex, Float, RealLike};

type C = Complex<f64>;

const BITS: u32 = 1024;

/// Squared masses, as binary64 products of MadGraph's masses.
const ME: f64 = 0.000511 * 0.000511;
const MMU: f64 = 0.10566 * 0.10566;
const MTAU: f64 = 1.777 * 1.777;
const MC: f64 = 1.27 * 1.27;
const MB: f64 = 4.7 * 4.7;
const MT: f64 = 173.0 * 173.0;
const MW: f64 = 80.419002 * 80.419002;
const MZ: f64 = 91.188 * 91.188;
const MH: f64 = 125.0 * 125.0;

fn on_stack(test: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new()
        .stack_size(128 * 1024 * 1024)
        .spawn(test)
        .unwrap()
        .join()
        .unwrap();
}

/// The worst error of the three coefficients, relative to the largest
/// reference coefficient, over every binary64 route (native code with the
/// hand-written sectors, with C0's negative-Källén kernel too, and with the
/// generated code alone; expressions; SymJIT); NaN counts as infinite.
fn binary64_error(family: ScalarIntegral, point: &[f64]) -> f64 {
    let mut precise = NativeEvaluator::<Float>::with_binary_precision(family, BITS).unwrap();
    let high: Vec<Complex<Float>> = point
        .iter()
        .map(|&x| Complex::new(Float::with_val(BITS, x), Float::new(BITS)))
        .collect();
    let mut out = vec![Complex::new(Float::new(BITS), Float::new(BITS)); 3];
    precise.evaluate(&high, &mut out).unwrap();
    let exact: Vec<C> = out
        .iter()
        .map(|z| C::new(z.re.to_f64(), z.im.to_f64()))
        .collect();
    let scale = exact.iter().map(|z| z.re.hypot(z.im)).fold(0.0, f64::max);
    let input: Vec<C> = point.iter().map(|&x| C::new(x, 0.0)).collect();
    let mut values = Vec::new();
    for (handwritten, kallen) in [(true, false), (true, true), (false, false)] {
        let mut evaluator = NativeEvaluator::<f64>::new(family).unwrap();
        evaluator.set_handwritten(handwritten);
        evaluator.set_handwritten_negative_kallen_c0(kallen);
        let mut output = vec![C::new(f64::NAN, f64::NAN); 3];
        evaluator.evaluate(&input, &mut output).unwrap();
        values.push(output);
    }
    for backend in [EvaluationBackend::Expression, EvaluationBackend::SymJit]
        .into_iter()
        .filter(|backend| backend.is_available())
    {
        let mut output = [C::new(f64::NAN, f64::NAN); 3];
        evaluate_with_backend(family, &input, &mut output, backend).unwrap();
        values.push(output.to_vec());
    }
    values
        .iter()
        .flat_map(|output| output.iter().zip(&exact))
        .map(|(value, exact)| (value.re - exact.re).hypot(value.im - exact.im) / scale)
        .fold(0.0, |worst: f64, error| {
            if error.is_nan() {
                f64::INFINITY
            } else {
                worst.max(error)
            }
        })
}

fn check(family: ScalarIntegral, points: &[(&str, Vec<f64>)]) {
    let failures: Vec<_> = points
        .iter()
        .map(|(label, point)| (label, binary64_error(family, point)))
        .filter(|(_, error)| error.is_nan() || *error > 1e-15)
        .collect();
    assert!(failures.is_empty(), "{failures:#?}");
}

/// Boxes `[p1², p2², p3², p4², s12, s23, m1², m2², m3², m4², μ²]` with an
/// electron line whose neighbours' legs are on their heavy shells, or two
/// electron lines with a massless leg between them. Binary64 was 2.4e-2 (one
/// electron line beside three tops), 2.1e-2 (two electron lines apart), 0.10
/// (beside three Ws), 8.8e-3 (three Zs), 3.3e-3 (a W, a Z and a top) and
/// 2.8e-3 (two electron lines side by side) off.
#[test]
fn boxes_with_an_electron_line() {
    on_stack(|| {
        check(
            ScalarIntegral::D0,
            &[
                (
                    "e t t t",
                    vec![
                        MT,
                        MT,
                        MT,
                        MT,
                        633240.540527698,
                        -625.1876383570382,
                        ME,
                        MT,
                        MT,
                        MT,
                        MT,
                    ],
                ),
                (
                    "e t e t",
                    vec![
                        ME,
                        MT,
                        MT,
                        ME,
                        768041.0609633035,
                        -341.2259829559952,
                        ME,
                        MT,
                        ME,
                        MT,
                        MT,
                    ],
                ),
                (
                    "e W W W",
                    vec![
                        MW,
                        MW,
                        MW,
                        MW,
                        954114.0717125299,
                        -183.82996139852835,
                        ME,
                        MW,
                        MW,
                        MW,
                        MT,
                    ],
                ),
                (
                    "e Z Z Z",
                    vec![
                        MZ,
                        MZ,
                        MZ,
                        MZ,
                        398047.9562578776,
                        -434.6269199311938,
                        ME,
                        MZ,
                        MZ,
                        MZ,
                        MT,
                    ],
                ),
                (
                    "e W Z t",
                    vec![
                        MW,
                        MZ,
                        MT,
                        MT,
                        928666.6255229708,
                        -4825.219127312421,
                        ME,
                        MW,
                        MZ,
                        MT,
                        MT,
                    ],
                ),
                (
                    "e e t t",
                    vec![
                        0.0,
                        0.0,
                        MT,
                        2709.40509044034,
                        -5033.767493258567,
                        -618433.5226042249,
                        ME,
                        ME,
                        MT,
                        MT,
                        MT,
                    ],
                ),
            ],
        );
    });
}

/// Boxes with two muon lines (3.7e-8 off in binary64) and two charm lines
/// (9.8e-9, the charm at 2.9e-6 times the largest argument).
#[test]
fn boxes_with_muon_and_charm_lines() {
    on_stack(|| {
        check(
            ScalarIntegral::D0,
            &[
                (
                    "t mu mu t",
                    vec![
                        MT,
                        MMU,
                        0.0,
                        MT,
                        4257.536240603489,
                        -205.47133496564615,
                        MT,
                        MMU,
                        MMU,
                        MT,
                        MT,
                    ],
                ),
                (
                    "c Z c H",
                    vec![
                        MZ,
                        MC,
                        MH,
                        MH,
                        556574.2149611978,
                        -498632.3916509229,
                        MC,
                        MZ,
                        MC,
                        MH,
                        MT,
                    ],
                ),
            ],
        );
    });
}

/// Boxes with a light line whose two legs are on the shells of its heavy
/// neighbours (a soft line), all legs on shell: two b quark lines beside Zs at
/// `|m_b| = 1.7e-4 S` (9.1e-10 off in binary64), one beside Zs at `1.1e-5 S`
/// (1.8e-10), two tau lines beside Ws at `1.1e-5 S` (2e-7).
#[test]
fn boxes_with_soft_light_lines() {
    on_stack(|| {
        let (s1, s2, s3) = (1.3e5, 2e6, 3e5);
        check(
            ScalarIntegral::D0,
            &[
                (
                    "b Z b Z",
                    vec![MZ, MZ, MZ, MZ, s1, -0.3 * s1, MB, MZ, MB, MZ, MT],
                ),
                (
                    "b Z Z Z",
                    vec![MZ, MZ, MZ, MZ, s2, -0.3 * s2, MB, MZ, MZ, MZ, MT],
                ),
                (
                    "tau W tau W",
                    vec![MW, MW, MW, MW, s3, -0.3 * s3, MTAU, MW, MTAU, MW, MT],
                ),
            ],
        );
    });
}

/// Triangles `[p1², p2², p3², m1², m2², m3², μ²]` with two light lines and a
/// massless or light leg between them (3.3e-4 off with electrons on the
/// expression and SymJIT routes, 1.8e-4 with muons on SymJIT), and a light
/// line next to a leg on its own shell beside a heavy one, where the generated
/// code was 2.0e-3 (electron) and 1.6e2 (muon) off and the native kernels were
/// right.
#[test]
fn triangles_with_light_lines() {
    on_stack(|| {
        check(
            ScalarIntegral::C0,
            &[
                ("e t e", vec![0.0, ME, 0.0, ME, MT, ME, MT]),
                ("Z mu mu", vec![MMU, 0.0, MMU, MZ, MMU, MMU, MT]),
                ("Z H e", vec![0.0, ME, 0.0, MZ, MH, ME, MT]),
                ("H mu t", vec![MMU, 0.0, MMU, MH, MMU, MT, MT]),
            ],
        );
    });
}

/// Bubbles `[p², m1², m2², μ²]`: an electron beside a Z on the Z's shell
/// (2.1e-10 off in binary64), and on the electron's shell beside a top, where
/// the generated code was 2.6e-5 off (and 7.2e-10 for a muon).
#[test]
fn bubbles_with_a_light_line() {
    on_stack(|| {
        check(
            ScalarIntegral::B0,
            &[
                ("Z e at the Z shell", vec![MZ, MZ, ME, MT]),
                ("e t at the electron shell", vec![ME, MT, ME, MT]),
                ("mu t at the muon shell", vec![MMU, MMU, MT, MT]),
            ],
        );
    });
}

/// Every binary64 route's three coefficients, as in [`binary64_error`].
fn route_values(family: ScalarIntegral, point: &[f64]) -> Vec<(String, Vec<C>)> {
    let input: Vec<C> = point.iter().map(|&x| C::new(x, 0.0)).collect();
    let mut values = Vec::new();
    for (handwritten, kallen) in [(true, false), (true, true), (false, false)] {
        let mut evaluator = NativeEvaluator::<f64>::new(family).unwrap();
        evaluator.set_handwritten(handwritten);
        evaluator.set_handwritten_negative_kallen_c0(kallen);
        let mut output = vec![C::new(f64::NAN, f64::NAN); 3];
        evaluator.evaluate(&input, &mut output).unwrap();
        values.push((format!("native {handwritten} {kallen}"), output));
    }
    for backend in [EvaluationBackend::Expression, EvaluationBackend::SymJit]
        .into_iter()
        .filter(|backend| backend.is_available())
    {
        let mut output = [C::new(f64::NAN, f64::NAN); 3];
        evaluate_with_backend(family, &input, &mut output, backend).unwrap();
        values.push((format!("{backend:?}"), output.to_vec()));
    }
    values
}

/// The vacuum triangle `C0(0, 0, 0; m², 0, 0)` at 1024 bits.
fn vacuum_triangle(m: f64, mu2: f64) -> Vec<Complex<Float>> {
    let mut precise =
        NativeEvaluator::<Float>::with_binary_precision(ScalarIntegral::C0, BITS).unwrap();
    let high: Vec<Complex<Float>> = [0.0, 0.0, 0.0, m, 0.0, 0.0, mu2]
        .iter()
        .map(|&x| Complex::new(Float::with_val(BITS, x), Float::new(BITS)))
        .collect();
    let mut out = vec![Complex::new(Float::new(BITS), Float::new(BITS)); 3];
    precise.evaluate(&high, &mut out).unwrap();
    out
}

/// Boxes the light-mass test leaves to the binary64 kernels, where
/// double-double is wrong (from the review of #35):
/// - a box with fewer than two non-zero invariants, here the vacuum box
///   `D0(0, 0, 0, 0, 0, 0; m_μ², 0, 0, m_H²)` at `μ² = m_Z²`, against the partial
///   fractions `[C0(0, 0, 0; m_μ², 0, 0) - C0(0, 0, 0; m_H², 0, 0)] / (m_μ² - m_H²)`
///   at 1024 bits on all three coefficients (double-double gives -0.0021166
///   for the finite part instead of -0.0832440);
/// - a double-double box that is exactly zero, here
///   `D0(m_μ², m_μ², m_t², m_t²; 0, -2.8e-7; m_τ², m_μ², m_t², m_t²)` with its
///   exactly vanishing channel, against the review's numerical Feynman
///   integral 2.48937e-8 (`Float` is not right there either).
#[test]
fn degenerate_boxes_keep_binary64() {
    on_stack(|| {
        let vacuum = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, MMU, 0.0, 0.0, MH, MZ];
        let (light, heavy) = (vacuum_triangle(MMU, MZ), vacuum_triangle(MH, MZ));
        let difference = Float::with_val(BITS, MMU) - Float::with_val(BITS, MH);
        let reference: Vec<C> = (0..3)
            .map(|k| {
                let re = (light[k].re.clone() - &heavy[k].re) / &difference;
                let im = (light[k].im.clone() - &heavy[k].im) / &difference;
                C::new(re.to_f64(), im.to_f64())
            })
            .collect();
        let scale = reference
            .iter()
            .map(|z| z.re.hypot(z.im))
            .fold(0.0, f64::max);
        for (route, values) in route_values(ScalarIntegral::D0, &vacuum) {
            let error = values
                .iter()
                .zip(&reference)
                .map(|(v, r)| (v.re - r.re).hypot(v.im - r.im) / scale)
                .fold(0.0, f64::max);
            assert!(
                error <= 1e-12,
                "vacuum box, {route}: {values:?} against {reference:?}"
            );
        }
        let zero = [MMU, MMU, MT, MT, 0.0, -2.8e-7, MTAU, MMU, MT, MT, MT];
        for (route, values) in route_values(ScalarIntegral::D0, &zero) {
            let finite = values[0].re;
            assert!(
                (finite / 2.48937e-8 - 1.0).abs() < 2e-6,
                "vanishing channel, {route}: {values:?}"
            );
        }
    });
}
