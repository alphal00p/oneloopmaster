//! Tolerance-based on-shell classification (`src/onshell.rs`): with the
//! recommended tolerances, invariants a few ulps from an infrared-singular
//! value are evaluated at that value on every numerical route; IR-finite
//! points are left unchanged. The default is the exact classification.
use oneloop::{
    EvaluationBackend, NativeTensorEvaluator, OnShellTolerance, PrecisionEvaluator, ScalarIntegral,
    TensorIntegral, onshell_tolerance, set_onshell_tolerance, snap_onshell,
    snap_onshell_with_tolerance,
};
use std::sync::Mutex;
use symbolica::domains::float::{Complex, DoubleFloat, Float, RealLike};

type C = Complex<f64>;

/// The tolerance is process wide: tests that read or change it take turns.
static TOLERANCE: Mutex<()> = Mutex::new(());

/// The recommended tolerances while held; the default (exact) again after.
struct Recommended(#[allow(dead_code)] std::sync::MutexGuard<'static, ()>);

impl Drop for Recommended {
    fn drop(&mut self) {
        set_onshell_tolerance(OnShellTolerance::EXACT).unwrap();
    }
}

fn lock() -> Recommended {
    let guard = TOLERANCE
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    set_onshell_tolerance(OnShellTolerance::RECOMMENDED).unwrap();
    Recommended(guard)
}

fn c(re: f64) -> C {
    C::new(re, 0.)
}

fn on_stack(action: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new()
        .stack_size(128 * 1024 * 1024)
        .spawn(action)
        .unwrap()
        .join()
        .unwrap();
}

/// `x` moved by `steps` ulps (negative: down).
fn ulps(x: f64, steps: i32) -> f64 {
    (0..steps.unsigned_abs()).fold(x, |y, _| {
        if steps > 0 {
            y.next_up()
        } else {
            y.next_down()
        }
    })
}

const STEPS: [i32; 6] = [-10, -2, -1, 1, 2, 10];

/// C0 with propagators (m², 0, 0): `p2` light-like between the two massless
/// lines, `p3` an on-shell massive leg next to a massless line. Its exact
/// value has a double pole.
const C0_SOFT_COLLINEAR: [f64; 7] = [-1.7601265871301415, 0., 1., 1., 0., 0., 1.];
/// Independent analytic value of that point (Feynman-parameter moments):
/// `[finite, 1/eps, 1/eps²]`, ten digits.
const C0_REFERENCE: [f64; 3] = [-0.1998112953, 0.3678369493, -0.1811511118];

/// D0 with propagators (m², 0, m², m²) and both legs of the massless line on
/// the shells of its neighbours (`p1² = p2² = m²`): soft.
const D0_SOFT: [f64; 11] = [1., 1., 0., 0., 4.7, -1.3, 1., 0., 1., 1., 1.];

fn point(values: &[f64]) -> Vec<C> {
    values.iter().copied().map(c).collect()
}

fn backends() -> Vec<EvaluationBackend> {
    [
        EvaluationBackend::Native,
        EvaluationBackend::SymJit,
        EvaluationBackend::Expression,
    ]
    .into_iter()
    .filter(|b| b.is_available())
    .collect()
}

fn eval(family: ScalarIntegral, input: &[C], backend: EvaluationBackend) -> [C; 3] {
    let mut output = [c(f64::NAN); 3];
    oneloop::evaluate_with_backend(family, input, &mut output, backend).unwrap();
    output
}

fn distance(a: &C, b: &C) -> f64 {
    (a.re - b.re).hypot(a.im - b.im)
}

fn bits(values: &[C]) -> Vec<(u64, u64)> {
    values
        .iter()
        .map(|z| (z.re.to_bits(), z.im.to_bits()))
        .collect()
}

/// Every perturbation of `slot` by `STEPS` ulps gives the exact point's
/// value bit for bit, on every backend; with the tolerance at zero at least
/// one perturbation changes the double or simple pole by more than `1e-3`
/// (the defect this guards against).
fn check_family(family: ScalarIntegral, exact: &[f64], slot: usize) {
    let _guard = lock();
    for backend in backends() {
        let reference = eval(family, &point(exact), backend);
        for steps in STEPS {
            let mut perturbed = exact.to_vec();
            perturbed[slot] = ulps(exact[slot], steps);
            let value = eval(family, &point(&perturbed), backend);
            assert_eq!(
                bits(&value),
                bits(&reference),
                "{} {backend:?} slot {slot} {steps:+} ulp: {value:?} != {reference:?}",
                family.name()
            );
        }
        let previous = set_onshell_tolerance(OnShellTolerance::EXACT).unwrap();
        let mut moved = false;
        for steps in STEPS {
            let mut perturbed = exact.to_vec();
            perturbed[slot] = ulps(exact[slot], steps);
            let value = eval(family, &point(&perturbed), backend);
            moved |= (1..3).any(|k| distance(&value[k], &reference[k]) > 1e-3);
        }
        set_onshell_tolerance(previous).unwrap();
        assert!(
            moved,
            "{} {backend:?}: exact classification no longer differs",
            family.name()
        );
    }
}

#[test]
fn c0_reproducer_snaps_at_every_ulp_offset() {
    on_stack(|| {
        check_family(ScalarIntegral::C0, &C0_SOFT_COLLINEAR, 2);
        let _guard = lock();
        let value = eval(
            ScalarIntegral::C0,
            &point(&[-1.7601265871301415, 0., 1.0000000000000002, 1., 0., 0., 1.]),
            EvaluationBackend::Native,
        );
        for (z, r) in value.iter().zip(C0_REFERENCE) {
            assert!((z.re - r).abs() < 1e-9 && z.im.abs() < 1e-9, "{value:?}");
        }
    });
}

#[test]
fn c0_mass_perturbation_snaps_too() {
    // Perturbing the mass instead of the invariant: p3² is moved onto the
    // given m0², so the value is the on-shell integral at that mass.
    on_stack(|| {
        let _guard = lock();
        for backend in backends() {
            let exact = eval(ScalarIntegral::C0, &point(&C0_SOFT_COLLINEAR), backend);
            for steps in STEPS {
                let mut perturbed = C0_SOFT_COLLINEAR;
                perturbed[3] = ulps(1., steps);
                let mut on_shell = perturbed;
                on_shell[2] = perturbed[3];
                let value = eval(ScalarIntegral::C0, &point(&perturbed), backend);
                let target = eval(ScalarIntegral::C0, &point(&on_shell), backend);
                assert_eq!(bits(&value), bits(&target), "{backend:?} {steps:+} ulp");
                for (z, e) in value.iter().zip(&exact) {
                    assert!(
                        distance(z, e) < 1e-13,
                        "{backend:?} {steps:+} ulp: {value:?}"
                    );
                }
            }
        }
    });
}

#[test]
fn c0_light_like_leg_snaps() {
    on_stack(|| {
        // p2 between the two massless lines, a few ulps of the scale from zero.
        let _guard = lock();
        for backend in backends() {
            let reference = eval(ScalarIntegral::C0, &point(&C0_SOFT_COLLINEAR), backend);
            for p2 in [
                2.220446049250313e-16,
                -2.220446049250313e-16,
                1e-15,
                -4e-15,
                1e-300,
            ] {
                let mut perturbed = C0_SOFT_COLLINEAR;
                perturbed[1] = p2;
                let value = eval(ScalarIntegral::C0, &point(&perturbed), backend);
                assert_eq!(bits(&value), bits(&reference), "{backend:?} p2²={p2:e}");
            }
        }
    });
}

#[test]
fn c0_nan_case_is_finite_without_snapping() {
    on_stack(|| {
        // The massless leg one ulp above zero returned NaN on the expression
        // route; with the exact classification every route is now finite.
        let _guard = lock();
        let previous = set_onshell_tolerance(OnShellTolerance::EXACT).unwrap();
        let mut failures = Vec::new();
        for backend in backends() {
            for p2 in [
                2.220446049250313e-16,
                4.440892098500626e-16,
                -1.1102230246251565e-16,
            ] {
                let mut input = C0_SOFT_COLLINEAR;
                input[1] = p2;
                let value = eval(ScalarIntegral::C0, &point(&input), backend);
                if !value.iter().all(|z| z.re.is_finite() && z.im.is_finite()) {
                    failures.push(format!("{backend:?} p2²={p2:e}: {value:?}"));
                }
            }
        }
        set_onshell_tolerance(previous).unwrap();
        assert!(failures.is_empty(), "{failures:#?}");
    });
}

#[test]
fn d0_soft_box_snaps_at_every_ulp_offset() {
    on_stack(|| {
        check_family(ScalarIntegral::D0, &D0_SOFT, 0);
        check_family(ScalarIntegral::D0, &D0_SOFT, 1);
    });
}

#[test]
fn db0_on_shell_snaps_at_every_ulp_offset() {
    on_stack(|| {
        check_family(ScalarIntegral::DB0, &[1., 0., 1., 1.], 0);
        check_family(ScalarIntegral::DB0, &[2.5, 2.5, 0., 1.], 0);
    });
}

#[test]
fn b0_scaleless_snaps() {
    on_stack(|| {
        let _guard = lock();
        for backend in backends() {
            let reference = eval(ScalarIntegral::B0, &point(&[0., 0., 0., 1.]), backend);
            for p in [1e-14, -1e-14, 2.220446049250313e-16, 1e-300] {
                let value = eval(ScalarIntegral::B0, &point(&[p, 0., 0., 1.]), backend);
                assert_eq!(bits(&value), bits(&reference), "{backend:?} p²={p:e}");
            }
        }
        // dB0 there is -1/p², with no finite value at zero: kept as given.
        let mut p = point(&[1e-14, 0., 0., 1.]);
        assert!(!snap_onshell(ScalarIntegral::DB0, &mut p));
        // Without snapping the same point is the (nonzero) off-shell bubble.
        let previous = set_onshell_tolerance(OnShellTolerance::EXACT).unwrap();
        let value = eval(
            ScalarIntegral::B0,
            &point(&[1e-14, 0., 0., 1.]),
            EvaluationBackend::Native,
        );
        set_onshell_tolerance(previous).unwrap();
        assert!((value[1].re - 1.).abs() < 1e-12, "{value:?}");
    });
}

#[test]
fn bubble_tensor_coefficients_snap() {
    on_stack(|| {
        let _guard = lock();
        for family in [
            TensorIntegral::B11,
            TensorIntegral::B111,
            TensorIntegral::B1111,
        ] {
            let mut evaluator = NativeTensorEvaluator::<f64>::new(family).unwrap();
            let mut reference = vec![c(f64::NAN); family.outputs()];
            evaluator
                .evaluate(&point(&[0., 0., 0., 1.]), &mut reference)
                .unwrap();
            for p in [1e-14, -2.220446049250313e-16] {
                let mut value = vec![c(f64::NAN); family.outputs()];
                evaluator
                    .evaluate(&point(&[p, 0., 0., 1.]), &mut value)
                    .unwrap();
                assert_eq!(bits(&value), bits(&reference), "{family:?} p²={p:e}");
            }
            let mut evaluator = NativeTensorEvaluator::<DoubleFloat>::new(family).unwrap();
            let dd = |x: f64| Complex::new(DoubleFloat::from(x), DoubleFloat::from(0.));
            let zero = || Complex::new(DoubleFloat::from(0.), DoubleFloat::from(0.));
            let mut reference = vec![zero(); family.outputs()];
            let mut value = vec![zero(); family.outputs()];
            evaluator
                .evaluate(&[dd(0.), dd(0.), dd(0.), dd(1.)], &mut reference)
                .unwrap();
            evaluator
                .evaluate(&[dd(1e-20), dd(0.), dd(0.), dd(1.)], &mut value)
                .unwrap();
            assert_eq!(value, reference, "{family:?} DoubleFloat");
        }
    });
}

#[test]
#[cfg(feature = "generated-evaluators")]
fn double_double_and_arbitrary_precision_snap() {
    on_stack(|| {
        let _guard = lock();
        // DoubleFloat through the native evaluator.
        let mut evaluator =
            oneloop::NativeEvaluator::<DoubleFloat>::new(ScalarIntegral::C0).unwrap();
        let dd = |x: f64| Complex::new(DoubleFloat::from(x), DoubleFloat::from(0.));
        let zero = || Complex::new(DoubleFloat::from(0.), DoubleFloat::from(0.));
        let exact: Vec<_> = C0_SOFT_COLLINEAR.iter().map(|&x| dd(x)).collect();
        let mut near = exact.clone();
        near[2] = dd(1.) + dd(1e-25);
        let (mut a, mut b) = ([zero(), zero(), zero()], [zero(), zero(), zero()]);
        evaluator.evaluate(&exact, &mut a).unwrap();
        evaluator.evaluate(&near, &mut b).unwrap();
        assert_eq!(a, b);
        // Float at 128 bits, through both arbitrary-precision routes.
        let f = |x: f64| Complex::new(Float::with_val(128, x), Float::new(128));
        let exact: Vec<_> = C0_SOFT_COLLINEAR.iter().map(|&x| f(x)).collect();
        let mut near = exact.clone();
        near[2] = Complex::new(
            Float::with_val(128, 1.) + Float::with_val(128, 2f64.powi(-100)),
            Float::new(128),
        );
        for backend in [EvaluationBackend::Native, EvaluationBackend::Expression] {
            if !backend.is_available() {
                continue;
            }
            let mut evaluator = PrecisionEvaluator::with_binary_precision_and_backend(
                ScalarIntegral::C0,
                128,
                backend,
            )
            .unwrap();
            let zero = || Complex::new(Float::new(128), Float::new(128));
            let (mut a, mut b) = ([zero(), zero(), zero()], [zero(), zero(), zero()]);
            evaluator.evaluate(&exact, &mut a).unwrap();
            evaluator.evaluate(&near, &mut b).unwrap();
            assert_eq!(a, b, "{backend:?}");
            assert!((a[2].re.to_f64() - C0_REFERENCE[2]).abs() < 1e-9, "{a:?}");
        }
    });
}

#[test]
fn batches_snap_row_by_row() {
    on_stack(|| {
        let _guard = lock();
        let generic = [-1.7601265871301415, -0.37, 0.61, 1., 0., 0.5, 1.];
        let mut near = C0_SOFT_COLLINEAR;
        near[2] = ulps(1., 1);
        let rows: Vec<C> = [generic, near, generic, C0_SOFT_COLLINEAR]
            .iter()
            .flat_map(|row| point(row))
            .collect();
        for backend in backends() {
            let mut output = vec![c(f64::NAN); 12];
            oneloop::evaluate_batch_with_backend(
                ScalarIntegral::C0,
                &rows,
                &mut output,
                4,
                backend,
            )
            .unwrap();
            assert_eq!(bits(&output[3..6]), bits(&output[9..12]), "{backend:?}");
            assert_eq!(
                bits(&output[0..3]),
                bits(&eval(ScalarIntegral::C0, &point(&generic), backend))
            );
        }
    });
}

#[test]
fn exact_classification_is_the_default() {
    // Outside `lock()` the process keeps its default.
    let _guard = TOLERANCE
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    assert_eq!(onshell_tolerance(), OnShellTolerance::EXACT);
    assert_eq!(OnShellTolerance::default(), OnShellTolerance::EXACT);
    let mut p = point(&C0_SOFT_COLLINEAR);
    p[2] = c(ulps(1., 1));
    assert!(!snap_onshell(ScalarIntegral::C0, &mut p));
    assert_eq!(p[2].re, ulps(1., 1));
}

#[test]
fn tolerance_setting() {
    let _guard = lock();
    assert_eq!(onshell_tolerance(), OnShellTolerance::RECOMMENDED);
    let custom = OnShellTolerance {
        on_shell: 1e-12,
        light_like: 1e-14,
    };
    assert_eq!(
        set_onshell_tolerance(custom).unwrap(),
        OnShellTolerance::RECOMMENDED
    );
    assert_eq!(onshell_tolerance(), custom);
    for bad in [-1e-12, f64::NAN, f64::INFINITY, 0.5] {
        for tolerance in [
            OnShellTolerance {
                on_shell: bad,
                ..custom
            },
            OnShellTolerance {
                light_like: bad,
                ..custom
            },
        ] {
            assert!(set_onshell_tolerance(tolerance).is_err(), "{tolerance:?}");
        }
    }
    assert_eq!(onshell_tolerance(), custom);
    assert!(OnShellTolerance::EXACT.is_exact() && !custom.is_exact());
    assert_eq!(
        set_onshell_tolerance(OnShellTolerance::RECOMMENDED).unwrap(),
        custom
    );
}

#[test]
fn snapping_leaves_regular_points_alone() {
    let unchanged = |family: ScalarIntegral, values: &[f64]| {
        let mut p = point(values);
        let before = bits(&p);
        assert!(
            !snap_onshell_with_tolerance(family, &mut p, OnShellTolerance::RECOMMENDED),
            "{family:?} {values:?}"
        );
        assert_eq!(bits(&p), before);
    };
    // Generic points.
    unchanged(ScalarIntegral::C0, &[-1.76, -0.37, 0.61, 1., 0., 0.5, 1.]);
    unchanged(
        ScalarIntegral::D0,
        &[0.3, -0.2, 1.1, 0.7, 4.7, -1.3, 1., 0.4, 0.9, 0.2, 1.],
    );
    // A massive leg next to a massless line, on shell to 1e-14, but its other
    // leg off shell: IR finite (a normal threshold), not moved.
    unchanged(
        ScalarIntegral::C0,
        &[1. + 1e-14, -0.7, -2.1, 1., 0., 1.3, 1.],
    );
    // B0 next to the on-shell point, and a small momentum through massive lines.
    unchanged(ScalarIntegral::B0, &[1. + 1e-14, 0., 1., 1.]);
    unchanged(ScalarIntegral::B0, &[1e-14, 1., 1., 1.]);
    unchanged(ScalarIntegral::DB0, &[1e-14, 0., 1., 1.]);
    // A light-like leg between two massive lines.
    unchanged(
        ScalarIntegral::D0,
        &[1., 1., 1e-14, 0., 4.7, -1.3, 1., 0., 1., 1., 1.],
    );
    // A width: the complex mass regulates the soft region.
    let mut p = point(&C0_SOFT_COLLINEAR);
    p[2] = c(ulps(1., 1));
    p[3] = C::new(1., -0.01);
    assert!(!snap_onshell_with_tolerance(
        ScalarIntegral::C0,
        &mut p,
        OnShellTolerance::RECOMMENDED
    ));
    // Tolerance zero changes nothing.
    let mut p = point(&C0_SOFT_COLLINEAR);
    p[2] = c(ulps(1., 1));
    assert!(!snap_onshell_with_tolerance(
        ScalarIntegral::C0,
        &mut p,
        OnShellTolerance::EXACT
    ));
}

#[test]
fn snapping_moves_singular_invariants_only() {
    // D0: the soft line's partners through a leg and through a channel.
    let mut p = point(&[
        ulps(1., 3),
        0.3,
        0.,
        0.,
        4.7,
        ulps(2., -3),
        1.,
        0.,
        1.,
        2.,
        1.,
    ]);
    assert!(snap_onshell_with_tolerance(
        ScalarIntegral::D0,
        &mut p,
        OnShellTolerance::RECOMMENDED
    ));
    assert_eq!((p[0].re, p[1].re, p[5].re), (1., 0.3, 2.));
    // The relative test is scale invariant: the reproducer at 1e12 times the
    // scale, with the same relative perturbation (absolute 2.2e-4, far
    // above an absolute 1e-9 threshold), and at 1e-12 times the scale (where
    // an absolute 1e-9 threshold would also merge genuinely distinct points).
    for scale in [1e12, 1e-12] {
        let mut p: Vec<C> = C0_SOFT_COLLINEAR
            .iter()
            .enumerate()
            .map(|(i, &x)| c(if i == 2 { ulps(scale, 1) } else { x * scale }))
            .collect();
        assert!(snap_onshell_with_tolerance(
            ScalarIntegral::C0,
            &mut p,
            OnShellTolerance::RECOMMENDED
        ));
        assert_eq!(p[2].re, scale);
        // A genuinely off-shell point (1e-6 relative) is kept at any scale.
        let mut q = p.clone();
        q[2] = c(scale * (1. + 1e-6));
        assert!(!snap_onshell_with_tolerance(
            ScalarIntegral::C0,
            &mut q,
            OnShellTolerance::RECOMMENDED
        ));
    }
    // The global-tolerance helper agrees with the explicit one.
    let _guard = lock();
    let mut p = point(&C0_SOFT_COLLINEAR);
    p[2] = c(ulps(1., -2));
    assert!(snap_onshell(ScalarIntegral::C0, &mut p));
    assert_eq!(p[2].re, 1.);
}

#[test]
fn light_like_tolerance_keeps_small_invariants() {
    on_stack(|| {
        // A light-like leg between the two massless lines, deliberately small
        // but far above rounding (5e-12 of the scale): the recommended light-like
        // tolerance (1e-13) keeps it, the on-shell one does not apply.
        let _guard = lock();
        let scale = 1.7601265871301415;
        let mut small = C0_SOFT_COLLINEAR;
        small[1] = 5e-12 * scale;
        let mut p = point(&small);
        assert!(!snap_onshell_with_tolerance(
            ScalarIntegral::C0,
            &mut p,
            OnShellTolerance::RECOMMENDED
        ));
        let wide = OnShellTolerance {
            on_shell: 1e-10,
            light_like: 1e-10,
        };
        assert!(snap_onshell_with_tolerance(
            ScalarIntegral::C0,
            &mut p,
            wide
        ));
        assert_eq!(p[1].re, 0.);
        for backend in backends() {
            let value = eval(ScalarIntegral::C0, &point(&small), backend);
            let previous = set_onshell_tolerance(OnShellTolerance::EXACT).unwrap();
            let exact = eval(ScalarIntegral::C0, &point(&small), backend);
            set_onshell_tolerance(previous).unwrap();
            assert_eq!(bits(&value), bits(&exact), "{backend:?}");
        }
    });
}

#[test]
fn tolerances_apply_to_their_own_targets() {
    // The reproducer's leg one ulp from its mass moves with the on-shell
    // tolerance only; a light-like leg one ulp from zero with the light-like
    // tolerance only.
    let on_shell_only = OnShellTolerance {
        on_shell: 1e-10,
        light_like: 0.,
    };
    let light_like_only = OnShellTolerance {
        on_shell: 0.,
        light_like: 1e-13,
    };
    let mut massive = C0_SOFT_COLLINEAR;
    massive[2] = ulps(1., 1);
    let mut light = C0_SOFT_COLLINEAR;
    light[1] = 2.220446049250313e-16;
    for (values, moves, keeps) in [
        (massive, on_shell_only, light_like_only),
        (light, light_like_only, on_shell_only),
    ] {
        let mut p = point(&values);
        assert!(!snap_onshell_with_tolerance(
            ScalarIntegral::C0,
            &mut p,
            keeps
        ));
        assert!(snap_onshell_with_tolerance(
            ScalarIntegral::C0,
            &mut p,
            moves
        ));
        assert_eq!(bits(&p), bits(&point(&C0_SOFT_COLLINEAR)));
    }
}

#[test]
fn singular_target_falls_back_to_the_given_point() {
    on_stack(|| {
        // p2² one ulp below m3², next to a massless line: the rule moves it,
        // but the moved box (p1² = p3² = s23 = 0 between massless lines) has
        // no finite coefficients. Every route then evaluates the point as
        // given, which stays finite.
        let _guard = lock();
        let given = [
            0.,
            24.793992696159453,
            0.,
            4.4395373645701115,
            -1.2111683846229997,
            0.,
            0.,
            0.,
            24.793992696159457,
            0.,
            1.,
        ];
        let mut moved = point(&given);
        assert!(snap_onshell(ScalarIntegral::D0, &mut moved));
        for backend in backends() {
            let value = eval(ScalarIntegral::D0, &point(&given), backend);
            assert!(
                value.iter().all(|z| z.re.is_finite() && z.im.is_finite()),
                "{backend:?} {value:?}"
            );
            let previous = set_onshell_tolerance(OnShellTolerance::EXACT).unwrap();
            let exact = eval(ScalarIntegral::D0, &point(&given), backend);
            set_onshell_tolerance(previous).unwrap();
            assert_eq!(bits(&value), bits(&exact), "{backend:?}");
            let mut batch = vec![c(f64::NAN); 3];
            oneloop::evaluate_batch_with_backend(
                ScalarIntegral::D0,
                &point(&given),
                &mut batch,
                1,
                backend,
            )
            .unwrap();
            assert_eq!(bits(&batch), bits(&exact), "{backend:?} batch");
        }
    });
}
