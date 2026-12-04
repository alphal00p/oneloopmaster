//! The native B0, C0 and D0 kernels against values of the `native` Cargo
//! feature (GMP, MPFR), so that a build with the `wasm` feature (Malachite,
//! Astro) and a build for another target can be compared with them.
//!
//! `data/arithmetic_parity.txt` holds, for every point of [`points`] and for
//! binary64, `DoubleFloat` and `Float` at 128, 256, 512 and 1024 bits, the
//! three Laurent coefficients of `NativeEvaluator` as the `native` feature
//! returned them on x86-64 Linux: binary64 and double-double words exactly,
//! `Float` in decimal with five digits more than its working precision and
//! with the precision Symbolica tracked for it, `value@bits`. The
//! points are those of a top-quark loop in units of the squared top mass,
//! `B0(x; 1, 1)`, `C0(0, x, y; 1, 1, 1)` and `D0(0, 0, 0, b; x, y; 1, 1, 1, 1)`
//! with `b = m_H² / m_t²`: below, at and next to the threshold `x = 4`, at
//! invariants up to 1e8 and down to 1e-8 of the mass, next to the soft limit
//! `x = b` of the two-mass triangle, and a few with unequal masses or in GeV².
//!
//! The test evaluates the same rows in the build at hand. In the build that
//! wrote the reference ([`REFERENCE_BUILD`]: the `native` feature on x86-64
//! Linux with glibc) every row has to come out character for character, so
//! that a change of the native values cannot leave the reference stale.
//!
//! Every other build is held to tolerances, per coefficient and relative to
//! its modulus: 40 bits in binary64 and 92 bits in `DoubleFloat`. A `Float`
//! coefficient has to agree to the precision tracked for its larger part, in
//! the reference or in this build, whichever is lower, less
//! [`TRACKING_SLACK`] bits: two arithmetics cannot agree beyond what a
//! point's cancellations leave, and next to the soft limit the kernels keep
//! about 30 bits fewer than they work with. The precision this build tracks
//! for that part may be at most [`TRACKED_DEFICIT`] bits below the
//! reference's, so that a build which loses its precision does not lower its
//! own requirement. The differences allowed for are the platform's
//! elementary functions in binary64 and `DoubleFloat` (the kernels call `ln`,
//! `atan2` and others of the C library; another target or C library can
//! return other last bits with the same Cargo features), and in `Float` the
//! backend's rounding and the limb count of its mantissas: Astro rounds a
//! precision up to whole words, of 64 bits on a 64-bit target and of 32 bits
//! on wasm32.
//!
//! The tolerances are those of these 36 points. The agreement of a
//! coefficient is measured against the precision of its larger part, and the
//! smaller part can be the less precise one. `2^-40` above the bubble's
//! threshold both arithmetics track the imaginary part, `2^-20` of the real
//! one, at 91 of 128 bits; they agree to 128 and to 91 bits in the two
//! parts, and this measure reads 111, more than 16 below the 128 of the real
//! part. Such a point would need its parts compared one by one.
//! `cargo test --test arithmetic_parity -- --nocapture` prints, for every
//! family and carrier, the number of rows equal to the reference character
//! for character, the least agreement in bits, and for `Float` the least
//! tracked precision, the largest excess of the tracked precision over the
//! agreement and the largest deficit of this build's tracked precision.
//!
//! Regenerate the reference with the `native` feature only:
//! `ONELOOP_PARITY_REFERENCE=tests/data/arithmetic_parity.txt cargo test --release
//! --features generated-evaluators --test arithmetic_parity write_reference -- --ignored`.
#![cfg(feature = "generated-evaluators")]
use oneloop::{NativeEvaluator, NativeFloat, ScalarIntegral};
use symbolica::domains::float::{Complex, DoubleFloat, Float, FloatLike, Real};

const REFERENCE: &str = include_str!("data/arithmetic_parity.txt");
const FLOAT_BITS: [u32; 4] = [128, 256, 512, 1024];
/// Bits by which the precision tracked for a `Float` is distrusted.
const TRACKING_SLACK: u32 = 16;
/// Bits by which the precision this build tracks for the larger part of a
/// `Float` coefficient may fall short of the reference's. Astro is one bit
/// short at most on these rows.
const TRACKED_DEFICIT: u32 = 8;
/// The build that wrote the reference. Binary64 and `DoubleFloat` rows pass
/// through the C library's elementary functions, so only this target is held
/// to the stored characters.
const REFERENCE_BUILD: bool = cfg!(all(
    feature = "native",
    target_arch = "x86_64",
    target_os = "linux",
    target_env = "gnu"
));

/// Real arguments in the order of the constructors, `mu²` last.
fn points() -> Vec<(ScalarIntegral, Vec<f64>)> {
    let b = 15625.0 / 29929.0;
    let below = 4.0 - 2f64.powi(-20);
    let above = 4.0 + 2f64.powi(-30);
    let mut points = Vec::new();
    for x in [
        -1e8, -2.75, -1e-8, b, 3.5, below, 4.0, above, 12.25, 1e4, 1e8,
    ] {
        points.push((ScalarIntegral::B0, vec![x, 1.0, 1.0, 1.0]));
    }
    // GeV²: a top bubble, and unequal masses 3.7 apart.
    points.push((ScalarIntegral::B0, vec![1e6, 29929.0, 29929.0, 29929.0]));
    points.push((
        ScalarIntegral::B0,
        vec![-250000.0, 6464.16, 29929.0, 8315.18],
    ));
    for x in [-1e6, b, below, above, 37.5, 1e8] {
        points.push((ScalarIntegral::C0, vec![0.0, 0.0, x, 1.0, 1.0, 1.0, 1.0]));
    }
    for x in [
        -2.5,
        -1e-7,
        b * (1.0 + 2f64.powi(-30)),
        4.0,
        above,
        5.25,
        1e6,
    ] {
        points.push((ScalarIntegral::C0, vec![0.0, x, b, 1.0, 1.0, 1.0, 1.0]));
    }
    for (x, y) in [
        (5.25, -2.125),
        (3.5, -0.5),
        (4.0, -1.5),
        (above, -1e-3),
        (30.0, -29.25),
        (-2.125, -2.625),
        (1e4, -1e-4),
        (1e6, -1e-2),
        (1e6, -4e5),
    ] {
        let mut point = vec![0.0, 0.0, 0.0, b, x, y];
        point.extend([1.0; 5]);
        points.push((ScalarIntegral::D0, point));
    }
    let mut point = vec![0.0, 0.0, 0.0, 15625.0, 1e6, -3e5];
    point.extend([29929.0; 5]);
    points.push((ScalarIntegral::D0, point));
    points
}

fn family_name(family: ScalarIntegral) -> &'static str {
    match family {
        ScalarIntegral::B0 => "B0",
        ScalarIntegral::C0 => "C0",
        ScalarIntegral::D0 => "D0",
        _ => unreachable!("the reference holds B0, C0 and D0"),
    }
}

/// A row of the build at hand: its text in the reference's notation, its six
/// real components, exactly, at [`width`] bits, and their tracked precisions.
struct Row {
    family: &'static str,
    carrier: String,
    arguments: String,
    text: Vec<String>,
    exact: Vec<Float>,
    tracked: Vec<u32>,
}

/// Enough bits to hold a component of any carrier and to subtract two.
fn width(bits: u32) -> u32 {
    2 * bits + 64
}

fn decimal_digits(bits: u32) -> usize {
    (f64::from(bits) * std::f64::consts::LOG10_2).ceil() as usize + 5
}

fn word(hex: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(hex, 16).unwrap())
}

/// Every point of `family` in the carrier `T`.
fn family_rows<T: NativeFloat>(
    family: ScalarIntegral,
    carrier: &str,
    bits: u32,
    lift: impl Fn(f64) -> T,
    text: impl Fn(&T) -> String,
    exact: impl Fn(&T) -> Float,
    rows: &mut Vec<Row>,
) {
    let mut evaluator = NativeEvaluator::<T>::with_binary_precision(family, bits).unwrap();
    for (_, point) in points().iter().filter(|(f, _)| *f == family) {
        let input = point
            .iter()
            .map(|&x| Complex::new(lift(x), lift(0.0)))
            .collect::<Vec<_>>();
        let mut output: [Complex<T>; 3] =
            core::array::from_fn(|_| Complex::new(lift(0.0), lift(0.0)));
        evaluator
            .evaluate(&input, &mut output)
            .unwrap_or_else(|error| panic!("{} {carrier} {point:?}: {error}", family_name(family)));
        let parts = output.iter().flat_map(|z| [&z.re, &z.im]);
        rows.push(Row {
            family: family_name(family),
            carrier: carrier.to_owned(),
            arguments: point
                .iter()
                .map(|x| format!("{x:e}"))
                .collect::<Vec<_>>()
                .join(","),
            text: parts.clone().map(&text).collect(),
            exact: parts.clone().map(&exact).collect(),
            tracked: parts.map(|x| x.get_precision()).collect(),
        });
    }
}

/// The rows of this build, in the order of the reference.
fn rows() -> Vec<Row> {
    let mut rows = Vec::new();
    for family in [ScalarIntegral::B0, ScalarIntegral::C0, ScalarIntegral::D0] {
        family_rows::<f64>(
            family,
            "f64",
            53,
            |x| x,
            |x| format!("{:016x}", x.to_bits()),
            |x| Float::with_val(width(53), *x),
            &mut rows,
        );
        family_rows::<DoubleFloat>(
            family,
            "dd",
            106,
            DoubleFloat::from,
            |x| {
                let pair = x.into_inner();
                format!("{:016x}:{:016x}", pair.hi().to_bits(), pair.lo().to_bits())
            },
            |x| {
                let pair = x.into_inner();
                Float::with_val(width(106), pair.hi()) + Float::with_val(width(106), pair.lo())
            },
            &mut rows,
        );
        for bits in FLOAT_BITS {
            let digits = decimal_digits(bits);
            family_rows::<Float>(
                family,
                &format!("f{bits}"),
                bits,
                |x| Float::with_val(bits, x),
                |x| format!("{x:.digits$e}@{}", x.prec()),
                |x| {
                    let mut wide = x.clone();
                    wide.set_prec(width(bits));
                    wide
                },
                &mut rows,
            );
        }
    }
    rows
}

fn line(row: &Row) -> String {
    format!(
        "{} {} {} {}",
        row.family,
        row.carrier,
        row.arguments,
        row.text.join(" ")
    )
}

/// A component of the reference, exactly, at `bits`, and its tracked precision.
fn reference_component(carrier: &str, text: &str, bits: u32) -> (Float, u32) {
    match carrier {
        "f64" => (Float::with_val(bits, word(text)), 53),
        "dd" => {
            let (hi, lo) = text.split_once(':').unwrap();
            (
                Float::with_val(bits, word(hi)) + Float::with_val(bits, word(lo)),
                106,
            )
        }
        _ => {
            let (value, tracked) = text.split_once('@').unwrap();
            (
                Float::parse(value, Some(bits)).unwrap(),
                tracked.parse().unwrap(),
            )
        }
    }
}

/// The largest `k <= cap` with `|actual - expected| <= 2^-k scale`.
fn agreement(actual: &Float, expected: &Float, scale: &Float, cap: u32) -> u32 {
    let delta = (actual.clone() - expected).norm();
    if delta.is_fully_zero() {
        return cap;
    }
    let half = Float::with_val(expected.prec(), 0.5);
    let within = |k: u32| delta <= scale.clone() * half.pow(u64::from(k));
    let (mut low, mut high) = (0, cap);
    if !within(low) {
        return 0;
    }
    while low < high {
        let middle = low + (high - low).div_ceil(2);
        if within(middle) {
            low = middle;
        } else {
            high = middle - 1;
        }
    }
    low
}

struct Summary {
    family: &'static str,
    carrier: String,
    rows: usize,
    identical: usize,
    least: u32,
    least_row: String,
    /// The least precision tracked for the larger part of a coefficient.
    least_tracked: u32,
    /// The most by which that precision exceeds the agreement.
    excess: u32,
    /// The most by which this build tracks that part below the reference.
    deficit: u32,
}

#[test]
fn kernels_agree_with_the_native_reference() {
    let reference = REFERENCE
        .lines()
        .filter(|line| !line.starts_with('#') && !line.trim().is_empty())
        .collect::<Vec<_>>();
    let computed = rows();
    assert_eq!(
        computed.len(),
        reference.len(),
        "the reference does not hold the rows of points()"
    );
    let mut summaries: Vec<Summary> = Vec::new();
    let mut failures = Vec::new();
    for (row, reference) in computed.iter().zip(&reference) {
        let expected = reference.split_whitespace().collect::<Vec<_>>();
        assert_eq!(expected.len(), 9, "{reference}");
        // Family, carrier and the exact binary64 arguments.
        assert_eq!(
            [row.family, &row.carrier, &row.arguments],
            expected[..3],
            "row order"
        );
        let bits = match row.carrier.as_str() {
            "f64" => 53,
            "dd" => 106,
            float => float[1..].parse::<u32>().unwrap(),
        };
        let (mut least, mut least_tracked, mut excess, mut deficit) = (bits, bits, 0, 0);
        let mut short = false;
        for coefficient in 0..3 {
            let parts = [2 * coefficient, 2 * coefficient + 1];
            let expected_parts =
                parts.map(|i| reference_component(&row.carrier, expected[3 + i], width(bits)));
            let scale = expected_parts[0].0.norm() + expected_parts[1].0.norm();
            if scale.is_fully_zero() {
                // A coefficient that vanishes does so in every arithmetic.
                if parts.iter().any(|&i| !row.exact[i].is_fully_zero()) {
                    least = 0;
                    short = true;
                }
                continue;
            }
            // The precision tracked for the larger part, in either build.
            let larger = usize::from(expected_parts[0].0.norm() < expected_parts[1].0.norm());
            let tracked_here = row.tracked[parts[larger]];
            let tracked = expected_parts[larger].1.min(tracked_here).min(bits);
            deficit = deficit.max(expected_parts[larger].1.saturating_sub(tracked_here));
            let required = match row.carrier.as_str() {
                "f64" => 40,
                "dd" => 92,
                _ => tracked.saturating_sub(TRACKING_SLACK),
            };
            let agreed = parts
                .into_iter()
                .zip(&expected_parts)
                .map(|(i, (expected_part, _))| {
                    assert!(row.exact[i].is_finite(), "{}", line(row));
                    agreement(&row.exact[i], expected_part, &scale, bits)
                })
                .min()
                .unwrap();
            short |= agreed < required;
            least = least.min(agreed);
            least_tracked = least_tracked.min(tracked);
            excess = excess.max(tracked.saturating_sub(agreed));
        }
        if short {
            failures.push(format!(
                "{least} bits with {least_tracked} tracked:\n  {}\n  {reference}",
                line(row)
            ));
        }
        if deficit > TRACKED_DEFICIT {
            failures.push(format!(
                "tracks {deficit} bits fewer than the reference:\n  {}\n  {reference}",
                line(row)
            ));
        }
        let identical = row.text == expected[3..];
        if REFERENCE_BUILD && !identical {
            failures.push(format!(
                "this build wrote the reference and no longer reproduces it (if the native \
                 values or the C library changed, review the difference and regenerate with \
                 write_reference):\n  {}\n  {reference}",
                line(row)
            ));
        }
        match summaries
            .iter_mut()
            .find(|s| s.family == row.family && s.carrier == row.carrier)
        {
            Some(summary) => {
                summary.rows += 1;
                summary.identical += usize::from(identical);
                if least < summary.least {
                    summary.least = least;
                    summary.least_row = row.arguments.clone();
                }
                summary.least_tracked = summary.least_tracked.min(least_tracked);
                summary.excess = summary.excess.max(excess);
                summary.deficit = summary.deficit.max(deficit);
            }
            None => summaries.push(Summary {
                family: row.family,
                carrier: row.carrier.clone(),
                rows: 1,
                identical: usize::from(identical),
                least,
                least_row: row.arguments.clone(),
                least_tracked,
                excess,
                deficit,
            }),
        }
    }
    println!(
        "family carrier rows identical least-agreement-bits least-tracked-bits \
         largest-tracked-minus-agreement largest-tracked-deficit least-agreement-at"
    );
    for summary in &summaries {
        println!(
            "{} {} {} {} {} {} {} {} {}",
            summary.family,
            summary.carrier,
            summary.rows,
            summary.identical,
            summary.least,
            summary.least_tracked,
            summary.excess,
            summary.deficit,
            summary.least_row
        );
    }
    assert!(
        failures.is_empty(),
        "{} rows:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

/// The rows of the build at hand in the reference's notation, for a
/// comparison between two builds that is not limited to the reference's
/// digits: `ONELOOP_PARITY_ROWS=path cargo test --test arithmetic_parity
/// write_rows -- --ignored`. Without the variable the rows go to stdout.
#[test]
#[ignore = "writes the rows of this build"]
fn write_rows() {
    let text = rows().iter().map(line).collect::<Vec<_>>().join("\n") + "\n";
    match std::env::var_os("ONELOOP_PARITY_ROWS") {
        Some(path) => std::fs::write(path, text).unwrap(),
        None => print!("{text}"),
    }
}

#[cfg(feature = "native")]
#[test]
#[ignore = "rewrites the reference from the build at hand"]
fn write_reference() {
    let path = std::env::var_os("ONELOOP_PARITY_REFERENCE")
        .expect("set ONELOOP_PARITY_REFERENCE to tests/data/arithmetic_parity.txt");
    let header = "\
# family carrier arguments finite_re finite_im pole1_re pole1_im pole2_re pole2_im
# NativeEvaluator with the native Cargo feature (GMP, MPFR) on x86-64 Linux,
# written by tests/arithmetic_parity.rs (write_reference). Arguments are real
# binary64 values, mu² last. f64: the binary64 words. dd: the two words of a
# DoubleFloat, high:low. f<bits>: Float at that working precision, in decimal,
# and the precision tracked for the value, value@bits.
";
    let text = rows().iter().map(line).collect::<Vec<_>>().join("\n");
    std::fs::write(path, format!("{header}{text}\n")).unwrap();
}
