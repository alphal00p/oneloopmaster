//! Reuse of one backend result for the Laurent tags of a point.
use symbolica::domains::float::Complex;

type C = Complex<f64>;

// A master exposes scalar Laurent tags, while its backend computes all three
// coefficients together. Keep four FIFO groups for tag-major SIMD callbacks:
// all lanes request one tag before requesting the next. Each tag is consumed
// once per group, including when several lanes have identical arguments.
// This avoids three backend calls per point without memoizing repeated points
// in throughput surveys. Bitwise keys preserve signed branch-axis zeros.
struct CoefficientGroup {
    arguments: [C; 11],
    values: [C; 3],
    used_tags: u8,
}

impl CoefficientGroup {
    fn new() -> Self {
        Self {
            arguments: [C::new(0., 0.); 11],
            values: [C::new(0., 0.); 3],
            used_tags: 0,
        }
    }

    fn reusable(&self, arguments: &[C], tag: usize) -> bool {
        self.used_tags != 0
            && self.used_tags & (1 << tag) == 0
            && arguments
                .iter()
                .zip(&self.arguments)
                .all(|(a, b)| a.re.to_bits() == b.re.to_bits() && a.im.to_bits() == b.im.to_bits())
    }

    fn invalidate(&mut self) {
        self.used_tags = 0;
    }
}

pub(crate) struct CoefficientGroups {
    groups: [CoefficientGroup; 4],
    oldest: usize,
}

impl CoefficientGroups {
    pub(crate) fn new() -> Self {
        Self {
            groups: core::array::from_fn(|_| CoefficientGroup::new()),
            oldest: 0,
        }
    }

    pub(crate) fn invalidate(&mut self) {
        for group in &mut self.groups {
            group.invalidate();
        }
        self.oldest = 0;
    }

    pub(crate) fn evaluate(
        &mut self,
        arguments: &[C],
        tag: usize,
        evaluate: impl FnOnce(&mut [C; 3]),
    ) -> C {
        crate::record_usage();
        for offset in 0..self.groups.len() {
            let index = (self.oldest + offset) % self.groups.len();
            let group = &mut self.groups[index];
            if group.reusable(arguments, tag) {
                group.used_tags |= 1 << tag;
                return group.values[tag];
            }
        }

        let index = self.oldest;
        self.oldest = (self.oldest + 1) % self.groups.len();
        let group = &mut self.groups[index];
        // Invalidate the evicted entry before calling the backend. If it
        // panics, this entry stays invalid and the shared mutex is poisoned;
        // no partially updated output is published. Other entries are intact.
        group.invalidate();
        let mut output = [C::new(0., 0.); 3];
        evaluate(&mut output);
        group.arguments[..arguments.len()].copy_from_slice(arguments);
        group.values = output;
        group.used_tags = 1 << tag;
        group.values[tag]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn counted_evaluate(
        group: &mut CoefficientGroups,
        arguments: &[C],
        tag: usize,
        calls: &mut usize,
    ) -> C {
        group.evaluate(arguments, tag, |output| {
            *calls += 1;
            for (index, value) in output.iter_mut().enumerate() {
                *value = C::new(*calls as f64, index as f64);
            }
        })
    }

    #[test]
    fn coefficient_groups_execute_once_per_point_in_every_tag_order() {
        let orders = [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ];
        let args = [C::new(2., 0.), C::new(1., 0.)];
        for first in orders {
            for second in orders {
                let mut group = CoefficientGroups::new();
                let mut calls = 0;
                for (point, order) in [first, second].into_iter().enumerate() {
                    for tag in order {
                        assert_eq!(
                            counted_evaluate(&mut group, &args, tag, &mut calls),
                            C::new((point + 1) as f64, tag as f64),
                            "orders={first:?}/{second:?}, point={point}, tag={tag}"
                        );
                        assert_eq!(calls, point + 1);
                    }
                }
            }
        }
    }

    #[test]
    fn coefficient_groups_repeated_tags_always_start_another_execution() {
        let args = [C::new(2., 0.), C::new(1., 0.)];
        for tag in 0..3 {
            let mut group = CoefficientGroups::new();
            let mut calls = 0;
            for expected_calls in 1..=4 {
                assert_eq!(
                    counted_evaluate(&mut group, &args, tag, &mut calls),
                    C::new(expected_calls as f64, tag as f64)
                );
                assert_eq!(calls, expected_calls);
            }
            for other_tag in (0..3).filter(|other| *other != tag) {
                assert_eq!(
                    counted_evaluate(&mut group, &args, other_tag, &mut calls),
                    C::new(1., other_tag as f64)
                );
                assert_eq!(calls, 4);
            }
        }
    }

    #[test]
    fn coefficient_groups_execute_again_for_signed_zeros_and_changed_points() {
        let args = [C::new(0., 0.); 11];
        // Exercise both component keys at every argument position, including
        // the last slot used by the largest scalar family.
        for index in 0..args.len() {
            for imaginary in [false, true] {
                let mut group = CoefficientGroups::new();
                let mut calls = 0;
                counted_evaluate(&mut group, &args, 0, &mut calls);
                let mut signed_axis = args;
                if imaginary {
                    signed_axis[index].im = -0.;
                } else {
                    signed_axis[index].re = -0.;
                }
                assert_eq!(
                    counted_evaluate(&mut group, &signed_axis, 1, &mut calls),
                    C::new(2., 1.)
                );
                assert_eq!(calls, 2);
                assert_eq!(
                    counted_evaluate(&mut group, &args, 2, &mut calls),
                    C::new(1., 2.)
                );
                assert_eq!(calls, 2);
                let mut other_point = args;
                other_point[index].re = 4.;
                assert_eq!(
                    counted_evaluate(&mut group, &other_point, 0, &mut calls),
                    C::new(3., 0.)
                );
                assert_eq!(calls, 3);
            }
        }
    }

    #[test]
    fn coefficient_groups_invalidate_explicitly_and_before_backend_failure() {
        let args = [C::new(2., 0.), C::new(1., 0.)];
        let mut group = CoefficientGroups::new();
        let mut calls = 0;
        counted_evaluate(&mut group, &args, 0, &mut calls);
        group.invalidate();
        assert_eq!(
            counted_evaluate(&mut group, &args, 1, &mut calls),
            C::new(2., 1.)
        );
        assert_eq!(calls, 2);

        // Fill the ring, leaving the previous point in the next victim slot.
        for index in 1..4 {
            let mut lane = args;
            lane[0].re += index as f64;
            counted_evaluate(&mut group, &lane, 0, &mut calls);
        }
        assert_eq!(calls, 5);

        let mut other_point = args;
        other_point[1].re = 4.;
        let failure = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            group.evaluate(&other_point, 2, |output| {
                calls += 1;
                output[0] = C::new(123., 456.);
                panic!("simulated backend failure after partial output");
            });
        }));
        assert!(failure.is_err());
        assert_eq!(calls, 6);
        assert_eq!(group.groups[0].used_tags, 0);
        assert!(group.groups[1..].iter().all(|entry| entry.used_tags == 1));
        // Tag 2 of the old point was unused: reusing it here would conceal a
        // missing invalidation on the failed transition.
        assert_eq!(
            counted_evaluate(&mut group, &args, 2, &mut calls),
            C::new(7., 2.)
        );
        assert_eq!(calls, 7);
    }

    #[test]
    fn coefficient_groups_tag_major_lanes_reuse_oldest_matching_point() {
        let orders = [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ];
        for lanes in [1, 2, 4] {
            for identical in [false, true] {
                for first in orders {
                    for second in orders {
                        let mut group = CoefficientGroups::new();
                        let mut calls = 0;
                        for (batch, order) in [first, second].into_iter().enumerate() {
                            for tag in order {
                                for lane in 0..lanes {
                                    let args = [
                                        C::new(if identical { 2. } else { 2. + lane as f64 }, 0.),
                                        C::new(1., 0.),
                                    ];
                                    assert_eq!(
                                        counted_evaluate(&mut group, &args, tag, &mut calls),
                                        C::new((batch * lanes + lane + 1) as f64, tag as f64),
                                        "lanes={lanes}, identical={identical}, orders={first:?}/{second:?}, batch={batch}, lane={lane}, tag={tag}"
                                    );
                                }
                                assert_eq!(calls, (batch + 1) * lanes);
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn coefficient_groups_evict_fifo_without_reusing_consumed_tags() {
        let mut group = CoefficientGroups::new();
        let mut calls = 0;
        for point in 0..5 {
            counted_evaluate(&mut group, &[C::new(point as f64, 0.)], 0, &mut calls);
        }
        assert_eq!(calls, 5);
        // Point zero was evicted; its missing tag must execute again.
        assert_eq!(
            counted_evaluate(&mut group, &[C::new(0., 0.)], 1, &mut calls),
            C::new(6., 1.)
        );
        assert_eq!(calls, 6);
        // Point two is still buffered and its tag remains unused.
        assert_eq!(
            counted_evaluate(&mut group, &[C::new(2., 0.)], 1, &mut calls),
            C::new(3., 1.)
        );
        assert_eq!(calls, 6);
        assert_eq!(
            counted_evaluate(&mut group, &[C::new(2., 0.)], 1, &mut calls),
            C::new(7., 1.)
        );
        assert_eq!(calls, 7);
    }

    #[test]
    fn coefficient_groups_manual_invalidation_clears_all_lanes() {
        for identical in [false, true] {
            let mut group = CoefficientGroups::new();
            let mut calls = 0;
            let args = core::array::from_fn::<_, 4, _>(|lane| {
                [C::new(if identical { 2. } else { lane as f64 }, 0.)]
            });
            for lane in &args {
                counted_evaluate(&mut group, lane, 0, &mut calls);
            }
            group.invalidate();
            assert!(group.groups.iter().all(|entry| entry.used_tags == 0));
            for (lane, arguments) in args.iter().enumerate() {
                assert_eq!(
                    counted_evaluate(&mut group, arguments, 1, &mut calls),
                    C::new((5 + lane) as f64, 1.)
                );
            }
            assert_eq!(calls, 8);
        }
    }
}
