// Written for solidcorex. Apache-2.0.
//! `geom::placement_chain` against about 100 bits: every bound it states holds what the chain
//! really reaches, to the last bit. The module's own tests read the chain in `f64` and allow for
//! that rounding, so a bound short by an ulp would pass them. Here the gap asked for is 0, and the
//! chain is read again in double-double by formulas of its own.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_algo::geom::datum::Line;
use scx_algo::geom::placement_chain::{Chain, ChainError, Link, Measure, Verdict};
use scx_base::hash::Rng;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::math::{Affine, Point3, Vec3};
use scx_testkit::dd::{self, Dd};

type V = [Dd; 3];

/// Allowed to the reference, relative to the size of the chain: its own error is near `1e-29`.
const REFERENCE: f64 = 1e-26;

fn dot(a: &V, b: &V) -> Dd {
    dd::dot(a, b)
}

fn cross(a: &V, b: &V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(v: Vec3) -> V {
    let v = dd::lift(v.to_array());
    let length = dot(&v, &v).sqrt();
    v.map(|c| c / length)
}

/// The columns of the turn nearest to the columns `a`, rigid to `1e-9`: Newton's step
/// `A (3 I - AᵀA) / 2` squares the error, so three leave none.
fn nearest(mut a: [V; 3]) -> [V; 3] {
    for _ in 0..3 {
        let b = a;
        for (j, column) in a.iter_mut().enumerate() {
            let by = [0, 1, 2].map(|k| {
                let own = Dd::from(if j == k { 3.0 } else { 0.0 });
                (own - dot(&b[k], &b[j])).scale(-1)
            });
            *column = [0, 1, 2].map(|i| dot(&[b[0][i], b[1][i], b[2][i]], &by));
        }
    }
    a
}

/// The measure with the inputs at `values`.
fn truth(links: &[Link], measure: Measure, values: &[Dd]) -> Dd {
    let zero = [Dd::from(0.0); 3];
    let (mut p, is_direction) = match measure {
        Measure::Along(_) | Measure::Distance => (zero, false),
        Measure::Angle { end, .. } => (unit(end), true),
        Measure::AxisOffset { end, station, .. } => {
            let (o, d) = (
                dd::lift(end.origin.to_vec().to_array()),
                unit(end.direction.as_vec()),
            );
            ([0, 1, 2].map(|i| o[i] + d[i] * station), false)
        }
    };
    for link in links.iter().rev() {
        p = match *link {
            Link::Fixed(place) => {
                let [x, y, z] = nearest(
                    [place.x_axis(), place.y_axis(), place.z_axis()]
                        .map(|v| dd::lift(v.to_array())),
                );
                let shift = dd::lift(place.translation_part().to_array());
                [0, 1, 2].map(|i| {
                    let turned = dot(&[x[i], y[i], z[i]], &p);
                    if is_direction {
                        turned
                    } else {
                        turned + shift[i]
                    }
                })
            }
            Link::Shift { .. } if is_direction => p,
            Link::Shift { axis, input } => {
                let a = unit(axis);
                [0, 1, 2].map(|i| p[i] + a[i] * values[input])
            }
            Link::Turn { axis, input } => {
                let a = unit(axis);
                let (sin, cos) = dd::sin_cos(values[input]);
                let (across, along) = (cross(&a, &p), dot(&a, &p) * (Dd::from(1.0) - cos));
                [0, 1, 2].map(|i| p[i] * cos + across[i] * sin + a[i] * along)
            }
        };
    }
    match measure {
        Measure::Along(v) => dot(&unit(v), &p),
        Measure::Distance => dot(&p, &p).sqrt(),
        Measure::Angle { start, .. } => {
            let start = unit(start);
            let across = cross(&start, &p);
            dd::atan2(dot(&across, &across).sqrt(), dot(&start, &p))
        }
        Measure::AxisOffset { start, .. } => {
            let from = dd::lift(start.origin.to_vec().to_array());
            let from = [0, 1, 2].map(|i| p[i] - from[i]);
            let across = cross(&from, &unit(start.direction.as_vec()));
            dot(&across, &across).sqrt()
        }
    }
}

/// How far `value` is out of `[lo, hi]`; 0 or less where it is inside.
fn past(within: Ivl, value: Dd) -> f64 {
    let (below, above) = (Dd::from(within.lo) - value, value - Dd::from(within.hi));
    below.to_f64().max(above.to_f64())
}

struct Case {
    links: Vec<Link>,
    inputs: Vec<Ivl>,
    measure: Measure,
    /// The size of its numbers.
    size: f64,
}

/// The kinds of chain drawn, each in turn.
const KINDS: u64 = 7;

/// A chain in space. By `kind`: plain; metres of shift for micrometres of tolerance; turns of up to
/// two rounds each way; every tolerance to one side or none; one input for all links; a turn far
/// from 0; fixed placements that are rigid to `1e-10` only.
fn drawn(r: &mut Rng, kind: u64) -> Case {
    let size = if kind == 1 { 1e6 } else { 50.0 };
    let any = |r: &mut Rng| match r.next_u64() % 5 {
        0 => Vec3::X,
        1 => Vec3::Y,
        2 => -Vec3::Z,
        _ => Vec3::new(
            r.next_signed_unit(),
            r.next_signed_unit(),
            r.next_signed_unit() + 1.5,
        ),
    };
    let place = |r: &mut Rng| {
        Point3::new(
            size * r.next_signed_unit(),
            size * r.next_signed_unit(),
            size * r.next_signed_unit(),
        )
    };
    let count = if kind == 4 { 1 } else { 1 + r.next_u64() % 3 } as usize;
    // Which inputs are angles.
    let first = r.next_u64() as usize % 2;
    let is_angle = |i: usize| (i + first).is_multiple_of(2);
    let inputs = (0..count)
        .map(|i| {
            let half = r.next_signed_unit().abs();
            let (mid, half) = match (is_angle(i), kind) {
                (true, 2) => (6.0 * r.next_signed_unit(), 6.0 * half),
                (true, 5) => (1e7 * r.next_signed_unit(), 0.3 * half),
                (true, _) => (3.2 * r.next_signed_unit(), 0.3 * half),
                (false, 1) => (size * r.next_signed_unit(), 1e-3 * half),
                (false, _) => (size * r.next_signed_unit(), half),
            };
            match r.next_u64() % 3 {
                0 if kind == 3 => Ivl::from(mid),
                1 if kind == 3 => Ivl::new(mid, mid + half),
                2 if kind == 3 => Ivl::new(mid - half, mid),
                _ => Ivl::new(mid - half, mid + half),
            }
        })
        .collect();
    let links = (0..=r.next_u64() % 7)
        .map(|_| {
            let (axis, input) = (any(r), r.next_u64() as usize % count);
            if r.next_u64().is_multiple_of(4) {
                let turn = Affine::rotation(place(r), axis, 3.0 * r.next_signed_unit()).unwrap();
                let mut off = |v: Vec3| if kind == 6 { v + any(r) * 1e-10 } else { v };
                Link::Fixed(Affine::from_axes(
                    off(turn.x_axis()),
                    off(turn.y_axis()),
                    off(turn.z_axis()),
                    Point3::ORIGIN + turn.translation_part(),
                ))
            } else if is_angle(input) {
                Link::Turn { axis, input }
            } else {
                Link::Shift { axis, input }
            }
        })
        .collect();
    let line = |r: &mut Rng| Line::new(place(r), any(r)).unwrap();
    let measure = match r.next_u64() % 4 {
        0 => Measure::Along(any(r)),
        1 => Measure::Distance,
        2 => Measure::Angle {
            end: any(r),
            start: any(r),
        },
        _ => Measure::AxisOffset {
            end: line(r),
            station: size * r.next_signed_unit(),
            start: line(r),
        },
    };
    Case {
        links,
        inputs,
        measure,
        size,
    }
}

/// Inputs to try: every combination of the ends and the middle, and as many drawn anywhere.
fn tried(r: &mut Rng, inputs: &[Ivl]) -> Vec<Vec<f64>> {
    let mut all = vec![];
    for mut rest in 0..2 * 3_usize.pow(inputs.len() as u32) {
        let drawn = rest >= 3_usize.pow(inputs.len() as u32);
        all.push(
            inputs
                .iter()
                .map(|x| {
                    let third = rest % 3;
                    rest /= 3;
                    let t = 0.5 + 0.5 * r.next_signed_unit();
                    match (drawn, third) {
                        (true, _) => (x.lo + (x.hi - x.lo) * t).clamp(x.lo, x.hi),
                        (_, 0) => x.lo,
                        (_, 1) => x.hi,
                        _ => x.mid(),
                    }
                })
                .collect(),
        );
    }
    all
}

/// 700 chains, each with work for the first readings only and with enough: no input tried, and none
/// the search itself names, takes the result past a bound; what is said to be reached is; a verdict
/// at limits a few ulps round the bounds is true.
#[test]
fn no_bound_is_short_by_an_ulp() {
    let mut r = Rng::new(534);
    for round in 0..700 {
        let Case {
            links,
            inputs,
            measure,
            size,
        } = drawn(&mut r, round % KINDS);
        let chain = Chain::new(links.clone(), inputs.len()).unwrap();
        let slack = REFERENCE * size;
        let mut points = tried(&mut r, &inputs);
        let at = |values: &[f64]| {
            let values: Vec<Dd> = values.iter().copied().map(Dd::from).collect();
            truth(&links, measure, &values)
        };
        let reading = links.len() as u64 + 1;
        let ranges = [3, 500].map(|readings| {
            let mut budget = Budget::new(readings * reading);
            chain
                .range(measure, &inputs, 0.0, &mut budget, &Stop::new())
                .unwrap()
        });
        for reached in ranges
            .iter()
            .flat_map(|found| [&found.lowest, &found.highest])
            .filter_map(|end| end.reached.as_ref())
        {
            let off = past(reached.value, at(&reached.at));
            assert!(off <= slack, "{round}: {reached:?} is off by {off:e}");
            points.push(reached.at.clone());
        }
        let exact: Vec<Dd> = points.iter().map(|values| at(values)).collect();
        for found in &ranges {
            for (values, exact) in points.iter().zip(&exact) {
                let off = past(found.proved(), *exact);
                assert!(
                    off <= slack,
                    "{round}: {measure:?} at {values:?} is {off:e} past {found:?}"
                );
            }
        }
        let proved = ranges[1].proved();
        let near = |r: &mut Rng, x: f64| x + x.abs() * f64::EPSILON * (20.0 * r.next_signed_unit());
        let limits = Ivl::new(near(&mut r, proved.lo), near(&mut r, proved.hi));
        if limits.lo > limits.hi {
            continue;
        }
        let mut budget = Budget::new(500 * reading);
        match chain
            .verdict(measure, &inputs, limits, 0.0, &mut budget, &Stop::new())
            .unwrap()
        {
            Verdict::Within(_) => assert!(exact.iter().all(|e| past(limits, *e) <= slack)),
            Verdict::Outside(reached) => assert!(past(limits, at(&reached.at)) >= -slack),
            Verdict::Undecided(_) => {}
        }
    }
}

/// The derivatives against differences over `2^-40`, which leave out a part near `1e-22`.
#[test]
fn an_effect_holds_the_slope() {
    let mut r = Rng::new(535);
    let mut read = 0;
    for round in 0..700 {
        let case = drawn(&mut r, round % KINDS);
        let chain = Chain::new(case.links.clone(), case.inputs.len()).unwrap();
        let values: Vec<f64> = case.inputs.iter().map(|x| x.mid()).collect();
        let effects = match chain.effects(case.measure, &values) {
            Ok(effects) => effects,
            Err(e) => {
                assert_eq!(e, ChainError::NoSlope);
                continue;
            }
        };
        let exact: Vec<Dd> = values.iter().copied().map(Dd::from).collect();
        let value = truth(&case.links, case.measure, &exact);
        assert!(past(effects.value, value) <= REFERENCE * case.size);
        // Nearer to a place without a slope a difference leaves more out.
        if value.to_f64() < 0.1 && !matches!(case.measure, Measure::Along(_)) {
            continue;
        }
        for (i, effect) in effects.by_input.iter().enumerate() {
            let near = |by: f64| {
                let mut values = exact.clone();
                values[i] = values[i] + Dd::from(by);
                truth(&case.links, case.measure, &values)
            };
            let h = dd::pow2(-40);
            let slope = (near(h) - near(-h)).scale(39);
            let off = past(*effect, slope);
            assert!(
                off <= 1e-17 * case.size,
                "{round} by {i}: {off:e} past {effect:?}"
            );
            read += 1;
        }
    }
    assert!(read > 800, "{read}");
}

/// Turns about slanting axes, each with a shift: a box round a turned box is wider than it, so an
/// enclosure widens with every turn by a factor. It holds the result all the same. The widths are
/// those the module's text states.
#[test]
fn a_long_slanting_chain_is_held_loosely() {
    let mut r = Rng::new(536);
    let mut any = || {
        Vec3::new(
            r.next_signed_unit(),
            r.next_signed_unit(),
            r.next_signed_unit(),
        )
    };
    let links: Vec<Link> = (0..120)
        .map(|i| match i % 2 {
            0 => Link::Turn {
                axis: any(),
                input: 0,
            },
            _ => Link::Shift {
                axis: any(),
                input: 1,
            },
        })
        .collect();
    let width = |x: Ivl| x.hi - x.lo;
    let at = [0.7, 10.0];
    for (turns, value, effect) in [(20, 1e-10, 1e-8), (40, 1e-8, 1e-4), (60, 1e-6, 1.0)] {
        let links = &links[..2 * turns];
        let chain = Chain::new(links.to_vec(), 2).unwrap();
        let effects = chain.effects(Measure::Along(Vec3::X), &at).unwrap();
        let exact = truth(links, Measure::Along(Vec3::X), &at.map(Dd::from));
        assert!(past(effects.value, exact) <= 0.0);
        let widest = effects
            .by_input
            .iter()
            .copied()
            .map(width)
            .fold(0.0, f64::max);
        assert!(width(effects.value) < value && widest < effect);
    }
}
