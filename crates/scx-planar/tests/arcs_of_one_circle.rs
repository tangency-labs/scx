// Written for solidcorex. Apache-2.0.
//! Two outlines whose arcs have one centre and radii that differ by less than the resolution
//! (#2705): the arcs are one, the answer is a region, and it does not depend on which outline
//! is given first.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{
    Region, RegionBooleanError, RegionOp, RegionPiece, Segment, Sense, Which, boolean_chorded,
    boolean_with_sources,
};

const CENTRE: Point2 = Point2::new(8.5, -4.5);

/// How far the radii differ: the three of #2705, its own, and nearly the resolution.
const APART: [f64; 7] = [1e-10, 5e-10, 1e-9, 1e-8, 1e-7, 1e-6, 9e-6];

/// Where the outline starts: round angles and the places seams have in practice.
const SEAMS: [f64; 6] = [0.0, FRAC_PI_2, 0.6131, 1.226, 1.9, 4.1];

fn at(r: f64, angle: f64) -> Point2 {
    Point2::new(CENTRE.x + r * cos(angle), CENTRE.y + r * sin(angle))
}

/// The arc from `from` over `sweep`, as an arc or as exact rational pieces of it.
fn arc(r: f64, from: f64, sweep: f64, spline: bool) -> Vec<Segment> {
    if !spline {
        let sense = if sweep > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        return vec![Segment::arc(
            CENTRE,
            at(r, from),
            at(r, from + sweep),
            sense,
        )];
    }
    let step = sweep / 4.0;
    (0..4)
        .map(|i| {
            let a = from + step * f64::from(i);
            let w = cos(0.5 * step);
            Segment::rational(at(r, a), at(r / w, a + 0.5 * step), at(r, a + step), w).unwrap()
        })
        .collect()
}

/// Half a ring from the angle `from` on, between the radii `inner` and `outer`.
fn half_ring(inner: f64, outer: f64, from: f64, spline: bool) -> Region {
    let mut segs = arc(outer, from, PI, spline);
    segs.push(Segment::line(at(outer, from + PI), at(inner, from + PI)));
    segs.extend(arc(inner, from + PI, -PI, spline));
    segs.push(Segment::line(at(inner, from), at(outer, from)));
    Region::new(segs, vec![], Resolution::DEFAULT).unwrap()
}

fn run(a: &Region, b: &Region, op: RegionOp) -> Vec<RegionPiece> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    boolean_with_sources(&[a], &[b], op, Resolution::DEFAULT, &mut budget, &stop).unwrap()
}

fn area(of: &[RegionPiece]) -> f64 {
    of.iter().map(|p| p.region.area()).sum()
}

/// The answer's segments, whatever the order of its regions and loops.
fn segments(of: &[RegionPiece]) -> Vec<String> {
    let mut all: Vec<String> = of
        .iter()
        .flat_map(|p| p.region.outer().segments())
        .map(|s| format!("{s:?}"))
        .collect();
    all.sort();
    all
}

/// Half a ring of radii 3 and 5, and one a quarter turn on and wider by a hair: the union is
/// three quarters of the ring (12 pi), the common part a quarter (4 pi), the rest of the first a
/// quarter. A panel less the union, its side through the ring, and the panel in common with it
/// make up the panel. Each to what a hair along the arcs can change.
#[test]
fn rings_a_hair_apart_are_one_ring() {
    for spline in [(false, false), (true, true), (false, true)] {
        for from in SEAMS {
            for d in APART.iter().flat_map(|&d| [d, -d]) {
                let a = half_ring(3.0, 5.0, from, spline.0);
                let b = half_ring(3.0 + d, 5.0 + d, from + FRAC_PI_2, spline.1);
                let near = |got: f64, want: f64, what: &str| {
                    let off = 40.0 * d.abs() + 1e-9;
                    assert!(
                        (got - want).abs() <= off,
                        "{what} {got} not {want}, {d} apart, from {from}, {spline:?}"
                    );
                };
                let union = run(&a, &b, RegionOp::Union);
                assert_eq!(union.len(), 1);
                assert!(union[0].region.holes().is_empty());
                near(area(&union), 12.0 * PI, "union");
                near(area(&run(&a, &b, RegionOp::Intersect)), 4.0 * PI, "common");
                near(area(&run(&a, &b, RegionOp::Subtract)), 4.0 * PI, "cut");

                let corners = [(-10.0, -10.0), (10.0, -10.0), (10.0, 1.5), (-10.0, 1.5)]
                    .map(|(x, y)| Point2::new(CENTRE.x + x, CENTRE.y + y));
                let sides = (0..4).map(|i| Segment::line(corners[i], corners[(i + 1) % 4]));
                let panel = Region::new(sides.collect(), vec![], Resolution::DEFAULT).unwrap();
                let joined = &union[0].region;
                let left = area(&run(&panel, joined, RegionOp::Subtract));
                let common = area(&run(&panel, joined, RegionOp::Intersect));
                assert!((left + common - 230.0).abs() <= 1e-9);
            }
        }
    }
}

/// Swapped, the two outlines give the same answer to the last bit, and each segment still names
/// the outline it came from.
#[test]
fn the_order_of_the_outlines_changes_nothing() {
    let other = |w: Which| match w {
        Which::A => Which::B,
        Which::B => Which::A,
    };
    for d in APART.iter().flat_map(|&d| [0.0, d, -d]) {
        for from in SEAMS {
            let a = half_ring(3.0, 5.0, from, false);
            let b = half_ring(3.0 + d, 5.0 + d, from + FRAC_PI_2, false);
            for op in [
                RegionOp::Union,
                RegionOp::Intersect,
                RegionOp::ExclusiveOr,
                RegionOp::Merge,
            ] {
                let (ab, ba) = (run(&a, &b, op), run(&b, &a, op));
                assert_eq!(segments(&ab), segments(&ba), "{op:?}, {d} apart");
                for (p, q) in ab.iter().zip(&ba) {
                    assert_eq!(p.left[0], q.left[1]);
                    assert_eq!(p.left[1], q.left[0]);
                    let (s, t) = (p.sources.as_ref().unwrap(), q.sources.as_ref().unwrap());
                    for (x, y) in s.outer.iter().zip(&t.outer) {
                        let mut y = y.clone();
                        for s in &mut y {
                            s.operand = other(s.operand);
                        }
                        y.sort();
                        assert_eq!(*x, y);
                    }
                }
            }
        }
    }
}

/// Two curves with the same area under them, the same ends and the same middle, that bow opposite
/// ways by less than the resolution: which one stays does not depend on the order either, for a
/// cubic and for a Bézier, and wherever each outline starts.
#[test]
fn curves_of_one_area_and_one_middle_do_not_depend_on_the_order() {
    let p = Point2::new;
    let outline = |z: f64, bezier: bool, first: usize| {
        let bottom = if bezier {
            let y = [0.0, z, 0.0, -z, 0.0];
            let of: Vec<Point2> = (0..5_u32)
                .zip(y)
                .map(|(i, y)| p(0.75 * f64::from(i), 1.0 + y))
                .collect();
            Segment::bezier(&of).unwrap()
        } else {
            Segment::cubic(p(0.0, 1.0), p(1.0, 1.0 + z), p(2.0, 1.0 - z), p(3.0, 1.0))
        };
        let mut segs = vec![
            bottom,
            Segment::line(p(3.0, 1.0), p(3.0, 2.0)),
            Segment::line(p(3.0, 2.0), p(0.0, 2.0)),
            Segment::line(p(0.0, 2.0), p(0.0, 1.0)),
        ];
        segs.rotate_left(first);
        Region::new(segs, vec![], Resolution::DEFAULT).unwrap()
    };
    // at most 8.8e-6 and 5.9e-6 apart
    for (bezier, z) in [(false, 1.0 / 65536.0), (true, 1.0 / 131_072.0)] {
        for first in 0..4 {
            let (a, b) = (outline(z, bezier, 0), outline(-z, bezier, first));
            assert_eq!(a.area().to_bits(), b.area().to_bits());
            for op in [
                RegionOp::Union,
                RegionOp::Intersect,
                RegionOp::ExclusiveOr,
                RegionOp::Merge,
            ] {
                let ask = |a: &Region, b: &Region| {
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let res = Resolution::DEFAULT;
                    boolean_with_sources(&[a], &[b], op, res, &mut budget, &stop)
                        .map(|of| segments(&of))
                };
                let (ab, ba) = (ask(&a, &b), ask(&b, &a));
                assert_eq!(ab, ba, "{op:?}, {bezier}, {first}");
                if matches!(op, RegionOp::Union | RegionOp::Intersect) {
                    assert!(ab.is_ok(), "{op:?}, {bezier}, {first}: {ab:?}");
                }
            }
        }
    }
}

/// What a union uses is enough for it, one unit less is not, and a raised stop ends it.
#[test]
fn a_union_pays_for_choosing_the_first_outline() {
    let a = half_ring(3.0, 5.0, 0.0, false);
    let b = half_ring(3.0, 5.0 + 1e-9, 1.0, false);
    let ask = |budget: &mut Budget, stop: &Stop| {
        let res = Resolution::DEFAULT;
        boolean_chorded(&[&a], &[&b], RegionOp::Union, res, budget, stop)
    };
    let mut whole = Budget::unlimited();
    ask(&mut whole, &Stop::new()).unwrap();
    let used = whole.used();
    assert!(ask(&mut Budget::new(used), &Stop::new()).is_ok());
    for short in [used - 1, 7, 0] {
        let e = ask(&mut Budget::new(short), &Stop::new()).unwrap_err();
        assert!(matches!(e, RegionBooleanError::Exhausted(_)), "{e:?}");
    }
    let stop = Stop::new();
    stop.set();
    let e = ask(&mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e, RegionBooleanError::Stopped);
}
