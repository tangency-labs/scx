// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use crate::boolean::RegionBooleanError;
use crate::{Region, Segment};

const ZONE: f64 = 1e-5;

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn dist(a: Point2, b: Point2) -> f64 {
    fmath::hypot(a.x - b.x, a.y - b.y)
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Resolution::DEFAULT).unwrap()
}

fn read(r: &Region) -> Region {
    r.arcs_within(ZONE, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// The upper half of a disc of 10 about the origin over a box 10 high, the round through
/// `joints` about `centres`.
fn half_round(centres: &[Point2], joints: &[Point2]) -> Vec<Segment> {
    let (a, b) = (pt(10.0, 0.0), pt(-10.0, 0.0));
    let mut at = vec![a];
    at.extend_from_slice(joints);
    at.push(b);
    let mut out: Vec<Segment> = centres
        .iter()
        .zip(at.windows(2))
        .map(|(c, w)| Segment::arc(*c, w[0], w[1], Sense::Forward))
        .collect();
    let through = [b, pt(-10.0, -10.0), pt(10.0, -10.0), a];
    out.extend(through.windows(2).map(|w| Segment::line(w[0], w[1])));
    out
}

/// The centre and the ends of each arc of the outer loop.
fn arcs(r: &Region) -> Vec<(Point2, [Point2; 2])> {
    let of = |s: &Segment| match *s {
        Segment::Arc {
            centre, start, end, ..
        } => Some((centre, [start, end])),
        _ => None,
    };
    r.outer().segments().iter().filter_map(of).collect()
}

/// A joint out along or across the round, and a centre out, by nearly the resolution: the
/// arcs are of one circle then, which the sides touch where they end, no side turned and every
/// point within the resolution of where it was, from each start of the outline.
#[test]
fn a_round_in_pieces_is_of_one_circle() {
    let o = pt(0.0, 0.0);
    for e in [5e-10, 1e-6, 4.2e-6, 8.4e-6, 9.999e-6] {
        for e in [e, -e] {
            for (centres, top) in [
                ([o, o], pt(0.0, 10.0 + e)),
                ([o, o], pt(e, 10.0)),
                ([o, o], pt(0.7 * e, 10.0 + 0.7 * e)),
                ([pt(0.0, 0.9 * e), o], pt(0.0, 10.0)),
                ([o, pt(0.5 * e, 0.0)], pt(0.0, 10.0)),
            ] {
                let drawn = half_round(&centres, &[top]);
                for start in 0..drawn.len() {
                    let mut drawn = drawn.clone();
                    drawn.rotate_left(start);
                    let was = region(drawn, Vec::new());
                    let now = read(&was);
                    let what = format!("{e} {centres:?} {top:?} from {start}");
                    let [(c, a), (d, b)] = arcs(&now)[..] else {
                        panic!("{what}");
                    };
                    assert_eq!(c, d, "{what}");
                    let r = dist(c, a[0]);
                    for p in [a[1], b[0], b[1]] {
                        // a joint moved along its arc is off by no more than is left alone
                        assert!(
                            (dist(c, p) - r).abs() < 1.1 * ZONE * ZONE / r,
                            "{what}: {p:?}"
                        );
                    }
                    for (s, t) in was.outer().segments().iter().zip(now.outer().segments()) {
                        if matches!(s, Segment::Line { .. }) {
                            let ((u, v), (p, q)) = ((s.start(), s.end()), (t.start(), t.end()));
                            assert!(
                                u.x == v.x && p.x == u.x && q.x == u.x
                                    || u.y == v.y && p == u && q == v,
                                "{what}: {t:?}"
                            );
                            for joint in [p, q].iter().filter(|p| p.y.abs() < 1.0) {
                                assert!((joint.y - c.y).abs() < 1e-14, "{what}: {t:?}");
                            }
                        }
                        for k in 0..=8 {
                            let k = f64::from(k) / 8.0;
                            let far = dist(s.point_at(k), t.point_at(k));
                            assert!(far <= 1.5 * ZONE, "{what}: {far}");
                        }
                    }
                    // the lines end where the arcs do
                    let segs = now.outer().segments();
                    for (s, t) in segs.iter().zip(segs.iter().cycle().skip(1)) {
                        assert_eq!(s.end(), t.start(), "{what}");
                    }
                }
            }
        }
    }
}

/// No joint moves by more than the zone, however far from the origin: a round in four pieces
/// whose middle joint is out by a little less is moved, by a little more it stays whole.
#[test]
fn no_joint_moves_further_than_the_zone_far_out() {
    for (x, y) in [
        (0.0, 0.0),
        (10_000.0, 0.0),
        (9_000_000.0, 0.0),
        (9_000_000.0, -9_000_000.0),
    ] {
        for (e, moves) in [
            (9.98e-6, true),
            (9.99e-6, true),
            (1e-5, false),
            (1.000_01e-5, false),
            (1.001e-5, false),
            (1.01e-5, false),
        ] {
            // what the coordinates can't hold is another drawing
            if y != 0.0 && e == 1.000_01e-5 {
                continue;
            }
            let c = pt(x, y);
            let s = (10.0 + 0.5 * e) * core::f64::consts::FRAC_1_SQRT_2;
            let at = [[10.0, 0.0], [s, s], [0.0, 10.0 + e], [-s, s], [-10.0, 0.0]]
                .map(|[u, v]| pt(x + u, y + v));
            let mut drawn: Vec<Segment> = at
                .windows(2)
                .map(|w| Segment::arc(c, w[0], w[1], Sense::Forward))
                .collect();
            drawn.push(Segment::line(at[4], at[0]));
            for start in 0..drawn.len() {
                let mut drawn = drawn.clone();
                drawn.rotate_left(start);
                let was = region(drawn, Vec::new());
                let now = read(&was);
                let what = format!("({x}, {y}), {e} from {start}");
                assert_eq!(now != was, moves, "{what}");
                for (s, t) in was.outer().segments().iter().zip(now.outer().segments()) {
                    for (p, q) in [(s.start(), t.start()), (s.end(), t.end())] {
                        assert!(dist(p, q) <= ZONE, "{what}: {p:?} to {q:?}");
                    }
                }
            }
        }
    }
}

/// An outline drawn exactly stays as it is to the last digit, far from the origin too, and so does
/// one whose arcs are further than the resolution from one circle.
#[test]
fn what_is_exact_or_further_out_stays() {
    // the second centre moved along its arc's bisector, which leaves its ends on the circle and
    // moves its middle
    let o = pt(0.0, 0.0);
    for out in [0.0, 1e-4, -1e-4] {
        let centres = [o, pt(out, -out)];
        let was = region(half_round(&centres, &[pt(0.0, 10.0)]), Vec::new());
        assert_eq!(read(&was), was, "{out}");
    }
    let turned = |t: f64| {
        pt(
            10_000.0 + 10.0 * fmath::cos(t),
            10_000.0 + 10.0 * fmath::sin(t),
        )
    };
    let c = pt(10_000.0, 10_000.0);
    let sides = (0..3).map(|k| {
        let at = |k: i32| turned(0.3 + 2.0 * PI * f64::from(k % 3) / 3.0);
        Segment::arc(c, at(k), at(k + 1), Sense::Forward)
    });
    let was = region(sides.collect(), Vec::new());
    assert_eq!(read(&was), was);
    // arcs that turn opposite ways are no circle
    let wave = vec![
        Segment::arc(pt(5.0, 0.0), pt(10.0, 0.0), pt(5.0, 5.0), Sense::Forward),
        Segment::arc(pt(5.0, 10.0), pt(5.0, 5.0), pt(0.0, 10.0), Sense::Reversed),
        Segment::line(pt(0.0, 10.0), pt(0.0, 0.0)),
        Segment::line(pt(0.0, 0.0), pt(10.0, 0.0)),
    ];
    let was = region(wave, Vec::new());
    assert_eq!(read(&was), was);
}

/// An arc whose ends are not as far from its centre runs at their mean distance, so just inside
/// an end it can be further out than the end itself: here 1.14e-5 from the circle whose joints are
/// all within 9.4e-6. The run stays, from every start, as an outer loop and as a hole.
#[test]
fn an_arc_further_out_than_its_ends_stays() {
    for (x, y) in [(0.0, 0.0), (10_000.0, -10_000.0), (9e6, -9e6)] {
        let s = 10.0 * core::f64::consts::FRAC_1_SQRT_2;
        let at = [[10.0, 0.0], [s, s], [0.0, 10.0], [-10.0, 0.0]].map(|[u, v]| pt(x + u, y + v));
        let about = [[4e-6, -7e-6], [10e-6, -9e-6], [2e-6, -10e-6]].map(|[u, v]| pt(x + u, y + v));
        let mut drawn: Vec<Segment> = about
            .iter()
            .zip(at.windows(2))
            .map(|(c, w)| Segment::arc(*c, w[0], w[1], Sense::Forward))
            .collect();
        drawn.push(Segment::line(at[3], at[0]));
        let back: Vec<Segment> = drawn
            .iter()
            .rev()
            .map(|s| match *s {
                Segment::Arc {
                    centre, start, end, ..
                } => Segment::arc(centre, end, start, Sense::Reversed),
                ref line => Segment::line(line.end(), line.start()),
            })
            .collect();
        let plate = [[-20.0, -20.0], [20.0, -20.0], [20.0, 20.0], [-20.0, 20.0]]
            .map(|[u, v]| pt(x + u, y + v));
        let plate: Vec<Segment> = (0..4)
            .map(|k| Segment::line(plate[k], plate[(k + 1) % 4]))
            .collect();
        for start in 0..drawn.len() {
            let (mut outer, mut hole) = (drawn.clone(), back.clone());
            outer.rotate_left(start);
            hole.rotate_left(start);
            for was in [region(outer, Vec::new()), region(plate.clone(), vec![hole])] {
                assert_eq!(read(&was), was, "({x}, {y}) from {start}");
            }
        }
    }
}

/// A line that ends past where the arc touches it by more than the zone leaves the arc's two ends
/// a hair further from its centre and nearer to it. That is no other circle: the arc stays, in
/// one piece and in two.
#[test]
fn a_side_just_past_its_touching_point_moves_nothing() {
    for e in [1.000_01e-5, 1.2e-5] {
        for joints in [&[][..], &[pt(0.0, 10.0)]] {
            let mut drawn = half_round(&[pt(0.0, 0.0); 2][..=joints.len()], joints);
            let (b, n) = (pt(-10.0, e), joints.len());
            let Segment::Arc { centre, start, .. } = drawn[n] else {
                panic!("an arc");
            };
            drawn[n] = Segment::arc(centre, start, b, Sense::Forward);
            drawn[n + 1] = Segment::line(b, pt(-10.0, -10.0));
            let was = region(drawn, Vec::new());
            assert_eq!(read(&was), was, "{e}, {n} joints");
        }
    }
}

/// Small steps from arc to arc don't add up: a round whose radius grows by a little at each
/// joint is no circle, and stays whole from every start.
#[test]
fn a_run_no_circle_holds_stays() {
    let n = 16;
    let at = |k: u32| {
        let (t, r) = (PI * f64::from(k) / f64::from(n), 10.0 + 9e-6 * f64::from(k));
        pt(r * fmath::cos(t), r * fmath::sin(t))
    };
    let mut drawn: Vec<Segment> = (0..n)
        .map(|k| Segment::arc(pt(0.0, 0.0), at(k), at(k + 1), Sense::Forward))
        .collect();
    drawn.push(Segment::line(at(n), at(0)));
    for start in 0..drawn.len() {
        let mut drawn = drawn.clone();
        drawn.rotate_left(start);
        let was = region(drawn, Vec::new());
        assert_eq!(read(&was), was, "from {start}");
    }
}

/// A hole drawn in halves is one circle all round, whichever half is first and whichever way it
/// runs; beside a side that is the resolution away it stays as drawn.
#[test]
fn a_hole_in_halves_is_one_circle() {
    let plate = |right: f64| {
        let at = [
            pt(-5.0, -5.0),
            pt(right, -5.0),
            pt(right, 5.0),
            pt(-5.0, 5.0),
            pt(-5.0, -5.0),
        ];
        at.windows(2)
            .map(|w| Segment::line(w[0], w[1]))
            .collect::<Vec<_>>()
    };
    let o = pt(0.0, 0.0);
    let (a, b) = (pt(2.0, 0.0), pt(-2.0, 8e-6));
    for (sense, [p, q]) in [
        (Sense::Forward, [a, b]),
        (Sense::Forward, [b, a]),
        (Sense::Reversed, [a, b]),
        (Sense::Reversed, [b, a]),
    ] {
        let hole = vec![
            Segment::arc(o, p, q, sense),
            Segment::arc(pt(0.0, 6e-6), q, p, sense),
        ];
        let now = read(&region(plate(5.0), vec![hole]));
        let segs = now.holes()[0].segments();
        let centres: Vec<Point2> = segs
            .iter()
            .map(|s| match *s {
                Segment::Arc { centre, .. } => centre,
                ref other => panic!("{other:?}"),
            })
            .collect();
        assert_eq!(centres[0], centres[1]);
        let far = |p| dist(centres[0], p);
        assert!((far(segs[0].start()) - far(segs[0].end())).abs() < 1e-14);
        assert!(segs[0].end() == segs[1].start() && segs[1].end() == segs[0].start());
    }
    // the left half about a centre further right: on one circle the right half goes 4.5e-6 out,
    // within the resolution of the side
    let (below, above) = (pt(0.0, -2.0), pt(0.0, 2.0));
    let hole = vec![
        Segment::arc(pt(9e-6, 0.0), below, above, Sense::Reversed),
        Segment::arc(o, above, below, Sense::Reversed),
    ];
    for (side, moves) in [(2.0 + 1.2e-5, false), (2.0 + 2e-5, true)] {
        let was = region(plate(side), vec![hole.clone()]);
        assert_eq!(read(&was) != was, moves, "{side}");
    }
}

/// A joint of two arcs at a pinch stays where it is.
#[test]
fn a_pinch_stays() {
    let o = pt(0.0, 0.0);
    let top = pt(0.0, 10.0 + 4e-6);
    let hole = vec![
        Segment::line(top, pt(1.0, 5.0)),
        Segment::line(pt(1.0, 5.0), pt(-1.0, 5.0)),
        Segment::line(pt(-1.0, 5.0), top),
    ];
    let was =
        Region::with_pinches(half_round(&[o, o], &[top]), vec![hole], Resolution::DEFAULT).unwrap();
    assert_eq!(was.pinches(), [top]);
    assert_eq!(read(&was), was);
}

/// The work is paid for before it is done: it grows as the outline does, a grant one short ends as
/// exhausted, and a stop is heard at the start and on the way.
#[test]
fn the_reading_is_paid_for() {
    let run = |r: &Region, grant: u64, stop: &Stop| {
        let mut budget = Budget::new(grant);
        let made = r.arcs_within(ZONE, &mut budget, stop);
        (made, budget.used())
    };
    let round = |n: u32, e: f64| {
        let at = |k: u32| {
            let t = 2.0 * PI * f64::from(k % n) / f64::from(n);
            let r = if k % n == 1 { 10.0 + e } else { 10.0 };
            pt(r * fmath::cos(t), r * fmath::sin(t))
        };
        let pieces = (0..n).map(|k| Segment::arc(pt(0.0, 0.0), at(k), at(k + 1), Sense::Forward));
        region(pieces.collect(), Vec::new())
    };
    let go = Stop::new();
    for e in [0.0, 5e-6] {
        let used = [25, 100].map(|n| {
            let r = round(n, e);
            let (made, used) = run(&r, u64::MAX, &go);
            assert_eq!(made.unwrap() != r, e > 0.0);
            assert!(run(&r, used, &go).0.is_ok());
            for short in [0, used / 2, used - 1] {
                assert!(matches!(
                    run(&r, short, &go).0,
                    Err(RegionBooleanError::Exhausted(_))
                ));
            }
            used
        });
        assert!(used[0] >= 50 && used[1] <= 5 * used[0], "{used:?}");
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        run(&round(4, 5e-6), u64::MAX, &stop),
        (Err(RegionBooleanError::Stopped), 0)
    ));
    // on the way: each pass asks at each segment
    for after in [0, 3, 9, 14] {
        let mut asked = 0;
        let mut segs = round(5, 5e-6).outer().segments().to_vec();
        let ended = super::on_one_circle(&mut segs, &[], ZONE, &mut || {
            asked += 1;
            if asked > after {
                return Err(RegionBooleanError::Stopped);
            }
            Ok(())
        });
        assert_eq!((ended.is_err(), asked), (true, after + 1));
    }
}

/// An arc in one piece whose centre is out along the sides it runs into touches them: the joints
/// move along the sides, which stay where they were. A side that meets the arc at an angle, or
/// that it touches further than the resolution from their joint, moves nothing.
#[test]
fn an_arc_alone_touches_its_sides() {
    for (out, moves) in [
        (1e-12, true),
        (-3e-6, true),
        (9.999e-6, true),
        (1.001e-5, false),
        (1.2e-5, false),
    ] {
        // both ends on the circle about a centre that is out
        let c = pt(0.0, out);
        let was = region(half_round(&[c], &[]), Vec::new());
        let now = read(&was);
        assert_eq!(now != was, moves, "{out}");
        if moves {
            let [(c, [a, b])] = arcs(&now)[..] else {
                panic!("{out}");
            };
            assert!(
                (a.x, b.x) == (10.0, -10.0) && a.y == c.y && b.y == c.y,
                "{out}"
            );
            assert!((dist(c, a) - 10.0).abs() < 1e-14, "{out}");
        }
    }
    // a segment of a disc on its chord
    let (a, b) = (pt(6.0, 8.0), pt(-6.0, 8.0));
    let cut = vec![
        Segment::arc(pt(0.0, 4e-6), a, b, Sense::Forward),
        Segment::line(b, a),
    ];
    let was = region(cut, Vec::new());
    assert_eq!(read(&was), was);
}
