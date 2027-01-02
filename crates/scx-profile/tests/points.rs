// Written for solidcorex. Apache-2.0.
//! Points, moved ends and boxes of loose segments (PF5069, research 107 slice S3; SolidCraft's
//! `cad_geom::sketch::{seg_point_at, seg_with_end_at, seg_hull, segs_reach}`).

use scx_num::vector2d::{Point2, Vec2};
use scx_profile::{Bezier, Loop2, Seg2, sub_bezier};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: Point2, b: Point2) -> Seg2 {
    Seg2::Line { a, b }
}

/// One of each kind, with a partial arc from a huge start angle and coordinates near 1e12.
fn segments() -> Vec<Seg2> {
    let far = p(1e12, -3e11);
    let quartic = [
        p(4.0, 0.0),
        p(5.0, 2.0),
        p(2.0, 4.0),
        p(-1.0, 2.0),
        p(0.0, 0.0),
    ];
    vec![
        line(p(0.1, 0.2), p(4.3, -0.7)),
        line(far, far + Vec2::new(0.3, 0.1)),
        Seg2::Arc {
            centre: p(2.0, 2.0),
            radius: 2.0,
            start: 0.3,
            sweep: 1.0,
        },
        Seg2::Arc {
            centre: p(-5.0, 1.0),
            radius: 1.5,
            start: 1e15,
            sweep: -0.4,
        },
        Seg2::Cubic {
            p0: p(4.0, 0.0),
            p1: p(5.0, 3.0),
            p2: p(-1.0, 3.0),
            p3: p(0.0, 0.0),
        },
        Seg2::Conic {
            a: p(4.0, 0.0),
            apex: p(2.0, 3.0),
            b: p(0.0, 0.0),
            w: 0.7,
        },
        Seg2::Conic {
            a: far,
            apex: far + Vec2::new(1.0, 9.0),
            b: far + Vec2::new(2.0, 0.0),
            w: 30.0,
        },
        Bezier::new(&quartic).map_or_else(|e| unreachable!("a quartic: {e}"), Seg2::Bezier),
    ]
}

/// Every point of a segment in steps of 1/1000 lies in its reach, and a pad is kept from the
/// sides.
#[test]
fn a_loops_reach_holds_every_point_of_its_segments() {
    for s in segments() {
        let of = Loop2 { segs: vec![s] };
        let (tight, padded) = (of.reach(0.0), of.reach(0.5));
        let (tight, padded) = (tight.expect("a box"), padded.expect("a box"));
        for i in 0..=1000 {
            let q = s.point(f64::from(i) / 1000.0).expect("a point");
            assert!(tight.contains_point(q, 0.0), "{s:?} {i}");
            let inner = padded.shrunk(0.5).expect("a box");
            assert!(inner.contains_point(q, 0.0), "{s:?} {i}");
        }
    }
}

/// No box for a coordinate that is not finite, a conic of negative weight, no segment, a box
/// that overflows or a pad that is no distance.
#[test]
fn a_loop_without_a_box_has_no_reach() {
    let reach = |segs: Vec<Seg2>, pad: f64| Loop2 { segs }.reach(pad);
    let good = line(p(0.0, 0.0), p(1.0, 0.0));
    let negative = Seg2::Conic {
        a: p(4.0, 0.0),
        apex: p(2.0, 3.0),
        b: p(0.0, 0.0),
        w: -0.5,
    };
    assert!(reach(vec![good], 0.0).is_some());
    assert_eq!(
        reach(vec![good, line(p(f64::NAN, 0.0), p(1.0, 0.0))], 0.0),
        None
    );
    assert_eq!(reach(vec![negative], 0.0), None);
    assert_eq!(reach(Vec::new(), 0.0), None);
    assert_eq!(reach(vec![line(p(f64::MAX, 0.0), p(1.0, 0.0))], 0.0), None);
    for pad in [f64::NAN, f64::INFINITY, -1.0] {
        assert_eq!(reach(vec![good], pad), None);
    }
}

/// The point at 0 and 1 is the start and the end; the middle of the half circle over (0, 0) is
/// its top, of the conic its shoulder, of the cubic the mean its weights 1, 3, 3, 1 give.
#[test]
fn a_loose_segment_has_its_points() {
    for s in segments().into_iter().filter(|s| s.start().is_some()) {
        let size = 1.0 + s.start().map_or(0.0, |q| q.x.abs());
        for (t, end) in [(0.0, s.start()), (1.0, s.end())] {
            let (q, end) = (s.point(t).expect("a point"), end.expect("an end"));
            assert!(q.distance(end) <= 1e-15 * size, "{s:?} {t}");
        }
    }
    let middle = |s: Seg2| s.point(0.5).expect("a point");
    let half = Seg2::Arc {
        centre: p(0.0, 0.0),
        radius: 2.0,
        start: 0.0,
        sweep: core::f64::consts::PI,
    };
    assert!(middle(half).distance(p(0.0, 2.0)) < 1e-15);
    // (a + 2 w apex + b) / (2 + 2 w) at w = 1: (0 + 4 + 4) / 4, (0 + 6 + 0) / 4.
    let conic = Seg2::Conic {
        a: p(0.0, 0.0),
        apex: p(2.0, 3.0),
        b: p(4.0, 0.0),
        w: 1.0,
    };
    assert_eq!(middle(conic), p(2.0, 1.5));
    let cubic = Seg2::Cubic {
        p0: p(0.0, 0.0),
        p1: p(0.0, 8.0),
        p2: p(8.0, 8.0),
        p3: p(8.0, 0.0),
    };
    assert_eq!(middle(cubic), p(4.0, 6.0));
}

/// A part up to an end of the curve ends in the curve's own end, to the bit: by the steps
/// `a + t (b - a)` the point at 1 of this cubic would be -0.2999999999999998.
#[test]
fn a_part_up_to_the_end_keeps_the_end() {
    let c = [p(1.2, 0.0), p(-2.1, 1.2), p(-3.8, -2.1), p(-0.3, -3.8)];
    let [p0, p1, p2, p3] = c;
    for from in [0.0, 0.25, 0.5, 0.75] {
        assert_eq!(sub_bezier(&c, from, 1.0).last(), Some(&p3), "{from}");
    }
    assert_eq!(sub_bezier(&c, 0.0, 1.0), c);
    assert_eq!(Seg2::Cubic { p0, p1, p2, p3 }.point(1.0), Some(p3));
}

/// The point at `t` is where the part up to `t` ends, to the bit, for every degree, past the ends
/// too.
#[test]
fn a_point_is_the_end_of_the_part_up_to_it() {
    let c = [
        p(1.2, 0.0),
        p(-2.1, 1.2),
        p(-3.8, -2.1),
        p(-0.3, -3.8),
        p(1e12, 0.7),
        p(0.1, 1e-9),
        p(5.5, -7.3),
        p(2.2, 0.3),
        p(-9.1, 4.4),
        p(0.6, 0.9),
    ];
    let bits = |q: Point2| [q.x.to_bits(), q.y.to_bits()];
    for n in 2..=c.len() {
        let mut curves = vec![Seg2::Bezier(Bezier::new(&c[..n]).unwrap())];
        if let [p0, p1, p2, p3] = c[..n] {
            curves.push(Seg2::Cubic { p0, p1, p2, p3 });
        }
        for curve in curves {
            for t in [0.0, -0.0, 1e-9, 0.1, 1.0 / 3.0, 0.5, 0.9, 1.0, -0.7, 1.3] {
                let end = *sub_bezier(&c[..n], 0.0, t).last().unwrap();
                assert_eq!(curve.point(t).map(bits), Some(bits(end)), "{n} at {t}");
            }
            assert_eq!(curve.point(f64::NAN), None);
        }
    }
}

/// A moved end is where it was put, and the other end stays; an arc keeps its circle and turns
/// the least way.
#[test]
fn a_segments_end_moves_alone() {
    // (an arc started past 1e12 turns has no tenth to read: its angles are 1/8 apart)
    let turned = |s: &Seg2| matches!(s, Seg2::Arc { start, .. } if start.abs() > 1e12);
    for s in segments().into_iter().filter(|s| !turned(s)) {
        let Seg2::Arc {
            centre,
            radius,
            sweep,
            ..
        } = s
        else {
            let q = s.start().expect("a start") + Vec2::new(0.25, -0.5);
            assert_eq!(s.with_start(q).start(), Some(q));
            assert_eq!(s.with_start(q).end(), s.end());
            assert_eq!(s.with_end(q).end(), Some(q));
            assert_eq!(s.with_end(q).start(), s.start());
            continue;
        };
        // A tenth of the arc further in from the start.
        let q = s.point(0.1).expect("a point");
        let moved = s.with_start(q);
        let Seg2::Arc {
            centre: c,
            radius: r,
            sweep: left,
            ..
        } = moved
        else {
            panic!("{moved:?}");
        };
        assert_eq!((c, r), (centre, radius));
        assert!((left - 0.9 * sweep).abs() < 1e-14, "{left}");
        assert!(moved.start().expect("a start").distance(q) < 1e-14);
    }
}

/// Arcs of the unit circle with an end about half a turn from where it is moved to. Each is the
/// place it is moved to, the angle that end is at, the angle the other end stays at, and the angle
/// the moved end has to come to: π, or -π where the way there is clockwise.
fn ends_moved_about_half_a_turn() -> Vec<(Point2, f64, f64, f64)> {
    use core::f64::consts::PI;
    // The step between the doubles beside π. The point (-1, y) is at the angle π - y, so the
    // point opposite is at -y: at 0 to an angle's rounding for a y of 1e-17, and two steps off 0
    // for one of 1e-15.
    let step = 2.0 * f64::EPSILON;
    let places = [
        (0.0, 0.0),
        (-0.0, 0.0),
        (1e-17, 0.0),
        (-1e-17, 0.0),
        (1e-15, -2.0 * step),
        (-1e-15, 2.0 * step),
    ];
    let mut cases = Vec::new();
    for (y, opposite) in places {
        // From before the point opposite the way back is the shorter one, from past it the way on.
        // From the point itself both are as long, and the end goes clockwise.
        for (was, to) in [
            (opposite - step, -PI),
            (opposite, -PI),
            (opposite + step, PI),
        ] {
            // the other end a radian before it or after it: a counter-clockwise arc and a clockwise
            for stays in [-1.0, 1.0] {
                cases.push((p(-1.0, y), was, stays, to));
            }
        }
    }
    cases
}

/// `s` is an arc of `sweep`, but for the 1e-15 that a place is off the half turn and rounding.
fn sweeps(s: &Seg2, sweep: f64) -> bool {
    matches!(s, Seg2::Arc { sweep: got, .. } if (got - sweep).abs() < 4e-15)
}

/// An arc's end moved about half a turn goes the shorter way, and clockwise from exactly opposite.
#[test]
fn an_arcs_end_moved_about_half_a_turn_goes_the_shorter_way() {
    for (q, was, stays, to) in ends_moved_about_half_a_turn() {
        let arc = Seg2::Arc {
            centre: p(0.0, 0.0),
            radius: 1.0,
            start: stays,
            sweep: was - stays,
        };
        let moved = arc.with_end(q);
        assert!(
            sweeps(&moved, to - stays),
            "{arc:?} to {q:?}: {moved:?}, not to {to}"
        );
        assert_eq!(moved.start(), arc.start());
        assert!(moved.end().expect("an end").distance(q) < 4e-15);
    }
}

/// An arc's start moved about half a turn goes the shorter way, and clockwise from exactly
/// opposite, so that the sweep is half a turn more there.
#[test]
fn an_arcs_start_moved_about_half_a_turn_goes_the_shorter_way() {
    for (q, was, stays, to) in ends_moved_about_half_a_turn() {
        let arc = Seg2::Arc {
            centre: p(0.0, 0.0),
            radius: 1.0,
            start: was,
            sweep: stays - was,
        };
        let moved = arc.with_start(q);
        assert!(
            sweeps(&moved, stays - to),
            "{arc:?} to {q:?}: {moved:?}, not to {to}"
        );
        assert!(moved.start().expect("a start").distance(q) < 4e-15);
        let (end, was_end) = (moved.end().expect("an end"), arc.end().expect("an end"));
        assert!(end.distance(was_end) < 4e-15);
    }
}
