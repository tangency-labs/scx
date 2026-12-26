// Written for solidcorex. Apache-2.0.
//! `surely_one_curve` (PF7381): the joints of a drawn profile across which one curve surely
//! runs on. Truth is how each pair was made: cut from one curve, or turned or bent by a known
//! amount at the joint.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment, surely_one_curve};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn lerp(a: Point2, b: Point2, t: f64) -> Point2 {
    a + (b - a) * t
}

fn cubic(c: [Point2; 4]) -> Segment {
    Segment::cubic(c[0], c[1], c[2], c[3])
}

/// The two parts of a cubic at `t` (de Casteljau).
fn cut(c: [Point2; 4], t: f64) -> [Segment; 2] {
    let [a, b, d] = [0, 1, 2].map(|i| lerp(c[i], c[i + 1], t));
    let (e, f) = (lerp(a, b, t), lerp(b, d, t));
    let m = lerp(e, f, t);
    [cubic([c[0], a, e, m]), cubic([m, f, d, c[3]])]
}

/// The answer for a pair, which must be the same walked the other way.
fn both_ways(a: &Segment, b: &Segment) -> bool {
    let res = Resolution::default();
    let ahead = surely_one_curve(a, b, res, &[]);
    let back = surely_one_curve(&b.reversed(), &a.reversed(), res, &[]);
    assert_eq!(ahead, back, "{a:?} {b:?}");
    ahead
}

fn on(c: Point2, r: f64, angle: f64) -> Point2 {
    let (sin, cos) = fmath::sin_cos(angle);
    p(c.x + r * cos, c.y + r * sin)
}

#[test]
fn a_curve_cut_anywhere_is_one_curve() {
    for far in [0.0, 100.0] {
        let c = [(0.0, 0.0), (1.0, 2.0), (4.0, 3.0), (6.0, -1.0)].map(|(x, y)| p(x + far, y - far));
        for t in [0.2, 0.37, 0.5, 0.81] {
            let [a, b] = cut(c, t);
            assert!(both_ways(&a, &b), "cubic at {far} cut at {t}");
        }
    }
    let c = p(3.0, -2.0);
    for (from, at, to) in [(0.3, 1.1, 2.9), (0.0, 3.0, 5.5)] {
        let (r, major) = (2.5, Vec2::new(2.0, 1.0));
        let arc = |a, b| Segment::arc(c, on(c, r, a), on(c, r, b), Sense::Forward);
        assert!(both_ways(&arc(from, at), &arc(at, to)), "arc cut at {at}");
        let e = |t: f64| {
            let (sin, cos) = fmath::sin_cos(t);
            p(
                c.x + major.x * cos - 0.5 * major.y * sin,
                c.y + major.y * cos + 0.5 * major.x * sin,
            )
        };
        let part = |a, b| Segment::ellipse(c, major, 0.5, [e(a), e(b)], Sense::Forward);
        assert!(
            both_ways(&part(from, at), &part(at, to)),
            "ellipse cut at {at}"
        );
    }
    let (a, m, b) = (p(-1.0, -1.0), p(0.0, 0.0), p(2.0, 2.0));
    assert!(
        both_ways(&Segment::line(a, m), &Segment::line(m, b)),
        "line"
    );
}

/// The bounds are of the differences from the centre, not of the coordinates' size.
#[test]
fn arcs_about_one_centre_are_one_circle_however_far_out() {
    let c = p(1.0e6, 0.0);
    let arc = |a: Point2, b: Point2| Segment::arc(c, a, b, Sense::Forward);
    let (e, n, w) = (p(c.x + 1.0, 0.0), p(c.x, 1.0), p(c.x - 1.0, 0.0));
    assert!(both_ways(&arc(e, n), &arc(n, w)));
}

/// The bound on the turn is 1e-9 of the whole enclosure, wherever the profile lies: rounding
/// the pieces to coordinates a thousand out does not turn a joint kept into one joined, nor
/// back.
#[test]
fn a_joint_turned_past_the_bound_is_an_edge() {
    for far in [0.0, 1000.0] {
        let at = |x: f64, y: f64| p(x, y + far);
        let before = cubic([at(1.0, 0.0), at(1.0, 1.2), at(-1.0, 1.2), at(-1.0, 0.0)]);
        let after = |turn: f64| {
            let c1 = at(-1.0 + 1.2 * turn, -1.2);
            cubic([at(-1.0, 0.0), c1, at(1.0, -1.2), at(1.0, 0.0)])
        };
        let line = |turn: f64| Segment::line(at(-1.0, 0.0), p(-1.0 - turn, far - 1.0));
        for turn in [0.0, 1e-12, -1e-11, 1e-10] {
            assert!(both_ways(&before, &after(turn)), "at {far} turned {turn}");
            let into = Segment::line(at(-1.0, 1.0), at(-1.0, 0.0));
            assert!(
                both_ways(&into, &line(turn)),
                "lines at {far} turned {turn}"
            );
        }
        for turn in [1e-8, -1e-8, 1e-6, 1e-3, 0.02, 1.0] {
            assert!(!both_ways(&before, &after(turn)), "at {far} turned {turn}");
        }
    }
    // straight back on itself: no turn by the cross product, and no curvature
    let (a, b) = (p(0.0, 0.0), p(1.0, 0.0));
    assert!(!both_ways(&Segment::line(a, b), &Segment::line(b, a)));
}

#[test]
fn a_joint_of_tangents_alone_is_an_edge() {
    let (centre, a, b) = (p(0.0, 1.0), p(0.0, 0.0), p(1.0, 1.0));
    let arc = Segment::arc(centre, a, b, Sense::Forward);
    assert!(
        !both_ways(&Segment::line(p(-1.0, 0.0), a), &arc),
        "line to arc"
    );
    let larger = Segment::arc(p(0.0, 1.5), a, p(1.5, 1.5), Sense::Forward);
    let into = Segment::arc(centre, p(-1.0, 1.0), a, Sense::Forward);
    assert!(!both_ways(&into, &larger), "arcs of two radii");
    assert!(both_ways(&into, &arc), "arcs of one");
    // the curvature off by a part in a million
    let before = cubic([p(1.0, 0.0), p(1.0, 1.2), p(-1.0, 1.2), p(-1.0, 0.0)]);
    let bent = cubic([
        p(-1.0, 0.0),
        p(-1.0, -1.2),
        p(1.0 + 2e-6, -1.2),
        p(1.0, 0.0),
    ]);
    assert!(!both_ways(&before, &bent), "a cubic bent more");
}

/// A handle of no length has no tangent, and one far shorter than the other side's bends far
/// more: neither joint is smooth.
#[test]
fn a_joint_at_a_short_handle_is_an_edge() {
    let before = cubic([p(1.0, 0.0), p(1.0, 1.2), p(-1.0, 1.2), p(-1.0, 0.0)]);
    for handle in [0.0, 1e-15, 1e-9, 1e-3] {
        let after = cubic([p(-1.0, 0.0), p(-1.0, -handle), p(1.0, -1.2), p(1.0, 0.0)]);
        assert!(!both_ways(&before, &after), "handle {handle}");
    }
}

/// Ends within the resolution meet, as a region takes them.
#[test]
fn ends_apart_by_more_than_the_resolution_are_not_joined() {
    let zone = Resolution::default().zone().mm();
    let first = Segment::line(p(0.0, 0.0), p(1.0, 0.0));
    let from = |gap: f64| Segment::line(p(1.0 + gap, 0.0), p(2.0, 0.0));
    assert!(both_ways(&first, &from(0.5 * zone)));
    assert!(!both_ways(&first, &from(2.0 * zone)));
}

/// A turn of `5e-10` is within the bound as drawn and past it where the profile is stretched
/// four times square to the tangent; along the tangent the stretch lessens it.
#[test]
fn a_stretch_that_enlarges_the_turn_makes_an_edge() {
    let turn = 5e-10;
    let into = Segment::line(p(-1.0, 0.0), p(0.0, 0.0));
    let on = Segment::line(p(0.0, 0.0), p(1.0, turn));
    let by = |x: f64, y: f64| {
        let axes = [Vec3::new(0.0, x, 0.0), Vec3::new(0.0, 0.0, y)];
        surely_one_curve(
            &into,
            &on,
            Resolution::default(),
            &[[Vec3::X, Vec3::Y], axes],
        )
    };
    assert!(by(1.0, 1.0) && by(4.0, 1.0) && by(4.0, 4.0));
    assert!(!by(1.0, 4.0));
    assert!(!by(1.0, 0.0), "a section of no area");
}

/// Ends three quarters of the resolution apart meet as drawn, but not in a section that doubles
/// the gap: the turn and the curvatures say nothing of it.
#[test]
fn a_stretch_that_opens_the_gap_makes_an_edge() {
    let zone = Resolution::default().zone().mm();
    let into = Segment::line(p(-1.0, 0.0), p(0.0, 0.0));
    let on = Segment::line(p(0.75 * zone, 0.0), p(1.0, 0.0));
    let by = |x: f64, y: f64| {
        let axes = [Vec3::X * x, Vec3::Y * y];
        surely_one_curve(&into, &on, Resolution::default(), &[axes])
    };
    assert!(by(1.0, 1.0) && by(1.0, 2.0));
    assert!(!by(2.0, 1.0));
}

/// Arcs that go round their circle twice join smoothly at every joint, but are no region's loop:
/// a sweep that makes one circle of a loop's arcs never meets a second lap.
#[test]
fn a_loop_that_laps_its_circle_twice_is_no_region() {
    let (c, e, w) = (p(0.0, 0.0), p(1.0, 0.0), p(-1.0, 0.0));
    let half = |a, b| Segment::arc(c, a, b, Sense::Forward);
    let once = vec![half(e, w), half(w, e)];
    let twice = [once.clone(), once.clone()].concat();
    for i in 0..4 {
        assert!(both_ways(&twice[i], &twice[(i + 1) % 4]));
    }
    assert!(Region::new(once, vec![], Resolution::default()).is_ok());
    assert!(Region::new(twice, vec![], Resolution::default()).is_err());
}
