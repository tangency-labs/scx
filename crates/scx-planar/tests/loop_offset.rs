// Written for solidcorex. Apache-2.0.
//! [`offset_loop`] against closed forms (row `KC-16`, SolidCraft's kernel `offset_loop`):
//! each moved line on its moved line, corners where the moved lines meet or cross, a free
//! curve's moved spans at its offset distance, a swallowed line, and the refusals.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{LoopOffsetError, Segment, offset_loop};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(pts: &[Point2]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

fn run(lp: &[Segment], d: f64) -> Result<Vec<Vec<Segment>>, LoopOffsetError> {
    offset_loop(
        lp,
        d,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn near(a: Point2, b: Point2, tol: f64) {
    assert!(a.distance(b) <= tol, "{a:?} != {b:?}");
}

/// The moved loop closes: each piece starts where the one before it ends.
fn closed(out: &[Vec<Segment>]) {
    let flat: Vec<Segment> = out.iter().flatten().copied().collect();
    for (a, b) in flat.iter().zip(flat.iter().cycle().skip(1)) {
        near(a.end(), b.start(), 1e-9);
    }
}

/// The app's test (`backend/regions.rs` `a_square_loop_offsets_outward_by_its_distance`):
/// a square's loop moved outward by 1 is the square one bigger each way, side by side; a
/// zero distance gives the loop as it is.
#[test]
fn a_square_loop_offsets_outward_by_its_distance() {
    let sq = polygon(&[p(0.0, 0.0), p(4.0, 0.0), p(4.0, 4.0), p(0.0, 4.0)]);
    let out = run(&sq, 1.0).unwrap();
    assert_eq!(out.len(), 4);
    let want = [
        (p(-1.0, -1.0), p(5.0, -1.0)),
        (p(5.0, -1.0), p(5.0, 5.0)),
        (p(5.0, 5.0), p(-1.0, 5.0)),
        (p(-1.0, 5.0), p(-1.0, -1.0)),
    ];
    for (moved, (a, b)) in out.iter().zip(want) {
        let [Segment::Line { start, end }] = moved.as_slice() else {
            panic!("{moved:?}");
        };
        near(*start, a, 1e-12);
        near(*end, b, 1e-12);
    }
    let same = run(&sq, 0.0).unwrap();
    assert_eq!(same.len(), 4);
    assert!(same.iter().zip(&sq).all(|(m, s)| m == &vec![*s]));
}

/// An L's reflex corner, moved outward, is a corner the offset goes into: the two moved
/// lines are cut where they cross, `(3, 3)` for the L below moved by 1.
#[test]
fn an_l_s_inside_corner_cuts_its_moved_lines_where_they_cross() {
    let l = polygon(&[
        p(0.0, 0.0),
        p(6.0, 0.0),
        p(6.0, 2.0),
        p(2.0, 2.0),
        p(2.0, 6.0),
        p(0.0, 6.0),
    ]);
    let out = run(&l, 1.0).unwrap();
    closed(&out);
    let [Segment::Line { end, .. }] = out[2].as_slice() else {
        panic!("{:?}", out[2]);
    };
    near(*end, p(3.0, 3.0), 1e-9);
    let [Segment::Line { start, .. }] = out[3].as_slice() else {
        panic!("{:?}", out[3]);
    };
    near(*start, p(3.0, 3.0), 1e-9);
}

/// A short line between two converging sides, moved inward past its length's reach, is
/// swallowed: its entry is empty and its neighbours meet where their moved lines do.
#[test]
fn a_short_tip_moved_inward_is_swallowed_and_its_neighbours_meet() {
    let lp = polygon(&[
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 4.0),
        p(5.2, 6.0),
        p(4.8, 6.0),
        p(0.0, 4.0),
    ]);
    let d = -1.5;
    let out = run(&lp, d).unwrap();
    assert!(out[3].is_empty(), "{:?}", out[3]);
    closed(&out);
    // the two roofs moved 1.5 inward meet on the axis x = 5
    let roof = |a: Point2, b: Point2| {
        let t = b - a;
        let l = t.length();
        let n = scx_num::vector2d::Vec2::new(t.y / l, -t.x / l);
        (a + n * d, t)
    };
    let (q, t) = roof(p(10.0, 4.0), p(5.2, 6.0));
    let s = (5.0 - q.x) / t.x;
    let apex = q + t * s;
    let [Segment::Line { end, .. }] = out[2].as_slice() else {
        panic!("{:?}", out[2]);
    };
    near(*end, apex, 1e-9);
}

/// A free curve bulging out of a square's side, moved outward by 1: its moved spans lie 1
/// from it (each sample's nearest point on the curve, sampled finely), and the parting
/// corners at its ends are carried on by straight pieces to the tangents' meet.
#[test]
fn a_cubic_side_moves_to_its_offset_and_its_corners_are_carried_on() {
    let cubic = Segment::cubic(p(4.0, 0.0), p(6.0, 1.0), p(6.0, 3.0), p(4.0, 4.0));
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        cubic,
        Segment::line(p(4.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ];
    let lp = segs;
    let out = run(&lp, 1.0).unwrap();
    closed(&out);
    let moved = &out[1];
    assert!(
        matches!(moved.first(), Some(Segment::Line { .. })),
        "{moved:?}"
    );
    assert!(
        matches!(moved.last(), Some(Segment::Line { .. })),
        "{moved:?}"
    );
    let curve: Vec<Point2> = (0..=4000)
        .map(|k| cubic.point_at(f64::from(k) / 4000.0))
        .collect();
    for s in &moved[1..moved.len() - 1] {
        for k in 0..=20 {
            let x = s.point_at(f64::from(k) / 20.0);
            let gap = curve
                .iter()
                .map(|c| c.distance(x))
                .fold(f64::INFINITY, f64::min);
            assert!((gap - 1.0).abs() < 1e-3, "{gap} at {x:?}");
        }
    }
}

/// A lens of two arcs meeting at sharp corners: each moved circle grows by 1 about its
/// centre and the corners go where they cross, `(±√85, 0)`.
#[test]
fn a_lens_s_moved_arcs_meet_where_their_circles_cross() {
    let (a, b) = (p(8.0, 0.0), p(-8.0, 0.0));
    let segs = vec![
        Segment::arc(p(0.0, 6.0), b, a, Sense::Forward),
        Segment::arc(p(0.0, -6.0), a, b, Sense::Forward),
    ];
    let lp = segs;
    let out = run(&lp, 1.0).unwrap();
    closed(&out);
    let x = 85.0_f64.sqrt();
    let [Segment::Arc { start, end, .. }] = out[0].as_slice() else {
        panic!("{:?}", out[0]);
    };
    near(*start, p(-x, 0.0), 1e-9);
    near(*end, p(x, 0.0), 1e-9);
}

/// A lens of two arcs of radius near 8192 whose centres are 1/16 apart, moved out by 1: its corners stay
/// halfway between the centres, at `(1/32, ±sqrt((r + 1)^2 - 1/1024))`.
#[test]
fn a_nearly_round_lens_keeps_its_corners_halfway_between_its_centres() {
    let (l, h) = (1.0 / 16.0, 8192.0_f64);
    let (low, high) = (p(l / 2.0, -h), p(l / 2.0, h));
    let lens = vec![
        Segment::arc(p(0.0, 0.0), low, high, Sense::Forward),
        Segment::arc(p(l, 0.0), high, low, Sense::Forward),
    ];
    let out = run(&lens, 1.0).unwrap();
    closed(&out);
    let [Segment::Arc { start, end, .. }] = out[0].as_slice() else {
        panic!("{:?}", out[0]);
    };
    let r = fmath::hypot(h, l / 2.0) + 1.0;
    let y = (r * r - l * l / 4.0).sqrt();
    near(*start, p(l / 2.0, -y), 4e-12);
    near(*end, p(l / 2.0, y), 4e-12);
}

/// The refusals: a half disc's arc meets its diameter at sharp corners; a strip moved inward
/// past its half width closes; a distance not finite.
#[test]
fn an_arc_at_a_sharp_corner_and_a_closing_offset_are_refused() {
    let half = vec![
        Segment::line(p(-5.0, 0.0), p(5.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward),
    ];
    assert!(matches!(
        run(&half, 1.0),
        Err(LoopOffsetError::ArcAtCorner { .. })
    ));
    let strip = polygon(&[p(0.0, 0.0), p(10.0, 0.0), p(10.0, 1.0), p(0.0, 1.0)]);
    assert_eq!(run(&strip, -0.6), Err(LoopOffsetError::Closes));
    assert!(matches!(
        run(&strip, f64::NAN),
        Err(LoopOffsetError::Distance { .. })
    ));
}

/// The same side moved inward by 0.5: its corners are ones the offset goes into, so the
/// moved cubic and the moved lines are cut where they cross (proved, not sampled): the
/// joints lie on the moved lines `y = 0.5` and `y = 3.5`, the spans 0.5 from the cubic.
#[test]
fn a_cubic_side_moved_inward_is_cut_where_it_crosses_its_moved_neighbours() {
    let cubic = Segment::cubic(p(4.0, 0.0), p(6.0, 1.0), p(6.0, 3.0), p(4.0, 4.0));
    let lp = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        cubic,
        Segment::line(p(4.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ];
    let out = run(&lp, -0.5).unwrap();
    closed(&out);
    let moved = &out[1];
    assert!(
        moved.iter().all(|s| !matches!(s, Segment::Line { .. })),
        "{moved:?}"
    );
    assert!(
        (moved[0].start().y - 0.5).abs() < 1e-9,
        "{:?}",
        moved[0].start()
    );
    assert!((moved[moved.len() - 1].end().y - 3.5).abs() < 1e-9);
    let curve: Vec<Point2> = (0..=4000)
        .map(|k| cubic.point_at(f64::from(k) / 4000.0))
        .collect();
    for s in moved {
        for k in 0..=20 {
            let x = s.point_at(f64::from(k) / 20.0);
            let gap = curve
                .iter()
                .map(|c| c.distance(x))
                .fold(f64::INFINITY, f64::min);
            assert!((gap - 0.5).abs() < 1e-3, "{gap} at {x:?}");
        }
    }
}

/// A smooth four-arc dumbbell whose bulbs still have positive radius when its concave waists
/// cross past each other and invert the loop's signed area: `arc_loop` must refuse it with
/// `Closes`, as `mixed_loop` does. A smaller inward offset before the waist closes still works,
/// and an empty loop with a non-zero offset is refused.
#[test]
fn an_all_arc_loop_that_inverts_its_area_closes() {
    let s = 3.0 / 2.0_f64.sqrt();
    let tl = p(-5.0 + s, s);
    let bl = p(-5.0 + s, -s);
    let br = p(5.0 - s, -s);
    let tr = p(5.0 - s, s);
    let dumbbell = [
        Segment::arc(p(-5.0, 0.0), tl, bl, Sense::Forward),
        Segment::arc(p(0.0, -5.0), bl, br, Sense::Reversed),
        Segment::arc(p(5.0, 0.0), br, tr, Sense::Forward),
        Segment::arc(p(0.0, 5.0), tr, tl, Sense::Reversed),
    ];
    let mild = run(&dumbbell, -0.2).unwrap();
    assert_eq!(mild.len(), 4);
    closed(&mild);
    assert_eq!(run(&dumbbell, -2.9), Err(LoopOffsetError::Closes));
    assert_eq!(run(&[], 1.0), Err(LoopOffsetError::Closes));
}
