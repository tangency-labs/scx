// Written for solidcorex. Apache-2.0.
//! What a line crosses is proved, or it is not settled.
use super::*;
use scx_nurbs::{KnotVector, NurbsCurve};

/// A span whose control points turn back past its start, though it does not: a ruling between the
/// two is not crossed and is not settled, one between its ends is crossed, and one off its hull is
/// not.
#[test]
fn a_ruling_is_crossed_between_a_spans_ends_only() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let about = Perpendicular::from_frame(&frame, TURN);
    let points = [0.0, 0.02, 0.08, -0.02, 1.0].map(|y| [100.0, 0.04 * y, 7.0]);
    let knots = KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap();
    let span = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
    let pieces = about.pieces(Some(&span), 1e-7);
    let [p] = pieces.as_slice() else {
        panic!("{pieces:?}");
    };
    for (p, way) in [(*p, 1), (p.reversed(), -1)] {
        let at = |y: f64| passes(&p, fmath::atan(y / 100.0), 1e-7);
        assert_eq!(at(-0.0004), None);
        assert_eq!(at(0.02), Some(way));
        assert_eq!(at(0.05), Some(0));
        assert_eq!(at(-0.01), Some(0));
    }
}

/// A plane whose origin is far out along it: where a line crosses it is enclosed, however much of it
/// is lost in the numbers.
#[test]
fn a_line_crosses_a_plane_with_a_far_origin_where_it_is_said_to() {
    let line = Line {
        from: Point3::new(0.0004, 0.0, -1.0),
        along: Vec3::Z,
    };
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let n = Vec3::new(half, 0.0, half);
    for far in [1.0, 1e6, 8_796_093_022_208.0] {
        let t = plane_hit(line, Point3::new(far, 0.0, -far), n, 4e-8).unwrap();
        assert!(t.lo <= 0.9996 && 0.9996 <= t.hi, "{far}: {t:?}");
    }
}

/// A line through a cylinder goes in and out; one that misses it crosses nothing, and one that
/// touches it, or runs along it, is not settled. A cone's other half is not there.
#[test]
fn a_line_crosses_a_wall_where_it_is() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let hits = |[radius, slope]: [f64; 2], from: [f64; 3], along: Vec3| {
        let wall = Wall {
            frame: &frame,
            radius,
            slope,
        };
        let from = Point3::from_array(from);
        wall_hits(Line { from, along }, &wall, 1e-6)
    };
    let close = |got: Option<Vec<(Ivl, bool)>>, truth: &[(f64, bool)]| {
        let got = got.unwrap();
        assert_eq!(got.len(), truth.len(), "{got:?}");
        for ((t, leaves), &(at, out)) in got.iter().zip(truth) {
            assert!(t.lo <= at && at <= t.hi && t.hi - t.lo < 1e-4, "{t:?} {at}");
            assert_eq!(*leaves, out);
        }
    };
    let (round, cone) = ([5.0, 0.0], [5.0, 1.0]);
    close(
        hits(round, [-20.0, 3.0, 3.0], Vec3::X),
        &[(16.0, false), (24.0, true)],
    );
    close(hits(round, [-20.0, 5.1, 3.0], Vec3::X), &[]);
    assert_eq!(hits(round, [-20.0, 5.0, 3.0], Vec3::X), None);
    assert_eq!(hits(round, [-20.0, 3.0, 3.0], Vec3::Z), None);
    // Radius 5 at height 0 and its tip at -5: across it at height 1, and up into it past the tip.
    close(
        hits(cone, [-20.0, 0.0, 1.0], Vec3::X),
        &[(14.0, false), (26.0, true)],
    );
    close(hits(cone, [3.0, 0.0, -20.0], Vec3::Z), &[(18.0, false)]);
    close(
        hits([5.0, -1.0], [3.0, 0.0, -20.0], Vec3::Z),
        &[(22.0, true)],
    );
}

/// A line through a ball goes in and out, at twice the pace at half the distance; one that misses it
/// crosses nothing, and one that touches it is not settled.
#[test]
fn a_line_crosses_a_ball_where_it_is() {
    let centre = Point3::new(1e5, -2e4, 7.0);
    let hits = |y: f64, pace: f64| {
        let line = Line {
            from: centre + Vec3::new(-20.0, y, 0.0),
            along: Vec3::X * pace,
        };
        ball_hits(line, centre, 5.0, 1e-6)
    };
    for pace in [1.0, 2.0] {
        let got = hits(3.0, pace).unwrap();
        for ((t, leaves), (at, out)) in got.iter().zip([(16.0, false), (24.0, true)]) {
            let at = at / pace;
            assert!(t.lo <= at && at <= t.hi && t.hi - t.lo < 1e-4, "{t:?} {at}");
            assert_eq!(*leaves, out);
        }
        assert_eq!(got.len(), 2);
        assert_eq!(hits(5.1, pace), Some(Vec::new()));
        assert_eq!(hits(5.0, pace), None);
    }
}

/// Lines are tried off every angle where pieces join, as far as they can be, over the turn's start too.
#[test]
fn lines_are_tried_between_joints() {
    let quarter: Vec<f64> = (0..=16).map(|k| f64::from(k) * PI / 32.0).collect();
    let tried = between([quarter.clone(), quarter.clone()].concat());
    assert_eq!(tried.len(), MOST_ROUND);
    for a in &tried {
        let off = |j: &f64| (a - j + PI).rem_euclid(TAU) - PI;
        assert!(
            quarter.iter().all(|j| off(j).abs() > 0.99 * PI / 64.0),
            "{a}"
        );
    }
    let two = between(vec![-0.5, 0.5]);
    assert!(
        (two[0] - PI).abs() < 1e-12 && (two[1] - TAU).abs() < 1e-12,
        "{two:?}"
    );
    assert_eq!(two.len(), 2);
    assert_eq!(between(Vec::new()), Vec::<f64>::new());
}
