// Written for solidcorex. Apache-2.0.
//! The pin's seam-angle unit tests (`topology_tests.rs`): `a_ruling_is_not_certified_one_way_by_its_rounding`,
//! `blocked_arcs_keep_a_seam_off_by_the_tolerance`, `a_piece_half_way_round_the_axis_is_halved_for_its_arcs`
//! `an_arc_of_points_not_finite_is_none`, `a_piece_within_the_tolerance_of_half_a_turn_is_halved_for_its_arcs`
//! and `a_near_miss_piece_blocks_a_seam_over_its_whole_height_range`.
use super::*;
use scx_nurbs::KnotVector;

/// Angles about the z axis from x.
fn about_z() -> Perpendicular {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    Perpendicular::from_frame(&frame.unwrap_or_else(|| panic!("frame")), Arcs::turn(TAU))
}

fn curve(
    degree: usize,
    knots: Vec<f64>,
    points: Vec<[f64; 3]>,
    weights: Option<Vec<f64>>,
) -> NurbsCurve<3> {
    let knots = KnotVector::new(degree, knots).unwrap_or_else(|e| panic!("{e:?}"));
    NurbsCurve::new(knots, points, weights).unwrap_or_else(|e| panic!("{e:?}"))
}

/// A seam's angle test: a ruling's angular speed is 0, and rounding leaves its one
/// coefficient a few 1e-17 either way; that is not one way. An arc's is.
#[test]
fn a_ruling_is_not_certified_one_way_by_its_rounding() {
    let ruling = [[0.1, 0.7], [0.3, 2.1]];
    let raw =
        ruling[0][0] * (ruling[1][1] - ruling[0][1]) - ruling[0][1] * (ruling[1][0] - ruling[0][0]);
    assert_ne!(raw, 0.0, "the case needs a rounded coefficient");
    assert_eq!(angular_sign(&ruling), None);
    // A quarter circle's rational quadratic, homogeneous: counterclockwise.
    let w = core::f64::consts::FRAC_1_SQRT_2;
    assert_eq!(angular_sign(&[[1.0, 0.0], [w, w], [0.0, 1.0]]), Some(1));
    assert_eq!(angular_sign(&[[0.0, 1.0], [w, w], [1.0, 0.0]]), Some(-1));
}

/// The arcs a seam must keep clear of are widened by their rounding and by the tolerance at
/// their radius: a vertex a rounding past a ruling's angle, or a loop within the tolerance of
/// the seam, is not clear.
#[test]
fn blocked_arcs_keep_a_seam_off_by_the_tolerance() {
    let frame = about_z();
    let tol = 1e-3;
    // A ruling at angle 0, radius 1.
    let ruling = curve(
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![[1.0, 0.0, 0.0], [1.0, 0.0, 1.0]],
        None,
    );
    let blocked = Blocked {
        arcs: frame
            .pieces(Some(&ruling), tol)
            .iter()
            .map(Piece::blocked)
            .collect(),
    };
    assert!(!blocked.clear(1e-12), "a rounding off the ruling");
    assert!(
        !blocked.clear(0.5 * tol),
        "within the tolerance of the ruling"
    );
    assert!(blocked.clear(2.0 * tol));
    // A hole's arc of radius 2 from 0.1 to 0.3 rad round the axis: clear only beyond tol / 2.
    let h = 0.1f64;
    let at = |a: f64, r: f64| [r * fmath::cos(a), r * fmath::sin(a), 0.0];
    let arc = curve(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![at(0.1, 2.0), at(0.2, 2.0 / fmath::cos(h)), at(0.3, 2.0)],
        Some(vec![1.0, fmath::cos(h), 1.0]),
    );
    let blocked = Blocked {
        arcs: frame
            .pieces(Some(&arc), tol)
            .iter()
            .map(Piece::blocked)
            .collect(),
    };
    assert!(!blocked.clear(0.3 + 0.25 * tol));
    assert!(blocked.clear(0.3 + 0.75 * tol / 2.0 + 0.5 * tol));
}

/// A closed rational cubic spline of two pieces, each an exact half circle of radius 1 about
/// the axis (a cylinder's rim as some exporters write it): a piece reaching half a turn has no
/// arc of its own, and its whole edge was taken to reach every angle, so a band between two
/// such rims had no angle left for its seam. Halved, each part has its arc.
#[test]
fn a_piece_half_way_round_the_axis_is_halved_for_its_arcs() {
    let frame = about_z();
    // (1, 0), (1, 2), (-1, 2), (-1, 0) with weights 1, 1/3, 1/3, 1, and the same turned half way.
    let w = 1.0 / 3.0;
    let half = |s: f64| {
        [
            [s, 0.0, 0.0],
            [s, s * 2.0, 0.0],
            [-s, s * 2.0, 0.0],
            [-s, 0.0, 0.0],
        ]
    };
    let (upper, lower) = (half(1.0), half(-1.0));
    let points: Vec<[f64; 3]> = upper.iter().chain(&lower[1..]).copied().collect();
    let weights = vec![1.0, w, w, 1.0, w, w, 1.0];
    let rim = curve(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        points,
        Some(weights),
    );
    let pieces = frame.pieces(Some(&rim), 1e-6);
    assert_eq!(pieces.len(), 4, "each half halved once");
    let mut turn = 0.0;
    for p in &pieces {
        let [a, b] = p.blocked();
        assert!(b - a < PI, "an arc of {} rad", b - a);
        turn += b - a;
    }
    // The four arcs cover the turn between them (each a little wider than its quarter).
    assert!((TAU..TAU + 0.1).contains(&turn), "{turn}");
}

/// The pin's `a_piece_within_the_tolerance_of_half_a_turn_is_halved_for_its_arcs` (#29426): a
/// piece that stops a little short of half a turn (a cubic from angle 0 to pi - 1e-9 at radius
/// 1, as a half-turn piece of a file reads when its end angle is a rounding short): its hull is
/// clear of the axis by 5e-10 only, less than the tolerance, where the tolerance is every angle.
/// It was given an arc of its own widened by `tol / r` = 2000 rad, the whole turn, so its edge
/// blocked every angle of a band's seam. It has no arc of its own, as a piece that reaches half
/// a turn has none: halved, each part has.
#[test]
fn a_piece_within_the_tolerance_of_half_a_turn_is_halved_for_its_arcs() {
    let frame = about_z();
    let tol = 1e-6;
    let short = PI - 1e-9;
    let (sin, cos) = fmath::sin_cos(short);
    let ends = [Point3::new(1.0, 0.0, 0.0), Point3::new(cos, sin, 0.0)];
    assert!(frame.span(&ends, 0.0).is_some(), "under half a turn");
    assert!(
        frame.span(&ends, tol).is_none(),
        "within the tolerance of the axis"
    );
    let piece = curve(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![
            [1.0, 0.0, 0.0],
            [1.0, 1.3, 0.0],
            [-1.0, 1.3, 0.0],
            [cos, sin, 0.0],
        ],
        None,
    );
    let pieces = frame.pieces(Some(&piece), tol);
    assert_eq!(pieces.len(), 2, "halved once");
    let mut turn = 0.0;
    for p in &pieces {
        let [a, b] = p.blocked();
        assert!(b - a < PI, "an arc of {} rad", b - a);
        turn += b - a;
    }
    // The two arcs cover the half turn between them (each a little wider than its part).
    assert!((short..short + 0.1).contains(&turn), "{turn}");
}

/// A control point that is not a number gives no arc (the whole turn is blocked), never one
/// that leaves it out.
#[test]
fn an_arc_of_points_not_finite_is_none() {
    let frame = about_z();
    let points = [
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(f64::NAN, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    assert!(frame.span(&points, 0.0).is_none());
    assert!(
        frame
            .span(
                &[Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                0.0
            )
            .is_some()
    );
}

/// Arcs that meet across the turn's end, and a piece turning back over its neighbour, are
/// found as pairs; two arcs share the angles they both reach.
#[test]
fn overlapping_arcs_are_paired_round_the_turn() {
    let piece = |a: f64, b: f64| Piece {
        arc: [a, b],
        pad: 0.0,
        runs: Some(1),
        on: [0.0, 1.0],
        heights: [0.0, 0.0],
        ends: [a, b],
        levels: [0.0, 0.0],
        travel: b - a,
    };
    let pieces = [piece(6.0, 6.5), piece(1.0, 2.0), piece(0.1, 0.3)];
    assert_eq!(overlapping_pairs(&pieces), vec![(0, 2)]);
    assert_eq!(overlap([6.0, 6.5], [0.1, 0.3]), vec![[0.1 + TAU, 6.5]]);
    assert!(overlap([1.0, 2.0], [0.1, 0.3]).is_empty());
}

/// A piece of a thread's edge that comes within its pad of a ruling's angle without crossing
/// it (a near miss) may meet the ruling anywhere over its hull's heights, not only at the end
/// nearer in angle: here both ends are below the ruling's vertex and the middle rises above
/// it, so a seam up the ruling is blocked from the vertex on. Read at its nearer end, the piece
/// would lie behind the vertex and be no matter.
#[test]
fn a_near_miss_piece_blocks_a_seam_over_its_whole_height_range() {
    let tol = 1e-3;
    let frame = about_z();
    // An arch on a cylinder of radius 10, 100 to 400 um short of the ruling at angle 0 (the pad
    // reaches tol / r = 100 um): its ends at height -2, its middle's control points at 6.
    let at = |angle: f64, z: f64| [10.0 * fmath::cos(angle), 10.0 * fmath::sin(angle), z];
    let arch = curve(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![
            at(-4e-5, -2.0),
            at(-3e-5, 6.0),
            at(-2e-5, 6.0),
            at(-1e-5, -2.0),
        ],
        None,
    );
    let pieces = frame.pieces(Some(&arch), tol);
    let [piece] = pieces.as_slice() else {
        panic!("{} pieces", pieces.len())
    };
    let reach =
        |along: &dyn Fn(f64) -> f64| match meets(&frame, Some(&arch), piece, 0.0, along, tol) {
            Meets::Hull(reach) => reach,
            Meets::Clear => panic!("the ruling passes within the piece's pad"),
            Meets::Once { d, .. } => {
                panic!("a crossing at {d}: the angle never reaches the ruling's")
            }
        };
    // From a vertex at height 0 up: the hull's lowest point is behind it.
    assert_eq!(reach(&|h| h), Some(0.0));
    // From a vertex at height -3 up: the whole hull is ahead, its lowest point 1 mm along.
    assert_eq!(reach(&|h| h + 3.0), Some(1.0));
    // From a vertex at height 7: up, the hull is behind it; down, its lowest point 1 mm along.
    assert_eq!(reach(&|h| h - 7.0), None);
    assert_eq!(reach(&|h| 7.0 - h), Some(1.0));
}

/// A loop winds more than a turn by the angles of its pieces' ends followed along it: a
/// helix's quarters one and a half turns round, then back down a turn and a half less a hair.
#[test]
fn a_loop_winds_by_its_pieces_ends_followed_along_it() {
    let quarter = |i: i32, way: f64| {
        let a = f64::from(i) * FRAC_PI_2;
        Piece {
            arc: [a, a + FRAC_PI_2],
            pad: 0.0,
            runs: Some(1),
            on: [0.0, 1.0],
            heights: [0.0, 0.0],
            ends: if way > 0.0 {
                [a, a + FRAC_PI_2]
            } else {
                [a + FRAC_PI_2, a]
            },
            levels: [0.0, 0.0],
            travel: FRAC_PI_2,
        }
    };
    let up: Vec<Piece> = (0..6).map(|i| quarter(i, 1.0)).collect();
    assert!(winds(&up));
    let mut round: Vec<Piece> = (0..4).map(|i| quarter(i, 1.0)).collect();
    assert!(!winds(&round));
    round.extend((0..4).rev().map(|i| quarter(i, -1.0)));
    assert!(!winds(&round), "out a turn and back is a turn wide");
}

/// A loop's pieces about `frame` in its order: each use `(curve, over, forward)` cut to its
/// NURBS form over `over`, its pieces turned where it runs backwards (as `pieces_of`).
fn loop_pieces(frame: &Perpendicular, uses: &[(&scx_curve::Curve, f64, f64, bool)]) -> Vec<Piece> {
    let mut out = Vec::new();
    for &(c, a, b, forward) in uses {
        let over = scx_num::extent1d::Extent1d::new(a, b).unwrap_or_else(|| panic!("{a} {b}"));
        let form = c.nurbs_form(over).unwrap_or_else(|e| panic!("{e:?}"));
        let mut own = frame.pieces(Some(&form.curve), 1e-6);
        if !forward {
            own.reverse();
            own = own.into_iter().map(Piece::reversed).collect();
        }
        out.extend(own);
    }
    out
}

/// A loop's whole turns about the axis (zzGP, PF5836): a rim's circle winds once, either way;
/// t2's window on a cone of radius 5 and tan a 1e-4 (two arcs at z -1 and -2 over angles
/// 0..0.5 and the two rulings between them) and the split shaft's half wall wind nothing; a
/// polyline round the axis whose knots crowd its first span winds once, though nine equal
/// parameter steps all fall within that span's eighth of a turn; a loop through the axis is not resolved.
#[test]
fn a_loops_turns_about_the_axis_are_read_from_its_pieces() {
    use scx_curve::{Circle, Curve, Line};
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    let frame = about_z();
    let tan = 1e-4;
    let circle = |z: f64| {
        let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X)
            .unwrap_or_else(|| panic!("frame"));
        Curve::Circle(
            Circle::new(f, Length::from_mm(5.0 + z * tan), Sense::Forward)
                .unwrap_or_else(|e| panic!("{e:?}")),
        )
    };
    let at = |t: f64, z: f64| {
        let r = 5.0 + z * tan;
        Point3::new(r * fmath::cos(t), r * fmath::sin(t), z)
    };
    let line =
        |p: Point3, q: Point3| Curve::Line(Line::new(p, q - p).unwrap_or_else(|e| panic!("{e:?}")));
    let rim = circle(0.0);
    assert_eq!(
        turns(&loop_pieces(&frame, &[(&rim, 0.0, TAU, true)])),
        Some(1)
    );
    assert_eq!(
        turns(&loop_pieces(&frame, &[(&rim, 0.0, TAU, false)])),
        Some(-1)
    );
    // The window: up the arc at z -1, down the ruling at 0.5, back along the arc at z -2,
    // up the ruling at 0.
    let (low, lower) = (circle(-1.0), circle(-2.0));
    let (r0, r1) = (
        line(at(0.0, -2.0), at(0.0, -1.0)),
        line(at(0.5, -1.0), at(0.5, -2.0)),
    );
    let window = [
        (&low, 0.0, 0.5, true),
        (&r1, 0.0, 1.0, true),
        (&lower, 0.0, 0.5, false),
        (&r0, 0.0, 1.0, true),
    ];
    assert_eq!(turns(&loop_pieces(&frame, &window)), Some(0));
    // The half wall: half the rim at z 0, the ruling up at pi, the half rim at z 10 back, the
    // ruling down at 0.
    let top = circle(10.0);
    let (up, down) = (
        line(at(PI, 0.0), at(PI, 10.0)),
        line(at(0.0, 10.0), at(0.0, 0.0)),
    );
    let wall = [
        (&rim, 0.0, PI, true),
        (&up, 0.0, 1.0, true),
        (&top, 0.0, PI, false),
        (&down, 0.0, 1.0, true),
    ];
    assert_eq!(turns(&loop_pieces(&frame, &wall)), Some(0));
    // Eight sides round the axis, the first over 0.99 of the parameter.
    let corners: Vec<[f64; 3]> = (0..=8)
        .map(|k| {
            let p = at(f64::from(k % 8) * TAU / 8.0, 0.0);
            [p.x, p.y, p.z]
        })
        .collect();
    let mut knots = vec![0.0, 0.0, 0.99];
    knots.extend((1..=6).map(|k| 0.99 + 0.01 * f64::from(k) / 7.0));
    knots.extend([1.0, 1.0]);
    let crowded = curve(1, knots, corners, None);
    let walk: Vec<f64> = (0..9)
        .map(|i| {
            let p = crowded
                .point(f64::from(i) / 8.0, Approach::Above)
                .unwrap_or_else(|e| panic!("{e:?}"));
            fmath::atan2(p[1], p[0])
        })
        .collect();
    assert!(
        walk.iter().all(|a| (0.0..TAU / 8.0).contains(a)),
        "{walk:?}"
    );
    let pieces = frame.pieces(Some(&crowded), 1e-6);
    assert_eq!(turns(&pieces), Some(1));
    // Through the axis: no arc of its own.
    let across = line(at(0.0, 0.0), at(PI, 0.0));
    let through = [(&across, 0.0, 1.0, true), (&rim, PI, TAU, true)];
    assert_eq!(turns(&loop_pieces(&frame, &through)), None);
}
