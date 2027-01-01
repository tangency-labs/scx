// Written for solidcorex. Apache-2.0.
//! Every expected place is worked out by hand from the cubic in the module text. Its weights
//! at a third are 7/27 for the chord, 4/27 and -2/27 for the tangents, at a half 1/2, 1/8 and
//! -1/8, at a quarter 5/32, 9/64 and -3/64.

use std::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

use super::*;
use scx_num::fmath;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn assert_close(found: Point3, wanted: Point3) {
    assert!(found.distance(wanted) < 1e-12, "{found:?} for {wanted:?}");
}

/// The four corners of a square of side 2 about the z axis, at each height.
fn squares(heights: &[f64]) -> Vec<Point3> {
    let square = |&z: &f64| {
        [
            p(1.0, 1.0, z),
            p(-1.0, 1.0, z),
            p(-1.0, -1.0, z),
            p(1.0, -1.0, z),
        ]
    };
    heights.iter().flat_map(square).collect()
}

/// The four walls between the squares whose first corners are `low` and `high`.
fn walls(low: usize, high: usize) -> impl Iterator<Item = Vec<usize>> {
    (0..4).map(move |i| vec![low + i, low + (i + 1) % 4, high + (i + 1) % 4, high + i])
}

/// Two open square tubes in one line, with a gap from z = 0 to z = 4.
fn two_tubes() -> (Vec<Point3>, Vec<Vec<usize>>) {
    let faces = walls(0, 4).chain(walls(8, 12)).collect();
    (squares(&[-1.0, 0.0, 4.0, 5.0]), faces)
}

/// Both tubes run along z, as the chords do, so the strands are straight for every blend.
#[test]
fn tubes_in_line_are_joined_by_evenly_spaced_rings() {
    let (points, faces) = two_tubes();
    let strands = [[4, 8], [5, 9], [6, 10], [7, 11]];
    for blend in [0.0, 0.3, 1.0] {
        let rings = bridge_rings(&points, &faces, &strands, 4, blend).unwrap();
        assert_eq!(rings.len(), 3);
        let wanted = squares(&[1.0, 2.0, 3.0]);
        for (&found, wanted) in rings.iter().flatten().zip(wanted) {
            assert_close(found, wanted);
        }
    }
    assert!(
        bridge_rings(&points, &faces, &strands, 1, 1.0)
            .unwrap()
            .is_empty()
    );
}

/// The pairing shifted by one corner: from (1, 1, 0) to (-1, 1, 4), a chord of (-2, 0, 4),
/// sqrt(20) long. Both tangents are (0, 0, sqrt 20). At a quarter they add 9/64 - 3/64 = 3/32
/// of it, at a half nothing, at three quarters -3/32.
#[test]
fn a_shifted_pairing_twists_the_bridge() {
    let (points, faces) = two_tubes();
    let strands = [[4, 9], [5, 10], [6, 11], [7, 8]];
    let rings = bridge_rings(&points, &faces, &strands, 4, 1.0).unwrap();
    let lift = 20f64.sqrt() * 3.0 / 32.0;
    let first: Vec<Point3> = rings.iter().map(|ring| ring[0]).collect();
    assert_close(first[0], p(0.6875, 1.0, 0.625 + lift));
    assert_close(first[1], p(0.0, 1.0, 2.0));
    assert_close(first[2], p(-0.6875, 1.0, 3.375 - lift));
    // A quarter turn about z carries each strand to the next.
    for ring in &rings {
        for i in 0..4 {
            let (a, b) = (ring[i], ring[(i + 1) % 4]);
            assert_close(b, p(-a.y, a.x, a.z));
        }
    }
}

/// A strip that comes up along z and one that goes off along x, 3 further and 3 higher. The
/// chord (3, 0, 3) is 3 sqrt 2 long. Halfway the strand is 3 sqrt 2 / 8 above and before the
/// chord's middle, and at a blend of a half it is half as far off.
#[test]
fn a_strand_turns_a_corner_with_its_faces() {
    let mut points = Vec::new();
    for y in [0.0, 1.0, 2.0] {
        points.extend([
            p(0.0, y, -1.0),
            p(0.0, y, 0.0),
            p(3.0, y, 3.0),
            p(4.0, y, 3.0),
        ]);
    }
    let faces = [0, 4].into_iter().flat_map(|i| {
        [
            vec![i, i + 1, i + 5, i + 4],
            vec![i + 2, i + 3, i + 7, i + 6],
        ]
    });
    let faces: Vec<_> = faces.collect();
    for (blend, off) in [
        (1.0, 3.0 * SQRT_2 / 8.0),
        (0.5, 3.0 * SQRT_2 / 16.0),
        (0.0, 0.0),
    ] {
        let rings = bridge_rings(&points, &faces, &[[5, 6]], 2, blend).unwrap();
        assert_close(rings[0][0], p(1.5 - off, 1.0, 1.5 + off));
    }
}

/// The strands from the hole of a [`plate`] with its first point at 0 to a square ring of points
/// from `second` on, in the order of [`squares`].
fn from_hole(second: [usize; 4]) -> [[usize; 2]; 4] {
    let mut strands = [[10, 0], [9, 0], [5, 0], [6, 0]];
    for (strand, second) in strands.iter_mut().zip(second) {
        strand[1] = second;
    }
    strands
}

/// A plate of 3 x 3 squares at height `z` with the middle one, 2 x 2 about the axis, open. Its
/// faces name the points from `first` on.
fn plate(z: f64, first: usize) -> (Vec<Point3>, Vec<Vec<usize>>) {
    let at = [-3.0, -1.0, 1.0, 3.0];
    let points = at.iter().flat_map(|&y| at.map(|x| p(x, y, z))).collect();
    let faces = (0..9)
        .filter(|&i| i != 4)
        .map(|i| first + i % 3 + 4 * (i / 3))
        .map(|low| vec![low, low + 1, low + 5, low + 4])
        .collect();
    (points, faces)
}

/// The plate and a tube `gap` above it, with the strands between them.
fn plate_and_tube(gap: f64) -> (Vec<Point3>, Vec<Vec<usize>>, [[usize; 2]; 4]) {
    let (mut points, mut faces) = plate(0.0, 0);
    points.extend(squares(&[gap, gap + 1.0]));
    faces.extend(walls(16, 20));
    (points, faces, from_hole([16, 17, 18, 19]))
}

/// Two plates `gap` apart, with the strands between their holes.
fn two_plates(gap: f64) -> (Vec<Point3>, Vec<Vec<usize>>, [[usize; 2]; 4]) {
    let (mut points, mut faces) = plate(0.0, 0);
    let (above, more) = plate(gap, 16);
    points.extend(above);
    faces.extend(more);
    (points, faces, from_hole([26, 25, 21, 22]))
}

/// At a corner of the hole two shared edges arrive, along -x and -y, so the strand leaves
/// diagonally into the hole. The tube is 3 above: a third of the way along the strand is
/// 3 * 4/27 = 4/9 nearer the axis and 3 (7/27 - 2/27) = 5/9 high.
#[test]
fn a_bridge_out_of_one_flat_wall_narrows_by_4_27ths_of_its_length() {
    let (points, faces, strands) = plate_and_tube(3.0);
    let ring = &bridge_rings(&points, &faces, &strands, 3, 1.0).unwrap()[0];
    let half = 1.0 - 4.0 / 9.0 * FRAC_1_SQRT_2;
    for (&found, corner) in ring.iter().zip(squares(&[0.0])) {
        assert_close(found, p(half * corner.x, half * corner.y, 5.0 / 9.0));
    }
}

/// Two plates 4 apart: both ends carry the strand inwards, so halfway up it is 4/4 = 1 nearer
/// the axis along its diagonal.
#[test]
fn a_bridge_between_two_flat_walls_narrows_by_a_quarter_of_its_length() {
    let (points, faces, strands) = two_plates(4.0);
    let ring = &bridge_rings(&points, &faces, &strands, 2, 1.0).unwrap()[0];
    let half = 1.0 - FRAC_1_SQRT_2;
    for (&found, corner) in ring.iter().zip(squares(&[0.0])) {
        assert_close(found, p(half * corner.x, half * corner.y, 2.0));
    }
}

/// The corners of the holes lie sqrt 2 from the axis. Between two plates they meet there at a
/// gap of 4 sqrt 2 = 5.657, between a plate and a tube at 27/4 sqrt 2 = 9.546. At half the blend
/// both ends carry the strand half as far, so twice the gap is reached.
#[test]
fn a_bridge_that_would_turn_inside_out_is_refused() {
    let builds = |(points, faces, strands): (Vec<_>, Vec<_>, [_; 4]), rows, blend| {
        bridge_rings(&points, &faces, &strands, rows, blend).is_ok()
    };
    assert!(builds(two_plates(5.65), 2, 1.0));
    assert!(!builds(two_plates(5.66), 2, 1.0));
    assert!(!builds(two_plates(50.0), 2, 1.0));
    assert!(builds(two_plates(11.31), 2, 0.5));
    assert!(!builds(two_plates(11.32), 2, 0.5));
    assert!(builds(two_plates(1_000.0), 64, 0.0));
    assert!(builds(plate_and_tube(9.54), 3, 1.0));
    assert!(!builds(plate_and_tube(9.55), 3, 1.0));
}

/// Two plates `h` apart, the pairing shifted by one corner: a chord is `c = sqrt(h^2 + 4)` long and
/// goes from one diagonal, sqrt 2 from the axis, to the next. A third of the way the cubic has
/// 20/27 of its first point and 7/27 of its last, and is drawn in along the two diagonals by 4/27
/// and 2/27 of `c`. So the first of three rows' two rings is at `20/27 sqrt 2 - 4/27 c` on the one
/// and `7/27 sqrt 2 - 2/27 c` on the other, and the second ring at the same two the other way
/// round. Halfway between the rings all strands meet on the axis if those add up to nothing:
/// `sqrt 2 = 6/27 c`, so `c = 4.5 sqrt 2` and `h = sqrt 36.5 = 6.0415`. The straight strands stay
/// 0.71 of the width apart, and on the rings the way still points as theirs does up to `h = 6.33`.
#[test]
fn a_twisted_bridge_that_turns_inside_out_between_two_rings_is_refused() {
    let shifted = |gap: f64, rows| {
        let (points, faces, _) = two_plates(gap);
        bridge_rings(&points, &faces, &from_hole([25, 21, 22, 26]), rows, 1.0)
    };
    let ring = &shifted(5.9, 3).unwrap()[0];
    let chord = (5.9f64 * 5.9 + 4.0).sqrt();
    let own = 20.0 / 27.0 * SQRT_2 - 4.0 / 27.0 * chord;
    let other = 7.0 / 27.0 * SQRT_2 - 2.0 / 27.0 * chord;
    for q in ring {
        let from_axis = q.to_vec().dot(q.to_vec()) - q.z * q.z;
        assert!(
            (from_axis - own * own - other * other).abs() < 1e-12,
            "{q:?}"
        );
    }
    assert!(shifted(6.03, 3).is_ok());
    for gap in [6.05, 6.2, 6.3, 6.5, 50.0] {
        let why = shifted(gap, 3).unwrap_err().to_string();
        assert!(why.contains("inside out"), "{gap}: {why}");
    }
    // The strands themselves meet halfway at c = 4 sqrt 2, h = sqrt 28 = 5.29, and with a ring there
    // it is refused from that height on.
    for rows in [2, 4] {
        assert!(shifted(5.29, rows).is_ok() && shifted(5.3, rows).is_err());
    }
}

/// A pairing shifted by half a turn: each strand goes to the corner across, so all four meet on
/// the axis halfway. With an odd number of rows no ring lies there. Shifted by one corner the
/// strands keep 1/sqrt 2 of the way out.
#[test]
fn half_a_turn_is_refused_whatever_the_number_of_rows() {
    let (near, faces) = two_tubes();
    let shifted = |by: usize| [0, 1, 2, 3].map(|i| [4 + i, 8 + (i + by) % 4]);
    let far: Vec<Point3> = near
        .iter()
        .map(|&q| q + Vec3::new(50_000.1, 40_000.3, 30_000.7))
        .collect();
    for points in [&near, &far] {
        for blend in [0.0, 0.5, 1.0] {
            let made = |by, rows| bridge_rings(points, &faces, &shifted(by), rows, blend);
            for rows in [1, 2, 3, 4, 5, 15, 63, 64] {
                let why = made(2, rows).unwrap_err().to_string();
                assert!(why.contains("with less twist"), "{rows}: {why}");
                assert!(made(1, rows).is_ok() && made(3, rows).is_ok());
            }
        }
    }
}

/// The two tubes, the upper one `size` times as wide and turned about the axis, so that each
/// strand of the plain pairing turns by `degrees`.
fn turned_tubes(size: f64, degrees: f64) -> (Vec<Point3>, Vec<Vec<usize>>) {
    let (mut points, faces) = two_tubes();
    let turn = degrees.to_radians();
    let (sin, cos) = (size * fmath::sin(turn), size * fmath::cos(turn));
    for q in points.iter_mut().skip(8) {
        *q = p(cos * q.x - sin * q.y, sin * q.x + cos * q.y, q.z);
    }
    (points, faces)
}

/// Straight strands turned by `a` come within `cos(a/2)` of the width without the twist, for
/// openings of different size too: that width is `1 - t + t size` of the first opening's, and the
/// way comes nearest where both openings have an equal part in it, at `t = 1/(1 + size)`. For sizes
/// 1, 1.5 and 2 that is 1/2, 2/5 and 1/3: between two rings of three rows, of three and of five.
/// Only at 180 degrees do the strands meet; just before and after they pass on one side.
#[test]
fn a_turn_is_refused_only_where_the_strands_meet() {
    let strands = [[4, 8], [5, 9], [6, 10], [7, 11]];
    for (size, rows) in [(1.0, 3), (1.5, 3), (2.0, 5), (1.0, 1), (1.0, 2), (2.0, 3)] {
        for blend in [0.0, 0.5, 1.0] {
            let made = |degrees| {
                let (points, faces) = turned_tubes(size, degrees);
                bridge_rings(&points, &faces, &strands, rows, blend)
            };
            for degrees in [
                150.0, 168.0, 169.0, 175.0, 179.0, 179.9, 180.1, 185.0, 191.0,
            ] {
                let made = made(degrees);
                assert!(made.is_ok(), "{size} {rows} {blend} {degrees}: {made:?}");
            }
            let why = made(180.0).unwrap_err().to_string();
            assert!(why.contains("with less twist"), "{size}: {why}");
        }
    }
    // Halfway between a corner, sqrt 2 from the axis, and the same corner turned by 178 degrees.
    let (points, faces) = turned_tubes(1.0, 178.0);
    let ring = &bridge_rings(&points, &faces, &strands, 2, 0.0).unwrap()[0];
    for q in ring {
        let from_axis = q.distance(p(0.0, 0.0, 2.0));
        let wanted = SQRT_2 * fmath::cos(89f64.to_radians());
        assert!((from_axis - wanted).abs() < 1e-12, "{q:?}");
    }
}

/// Half a turn onto an opening whose corners are each moved by a tenth of their distance from the
/// axis, so that halfway the ring is a square of a twentieth of the size. No two strands meet.
/// Where the moves are those of the corners turned by 60 degrees, that small square runs round as
/// the openings do, and the bridge is a turn of about 175 degrees. Where they are those of the
/// corners mirrored about the line at 30 degrees, it runs round the other way: the bridge has
/// turned over on the way there and turns back after it, so it runs through itself.
#[test]
fn uneven_half_turns_are_refused_where_the_strands_pass_on_both_sides() {
    let (sin, cos) = (
        fmath::sin(60f64.to_radians()),
        fmath::cos(60f64.to_radians()),
    );
    let half_turn = |mirrored: bool| {
        let (mut points, faces) = two_tubes();
        for q in points.iter_mut().skip(8) {
            let y = if mirrored { -q.y } else { q.y };
            let (dx, dy) = (cos * q.x - sin * y, sin * q.x + cos * y);
            *q = p(0.1 * dx - q.x, 0.1 * dy - q.y, q.z);
        }
        (points, faces)
    };
    let strands = [[4, 8], [5, 9], [6, 10], [7, 11]];
    for rows in [1, 2, 3, 4, 5, 64] {
        for blend in [0.0, 1.0] {
            let made = |mirrored| {
                let (points, faces) = half_turn(mirrored);
                bridge_rings(&points, &faces, &strands, rows, blend)
            };
            assert!(made(false).is_ok(), "{rows} {blend}");
            let why = made(true).unwrap_err().to_string();
            assert!(why.contains("with less twist"), "{rows} {blend}: {why}");
        }
    }
}

/// A handle: two tubes side by side that both come up to z = 0, about x = 0 and x = 5, each strand
/// to the corner mirrored at the middle. The inner chords are 3 long and the outer ones 7. Halfway
/// a strand is a quarter of its chord up, so the inner ones are at 0.75 and the outer ones at 1.75,
/// above each other. With the second tube's outer wall 0.1 further out and lower, the outer chord
/// is sqrt(7.1^2 + 0.1^2) long, and the straight strands, 0.07 apart, point down and not up.
#[test]
fn a_handles_strands_rise_over_each_other() {
    let handle = |off: f64| -> (Vec<Point3>, Vec<Vec<usize>>) {
        let second = |q: &Point3| {
            if q.x > 0.0 {
                p(6.0 + off, q.y, q.z - off)
            } else {
                p(4.0, q.y, q.z)
            }
        };
        let first = squares(&[-1.0, 0.0]);
        let both = first.iter().copied().chain(first.iter().map(second));
        (both.collect(), walls(0, 4).chain(walls(8, 12)).collect())
    };
    // The corners are (1, 1), (-1, 1), (-1, -1), (1, -1); the mirror swaps the two of each side.
    let strands = [[4, 13], [5, 12], [6, 15], [7, 14]];
    for off in [0.0, 0.1] {
        let (points, faces) = handle(off);
        let ring = &bridge_rings(&points, &faces, &strands, 2, 1.0).unwrap()[0];
        let outer = ((7.0 + off) * (7.0 + off) + off * off).sqrt() / 4.0 - off / 2.0;
        let (inner, outer) = ((2.5, 0.75), (2.5 + off / 2.0, outer));
        for (&found, ((x, z), y)) in
            ring.iter()
                .zip([(inner, 1.0), (outer, 1.0), (outer, -1.0), (inner, -1.0)])
        {
            assert_close(found, p(x, y, z));
        }
        // No ring lies halfway with three rows, and the strands still stay apart.
        assert!(bridge_rings(&points, &faces, &strands, 3, 1.0).is_ok());
        for rows in [2, 3] {
            let made = |blend| bridge_rings(&points, &faces, &strands, rows, blend);
            if off > 0.0 {
                // Straight, the outer strands pass 0.05 under the inner ones.
                assert!(made(0.0).is_ok());
            } else {
                // However little they rise over them, they stay apart. Straight they meet.
                assert!(made(0.01).is_ok());
                let why = made(0.0).unwrap_err().to_string();
                assert!(why.contains("with less twist"), "{why}");
            }
        }
        // The strands of a single row are straight.
        let single = bridge_rings(&points, &faces, &strands, 1, 1.0);
        assert_eq!(single.is_ok(), off > 0.0);
    }
}

/// The same handle with both tubes leaning by 2 degrees toward each other. Halfway the straight
/// strands of the inner and the outer side are 2 sin 2 = 0.07 apart, and near there the way from
/// the one strand to the other points against theirs, but it is over 1/2 long: the outer strand
/// passes well over the inner one.
#[test]
fn a_handle_that_leans_a_little_is_built() {
    let first = squares(&[-1.0, 0.0]);
    let turn = 2f64.to_radians();
    let lean = |q: &Point3, side: f64| {
        let (sin, cos) = (side * fmath::sin(turn), fmath::cos(turn));
        p(cos * q.x + sin * q.z, q.y, cos * q.z - sin * q.x)
    };
    let second = first
        .iter()
        .map(|q| lean(q, -1.0) + Vec3::new(5.0, 0.0, 0.0));
    let points: Vec<_> = first.iter().map(|q| lean(q, 1.0)).chain(second).collect();
    let faces: Vec<_> = walls(0, 4).chain(walls(8, 12)).collect();
    let strands = [[4, 13], [5, 12], [6, 15], [7, 14]];
    for rows in [2, 3, 5] {
        let rings = bridge_rings(&points, &faces, &strands, rows, 1.0).unwrap();
        for ring in &rings {
            assert!(ring[0].distance(ring[1]) > 0.5, "{rows}: {ring:?}");
        }
    }
}

/// Two strands that end in one point may run together, and so may one given twice.
#[test]
fn strands_that_share_a_point_are_not_a_crossing() {
    let (points, faces) = two_tubes();
    for strands in [[[4, 8], [5, 8]], [[4, 8], [4, 8]]] {
        assert!(bridge_rings(&points, &faces, &strands, 4, 0.0).is_ok());
    }
}

/// Three faces round point 0, whose two shared edges arrive from both sides along one line and
/// cancel: the middles of the faces decide. By symmetry the way out is along y. The first face's
/// middle is straight above, the other two pull up less than it pushes down.
#[test]
fn shared_edges_that_cancel_leave_the_direction_to_the_faces_middles() {
    let points = [
        p(0.0, 0.0, 0.0),
        p(5.0, 0.0, 0.0),
        p(5.0, 5.0, 0.0),
        p(-5.0, 5.0, 0.0),
        p(-5.0, 0.0, 0.0),
        p(-5.0, -5.0, 0.0),
        p(-1.0, -5.0, 0.0),
        p(1.0, -5.0, 0.0),
        p(5.0, -5.0, 0.0),
        p(0.0, 0.0, 4.0),
    ];
    let faces = [vec![0, 1, 2, 3, 4], vec![0, 4, 5, 6], vec![0, 7, 8, 1]];
    let rings = bridge_rings(&points, &faces, &[[0, 9]], 2, 1.0).unwrap();
    // The middles lie at (0, 2) and (±2.75, -2.5): twice 2.5/3.72 is 1.35 up, 1 down. The strand
    // is 4 long, leaves along y and arrives along the chord. Halfway that is 4/8 aside, and 4/2 - 4/8
    // high.
    assert_close(rings[0][0], p(0.0, 0.5, 1.5));
}

/// Three spokes at 120 degrees with a face between each two: their directions add up to nothing,
/// and so do those from the faces' middles, so the strand is straight. At 93,000 mm from the
/// origin rounding leaves about 1e-8 of the sum, which must not become the direction.
#[test]
fn what_rounding_leaves_of_a_sum_is_no_direction() {
    let e = 1e-3;
    let spoke = |k: i32, far: f64| {
        let turn = 0.3 + f64::from(k) * std::f64::consts::TAU / 6.0;
        p(far * fmath::cos(turn), far * fmath::sin(turn), 0.0)
    };
    let faces = [vec![0, 1, 2, 3], vec![0, 3, 4, 5], vec![0, 5, 6, 1]];
    for away in [Vec3::ZERO, Vec3::new(70_000.1, 60_000.3, 10_000.7)] {
        let mut points = vec![p(0.0, 0.0, 0.0)];
        points.extend((0..6).map(|k| spoke(k, if k % 2 == 0 { e } else { 1.7 * e })));
        points.push(p(0.0, 0.0, e));
        let moved: Vec<Point3> = points.iter().map(|&q| q + away).collect();
        let rings = bridge_rings(&moved, &faces, &[[0, 7]], 2, 1.0).unwrap();
        let found = rings[0][0] - away;
        assert!(found.distance(p(0.0, 0.0, e / 2.0)) < 1e-9, "{found:?}");
    }
}

/// The corner (1, 1, 0) of a single square has no shared edge: its strand leaves away from the
/// square's middle. The other end has no face and takes the chord (0, 0, 2) for its tangent:
/// halfway, 2/8 out along the diagonal and 1 - 2/8 high.
#[test]
fn a_sheets_corner_leaves_diagonally_and_a_bare_point_along_the_chord() {
    let points = [
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
        p(1.0, 1.0, 2.0),
    ];
    let faces = [vec![0, 1, 2, 3]];
    let rings = bridge_rings(&points, &faces, &[[2, 4]], 2, 1.0).unwrap();
    let out = 1.0 + 0.25 * FRAC_1_SQRT_2;
    assert_close(rings[0][0], p(out, out, 0.75));
    let bare = bridge_rings(&points, &[], &[[2, 4]], 2, 1.0).unwrap();
    assert_close(bare[0][0], p(1.0, 1.0, 1.0));
}

#[test]
fn input_no_bridge_can_have_is_refused() {
    let (points, faces) = two_tubes();
    let one = [[4, 8]];
    let refused = |points: &[Point3], faces: &[Vec<usize>], strands: &[[usize; 2]], rows, blend| {
        bridge_rings(points, faces, strands, rows, blend).is_err()
    };
    assert!(!refused(&points, &faces, &one, MAX_ROWS, 1.0));
    assert!(refused(&points, &faces, &one, 0, 1.0));
    assert!(refused(&points, &faces, &one, MAX_ROWS + 1, 1.0));
    assert!(refused(&points, &faces, &[], 2, 1.0));
    assert!(refused(
        &points,
        &faces,
        &vec![[4, 8]; MAX_STRANDS + 1],
        2,
        1.0
    ));
    for blend in [-0.1, 1.1, f64::NAN] {
        assert!(refused(&points, &faces, &one, 2, blend));
    }
    assert!(refused(&points, &faces, &[[4, 16]], 2, 1.0));
    assert!(refused(&points, &[vec![4, 5, 16]], &one, 2, 1.0));
    for bad in [f64::NAN, f64::INFINITY, 2.0 * COORDINATE_LIMIT] {
        let mut points = points.clone();
        points[8].z = bad;
        assert!(refused(&points, &faces, &one, 2, 1.0));
    }
    // Both ends lie on the budget's edge and their tangents point out of it:
    // a quarter of the way along, the strand is about 6,600 mm outside.
    let edge = [p(COORDINATE_LIMIT, 0.0, 0.0), p(0.0, COORDINATE_LIMIT, 0.0)];
    let inside = [
        p(COORDINATE_LIMIT - 1.0, 0.0, 0.0),
        p(0.0, COORDINATE_LIMIT - 1.0, 0.0),
    ];
    let points = [edge, inside].concat();
    let faces = [vec![0, 2, 2], vec![1, 3, 3]];
    assert!(refused(&points, &faces, &[[0, 1]], 4, 1.0));
    assert!(!refused(&points, &faces, &[[0, 1]], 4, 0.0));
}

/// The second opening walked the wrong way round. Paired about a diagonal, two corners keep their
/// place and the two that lie opposite change theirs: only those meet, on the axis. Paired about
/// the middle of a side, corners beside each other change places.
#[test]
fn openings_that_run_against_each_other_are_refused() {
    let (points, faces) = two_tubes();
    let diagonal = [[4, 8], [5, 11], [6, 10], [7, 9]];
    let side = [[4, 11], [5, 10], [6, 9], [7, 8]];
    for strands in [diagonal, side] {
        for rows in [1, 2, 3, 4, 7] {
            for blend in [0.0, 1.0] {
                let why = bridge_rings(&points, &faces, &strands, rows, blend).unwrap_err();
                assert!(why.to_string().contains("with less twist"), "{rows}: {why}");
            }
        }
    }
}

/// Without faces no strand is known to be beside another. Half a turn is refused all the same.
#[test]
fn half_a_turn_is_refused_without_faces() {
    let (points, _) = two_tubes();
    let made = |by: usize| {
        let strands = [0, 1, 2, 3].map(|i| [4 + i, 8 + (i + by) % 4]);
        bridge_rings(&points, &[], &strands, 3, 1.0)
    };
    assert!(made(0).is_ok() && made(1).is_ok() && made(2).is_err());
}

/// Neither the order of the strands nor which opening comes first changes the bridge.
#[test]
fn a_bridge_does_not_depend_on_the_order_of_its_strands_or_openings() {
    let (points, faces) = turned_tubes(1.5, 70.0);
    let strands = [[4, 8], [5, 9], [6, 10], [7, 11]];
    let shuffled = [2, 0, 3, 1];
    let rings = bridge_rings(&points, &faces, &strands, 5, 0.7).unwrap();
    let other = shuffled.map(|i: usize| strands[i]);
    let other = bridge_rings(&points, &faces, &other, 5, 0.7).unwrap();
    let back = strands.map(|[from, to]| [to, from]);
    let back = bridge_rings(&points, &faces, &back, 5, 0.7).unwrap();
    for (row, ring) in rings.iter().enumerate() {
        for (slot, &strand) in shuffled.iter().enumerate() {
            assert_eq!(other[row][slot], ring[strand]);
        }
        for (&found, &wanted) in back[3 - row].iter().zip(ring) {
            assert_close(found, wanted);
        }
    }
}

/// Two tubes that lie in the gap between their own far openings, at z = 0 and 4. At a blend of 1
/// a strand sets out down along its wall's direction, away from the other opening. A quarter of
/// the way it is 4 (5/32 - 9/64 + 3/64) = 1/4 high, with straight strands 1.
#[test]
fn openings_that_face_away_from_each_other_are_joined_through_the_cage() {
    let points = squares(&[1.0, 0.0, 4.0, 3.0]);
    let faces: Vec<_> = walls(0, 4).chain(walls(8, 12)).collect();
    let strands = [[4, 8], [5, 9], [6, 10], [7, 11]];
    for (blend, height) in [(0.0, 1.0), (1.0, 0.25)] {
        let ring = &bridge_rings(&points, &faces, &strands, 4, blend).unwrap()[0];
        for (&found, wanted) in ring.iter().zip(squares(&[height])) {
            assert_close(found, wanted);
        }
    }
}

/// The caller hears of the work before it is done and can end the bridge at any of it with its
/// own error: 16 points and 32 face corners, three rings of 4, then each strand with those after
/// it, 4 rows for each two that are beside each other, none that a twist draws together,
/// and the 16 faces, before each of the four rows and each face is looked at. Between
/// them come the pieces of the strands.
#[test]
fn the_work_is_told_before_it_is_done_and_a_stop_comes_out_as_itself() {
    #[derive(Debug, PartialEq)]
    enum Ended {
        Cage(CageError),
        Stopped(usize),
    }
    impl From<CageError> for Ended {
        fn from(cause: CageError) -> Self {
            Self::Cage(cause)
        }
    }
    let (points, faces) = two_tubes();
    let strands = [[4, 8], [5, 9], [6, 10], [7, 11]];
    let told = |stop: usize| {
        let mut work = Vec::new();
        let done = bridge_rings_watched(&points, &faces, &strands, 4, 1.0, |size| {
            if work.len() == stop {
                return Err(Ended::Stopped(stop));
            }
            work.push(size);
            Ok(())
        });
        (work, done)
    };
    let (work, done) = told(usize::MAX);
    assert!(done.is_ok());
    // Then the 20 corners of the strands, 5 by 5, and their 16 pieces; last the 16 faces.
    let first = [
        48, 4, 4, 4, 4, 4, 4, 3, 4, 2, 4, 1, 4, 3, 2, 1, 0, 20, 5, 5, 5, 5, 16,
    ];
    assert!(work.starts_with(&first), "{work:?}");
    let faces = [16, 4, 4, 4, 4, 1];
    assert!(
        work[first.len()..].windows(6).any(|w| w == faces),
        "{work:?}"
    );
    for stop in 0..work.len() {
        let (work, done) = told(stop);
        assert_eq!((work.len(), done), (stop, Err(Ended::Stopped(stop))));
    }
}

/// Six and eight points joined with strands that share points: the triangle between two strands
/// from one point and the faces beside it are no crossing.
#[test]
fn faces_that_share_corners_are_not_a_crossing() {
    let ring = |n: u32, z: f64| {
        (0..n).map(move |i| {
            let turn = std::f64::consts::TAU * f64::from(i) / f64::from(n);
            p(fmath::cos(turn), fmath::sin(turn), z)
        })
    };
    let points: Vec<Point3> = ring(6, 0.0)
        .chain(ring(6, -1.0))
        .chain(ring(8, 3.0))
        .chain(ring(8, 4.0))
        .collect();
    let wall = |low: usize, high: usize, n: usize| {
        (0..n).map(move |i| vec![low + i, low + (i + 1) % n, high + (i + 1) % n, high + i])
    };
    let faces: Vec<_> = wall(6, 0, 6).chain(wall(12, 20, 8)).collect();
    let strands: Vec<[usize; 2]> = (0..8).map(|i| [(i * 3 + 2) / 4 % 6, 12 + i]).collect();
    for rows in [1, 2, 5] {
        for blend in [0.0, 1.0] {
            let made = bridge_rings(&points, &faces, &strands, rows, blend);
            assert!(made.is_ok(), "{rows} {blend}: {made:?}");
        }
    }
}

/// Whether the closed line through `ring`, seen along z, crosses itself: a look of its own at what
/// the bridge should be refused for.
fn crosses_itself(ring: &[Point3]) -> bool {
    let n = ring.len();
    let side =
        |a: Point3, b: Point3, c: Point3| (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    (0..n).any(|i| {
        (i + 2..n).filter(|&j| (j + 1) % n != i).any(|j| {
            let [a, b, c, d] = [ring[i], ring[(i + 1) % n], ring[j], ring[(j + 1) % n]];
            side(a, b, c) * side(a, b, d) <= 0.0 && side(c, d, a) * side(c, d, b) <= 0.0
        })
    })
}

/// 600 pairs of uneven openings of 4 to 12 points, turned by 150 to 180 degrees: a bridge of
/// straight strands is cut at 400 heights, and at 2,000 more about its waist. None whose cut
/// crosses itself is built, though the strands alone miss some. A few others may be refused.
#[test]
fn no_uneven_bridge_that_runs_through_itself_is_built() {
    let mut state = 4_u64;
    let mut random = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as f64 / f64::from(1_u32 << 31)
    };
    // crossing: refused by the strands, refused by the faces, built; apart: the same three.
    let mut counts = [[0; 3]; 2];
    for case in 0..600 {
        let n = [4, 5, 6, 8, 12][case % 5];
        let degrees = [150.0, 165.0, 170.0, 174.0, 177.0, 179.0, 180.0][case % 7];
        let noise = [0.004, 0.02, 0.1][case % 3];
        let size = [1.0, 1.5, 2.0][case / 3 % 3];
        let mut ring = |z: f64, by: f64, size: f64| -> Vec<Point3> {
            (0..n)
                .map(|i| {
                    let turn = std::f64::consts::TAU * i as f64 / n as f64 + by;
                    let mut off = || noise * (random() + random() - 1.0);
                    p(
                        size * (fmath::cos(turn) + off()),
                        size * (fmath::sin(turn) + off()),
                        z,
                    )
                })
                .collect()
        };
        let (low, high) = (
            ring(0.0, 0.0, 1.0),
            ring(4.0, f64::to_radians(degrees), size),
        );
        if crosses_itself(&low) || crosses_itself(&high) {
            continue;
        }
        let waist = 1.0 / (1.0 + size);
        let everywhere = (0..=400).map(|k| f64::from(k) / 400.0);
        let near = (-1_000..=1_000).map(|k| waist + f64::from(k) * 5e-5);
        let crosses = everywhere.chain(near).any(|t| {
            let ends = low.iter().zip(&high);
            crosses_itself(&ends.map(|(&a, &b)| a + (b - a) * t).collect::<Vec<_>>())
        });
        let points = [low, high].concat();
        // An opening's own outline is face enough to say which points are beside each other.
        let faces = [(0..n).collect(), (n..2 * n).collect()];
        let strands: Vec<_> = (0..n).map(|i| [i, n + i]).collect();
        let slot = match bridge_rings(&points, &faces, &strands, 4, 0.0) {
            Ok(_) => 2,
            Err(why) if why.to_string().contains("runs through itself") => 1,
            Err(_) => 0,
        };
        counts[usize::from(!crosses)][slot] += 1;
    }
    println!("crossing, then apart: strands refuse, faces refuse, built: {counts:?}");
    let [[_, by_faces, built], [strands, faces, good]] = counts;
    assert_eq!(built, 0, "{counts:?}");
    assert!(by_faces > 0 && good > 300, "{counts:?}");
    assert!(100 * (strands + faces) < good, "{counts:?}");
}

/// Straight strands on tilted openings. The first runs along (3t, 0, 3t), the second from (2, 0, 0)
/// to (0, `aside`, `high`), at the part u of its way. Where `aside` is 0 they meet at
/// u = 2/(2 + high) and t = high u/3: at (1, 0, 1) for a height of 2, a third of the way along the
/// one and half along the other. That is in one row or in two. A little aside they pass each other.
#[test]
fn strands_that_meet_at_different_parts_of_their_ways_are_refused() {
    let made = |high: f64, aside: f64, rows, back: bool| {
        let points = [
            p(0.0, 0.0, 0.0),
            p(2.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(3.0, 0.0, 3.0),
            p(0.0, aside, high),
            p(1.0, -1.0, 4.0),
        ];
        let strands = [[0, 3], [1, 4], [2, 5]].map(|[a, b]| if back { [b, a] } else { [a, b] });
        bridge_rings(&points, &[], &strands, rows, 0.0)
    };
    for rows in [1, 2, 3, 4, 7, 64] {
        for back in [false, true] {
            for high in [1.5, 2.0, 3.0] {
                let why = made(high, 0.0, rows, back).unwrap_err().to_string();
                assert!(why.contains("meet"), "{high} {rows}: {why}");
            }
            for high in [1.5, 2.0] {
                for aside in [-0.01, 0.01] {
                    let made = made(high, aside, rows, back);
                    assert!(made.is_ok(), "{high} {aside} {rows}: {made:?}");
                }
            }
        }
    }
}

/// Two strands from one point, or from two that lie on each other. To ends behind each other they
/// run along each other; to ends beside each other they only share the point.
#[test]
fn strands_from_one_point_may_not_run_along_each_other() {
    let made = |second: Point3, from: usize, rows| {
        let points = [p(0.0, 0.0, 0.0), p(0.0, 0.0, 2.0), second, p(0.0, 0.0, 0.0)];
        bridge_rings(&points, &[], &[[0, 1], [from, 2]], rows, 0.0)
    };
    for from in [0, 3] {
        for rows in [1, 3] {
            assert!(made(p(0.0, 0.0, 4.0), from, rows).is_err());
            assert!(made(p(0.01, 0.0, 4.0), from, rows).is_ok());
        }
    }
}

/// Sixteen rows of strands beside each other, a ten-thousandth apart: as much work far from the
/// origin as at it, but for a few steps.
#[test]
fn a_moved_bridge_costs_the_same_work() {
    for n in [16, 64] {
        let told = |x: f64| {
            let at = |z: f64| (0..n).map(move |i| p(x, 1e-4 * i as f64, z));
            let points: Vec<Point3> = at(0.0).chain(at(0.01)).collect();
            let strands: Vec<_> = (0..n).map(|i| [i, n + i]).collect();
            let mut work = 0;
            let made = bridge_rings_watched(&points, &[], &strands, 16, 0.0, |size| {
                work += size;
                Ok::<(), CageError>(())
            });
            assert!(made.is_ok(), "{n} {x}: {made:?}");
            work
        };
        let (here, moved) = (told(0.0), told(10_000.0));
        println!("{n} strands: work {here}, moved {moved}");
        assert!(here.abs_diff(moved) * 50 <= here, "{here} and {moved}");
    }
}
