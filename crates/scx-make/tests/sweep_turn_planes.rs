// Written for solidcorex. Apache-2.0.
//! `sweep_solid` by a turn of a body bounded by planes at any angle to the axis (BB2, the
//! pin's `swept_volume` prism route): the body united with what each front piece of its faces
//! sweeps.
//!
//! Truth, independent of the build: the swept solid's section by each plane square to the
//! axis is the area the body's section (a convex polygon, from the block's corners) sweeps
//! in that plane, so the volume is the integral over height of `sweep_turn`'s truth integral
//! (`swept_area`: the measure of the lengthened arcs on each circle, a union on the circle,
//! integrated over the radius), taken between the heights of the block's corners. No kernel
//! call; orbits that meet the block twice (a circle past a corner) are counted once.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Motion, Route, SweepSolidError, SweepSolidRefusal, Swept, block, sweep_solid};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::sweep_turn::{integrate, swept_area};

fn doc() -> Document {
    Document::default()
}

fn turn_about(
    body: &Brep,
    origin: Point3,
    axis: Vec3,
    angle: f64,
) -> Result<Swept, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_solid(
        body,
        &Motion::Turn {
            origin,
            axis,
            angle,
        },
        &mut cx,
    )
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn is_solid(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
}

/// The block of `size` at `frame` (its corner at the origin, along `x`, `y`, `z`).
fn tilted_block(frame: &Frame, size: [f64; 3]) -> Brep {
    block(
        frame,
        size.map(Length::from_mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The block's corners in the frame of the axis (origin `o`, `z` along unit `k`).
fn axis_corners(frame: &Frame, size: [f64; 3], o: Point3, k: Vec3) -> Vec<[f64; 3]> {
    let ex = if k.cross(Vec3::X).length() > 0.5 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let x = (ex - k * ex.dot(k)).normalized().unwrap().as_vec();
    let y = k.cross(x);
    let e = [
        frame.x().as_vec() * size[0],
        frame.y().as_vec() * size[1],
        frame.z().as_vec() * size[2],
    ];
    let mut out = Vec::new();
    for i in 0..8 {
        let mut p = frame.origin();
        for (b, ei) in e.iter().enumerate() {
            if i >> b & 1 == 1 {
                p += *ei;
            }
        }
        let d = p - o;
        out.push([d.dot(x), d.dot(y), d.dot(k)]);
    }
    out
}

/// The block's section at height `h` (corners as [`axis_corners`] gives them, bit `b` of the
/// index along edge `b`): a convex polygon, counter-clockwise.
fn section(c: &[[f64; 3]], h: f64) -> Vec<[f64; 2]> {
    let mut pts: Vec<[f64; 2]> = Vec::new();
    for i in 0..8usize {
        for b in 0..3 {
            let j = i | (1 << b);
            if j == i {
                continue;
            }
            let (Some(&p), Some(&q)) = (c.get(i), c.get(j)) else {
                continue;
            };
            if (p[2] - h) * (q[2] - h) <= 0.0 && p[2] != q[2] {
                let t = (h - p[2]) / (q[2] - p[2]);
                pts.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
            }
        }
    }
    let n = pts.len() as f64;
    let m = pts
        .iter()
        .fold([0.0, 0.0], |a, p| [a[0] + p[0] / n, a[1] + p[1] / n]);
    pts.sort_by(|a, b| {
        fmath::atan2(a[1] - m[1], a[0] - m[0]).total_cmp(&fmath::atan2(b[1] - m[1], b[0] - m[0]))
    });
    pts
}

fn slice_truth(frame: &Frame, size: [f64; 3], o: Point3, k: Vec3, angle: f64) -> f64 {
    let c = axis_corners(frame, size, o, k);
    let mut hs: Vec<f64> = c.iter().map(|p| p[2]).collect();
    hs.sort_by(f64::total_cmp);
    hs.dedup();
    hs.windows(2)
        .map(|w| {
            let f = |h: f64| swept_area(&[section(&c, h)], angle);
            let [lo, hi] = [w.first(), w.last()].map(|x| x.copied().unwrap_or(0.0));
            integrate(&f, lo, hi, 1e-9, 10, 1)
        })
        .sum()
}

#[track_caller]
fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs(),
        "volume {got}, truth {want}, off by {:e}",
        (got - want) / want
    );
}

/// A block leaning 20 degrees, 10 out from the `z` axis, turned 0.15 rad about it: four of
/// its faces are cut by their characteristic, and some orbits meet the block twice (the
/// pieces' solids overlap, which the union takes once); the volume is the slice truth.
#[test]
fn leaning_block_turned_is_the_slice_truth() {
    let lean = 20f64.to_radians();
    let frame = Frame::new(
        Point3::new(10.0, -0.5, -1.0),
        Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean)),
        Vec3::new(fmath::cos(lean), 0.0, -fmath::sin(lean)),
    )
    .unwrap();
    let size = [1.5, 1.0, 2.0];
    let body = tilted_block(&frame, size);
    let (o, k, angle) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, 0.15);
    let s = turn_about(&body, o, k, angle).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    // its front (one whole face, four cut faces' pieces) joins into two once-met patches
    assert_eq!(s.pieces, 2);
    is_solid(&s.body);
    close(volume(&s.body), slice_truth(&frame, size, o, k, angle));
}

/// The brep-bench bar facing the axis (3 x 4 x 6, leaning 20 degrees, centred 10 out),
/// turned 280 degrees about `z`: most of a turn, so the turned copies of its front pieces
/// reach round behind the body; the volume is the slice truth (where the bench cuts it with
/// a ring sector, SolidCraft's volume is matched to 2e-15).
#[test]
fn a_leaning_bar_turned_most_of_a_turn_is_the_slice_truth() {
    let lean = 20f64.to_radians();
    let (l, w) = (
        Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean)),
        Vec3::new(fmath::cos(lean), 0.0, -fmath::sin(lean)),
    );
    let o = Point3::new(10.0, 0.0, 0.0) - Vec3::Y * 2.0 - l * 3.0;
    let frame = Frame::new(o, l, w).unwrap();
    let size = [3.0, 4.0, 6.0];
    let body = tilted_block(&frame, size);
    let (o, k, angle) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, 280f64.to_radians());
    let s = turn_about(&body, o, k, angle).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    assert_eq!(s.pieces, 2);
    is_solid(&s.body);
    close(volume(&s.body), slice_truth(&frame, size, o, k, angle));
}

/// The box along the axes with its lowest corner at `corner`, turned about the line through the origin
/// along `axis` by each of `turns` (degrees): a solid of the slice truth, made of `pieces`.
#[track_caller]
fn box_turned(corner: [f64; 3], size: [f64; 3], axis: [f64; 3], turns: &[f64], pieces: usize) {
    let ([x, y, z], [kx, ky, kz]) = (corner, axis);
    let frame = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let body = tilted_block(&frame, size);
    let o = Point3::new(0.0, 0.0, 0.0);
    let k = Vec3::new(kx, ky, kz).normalized().unwrap().as_vec();
    for turn in turns {
        let angle = turn.to_radians();
        let s = turn_about(&body, o, k, angle).unwrap_or_else(|e| panic!("{turn}: {e}"));
        assert_eq!(s.route, Route::TurnFaces);
        assert_eq!(s.pieces, pieces, "{turn}");
        is_solid(&s.body);
        close(volume(&s.body), slice_truth(&frame, size, o, k, angle));
    }
}

/// Boxes whose front falls into parts that share no edge: of one cut face only a small triangle at a
/// corner leads, and none of the faces at that corner lead beside it. Each part is a sheet of its own.
/// At 330 degrees what the parts sweep comes round to the start of the box.
#[test]
fn a_box_whose_front_is_in_two_parts_is_the_slice_truth() {
    let cube = [3.0; 3];
    box_turned(
        [11.0, 0.0, -1.0],
        cube,
        [-0.05, 0.15, 1.0],
        &[30.0, 90.0, 330.0],
        2,
    );
    box_turned(
        [14.0, -2.0, -3.0],
        [7.0, 5.0, 3.0],
        [0.2, 1.0, -0.15],
        &[180.0, 330.0],
        2,
    );
    box_turned(
        [9.0, -1.0, -4.0],
        [3.0, 5.0, 4.0],
        [-0.05, 1.0, 0.15],
        &[30.0],
        2,
    );
    box_turned(
        [13.0, -6.0, -12.0],
        [7.0, 5.0, 7.0],
        [0.0, -0.1, -1.0],
        &[180.0],
        2,
    );
}

/// Two parts of the front that meet in one point: the line where the face x = 14 stops leading runs
/// through its corner (14, 1, 2), where the leading face y = 1 begins. A face cut in its own corner is
/// swept by itself.
#[test]
fn a_box_whose_front_parts_meet_in_a_point_is_the_slice_truth() {
    let axis = [-0.1, 0.5, 1.0];
    box_turned([11.0, 0.0, -1.0], [3.0, 1.0, 3.0], axis, &[30.0, 180.0], 3);
}

/// As the axis tilts, the triangle of the face x = 14 that leads shrinks to nothing (at 0.05), and the
/// front goes from two sheets to one. At 0.055 and 0.051 the triangle leads, but stays within the
/// resolution of its face, and is left out.
#[test]
fn a_box_whose_small_front_part_shrinks_away_is_the_slice_truth() {
    for (tilt, pieces) in [
        (0.1, 2),
        (0.06, 2),
        (0.055, 1),
        (0.051, 1),
        (0.05, 1),
        (0.04, 1),
    ] {
        box_turned(
            [11.0, 0.1, -1.0],
            [3.0; 3],
            [-0.05, tilt, 1.0],
            &[30.0],
            pieces,
        );
    }
}

/// The cube whose face x = 14 leads the turn in a triangle at its corner (14, y, 2) alone, a small one
/// near y = 0.3.
const NEAR_THE_LINE: [f64; 3] = [-0.05, 0.15, 1.0];

/// The corner leaves the face by less than the resolution and comes back into it: at y = 0.29 by at
/// most 0.0000035, on the first 0.02 of its path. That part of the front is left out, and one piece is
/// swept. The limit is just below y = 0.2831, where it gets out of the plane by a hair less than the
/// resolution and a little past the face's side with it.
#[test]
fn a_box_whose_front_part_stays_within_the_resolution_is_the_slice_truth() {
    for y in [0.2831, 0.2835, 0.29, 0.295, 0.299, 0.2999] {
        box_turned([11.0, y, -1.0], [3.0; 3], NEAR_THE_LINE, &[90.0], 1);
    }
}

/// A turn that ends while that corner is still outside the face: it is back after 0.081 degrees.
#[test]
fn a_box_turned_while_a_front_part_is_still_out_is_the_slice_truth() {
    box_turned(
        [11.0, 0.29, -1.0],
        [3.0; 3],
        NEAR_THE_LINE,
        &[0.03, 0.06],
        1,
    );
}

/// Just past the limit the part's lens is thicker than the resolution and it is swept: at y = 0.28 the
/// union takes it, at y = 0.283, where it is still too thin for the union, the turn is refused by name.
#[test]
fn a_box_whose_front_part_leaves_by_more_than_the_resolution_keeps_it() {
    box_turned([11.0, 0.28, -1.0], [3.0; 3], NEAR_THE_LINE, &[90.0], 2);
    let frame = Frame::new(Point3::new(11.0, 0.283, -1.0), Vec3::Z, Vec3::X).unwrap();
    let body = tilted_block(&frame, [3.0; 3]);
    let k = Vec3::new(-0.05, 0.15, 1.0).normalized().unwrap().as_vec();
    let said = turn_about(&body, Point3::new(0.0, 0.0, 0.0), k, 90f64.to_radians()).unwrap_err();
    assert!(
        matches!(
            said,
            SweepSolidError::Boolean(scx_boolean::BooleanError::Refused(
                scx_boolean::BooleanRefusal::ThinWall { .. }
            ))
        ),
        "{said}"
    );
}

/// A wedge from `x` 10 to 20 and `y` `-h` to 1, its roof falling from 1 to 0, and its reflection across
/// `y = 0` where `side` is -1: its corners, its faces and the body.
fn wedge(h: f64, side: f64) -> (Vec<Point3>, Vec<Vec<usize>>, Brep) {
    let corners: Vec<Point3> = [-h, 1.0]
        .iter()
        .flat_map(|&y| {
            [[10.0, 0.0], [20.0, 0.0], [10.0, 1.0]].map(|[x, z]| Point3::new(x, side * y, z))
        })
        .collect();
    let mut rings = vec![
        vec![0, 1, 2],
        vec![3, 5, 4],
        vec![0, 3, 4, 1],
        vec![1, 4, 5, 2],
        vec![2, 5, 3, 0],
    ];
    if side < 0.0 {
        for ring in &mut rings {
            ring.reverse();
        }
    }
    let body = scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    (corners, rings, body)
}

/// A wedge turned about the upright axis, and its reflection turned the other way. Its roof leads in a
/// strip `h` wide. At `h = 0.015` that strip stays within the resolution of the roof and is left out. At
/// 0.04 it is within the resolution of the roof's plane, but its low corner goes 0.00004 past the roof's
/// end, so it is no part to leave out: the turn is refused, the lens being too thin to decide. At
/// 0.05 the strip is swept, or the turn is refused.
#[test]
fn a_wedge_whose_roof_leads_in_a_strip_is_the_slice_truth_or_refused() {
    for side in [1.0, -1.0] {
        for (h, angle, pieces) in [
            (0.015, 0.003, Some(1)),
            (0.015, 0.1, Some(1)),
            (0.04, 0.003, None),
            (0.04, 0.1, None),
            (0.05, 0.003, None),
            (0.05, 0.1, Some(2)),
        ] {
            let (corners, rings, body) = wedge(h, side);
            let got = turn_about(&body, Point3::ORIGIN, Vec3::Z * side, angle);
            let Some(pieces) = pieces else {
                let said = got.unwrap_err();
                assert!(
                    matches!(
                        said,
                        SweepSolidError::Boolean(scx_boolean::BooleanError::Defect(
                            scx_boolean::BooleanDefect::UndecidedSpan { .. }
                        ))
                    ),
                    "{side} {h} {angle}: {said:?}"
                );
                continue;
            };
            let got = got.unwrap_or_else(|e| panic!("{side} {h} {angle}: {e}"));
            assert_eq!(got.route, Route::TurnFaces);
            assert_eq!(got.pieces, pieces, "{side} {h} {angle}");
            is_solid(&got.body);
            // the reflection sweeps the reflected solid
            let truth = if side > 0.0 {
                hull_truth(&corners, &rings, angle)
            } else {
                let (corners, rings, _) = wedge(h, 1.0);
                hull_truth(&corners, &rings, angle)
            };
            close(volume(&got.body), truth);
        }
    }
}

/// An L, 3 long, its arms 1 thick and 3 long, turned 60 degrees: a body that is not convex, its front
/// in parts that share no edge. The slice truth, over the two boxes the L is made of, takes minutes:
/// its value stands here.
#[test]
fn an_ell_whose_front_is_in_parts_is_the_slice_truth() {
    let outline = [
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 1.0],
        [1.0, 1.0],
        [1.0, 3.0],
        [0.0, 3.0],
    ];
    let corners: Vec<Point3> = [11.0, 14.0]
        .iter()
        .flat_map(|&x| outline.map(|[y, z]| Point3::new(x, y, z - 1.0)))
        .collect();
    let mut rings = vec![(0..6).rev().collect::<Vec<_>>(), (6..12).collect()];
    rings.extend((0..6).map(|i| vec![i, (i + 1) % 6, (i + 1) % 6 + 6, i + 6]));
    let body = scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    is_solid(&body);
    let k = Vec3::new(-0.05, 0.15, 1.0).normalized().unwrap().as_vec();
    let s = turn_about(&body, Point3::new(0.0, 0.0, 0.0), k, 60f64.to_radians()).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    close(volume(&s.body), 144.572577);
}

/// A vertex on the axis is refused, as the pin refuses it (`Refusal::OnAxis`).
#[test]
fn a_vertex_on_the_axis_is_refused() {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.2, 0.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    let body = tilted_block(&frame, [1.0; 3]);
    assert!(matches!(
        turn_about(&body, Point3::new(0.0, 0.0, 0.0), Vec3::Z, 0.5),
        Err(SweepSolidError::Refused(SweepSolidRefusal::OnAxis { .. }))
    ));
}

/// A unit frame at `origin` whose `z` is along `z` and `x` the part of `x` square to it.
fn frame_along(origin: Point3, z: Vec3, x: Vec3) -> Frame {
    let z = z.normalized().unwrap().as_vec();
    let x = (x - z * x.dot(z)).normalized().unwrap().as_vec();
    Frame::new(origin, z, x).unwrap()
}

/// A cube askew to the `z` axis, 20 out from it, turned 0.6 rad: every face is wholly front
/// or wholly back (the characteristic planes pass far from it), and the front faces make
/// one patch every orbit meets once, so it sweeps as one piece, walls only on the patch's
/// rim (SD50: the face-by-face pieces stood two on each shared wall, and their union met
/// singular contacts there); the volume is the slice truth.
#[test]
fn a_skew_cube_turned_sweeps_its_front_patch_as_one_piece() {
    let frame = frame_along(
        Point3::new(20.0, 2.0, -1.0),
        Vec3::new(0.3, 0.5, 0.81),
        Vec3::new(1.0, -0.2, 0.1),
    );
    let size = [2.0; 3];
    let body = tilted_block(&frame, size);
    let (o, k, angle) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, 0.6);
    let s = turn_about(&body, o, k, angle).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    assert_eq!(s.pieces, 1);
    is_solid(&s.body);
    close(volume(&s.body), slice_truth(&frame, size, o, k, angle));
}

/// The section at height `h` (along `z`) of the convex polyhedron with `corners` and `rings`:
/// where its edges cross the plane, counter-clockwise about their mean.
fn hull_section(corners: &[Point3], rings: &[Vec<usize>], h: f64) -> Vec<[f64; 2]> {
    let mut pts: Vec<[f64; 2]> = Vec::new();
    for ring in rings {
        for (&i, &j) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let (Some(&p), Some(&q)) = (corners.get(i), corners.get(j)) else {
                continue;
            };
            if (p.z - h) * (q.z - h) <= 0.0 && p.z != q.z {
                let t = (h - p.z) / (q.z - p.z);
                pts.push([p.x + t * (q.x - p.x), p.y + t * (q.y - p.y)]);
            }
        }
    }
    let n = pts.len() as f64;
    let m = pts
        .iter()
        .fold([0.0, 0.0], |a, p| [a[0] + p[0] / n, a[1] + p[1] / n]);
    pts.sort_by(|a, b| {
        fmath::atan2(a[1] - m[1], a[0] - m[0]).total_cmp(&fmath::atan2(b[1] - m[1], b[0] - m[0]))
    });
    pts
}

/// The slice truth of a convex polyhedron turned by `angle` about `z` through the origin.
fn hull_truth(corners: &[Point3], rings: &[Vec<usize>], angle: f64) -> f64 {
    let mut hs: Vec<f64> = corners.iter().map(|p| p.z).collect();
    hs.sort_by(f64::total_cmp);
    hs.dedup();
    hs.windows(2)
        .map(|w| {
            let f = |h: f64| swept_area(&[hull_section(corners, rings, h)], angle);
            let [lo, hi] = [w.first(), w.last()].map(|x| x.copied().unwrap_or(0.0));
            integrate(&f, lo, hi, 1e-9, 10, 1)
        })
        .sum()
}

/// The brep-bench creased bar: a drafted bar as a convex polyhedron (sections at heights
/// -4, 0 and 4 along `n` rectangles, joined by two caps and eight trapezoids), leaning 20
/// degrees, 10 out from `z`, set at `set` degrees about `z`: its corners and faces, and the
/// body.
fn creased_bar(set: f64) -> (Vec<Point3>, Vec<Vec<usize>>, Brep) {
    let t = fmath::tan(2f64.to_radians());
    let (c20, s20) = (
        fmath::cos(20f64.to_radians()),
        fmath::sin(20f64.to_radians()),
    );
    let (v, n) = (Vec3::new(0.0, c20, -s20), Vec3::new(0.0, s20, c20));
    let (c, s) = (fmath::cos(set.to_radians()), fmath::sin(set.to_radians()));
    let mut corners = Vec::new();
    for h in [-4.0_f64, 0.0, 4.0] {
        let d = h.abs() * t;
        let (a0, a1, b) = (10.0 + d, 13.0 - d, 2.0 - d);
        for (a, bb) in [(a0, -b), (a1, -b), (a1, b), (a0, b)] {
            let p = Point3::new(a, 0.0, 0.0) + v * bb + n * h;
            corners.push(Point3::new(c * p.x - s * p.y, s * p.x + c * p.y, p.z));
        }
    }
    let mut rings = vec![vec![8, 9, 10, 11], vec![0, 3, 2, 1]];
    for k in 0..2 {
        for j in 0..4 {
            let j1 = (j + 1) % 4;
            rings.push(vec![
                4 * k + j,
                4 * k + j1,
                4 * (k + 1) + j1,
                4 * (k + 1) + j,
            ]);
        }
    }
    let body = scx_make::polyhedron(&corners, &rings, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    (corners, rings, body)
}

/// The brep-bench creased bar ([`creased_bar`]) set at -140 degrees and turned 280 degrees
/// about `z`, as the bench places it. Its whole front (wholly front faces and cut faces' front pieces, joined)
/// is met twice by orbits just past its outer face, so the certificate refuses it whole
/// and it is split up front into sub-patches that each pass: more than one piece. The
/// volume is the slice truth. (Placed at 0 degrees instead, two sub-patches' walls are one
/// surface: [`the_creased_bar_turned_from_zero_reads_its_twin_walls_as_one_surface`].)
#[test]
#[ignore = "wide sweep, about 2 minutes in the test profile: CI's slow tier"]
fn the_creased_bar_turned_splits_its_front_into_once_met_patches() {
    let (corners, rings, body) = creased_bar(-140.0);
    let (o, k, angle) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, 280f64.to_radians());
    let got = turn_about(&body, o, k, angle).unwrap();
    assert_eq!(got.route, Route::TurnFaces);
    assert!(got.pieces > 1, "{} pieces", got.pieces);
    is_solid(&got.body);
    close(volume(&got.body), hull_truth(&corners, &rings, angle));
}

/// The slice truths of the two turns below ([`hull_truth`], [`slice_truth`]), each over a
/// minute in the test profile, so taken once here (the bar end's is the pin's volume too,
/// 631.98609752 from a probe of its `swept_volume`).
const CREASED_FROM_ZERO: f64 = 1_609.881_863_532_215;
const BAR_END: f64 = 631.986_097_519_878;

/// The brep-bench bar end: a bar 3 x 4 x 3 leaning 20 degrees from `z` and turned 5 degrees
/// about its own axis, a corner 10 out: its frame.
fn bar_end() -> Frame {
    let (c20, s20) = (
        fmath::cos(20f64.to_radians()),
        fmath::sin(20f64.to_radians()),
    );
    let (c5, s5) = (fmath::cos(5f64.to_radians()), fmath::sin(5f64.to_radians()));
    let u = Vec3::new(c20, 0.0, -s20);
    let n = Vec3::new(s20, 0.0, c20);
    let ep = Vec3::new(c5 * u.x, s5, c5 * u.z);
    let eq = Vec3::new(-s5 * u.x, c5, -s5 * u.z);
    let corner = Point3::new(10.0, 0.0, 0.0) - eq * 2.0;
    Frame::new(corner, n, ep).unwrap()
}

/// The bar end turned 280 degrees about `z`. Four of its five front faces are cut by their
/// characteristic, and the front splits into once-met sub-patches; an edge split where they
/// meet stands a wall on each collinear piece. Those two walls are one surface touching
/// along the split point's orbit, which the union reads from their records (PF1560), so it
/// builds: the slice truth.
#[test]
fn the_bar_end_turned_reads_its_twin_walls_as_one_surface() {
    let (o, k, angle) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, 280f64.to_radians());
    let s = turn_about(&tilted_block(&bar_end(), [3.0, 4.0, 3.0]), o, k, angle).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    close(volume(&s.body), BAR_END);
}

/// The creased bar set at 0 degrees and turned 280 degrees about `z`: two sub-patches' walls
/// stand on one record, and others on collinear pieces of one edge, so the union meets twin
/// walls, one surface each, which it reads from their records (PF1560): the slice truth.
/// The pin refuses this turn (docs/12 `creased-bar-turned-refused`).
#[test]
fn the_creased_bar_turned_from_zero_reads_its_twin_walls_as_one_surface() {
    let (_, _, body) = creased_bar(0.0);
    let (o, k, angle) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, 280f64.to_radians());
    let s = turn_about(&body, o, k, angle).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    close(volume(&s.body), CREASED_FROM_ZERO);
}

/// The two truths above are the slice integrals.
#[test]
#[ignore = "the slice integrals, about two minutes in the test profile: CI's slow tier"]
fn the_twin_wall_turns_truths_are_the_slice_integrals() {
    let (corners, rings, _) = creased_bar(0.0);
    let angle = 280f64.to_radians();
    close(CREASED_FROM_ZERO, hull_truth(&corners, &rings, angle));
    let (o, k) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z);
    close(
        BAR_END,
        slice_truth(&bar_end(), [3.0, 4.0, 3.0], o, k, angle),
    );
}
