// Written for solidcorex. Apache-2.0.
//! A floor and a side wall of a block moved together by exactly the resolution, a bar through both (row PF10945).
//! What the floor sweeps is a slab whose upright edges are 1e-5 long to a rounding either way. The check takes such
//! an edge, and the Boolean reads its two ends as one vertex: the slab was made where it had been refused, the cut
//! refused after it, and a move that had built was lost. The same goes for a body on the way whose loops stand 1e-5
//! apart. By which side of 1e-5 a corner is rounded to, so every place and size is asked.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, FaceId};
use scx_local::Motion;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::direct::move_faces;
use scx_surface::Surface;

use crate::sc_b11::{mm, with_cx};

const STEP: f64 = 1e-5;

/// A block `20 s` a side with a bar leaning by `lean` in x and z, `14 s` long and `3 s` thick and from `9 s` to `24 s`
/// in y, that leaves it by the side x and the side y. The bar's lowest corner is `s` over the floor.
fn barred(s: f64, lean: f64, at: Point3, [x, y, z]: [Vec3; 3]) -> Brep {
    let block = |p: [f64; 3], (up, along): (Vec3, Vec3), size: [f64; 3]| {
        let o = at + x * p[0] + y * p[1] + z * p[2];
        with_cx(|cx| scx_make::block(&Frame::new(o, up, along).unwrap(), size.map(mm), cx).unwrap())
            .body
    };
    let (sin, cos) = fmath::sin_cos(lean);
    let base = block([0.0; 3], (z, x), [20.0 * s; 3]);
    let ways = (z * cos - x * sin, x * cos + z * sin);
    let bar = block([9.0 * s, 9.0 * s, s], ways, [14.0 * s, 15.0 * s, 3.0 * s]);
    with_cx(|cx| boolean(&base, &bar, BooleanOp::Union, cx).unwrap()).body
}

/// The volume of [`barred`] with the block from `x0` to `x1` and from the floor `d` up, and of the bar only what
/// stood outside it or does now.
fn volume(s: f64, lean: f64, [x0, x1]: [f64; 2], d: f64) -> f64 {
    let (sin, cos) = fmath::sin_cos(lean);
    // How far along the bar its middle line comes to `x1`: past it stands a strip as wide as the bar.
    let along = (x1 - 9.0 * s + sin * 1.5 * s) / cos;
    let whole = 4.0 * s * 14.0 * s * 3.0 * s;
    (x1 - x0) * 20.0 * s * (20.0 * s - d) + whole + 11.0 * s * 3.0 * s * (14.0 * s - along)
}

/// The flat faces that look along `n` and hold a corner at `h` along it from `at`.
fn walls(b: &Brep, at: Point3, n: Vec3, h: f64) -> Vec<FaceId> {
    let on = |p: Point3| ((p - at).dot(n) - h).abs() < 1e-6;
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => p.frame().z().as_vec().dot(n) > 0.999_999,
            _ => false,
        })
        .filter(|f| {
            f.uses()
                .next()
                .is_some_and(|u| on(u.edge().start().point()))
        })
        .map(scx_brep::Face::id)
        .collect()
}

const HOME: [Vec3; 3] = [Vec3::X, Vec3::Y, Vec3::Z];

/// The axes turned, the `k`th way.
fn turned(k: u32) -> [Vec3; 3] {
    let a = 0.3 * f64::from(k);
    let ((sa, ca), (sb, cb), (sc, cc)) = (
        fmath::sin_cos(0.7 + a),
        fmath::sin_cos(0.5 * a - 0.4),
        fmath::sin_cos(1.1 + 0.7 * a),
    );
    let x = Vec3::new(ca * cb, sa * cb, -sb);
    let y = Vec3::new(ca * sb * sc - sa * cc, sa * sb * sc + ca * cc, cb * sc);
    [x, y, x.cross(y)]
}

/// `faces` of `b` moved by `by`, checked in full and to have one of the volumes `want`.
fn moved(case: &str, b: &Brep, faces: &[FaceId], by: Motion, want: &[f64]) -> Brep {
    let made = with_cx(|cx| move_faces(b, faces, by, cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .body;
    let check = with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full).unwrap());
    assert!(check.is_clean(), "{case}: {check:?}");
    let got = scx_mass::volume(
        &made,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap()
    .value;
    // One side of the block a resolution off alone is 5e-8 of it at the largest size.
    let right = want.iter().any(|w| (got - w).abs() < 2e-9 * w);
    assert!(right, "{case}: {got} for {want:?}");
    made
}

#[test]
fn a_floor_and_a_wall_moved_by_the_resolution_build_wherever_the_block_stands() {
    let (near, far) = (Point3::new(3.0, -7.0, 2.0), Point3::new(1e5, -3.5e4, 1.1e5));
    let home = [(Point3::new(0.0, 0.0, 0.0), HOME), (far, HOME)];
    let ways = (0..12).flat_map(|k| [(near, turned(k)), (far, turned(k))]);
    for (at, axes) in home.into_iter().chain(ways) {
        let [x, _, z] = axes;
        for s in [0.5, 1.0, 10.0] {
            let b = barred(s, 0.2, at, axes);
            let w = 20.0 * s;
            let floor = walls(&b, at, -z, 0.0);
            for d in [STEP, -STEP] {
                for (side, ends, way) in [
                    (walls(&b, at, x, w), [0.0, w - d], z - x),
                    (walls(&b, at, -x, 0.0), [d, w], z + x),
                ] {
                    let faces = [&floor[..], &side[..]].concat();
                    assert_eq!(faces.len(), 2, "{at:?} {s}");
                    let case = format!("{at:?} s {s} d {d:e} {ends:?}");
                    let want = volume(s, 0.2, ends, d);
                    moved(&case, &b, &faces, Motion::Offset(mm(-d)), &[want]);
                    // A face the move carries a rounding less than the resolution is left where it is.
                    let left = [([0.0, w], 0.0), ([0.0, w], d), (ends, 0.0)];
                    let [none, down, aside] = left.map(|(ends, d)| volume(s, 0.2, ends, d));
                    let wants = [want, none, down, aside];
                    moved(&case, &b, &faces, Motion::Translate(way * d), &wants);
                }
            }
        }
    }
}

/// The floor comes to the resolution under the bar and goes back: with the side moved after the floor, the floor's
/// loop stands 1e-5 from the bar's on the way.
#[test]
fn a_floor_moved_to_the_resolution_under_a_bar_goes_back() {
    let (at, [x, _, z]) = (Point3::new(0.0, 0.0, 0.0), HOME);
    for lean in [0.03, 0.2, 0.394_791_119_699_761_55] {
        let b = barred(10.0, lean, at, HOME);
        let d = 10.0 - STEP;
        let ends = [0.0, 200.0 - d];
        let faces = [walls(&b, at, -z, 0.0), walls(&b, at, x, 200.0)].concat();
        let up = moved(
            "up",
            &b,
            &faces,
            Motion::Offset(mm(-d)),
            &[volume(10.0, lean, ends, d)],
        );
        let floor = walls(&up, at, -z, -d);
        assert_eq!(floor.len(), 1, "{lean}");
        moved(
            "back",
            &up,
            &floor,
            Motion::Offset(mm(d)),
            &[volume(10.0, lean, ends, 0.0)],
        );
    }
}

/// A boss 10 wide and high on a plate, one corner rounded by 2, its top turned about the edge it has at the other end
/// until the far wall stands exactly the resolution high. The rim round the corner leaves that wall tangent to it, and
/// the plate's own arc runs 1e-5 beside its end: two places, by the full check too, where the body lies askew.
#[test]
fn a_top_turned_down_to_the_resolution_beside_a_rounded_corner_is_clean() {
    use scx_num::math::Affine;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let at = |x: f64, y: f64| Point2::new(x, y);
    let forward = scx_num::frame::Sense::Forward;
    let boss = vec![
        Segment::line(at(0.0, 0.0), at(10.0, 0.0)),
        Segment::line(at(10.0, 0.0), at(10.0, 8.0)),
        Segment::arc(at(8.0, 8.0), at(10.0, 8.0), at(8.0, 10.0), forward),
        Segment::line(at(8.0, 10.0), at(0.0, 10.0)),
        Segment::line(at(0.0, 10.0), at(0.0, 0.0)),
    ];
    let axis = Vec3::new(0.3, -0.5, 0.8).normalized().unwrap().as_vec();
    let askew = Affine::rotation(Point3::ORIGIN, axis, 0.7).unwrap();
    let b = with_cx(|cx| {
        let region = Region::new(boss.clone(), vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(0.0), mm(10.0));
        let boss = scx_make::extrude(&region, &Frame::WORLD, span, cx)
            .unwrap()
            .body;
        let under = Frame::new(Point3::new(-8.0, -6.0, -4.0), Vec3::Z, Vec3::X).unwrap();
        let plate = scx_make::block(&under, [30.0, 24.0, 4.0].map(mm), cx)
            .unwrap()
            .body;
        let body = boolean(&plate, &boss, BooleanOp::Union, cx).unwrap().body;
        let mut d = body.edit();
        d.transform(&askew, cx.doc).unwrap();
        d.finish(cx.doc).map_err(|u| u.cause).unwrap().0
    });
    let up = askew.apply_vec(Vec3::Z);
    let top = walls(&b, askew.apply(Point3::ORIGIN), up, 10.0);
    assert_eq!(top.len(), 1);
    let slope = (10.0 - STEP) / 10.0;
    let turn = Motion::Rotate {
        point: askew.apply(Point3::new(0.0, 0.0, 10.0)),
        axis: askew.apply_vec(Vec3::Y).normalized().unwrap(),
        angle: fmath::atan(slope),
    };
    // The square less what the round takes off its corner, and the same about the edge.
    let off = 4.0 - core::f64::consts::PI;
    let (area, about) = (100.0 - off, 500.0 - (8.0 * off + 4.0 / 3.0));
    let want = 30.0 * 24.0 * 4.0 + 10.0 * area - slope * about;
    moved("askew", &b, &top, turn, &[want]);
}
