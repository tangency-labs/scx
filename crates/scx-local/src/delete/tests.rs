// Written for solidcorex. Apache-2.0.
//! A ring's reach in pieces ([`super::surface_pieces`], test-gaps BRM19a): the grouping past
//! [`super::RING_PIECES`] patches and the one-box fallback. A plane face held in its own plane
//! ([`super::flat::Flat`], PF808). A coaxial ring's band ([`super::Band`]) and a box outside
//! a cylinder ([`super::misses_boxes`]), PF1841. A ring's box past a cylinder's seam on its face's
//! period (PF2370).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, PoisonError};
use std::thread::ThreadId;

use scx_brep::op::PlainCx;
use scx_brep::{
    Brep, Document, EdgeId, EdgeShape, EdgeUse, Face, FaceId, Finished, LoopRecord, UseGeom,
};
use scx_curve::{Circle, Curve, Curve2, CurveError, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_ssi::analytic::{Contact, IntersectionCurve};
use scx_surface::{Cone, Cylinder, Plane, RecognizeKinds, Sphere, Surface, Torus};

use super::Held;
use super::eaten::{Bounds, eats_flat, judged, near_outlines};
use super::flat::Flat;
use super::slide::tests::{Step, enter, with_errors};
use super::{
    Band, Bound, Distances, Plan, RING_PIECES, Stretch, Tube, anchored, arc_between, beside_plane,
    beyond_fill, bounds_region, changed_uses, held_toward, in_cone, in_its_rim, in_tube, keeps_out,
    misses_boxes, nearest_run, net_apart, net_held, net_keeps_off, off_rim, off_tube, on_seam,
    only_joints, outside_trim, plane_apart, planning, read_as, surface_pieces, within,
};
use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};
use crate::replace::{ReplaceRefusal, Work};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn upright() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The pieces of `s` over `over` against the circle of radius 10 about the z axis.
fn pieces(s: &Surface, over: Extent2d) -> Option<Vec<Extent3d>> {
    pieces_within(s, over, &mut Budget::unlimited()).unwrap()
}

/// [`pieces`] for no more work than `budget` holds.
fn pieces_within(
    s: &Surface,
    over: Extent2d,
    budget: &mut Budget,
) -> Result<Option<Vec<Extent3d>>, LocalError> {
    let doc = Document::default();
    let body = scx_make::block(
        &upright(),
        [mm(1.0), mm(1.0), mm(1.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let res = doc.resolution();
    let stop = Stop::new();
    let mut work = planning(
        &body,
        (res, res.xsect().mm()),
        budget,
        &stop,
        Distances::Automatic,
    );
    let curve = Curve::Circle(Circle::new(upright(), mm(10.0), Sense::Forward).unwrap());
    let period = curve.domain().period().unwrap();
    let ivl = Extent1d::new(0.0, period).unwrap();
    surface_pieces(&mut work, s, over, 0.0, (&curve, ivl))
}

/// The torus of the ring: tube radius 1 about the circle of radius 10, its inner quarter
/// (`v` from a quarter to a half turn), as an exact NURBS net with `extra` knots inserted
/// along the tube.
fn ring_net(extra: usize) -> (Surface, Extent2d) {
    let torus = Torus::new(upright(), mm(10.0), mm(1.0), Sense::Forward).unwrap();
    let over = Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(0.25, 0.5).unwrap(),
    );
    let mut net = Surface::Torus(torus).to_nurbs(&over).unwrap();
    for k in 1..=extra {
        let d = net.domain().y_interval();
        let t = d.min() + d.length() * k as f64 / (extra + 1) as f64;
        net = net.insert_knot(ParamAxis::V, t, 1).unwrap();
    }
    let dom = net.domain();
    (Surface::Nurbs(Arc::new(net)), dom)
}

/// Every piece holds the points of the surface it stands for: the corners and middle of
/// each knot span.
fn holds_surface(s: &Surface, over: Extent2d, pieces: &[Extent3d]) {
    for i in 0..=40 {
        for j in 0..=8 {
            let u = over.x_interval().min() + over.x_interval().length() * f64::from(i) / 40.0;
            let v = over.y_interval().min() + over.y_interval().length() * f64::from(j) / 8.0;
            let p = s.point(Point2::new(u, v));
            assert!(
                pieces.iter().any(|b| b.contains_point(p, 1e-9)),
                "{p:?} in no piece"
            );
        }
    }
}

#[test]
fn a_ring_face_with_few_patches_gives_one_piece_each() {
    let (s, over) = ring_net(0);
    let got = pieces(&s, over).unwrap();
    // Four quarter arcs round the axis, one span along the tube.
    assert_eq!(got.len(), 4);
    holds_surface(&s, over, &got);
}

#[test]
fn past_the_cap_consecutive_patches_share_a_piece() {
    // Four quarters times 20 spans along the tube: 80 patches, over the cap.
    let (s, over) = ring_net(19);
    let got = pieces(&s, over).unwrap();
    assert!(got.len() <= RING_PIECES, "{} pieces", got.len());
    assert_eq!(got.len(), 80usize.div_ceil(80usize.div_ceil(RING_PIECES)));
    holds_surface(&s, over, &got);
    // Grouped, each piece is still a part of the ring: consecutive patches along the tube
    // within one quarter turn, so no piece is wider than a quarter's box (the tube's outer
    // radius, 11).
    for b in &got {
        let (lo, hi) = (b.min(), b.max());
        assert!(
            hi.x - lo.x <= 11.0 + 1e-9 && hi.y - lo.y <= 11.0 + 1e-9,
            "{b:?}"
        );
    }
}

#[test]
fn a_piece_whose_feet_span_half_the_edge_falls_back_to_one_box() {
    // A square across the axis: its corners' feet lie a quarter turn apart round the
    // circle, its one patch spans three quarters of it.
    let plane = Surface::Plane(Plane::new(upright()));
    let over = Extent2d::from_intervals(
        Extent1d::new(-1.0, 1.0).unwrap(),
        Extent1d::new(-1.0, 1.0).unwrap(),
    );
    assert!(pieces(&plane, over).is_none());
}

/// A block 10 on a side from the origin, turned `angle` about the z axis through the origin.
fn turned_block(angle: f64) -> Brep {
    let doc = Document::default();
    let b = scx_make::block(
        &upright(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    if angle == 0.0 {
        return b;
    }
    let map = Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), angle).unwrap();
    let mut d = b.into_draft();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The face of `b` whose stored box starts at height `z`.
fn bottom_at(b: &Brep, z: f64) -> Face<'_, Finished> {
    b.faces()
        .find(|f| {
            f.bounding_box()
                .is_some_and(|x| (x.z_min() - z).abs() < 1e-6 && x.z_max() - x.z_min() < 1.0)
        })
        .unwrap()
}

fn cube(lo: [f64; 3], side: f64) -> Extent3d {
    Extent3d::from_corners(
        Point3::new(lo[0], lo[1], lo[2]),
        Point3::new(lo[0] + side, lo[1] + side, lo[2] + side),
    )
    .unwrap()
}

#[test]
fn an_axis_following_plane_face_misses_what_its_box_misses() {
    let b = turned_block(0.0);
    let zone = Document::default().resolution().zone().mm();
    let top = bottom_at(&b, 10.0 - zone);
    let held = Flat::of(top, zone).unwrap();
    let stored = top.bounding_box().unwrap();
    // Above the top, beside it, on it, across its corner, and just past its edge, at three
    // touch allowances.
    let probes = [
        cube([2.0, 2.0, 10.5], 1.0),
        cube([10.5, 2.0, 9.0], 1.0),
        cube([2.0, 2.0, 9.5], 1.0),
        cube([9.5, 9.5, 9.5], 1.0),
        cube([10.0 + 2.0 * zone, 2.0, 9.5], 1.0),
    ];
    for p in &probes {
        for by in [0.0, -4.0 * zone, 1.0] {
            assert_eq!(
                held.misses(p, by),
                stored.are_disjoint(p, by),
                "{p:?} by {by}"
            );
        }
    }
}

#[test]
fn a_turned_plane_face_misses_a_box_beside_it_its_box_meets() {
    // An eighth of a turn about z: the top is a square standing on a corner, its box the
    // square round it, about 14.1 a side.
    let b = turned_block(core::f64::consts::FRAC_PI_4);
    let zone = Document::default().resolution().zone().mm();
    let top = bottom_at(&b, 10.0 - zone);
    let held = Flat::of(top, zone).unwrap();
    let stored = top.bounding_box().unwrap();
    let (lo, hi) = (stored.min(), stored.max());
    let mid_y = 0.5 * (lo.y + hi.y);
    // In the box's corner beyond the square's edge: the box meets it, the face does not.
    let corner = cube([hi.x - 1.0, hi.y - 1.0, 9.5], 1.0);
    assert!(!stored.are_disjoint(&corner, 0.0));
    assert!(held.misses(&corner, 0.0));
    // A box over the square's middle, and one over its corner on the x side, meet it.
    let middle = cube([0.5 * (lo.x + hi.x) - 0.5, mid_y - 0.5, 9.5], 1.0);
    assert!(!held.misses(&middle, 0.0));
    assert!(!held.misses(&cube([hi.x - 0.5, mid_y - 0.5, 9.5], 1.0), 0.0));
}

/// The block's faces, each the first deleted face of a piece: along the axes (unturned, or a
/// quarter turn about z, its frames carrying the turn's rounding) the reach stays in world
/// coordinates (PF808).
#[test]
fn a_body_along_the_axes_is_held_in_world_coordinates() {
    for angle in [0.0, core::f64::consts::FRAC_PI_2, core::f64::consts::PI] {
        let b = turned_block(angle);
        for f in b.faces() {
            assert!(Held::of(&b, &[f.id()]).is_world(), "{angle}: {:?}", f.id());
        }
    }
}

/// Turned an eighth about z, the block's top is held in its plane's frame: its box there is
/// the 10 square grown by its growth, and each vertex lies in it; its stored box is the
/// square round the turned one, about 14.1 a side. Each edge's box in the frame is a segment
/// one axis long, and points go into the frame and back (PF808).
#[test]
fn a_turned_face_and_its_edges_are_held_tight_in_its_frame() {
    let b = turned_block(core::f64::consts::FRAC_PI_4);
    let zone = Document::default().resolution().zone().mm();
    let top = bottom_at(&b, 10.0 - zone);
    let held = Held::of(&b, &[top.id()]);
    assert!(!held.is_world());
    let stored = top.bounding_box().unwrap();
    assert!(stored.x_max() - stored.x_min() > 14.0);
    let tight = held.face(top, zone).unwrap();
    let size = tight.size();
    let mut sides = [size.x, size.y, size.z];
    sides.sort_by(f64::total_cmp);
    assert!(sides[0] < 1e-3, "{sides:?}");
    for s in &sides[1..] {
        assert!((s - 10.0).abs() < 1e-3, "{sides:?}");
    }
    for u in top.uses() {
        let e = u.edge();
        for p in [e.start().point(), e.end().point()] {
            assert!(held.contains(&tight, p, 0.0), "{p:?}");
            assert!(held.world(held.point(p)).distance(p) < 1e-12);
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("an edge with no curve")
        };
        let c = held.curve(curve, interval.min(), interval.max()).unwrap();
        let s = c.size();
        let mut s = [s.x, s.y, s.z];
        s.sort_by(f64::total_cmp);
        assert!(s[1] < 1e-9 && (s[2] - 10.0).abs() < 1e-9, "{s:?}");
    }
    // The world corners of the frame box hold the face's vertices' hull.
    let corners = held.corners(&tight);
    assert_eq!(corners.len(), 8);
    let back = Extent3d::hull(corners).unwrap();
    assert!(back.contains_point(top.uses().next().unwrap().edge().start().point(), 0.0));
}

/// A cylinder's side, its axis `axis` and its seam `seam` (square to the axis).
fn cylinder_side(axis: Vec3, seam: Vec3) -> Brep {
    let doc = Document::default();
    let f = Frame::new(Point3::new(1.0, 2.0, 3.0), axis, seam).unwrap();
    scx_make::cylinder(&f, mm(1.65), mm(5.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A hole whose axis lies along a world axis is held in world coordinates whatever its seam:
/// a surface of revolution's frame is fixed only up to a turn about its axis (PF1485). One
/// whose axis is turned keeps a frame of its own.
#[test]
fn a_cylinder_along_an_axis_is_held_in_world_coordinates_whatever_its_seam() {
    for deg in [0.0_f64, 35.0, 90.0, 200.0] {
        let t = deg.to_radians();
        let b = cylinder_side(
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(fmath::cos(t), fmath::sin(t), 0.0),
        );
        let side = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        assert!(Held::of(&b, &[side]).is_world(), "{deg}");
        let all: Vec<_> = b.faces().map(Face::id).collect();
        assert!(Held::of(&b, &all).is_world(), "{deg}");
    }
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let b = cylinder_side(Vec3::new(s, s, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let side = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    assert!(!Held::of(&b, &[side]).is_world());
}

/// A turned cylinder's side held as a net gives the frame of its axis, and one along a world axis
/// the world's, as the cylinder itself does; so does a turned block's flat net (row PF7739).
#[test]
fn a_net_of_a_cylinder_or_a_plane_gives_the_frame_it_would() {
    let nets = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    // A point 5 along `z`: the frame's image of it lies on one of its axes.
    let on_axis = |held: &Held, z: Vec3| {
        let p = held.vec(z * 5.0);
        let far = p.x.abs().max(p.y.abs()).max(p.z.abs());
        (far - 5.0).abs() < 1e-9
    };
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let lean = Vec3::new(s, s, 0.0);
    let b = nets(&cylinder_side(lean, Vec3::new(0.0, 0.0, 1.0)));
    let all: Vec<_> = b.faces().map(Face::id).collect();
    let held = Held::of(&b, &all);
    assert!(!held.is_world() && on_axis(&held, lean));
    let up = nets(&cylinder_side(
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    ));
    let all: Vec<_> = up.faces().map(Face::id).collect();
    assert!(Held::of(&up, &all).is_world());
    let b = nets(&turned_block(core::f64::consts::FRAC_PI_4));
    let top: Vec<_> = b.faces().map(Face::id).take(1).collect();
    let held = Held::of(&b, &top);
    assert!(!held.is_world() && on_axis(&held, Vec3::new(0.0, 0.0, 1.0)));
}

fn about(o: [f64; 3], z: Vec3) -> Frame {
    let x = if z.x == 0.0 && z.y == 0.0 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn bore(x: f64, r: f64, z: Vec3) -> Surface {
    Surface::Cylinder(Cylinder::new(about([x, 0.0, 2.0], z), mm(r), Sense::Forward).unwrap())
}

#[test]
fn a_band_clears_a_parallel_bore_or_ball_wholly_inside_or_outside_it() {
    // The rim round of PF1841: what the heal adds lies 0.9 to 1.1 from the z axis.
    let band = Band {
        axis: about([0.0, 0.0, 3.0], Vec3::new(0.0, 0.0, -1.0)),
        lo: 0.9,
        hi: 1.1,
    };
    let tol = 1e-7;
    let up = Vec3::new(0.0, 0.0, 1.0);
    // Inside: 0.5 + 0.12 < 0.9; outside: 1.5 - 0.12 > 1.1; either way along the axis.
    assert!(band.misses(&bore(0.5, 0.12, up), tol));
    assert!(band.misses(&bore(0.5, 0.12, -up), tol));
    assert!(band.misses(&bore(1.5, 0.12, up), tol));
    // Crossing the band, or touching it within `tol`, is not cleared.
    assert!(!band.misses(&bore(0.85, 0.12, up), tol));
    assert!(!band.misses(&bore(0.78, 0.12, up), tol));
    assert!(!band.misses(&bore(1.22, 0.12, up), tol));
    // Round the axis: clear where the band lies inside it, 2 - 0.8 > 1.1, and not where it crosses it or
    // touches it within `tol`.
    assert!(band.misses(&bore(0.0, 2.0, up), tol));
    assert!(band.misses(&bore(0.8, 2.0, up), tol));
    assert!(!band.misses(&bore(0.9, 2.0, up), tol));
    assert!(!band.misses(&bore(1.0, 2.0, up), tol));
    // Tilted: its distances from the axis are not `d - r ..= d + r`, so not cleared.
    let tilted = Vec3::new(0.0, 0.6, 0.8);
    assert!(!band.misses(&bore(0.5, 0.12, tilted), tol));
    // A ball, any way round.
    let ball = |x: f64, r: f64| {
        Surface::Sphere(Sphere::new(about([x, 0.0, 7.0], up), mm(r), Sense::Forward).unwrap())
    };
    assert!(band.misses(&ball(0.3, 0.5), tol));
    assert!(band.misses(&ball(2.0, 0.5), tol));
    assert!(!band.misses(&ball(1.0, 0.05), tol));
    // One about the axis, or round it, has points at every distance from it up to its radius.
    assert!(!band.misses(&ball(0.0, 3.0), tol));
    assert!(!band.misses(&ball(0.5, 3.0), tol));
    // A plane is never cleared.
    assert!(!band.misses(&Surface::Plane(Plane::new(about([0.0; 3], up))), tol));
}

/// A bore whose wall is a NURBS cylinder (the exact image of the analytic one, as a hole
/// drilled with a NURBS side has) is cleared by its control points where it lies inside the
/// band's `lo` (PF1841's c = 0.50 bore: rho 0.38 to 0.62 against lo 0.9), and not where it
/// crosses the band or lies outside it (only the inside is read on the net). A surface not
/// NURBS or procedural is never read on its net.
#[test]
fn a_band_clears_a_nurbs_bore_wholly_inside_it_by_its_control_points() {
    let band = Band {
        axis: about([0.0, 0.0, 3.0], Vec3::new(0.0, 0.0, -1.0)),
        lo: 0.9,
        hi: 1.1,
    };
    let tol = 1e-7;
    let up = Vec3::new(0.0, 0.0, 1.0);
    // One turn of each bore (`u` its arc length, 2 pi r), 1 high.
    let over = |r: f64| {
        Extent2d::from_intervals(
            Extent1d::new(0.0, std::f64::consts::TAU * r).unwrap(),
            Extent1d::new(0.0, 1.0).unwrap(),
        )
    };
    let net = |x: f64, r: f64| {
        let s = bore(x, r, up);
        Surface::Nurbs(Arc::new(s.to_nurbs(&over(r)).unwrap()))
    };
    // Inside: the control polygon of a circle r reaches r / cos(pi / n) from its centre, still
    // under lo here; the analytic bore is cleared by `misses`, its image only by its net.
    let inside = net(0.5, 0.12);
    assert!(!band.misses(&inside, tol));
    assert!(band.net_inside(&inside, over(0.12), tol));
    // Crossing the band, or touching lo: not cleared.
    assert!(!band.net_inside(&net(0.85, 0.12), over(0.12), tol));
    assert!(!band.net_inside(&net(0.78, 0.12), over(0.12), tol));
    // Outside the band: not read on the net (the analytic `misses` clears it).
    assert!(!band.net_inside(&net(1.5, 0.12), over(0.12), tol));
    // Close under lo, but its control polygon past it: not cleared (sound, not tight).
    assert!(!band.net_inside(&net(0.7, 0.19), over(0.19), tol));
    // An analytic surface is not read on its net.
    assert!(!band.net_inside(&bore(0.5, 0.12, up), over(0.12), tol));
}

#[test]
fn a_box_is_outside_a_cylinder_only_when_its_shadow_keeps_past_the_radius() {
    let c = Cylinder::new(
        about([0.0; 3], Vec3::new(0.0, 0.0, 1.0)),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let c = Surface::Cylinder(c);
    let outside = |lo: [f64; 3], hi: [f64; 3]| {
        let b = Extent3d::from_bounds(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]).unwrap();
        misses_boxes(&c, Held::WORLD, &[b], 1e-7)
    };
    // Beside it: x from 1.5.
    assert!(outside([1.5, -2.0, -5.0], [3.0, 2.0, 5.0]));
    // Its corner shadow (0.8, 0.8) is past the radius (1.13), but its near edge (x = 0.8,
    // y from -2 to 2) passes within 0.8 of the axis: not outside.
    assert!(!outside([0.8, -2.0, 0.0], [3.0, 2.0, 1.0]));
    // A corner box past the radius on the diagonal: its nearest point (0.75, 0.75) is 1.06
    // from the axis.
    assert!(outside([0.75, 0.75, 0.0], [2.0, 2.0, 1.0]));
    // Holding the axis: not outside.
    assert!(!outside([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0]));
    // Touching within the tolerance: not outside.
    assert!(!outside([1.0, -1.0, 0.0], [2.0, 1.0, 1.0]));
    // A box flat along the axis (all corners on one shadow segment) beside it.
    assert!(outside([1.5, 0.0, 0.0], [3.0, 0.0, 1.0]));
}

/// A plane through a point both boxes hold is not cleared, wherever its origin lies: with the
/// origin 1e12 off, the boxes' coordinates round away against it (t2 1221zzUZ).
#[test]
fn a_plane_through_both_boxes_is_met_however_far_its_origin() {
    let own = Extent3d::from_bounds(-1.0, -1.0, -0.000_11, 0.000_05, 0.000_05, 2.0).unwrap();
    let heal = Extent3d::from_bounds(-1.0, -1.0, -2.0, 1.0, 1.0, -0.000_05).unwrap();
    let shared = Point3::new(0.000_04, 0.000_04, -0.000_08);
    assert!(own.contains_point(shared, 0.0) && heal.contains_point(shared, 0.0));
    for d in [0.0, 1e3, 1e6, 1e9, 1e12] {
        let at = Frame::new(Point3::new(d, -d, 0.0), Vec3::new(1.0, 1.0, 1.0), Vec3::X).unwrap();
        let s = Surface::Plane(Plane::new(at));
        assert!(!keeps_out(&own, &s, Held::WORLD, &[heal], 2e-5), "{d}");
    }
    // A plane well clear of what the boxes share is cleared from an origin near it.
    let at = Frame::new(
        Point3::new(1.0, 1.0, 1.0),
        Vec3::new(1.0, 1.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    let s = Surface::Plane(Plane::new(at));
    assert!(keeps_out(&own, &s, Held::WORLD, &[heal], 2e-5));
}

/// A bore that touches a heal's box along the box's own side, where the bore's face is trimmed: the
/// two share the line, so the bore is met; a tenth clear of it, it keeps out. The same from an
/// origin moved along the axis.
#[test]
fn a_bore_touching_a_box_at_its_trimmed_end_is_met() {
    let heal = Extent3d::from_bounds(5.0, -1.0, 0.0, 7.0, 1.0, 3.0).unwrap();
    // The bore's face from z = 3 up: it shares the box's top side alone.
    let own = Extent3d::from_bounds(-5.0, -5.0, 3.0, 5.0, 5.0, 9.0).unwrap();
    let wide = Extent3d::from_bounds(-5.0, -5.0, 3.0, 5.1, 5.0, 9.0).unwrap();
    for z in [0.0, 1e3, -1e6] {
        let bore = |r| {
            let at = about([0.0, 0.0, z], Vec3::new(0.0, 0.0, 1.0));
            Surface::Cylinder(Cylinder::new(at, mm(r), Sense::Forward).unwrap())
        };
        assert!(!keeps_out(&own, &bore(5.0), Held::WORLD, &[heal], 2e-5));
        assert!(keeps_out(&wide, &bore(4.9), Held::WORLD, &[heal], 2e-5));
    }
}

/// The angle about the z axis between two points, from their parts square to it.
fn turn_between(a: Point3, b: Point3) -> f64 {
    let (x, y) = (Vec3::new(a.x, a.y, 0.0), Vec3::new(b.x, b.y, 0.0));
    fmath::atan2(x.cross(y).length(), x.dot(y))
}

fn close_to(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// A cone face's ring (the pin's `analytic_extended_sides`): along each ruling by `ext` of
/// ruling, and round the axis by `ext` of the parallel at the middle of the face's `v`, both
/// measured on the cone; a cone's `u` is a turn over `[0, 1]`, so `ext` is not added to it.
#[test]
fn a_cone_face_grows_by_the_distance_along_its_rulings_and_round_its_middle_parallel() {
    // Radius 5 at v = 0 narrowing to 3 at v = 20: k = -0.1, the apex at v = 50.
    let cone =
        Surface::Cone(Cone::new(upright(), mm(5.0), fmath::atan(-0.1), Sense::Forward).unwrap());
    let uv = Extent2d::from_bounds(0.1, 8.0, 0.4, 20.0).unwrap();
    // Short of the cap round the axis (a quarter of about 0.7 of a turn, 1.1 radians).
    let ext = 2.0;
    let g = super::extended::grown(&cone, uv, ext, false).unwrap();
    let p = |u: f64, v: f64| cone.point(Point2::new(u, v));
    // Along a ruling at each end of v.
    close_to(p(0.1, g.y_min()).distance(p(0.1, 8.0)), ext);
    close_to(p(0.1, g.y_max()).distance(p(0.1, 20.0)), ext);
    // Round the parallel at the middle of v (radius 5 - 0.1 * 14 = 3.6).
    let rho = 3.6;
    close_to(rho * turn_between(p(g.x_min(), 14.0), p(0.1, 14.0)), ext);
    close_to(rho * turn_between(p(0.4, 14.0), p(g.x_max(), 14.0)), ext);
    // A whole-turn face keeps its u as it is.
    let r = super::extended::grown(&cone, uv, ext, true).unwrap();
    assert_eq!((r.x_min(), r.x_max()), (0.1, 0.4));
    assert_eq!((r.y_min(), r.y_max()), (g.y_min(), g.y_max()));
}

/// Never past the apex along a ruling, and round the axis no more than a quarter of the turn
/// the face leaves open.
#[test]
fn a_cone_face_grows_no_further_than_its_apex_or_a_quarter_of_its_open_turn() {
    // Radius 1 at v = 0, k = 0.5: the apex at v = -2.
    let c = Cone::new(upright(), mm(1.0), fmath::atan(0.5), Sense::Forward).unwrap();
    let cone = Surface::Cone(c);
    // u three quarter arcs, from 0 to 0.75: a quarter of the turn left open, a quarter of
    // that each side.
    let uv = Extent2d::from_bounds(0.0, 0.0, 0.75, 2.0).unwrap();
    let g = super::extended::grown(&cone, uv, 100.0, false).unwrap();
    assert_eq!(g.y_min(), c.pole().v);
    close_to(g.y_min(), -2.0);
    close_to(
        g.y_max(),
        2.0 + 100.0 / (1.0 + c.slope() * c.slope()).sqrt(),
    );
    let p = |u: f64| cone.point(Point2::new(u, 1.0));
    let quarter = 0.25 * 0.25 * core::f64::consts::TAU;
    close_to(turn_between(p(g.x_min()), p(0.0)), quarter);
    close_to(turn_between(p(0.75), p(g.x_max())), quarter);
}

/// A sphere's face grows along its meridians by the distance, never past a pole, and round
/// the axis along the parallel at its middle latitude.
#[test]
fn a_sphere_face_grows_along_its_meridians_to_the_pole_and_round_its_middle_parallel() {
    let ball = Surface::Sphere(Sphere::new(upright(), mm(10.0), Sense::Forward).unwrap());
    // Latitudes of v = 0.5 (the equator) to 0.75, u a tenth of the turn.
    let uv = Extent2d::from_bounds(0.0, 0.5, 0.1, 0.75).unwrap();
    let g = super::extended::grown(&ball, uv, 2.0, false).unwrap();
    let p = |u: f64, v: f64| ball.point(Point2::new(u, v));
    // The meridian's arc below the equator: 2 of length on radius 10.
    let lat = |v: f64| {
        let q = p(0.0, v);
        fmath::atan2(q.z, fmath::hypot(q.x, q.y))
    };
    close_to(10.0 * (lat(0.5) - lat(g.y_min())), 2.0);
    close_to(10.0 * (lat(g.y_max()) - lat(0.75)), 2.0);
    // Round the parallel at the middle of v.
    let mid = 0.5 * (0.5 + 0.75);
    let rho = 10.0 * fmath::cos(lat(mid));
    close_to(rho * turn_between(p(g.x_min(), mid), p(0.0, mid)), 2.0);
    // Far enough, the meridian stops at the pole.
    let far = super::extended::grown(&ball, uv, 50.0, false).unwrap();
    assert_eq!((far.y_min(), far.y_max()), (0.0, 1.0));
}

/// A torus's face grows round its tube by the distance on the minor circle, no more than half
/// the tube's turn it leaves open on each side, and round the axis along the parallel at its
/// middle.
#[test]
fn a_torus_face_grows_round_its_tube_and_round_its_middle_parallel() {
    let ring = Surface::Torus(Torus::new(upright(), mm(10.0), mm(2.0), Sense::Forward).unwrap());
    // The tube from its outer equator (v = 0) a quarter round (v = 0.25), u an eighth.
    let uv = Extent2d::from_bounds(0.0, 0.0, 0.125, 0.25).unwrap();
    let g = super::extended::grown(&ring, uv, 1.0, false).unwrap();
    let p = |u: f64, v: f64| ring.point(Point2::new(u, v));
    // The tube's angle about its centre circle, in the meridian plane of u = 0.
    let w = |v: f64| {
        let q = p(0.0, v);
        fmath::atan2(q.z, q.x - 10.0)
    };
    close_to(2.0 * (w(0.0) - w(g.y_min())), 1.0);
    close_to(2.0 * (w(g.y_max()) - w(0.25)), 1.0);
    let mid = 0.125;
    let rho = 10.0 + 2.0 * fmath::cos(w(mid));
    close_to(rho * turn_between(p(g.x_min(), mid), p(0.0, mid)), 1.0);
    // Far enough, each side stops at half the three quarters of the tube left open.
    let far = super::extended::grown(&ring, uv, 100.0, false).unwrap();
    let w_far = |v: f64| ring_angle(&ring, v);
    close_to(
        w_far(0.0) - w_far(far.y_min()),
        0.375 * core::f64::consts::TAU,
    );
    close_to(
        w_far(far.y_max()) - w_far(0.25),
        0.375 * core::f64::consts::TAU,
    );
}

/// The tube angle at `v` of a torus, continuous past its turn (its STEP `v`).
fn ring_angle(s: &Surface, v: f64) -> f64 {
    let Surface::Torus(t) = s else { panic!() };
    t.to_step(Point2::new(0.0, v)).y
}

/// A cylinder face with a side on the seam (`u = 0`, as fillet1019's round): its ring's box
/// runs past the seam, and the face maker writes it a period away from the face's loop. The
/// box is moved back over the face, so the hole it takes lies inside it in uv (PF2370).
#[test]
fn a_ring_box_past_the_seam_stands_over_its_face() {
    let doc = Document::default();
    let cyl = Surface::Cylinder(Cylinder::new(upright(), mm(5.08), Sense::Forward).unwrap());
    let period = cyl.domain().u.period().unwrap();
    // The face: from the seam a quarter of the way round, 10 high.
    let face = Extent2d::from_bounds(0.0, 0.0, 0.25 * period, 10.0).unwrap();
    let grown = super::extended::grown(&cyl, face, 4.0, false).unwrap();
    assert!(grown.x_min() < 0.0 && grown.x_max() > 0.0);
    let mut plain = PlainCx::new();
    let made = super::extended::boxed_face(&cyl, grown, &mut plain.cx(&doc)).unwrap();
    let extent = |b: &Brep| b.face(made.faces).unwrap().record().uv_extent().unwrap();
    // As made, a period away (the fault this guards).
    let at = extent(&made.body);
    close_to((grown.mid().x - at.mid().x).abs(), period);
    let mut draft = made.body.edit();
    super::extended::on_period(&mut draft, &made, &cyl, grown).unwrap();
    let (moved, _) = draft.finish(&doc).unwrap();
    let at = extent(&moved);
    close_to(at.x_min(), grown.x_min());
    close_to(at.x_max(), grown.x_max());
    // The face's own region is inside the box's, and the box's point there is the face's.
    let inside = moved.face(made.faces).unwrap().contains_uv(face.mid());
    assert_eq!(inside, Some(scx_brep::UvSide::Inside));
}

/// A face whose making is stopped is the caller's stop, no boundary this build cannot make. A box
/// wider than the surface's turn is such a boundary.
#[test]
fn a_boxed_face_stopped_says_so() {
    let doc = Document::default();
    let cyl = Surface::Cylinder(Cylinder::new(upright(), mm(5.0), Sense::Forward).unwrap());
    let period = cyl.domain().u.period().unwrap();
    let uv = |turns: f64| Extent2d::from_bounds(0.0, 0.0, turns * period, 10.0).unwrap();
    let make = |turns: f64, stop: &Stop| {
        let mut plain = PlainCx::new();
        super::extended::boxed_face(&cyl, uv(turns), &mut plain.cx_stopping(&doc, stop))
    };
    let (clear, set) = (Stop::new(), Stop::new());
    set.set();
    assert!(make(0.25, &clear).is_ok());
    assert_eq!(make(0.25, &set).unwrap_err(), LocalError::Stopped);
    let wide = make(1.5, &clear).unwrap_err();
    assert!(
        matches!(wide, LocalError::Unsupported(LocalCause::Boundary(_))),
        "{wide:?}"
    );
    let spent = scx_surface::SurfaceError::Exhausted(scx_num::budget::Exhausted { limit: 7 });
    let short = super::extended::face_not_made(spent.into());
    assert_eq!(short.kind(), scx_num::error::ErrorKind::Exhausted);
}

/// Three bores, radius 3, through an 80 x 50 x 10 block, their axes (q, q, 1) for q 0, 8e-7
/// and 1.6e-6: the outer two fail the parallel test against each other and each passes it
/// against the middle one, so the middle bore's frame reuses the x the first bore's walk
/// made square to its own axis. The block is turned 0.3 about world z. Held on the top and
/// the three walls, points go into the frame and back, a box in the frame holds the points it
/// was made of, and the block's base plane is not cleared from a wall's box that reaches it
/// (t2 1218zzBJ: the cached x, square to another axis, left the frame skew; the round trip
/// missed by 4.08e-5 and the base plane was cleared).
#[test]
fn near_parallel_bores_hold_a_square_frame() {
    let doc = Document::default();
    let mut body = scx_make::block(
        &Frame::WORLD,
        [mm(80.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    for i in 0..3 {
        let k = f64::from(i);
        let q = 8e-7 * k;
        let f = Frame::new(
            Point3::new(15.0 + 25.0 * k, 25.0, -5.0),
            Vec3::new(q, q, 1.0),
            Vec3::X,
        )
        .unwrap();
        let bore = scx_make::cylinder(&f, mm(3.0), mm(20.0), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        body = scx_boolean::boolean(
            &body,
            &bore,
            scx_boolean::BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
    }
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.3).unwrap();
    let mut d = body.into_draft();
    d.transform(&turn, &doc).unwrap();
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let walls: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .collect();
    assert_eq!(walls.len(), 3);
    let top = bottom_at(&body, 10.0 - doc.resolution().zone().mm());
    let mut faces: Vec<_> = walls.iter().map(|f| f.id()).chain([top.id()]).collect();
    faces.sort();
    let held = Held::of(&body, &faces);
    assert!(!held.is_world());
    let corner = turn.apply(Point3::new(80.0, 50.0, 10.0));
    let miss = held.world(held.point(corner)).distance(corner);
    assert!(miss < 1e-12, "{miss}");
    let wall = walls.iter().min_by_key(|f| f.id()).unwrap();
    let feet: Vec<Point3> = wall.uses().map(|u| u.start().point()).collect();
    let low = feet.iter().map(|p| p.z).fold(f64::INFINITY, f64::min);
    assert!(low.abs() < 1e-9, "{low}");
    let hull = held.hull(feet.iter().copied()).unwrap();
    for p in &feet {
        assert!(held.contains(&hull, *p, 1e-12), "{p:?}");
    }
    let lowest = held
        .corners(&hull)
        .iter()
        .map(|p| p.z)
        .fold(f64::INFINITY, f64::min);
    assert!(lowest <= low + 1e-12, "{lowest} over {low}");
    let base = Surface::Plane(Plane::new(Frame::WORLD));
    assert!(!misses_boxes(&base, held, &[hull], 1e-5));
}

fn block(at: &Frame, size: [f64; 3], doc: Document) -> Brep {
    scx_make::block(at, size.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn both(a: &Brep, b: &Brep, op: scx_boolean::BooleanOp, doc: Document) -> Brep {
    scx_boolean::boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The gap cycles of `faces` and what [`super::close`] answers for them, the cycles taken from
/// the `turn`th on.
fn closed(
    body: &Brep,
    faces: &[FaceId],
    turn: usize,
    doc: Document,
) -> (usize, Result<super::Reach, LocalError>) {
    let res = doc.resolution();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        body,
        (res, res.xsect().mm()),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    work.held = Held::of(body, faces);
    let gone: BTreeSet<_> = faces.iter().copied().collect();
    let mut cycles = super::cycles(&super::bounds(&work, &gone).unwrap().0).unwrap();
    let n = cycles.len();
    cycles.rotate_left(turn % n);
    let out = super::close(
        &mut work,
        faces,
        &cycles,
        (&BTreeMap::new(), true),
        &mut Plan::default(),
        &mut PlainCx::new().cx(&doc),
    );
    (n, out)
}

/// A disc of radius 20 and height 30, kept where `x > 0` and `y > -5`, the four edges of its
/// flat on `x = 0` cut back by planes: 4 along the top, the bottom and the wall `y = -5`, and
/// along the round side as far as the cuts meet on the top's own rim. The top's rim runs on past its cut along a circle, which bows out of
/// the box of its ends. The cut faces.
fn cut_half_disc(at: &Frame, doc: Document) -> (Brep, Vec<FaceId>) {
    use scx_boolean::BooleanOp::{Intersect, Subtract};
    let (o, z, x) = (at.origin(), *at.z(), *at.x());
    let y = z.cross(x);
    let point = |a: f64, b: f64, c: f64| o + x * a + y * b + z * c;
    let disc = scx_make::cylinder(at, mm(20.0), mm(30.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let half = Frame::new(point(0.0, -5.0, -10.0), z, x).unwrap();
    let mut b = both(
        &disc,
        &block(&half, [30.0, 60.0, 50.0], doc),
        Intersect,
        doc,
    );
    // Each cut takes off the side of `n` past `p`, along `along`.
    let side = 4.0 + 20.0 - 384.0_f64.sqrt();
    for (p, n, along) in [
        (point(4.0, 0.0, 30.0), z - x, y),
        (point(4.0, 0.0, 0.0), -z - x, y),
        (point(side, 20.0, 15.0), y - x, z),
        (point(4.0, -5.0, 15.0), -y - x, z),
    ] {
        let n = n * 0.5_f64.sqrt();
        let w = n.cross(along);
        let corner = p - along * 60.0 - w * 60.0;
        let tool = Frame::new(corner, n, along).unwrap();
        b = both(&b, &block(&tool, [120.0, 120.0, 40.0], doc), Subtract, doc);
    }
    let cuts: Vec<_> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = *p.frame().z();
                [x, y, z].iter().all(|d| n.dot(*d).abs() < 0.9)
            }
            _ => false,
        })
        .map(Face::id)
        .collect();
    assert_eq!(cuts.len(), 4);
    (b, cuts)
}

/// The rebuild's reach in pieces holds what the heal adds: every point of a grid that the body
/// healed holds and the body cut does not lies in a piece.
#[test]
fn a_rebuilds_pieces_hold_what_it_adds() {
    let turned = Frame::new(
        Point3::new(3.0, -2.0, 5.0),
        Vec3::new(2.0, 3.0, 6.0),
        Vec3::new(3.0, -6.0, 2.0),
    )
    .unwrap();
    for at in [upright(), turned] {
        let doc = Document::default();
        let (b, cuts) = cut_half_disc(&at, doc);
        let (_, reach) = closed(&b, &cuts, 0, doc);
        let reach = reach.unwrap();
        assert!(reach.fine && reach.parts.len() > 1, "{:?}", reach.parts);
        let held = Held::of(&b, &cuts);
        let whole = crate::delete_faces(&b, &cuts, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let inside = |body: &Brep, p: Point3| {
            let c =
                scx_bodyq::classify_point(body, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
            matches!(c, scx_bodyq::PointClass::In(r) if r != body.outside().id())
        };
        let (z, x) = (*at.z(), *at.x());
        let y = z.cross(x);
        let mut added = 0;
        for i in 0..14 {
            for j in 0..41 {
                for k in 0..31 {
                    let [a, b_, c] = [
                        0.05 + 0.3 * f64::from(i),
                        -19.93 + 0.9965 * f64::from(j),
                        0.05 + 0.99 * f64::from(k),
                    ];
                    let p = at.origin() + x * a + y * b_ + z * c;
                    if inside(&whole, p) && !inside(&b, p) {
                        added += 1;
                        assert!(
                            reach.parts.iter().any(|q| held.contains(q, p, 0.0)),
                            "({a}, {b_}, {c}) is in no piece"
                        );
                    }
                }
            }
        }
        assert!(added > 500, "{added}");
    }
}

/// A boss's side, its one rim round the block's top a hole and its other its own top's outer
/// loop: refused for one cause whichever of the two comes first.
#[test]
fn mixed_whole_loops_answer_alike_in_any_order() {
    let doc = Document::default();
    let at = Frame::new(Point3::new(-20.0, -20.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let boss = scx_make::cylinder(&upright(), mm(5.0), mm(8.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = both(
        &block(&at, [40.0, 40.0, 10.0], doc),
        &boss,
        scx_boolean::BooleanOp::Union,
        doc,
    );
    let side: Vec<_> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(Face::id)
        .collect();
    let said = [0, 1].map(|turn| {
        let (n, out) = closed(&b, &side, turn, doc);
        assert_eq!(n, 2);
        format!("{:?}", out.err().unwrap())
    });
    assert!(said[0].contains("NotEnclosed"), "{}", said[0]);
    assert_eq!(said[0], said[1]);
}

#[test]
fn a_closed_nonperiodic_section_has_two_runs_across_the_cut() {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let doc = Document::default();
    let body = scx_make::block(&upright(), [mm(1.); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let res = doc.resolution();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        &body,
        (res, res.xsect().mm()),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    // A closed section with a cut halfway down the left side.
    let section = |gap: f64| {
        let knots = KnotVector::new(1, vec![0., 0., 1., 3., 5., 7., 8., 8.]).unwrap();
        let pts = vec![
            [0., 1., 0.],
            [0., 0., 0.],
            [2., 0., 0.],
            [2., 2., 0.],
            [0., 2., 0.],
            [0., 1. + gap, 0.],
        ];
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
    };
    let closed = section(0.);
    let p = |x, y| Point3::new(x, y, 0.);
    let (a, b) = (p(0., 1.5), p(0., 0.5));
    let cut = p(0., 1.);
    let far = p(2., 1.);
    for (from, to) in [(a, b), (b, a)] {
        for (mid, len) in [(cut, 1.), (far, 7.)] {
            let nearest = super::arc_near(&mut work, &closed, from, to, &[mid])
                .unwrap()
                .unwrap();
            let through = super::arc_through(&mut work, &closed, from, to, &[mid])
                .unwrap()
                .unwrap();
            for (c, i) in [nearest, through] {
                assert!(c.point(i.min()).distance(from) < 1e-10);
                assert!(c.point(i.mid()).distance(mid) < 1e-10);
                assert!(c.point(i.max()).distance(to) < 1e-10);
                assert!((i.length() - len).abs() < 1e-10);
            }
        }
        let (_, i) = super::arc_near(&mut work, &section(1e-8), from, to, &[cut])
            .unwrap()
            .unwrap();
        assert!((i.length() - 7.).abs() < 1e-6);
    }
    assert!(
        super::arc_through(&mut work, &closed, a, b, &[cut, far])
            .unwrap()
            .is_none()
    );
    assert!(
        super::arc_near(&mut work, &closed, a, a, &[cut])
            .unwrap()
            .is_none()
    );
    for (from, to) in [(cut, b), (a, cut), (b, cut), (cut, a)] {
        let (c, i) = super::arc_near(&mut work, &closed, from, to, &[cut])
            .unwrap()
            .unwrap();
        assert!((i.length() - 0.5).abs() < 1e-10);
        assert!(c.point(i.min()).distance(from) < 1e-10);
        assert!(c.point(i.max()).distance(to) < 1e-10);
    }
}

/// A closed degree one section round the square [0, 2]^2, cut halfway down its left side.
fn cut_square(knots: Vec<f64>, inner: &[[f64; 3]]) -> Curve {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let mut pts = vec![[0., 1., 0.]];
    pts.extend_from_slice(inner);
    pts.push([0., 1., 0.]);
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), pts, None).unwrap(),
    ))
}

/// A knot next to one end of the domain, far finer than the parameter at the other end: moved
/// there it rounds onto the end (8 + 2^-60 = 8). The short run over the cut is still the one
/// chosen, on the section and on its reverse.
#[test]
fn a_fine_knot_beside_the_cut_keeps_the_run_across_it() {
    let doc = Document::default();
    let body = scx_make::block(&upright(), [mm(1.); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let res = doc.resolution();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        &body,
        (res, res.xsect().mm()),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let fine = f64::EPSILON / 256.; // 2^-60
    let square = cut_square(
        vec![0., 0., fine, 3., 5., 7., 8., 8.],
        &[[0., 0., 0.], [2., 0., 0.], [2., 2., 0.], [0., 2., 0.]],
    );
    let (top, bottom) = (Point3::new(0., 2., 0.), Point3::new(0., 0., 0.));
    let (cut, far) = (Point3::new(0., 1., 0.), Point3::new(2., 1., 0.));
    for c in [square.clone(), square.reversed()] {
        for (from, to) in [(top, bottom), (bottom, top)] {
            for (q, len) in [(cut, 1.), (far, 7.)] {
                let nearest = super::arc_near(&mut work, &c, from, to, &[q])
                    .unwrap()
                    .unwrap();
                let through = super::arc_through(&mut work, &c, from, to, &[q])
                    .unwrap()
                    .unwrap();
                for (c, i) in [nearest, through] {
                    assert!(c.point(i.min()).distance(from) < 1e-10);
                    assert!(c.point(i.max()).distance(to) < 1e-10);
                    assert!((i.length() - len).abs() < 1e-10);
                    // The short run keeps to the left side, the other passes the right one.
                    let right = c.point(i.mid()).x;
                    assert!(if len < 2. { right == 0. } else { right > 1. });
                }
            }
        }
    }
}

/// Fine knots at both ends of the run over the cut: whichever piece moves, two of them round
/// together and the run has no curve. It is declined where it is the nearer one, never
/// answered by the other run, which is still taken where that one is nearer.
#[test]
fn a_run_across_the_cut_without_a_curve_is_declined() {
    let doc = Document::default();
    let body = scx_make::block(&upright(), [mm(1.); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let res = doc.resolution();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        &body,
        (res, res.xsect().mm()),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let a = f64::EPSILON / 256.; // 2^-60
    let square = cut_square(
        vec![0., 0., a, 2. * a, 3. * a, 5., 7., 8., 8.],
        &[
            [0., 0., 0.],
            [2., 0., 0.],
            [2., 1., 0.],
            [2., 2., 0.],
            [0., 2., 0.],
        ],
    );
    let (left, right) = (Point3::new(0., 0., 0.), Point3::new(2., 0., 0.));
    let (below, above) = (Point3::new(1., 0., 0.), Point3::new(2., 2., 0.));
    for c in [square.clone(), square.reversed()] {
        for (from, to) in [(left, right), (right, left)] {
            assert!(
                super::arc_near(&mut work, &c, from, to, &[above])
                    .unwrap()
                    .is_none()
            );
            assert!(
                super::arc_through(&mut work, &c, from, to, &[above])
                    .unwrap()
                    .is_none()
            );
            let (c, i) = super::arc_near(&mut work, &c, from, to, &[below])
                .unwrap()
                .unwrap();
            assert!(c.point(i.min()).distance(from) < 1e-10);
            assert!(c.point(i.mid()).distance(below) < 1e-10);
            assert!(c.point(i.max()).distance(to) < 1e-10);
        }
    }
}

#[test]
fn the_middle_of_a_curved_rim_can_meet_the_reach() {
    let doc = Document::default();
    let b = scx_make::cylinder(&upright(), mm(5.), mm(2.), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let base = b
        .faces()
        .find(|f| matches!(f.surface(),Surface::Plane(p) if p.frame().origin().z.abs()<1e-8))
        .unwrap();
    let res = b.resolution();
    // In the rectangular bounds in all three cases, away from the seam.
    for (scale, clear) in [(0.99, false), (1., false), (1.01, true)] {
        let q = Point3::new(3. * scale, 4. * scale, 0.);
        let reach = Extent3d::hull([q]).unwrap().expanded(0.001).unwrap();
        assert_eq!(
            super::rim_apart(
                &b,
                base.id(),
                Held::WORLD,
                &reach,
                res.zone().mm(),
                res.xsect().mm()
            ),
            Some(clear)
        );
    }
}

/// How many uses, points and faces the walks that say so ([`visits`]) have read, by the thread of the
/// test that asked for a count ([`counted`]).
static VISITS: Mutex<Vec<(ThreadId, usize)>> = Mutex::new(Vec::new());

/// A walk of `n` uses, points or faces is made here.
pub(super) fn visits(n: usize) {
    let me = std::thread::current().id();
    let mut all = VISITS.lock().unwrap_or_else(PoisonError::into_inner);
    if let Some((_, seen)) = all.iter_mut().find(|(of, _)| *of == me) {
        *seen += n;
    }
}

/// What `f` answers, and how much the walks it makes on this thread read.
fn counted<T>(f: impl FnOnce() -> T) -> (T, u64) {
    let me = std::thread::current().id();
    let all = || VISITS.lock().unwrap_or_else(PoisonError::into_inner);
    all().push((me, 0));
    let out = f();
    let mut all = all();
    let at = all.iter().position(|(of, _)| *of == me).unwrap();
    (out, all.swap_remove(at).1 as u64)
}

/// Sets the stop where a test asks for it at the work done so far ([`Step::Charged`]).
pub(super) fn before_paying(work: &Work<'_, '_>) {
    if enter(work.stop, Step::Charged(work.budget.used())).is_some() {
        work.stop.set();
    }
}

/// A cell beside a square face clears its trim for the work of reading its uses and its region. A
/// grant short of that is an exhausted budget, never a face that is met.
#[test]
fn a_trim_scan_cut_short_is_exhausted_not_a_contact() {
    let doc = Document::default();
    let body = scx_make::block(&upright(), [mm(1.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let top = top_of(&body, 1.0);
    let cell = Extent3d::hull([Point3::new(2.0, 0.0, 0.5), Point3::new(3.0, 1.0, 1.5)]).unwrap();
    let run = |limit| trim_read(&body, top, &cell, limit, &Stop::new());
    let (out, total) = run(u64::MAX);
    assert!(matches!(out, Ok(true)), "{out:?}");
    assert!((4..100).contains(&total), "{total}");
    for limit in 0..total {
        let (out, _) = run(limit);
        assert!(ran_out(&out, limit), "{limit}: {out:?}");
    }
    // a boundary read before costs what the first read did
    let (out, used) = run(total);
    assert!(matches!(out, Ok(true)) && used == total);
}

/// The face of `body` whose edges are all at height `z`.
fn top_of(body: &Brep, z: f64) -> FaceId {
    let mut all = body.faces();
    all.find(|f| f.uses().all(|u| (u.start().point().z - z).abs() < 1e-12))
        .unwrap()
        .id()
}

/// [`outside_trim`] of `cell` for no more work than `limit`, and the work done.
fn trim_read(
    body: &Brep,
    face: FaceId,
    cell: &Extent3d,
    limit: u64,
    stop: &Stop,
) -> (Result<bool, LocalError>, u64) {
    let mut budget = Budget::new(limit);
    let of = (body.resolution(), body.resolution().xsect().mm());
    let mut work = planning(body, of, &mut budget, stop, Distances::Automatic);
    let out = outside_trim(&mut work, face, Held::WORLD, cell);
    (out, budget.used())
}

/// A square's side drawn as a spline of 65,536 spans is one use, and is paid for by its length before
/// the region is read: a short grant and a stop leave the region unread.
#[test]
fn a_long_spline_trim_is_paid_for_before_it_is_read() {
    const SPANS: u32 = 65_536;
    let doc = Document::default();
    let block = scx_make::block(&upright(), [mm(1.0); 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let top = top_of(&block, 1.0);
    let mut d = block.into_draft();
    let face = d.face_mut(top).unwrap();
    let UseGeom::Pcurve { curve, interval } = &mut face.loops[0].uses[0].geom else {
        unreachable!()
    };
    let ts: Vec<f64> = (0..=SPANS)
        .map(|k| interval.evaluate(f64::from(k) / f64::from(SPANS)))
        .collect();
    let points = ts.iter().map(|&t| curve.point(t)).map(|p| [p.x, p.y]);
    let points = points.collect();
    let knots = [vec![ts[0]], ts.clone(), vec![ts[SPANS as usize]]].concat();
    let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    *curve = Curve2::Nurbs(Arc::new(line));
    let mut body = d.finish(&doc).unwrap().0;
    body.shed_cells();
    let body = body;
    let seen = || body.face(top).unwrap().uv_box_is_read();
    assert!(!seen(), "the region is read already");
    let cell = Extent3d::hull([Point3::new(2.0, 0.0, 0.5), Point3::new(3.0, 1.0, 1.5)]).unwrap();
    for limit in [0, 3, 4, 1000, 16_000] {
        let (out, _) = trim_read(&body, top, &cell, limit, &Stop::new());
        assert!(ran_out(&out, limit) && !seen(), "{limit}: {out:?}");
    }
    let stop = Stop::new();
    stop.set();
    let (out, used) = trim_read(&body, top, &cell, u64::MAX, &stop);
    assert!(matches!(out, Err(LocalError::Stopped)) && used == 0 && !seen());
    let (out, cold) = trim_read(&body, top, &cell, u64::MAX, &Stop::new());
    assert!(matches!(out, Ok(true)) && seen(), "{out:?}");
    // (a unit is a pass over 16 stored numbers: the poles and the knots, each twice)
    assert!(cold > u64::from(SPANS) / 4, "{cold}");
    let (out, warm) = trim_read(&body, top, &cell, u64::MAX, &Stop::new());
    assert!(matches!(out, Ok(true)) && warm == cold);
}

/// A flat with many holes round a stepped bore: that it is clear of what fills the bore's narrow part is
/// read hole by hole, each read paid for before it is made. A grant ends it at the unit it is short
/// of and a stop at the next one, up to the last hole; and faces of which none has an axis are paid for too.
#[test]
fn a_ledge_with_many_loops_is_paid_for_as_it_is_read() {
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let p = Point2::new;
    let ring = |x: f64, y: f64, r: f64| vec![Segment::circle(p(x, y), r, Sense::Reversed)];
    let corners = [p(-50., -50.), p(50., -50.), p(50., 50.), p(-50., 50.)];
    let square: Vec<_> = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let mut holes = vec![ring(0., 0., 8.)];
    holes.extend((0..40).map(|i| ring(-40. + 2. * f64::from(i), 30., 0.5)));
    let layer = |holes, from: f64, to: f64| {
        let region = Region::new(square.clone(), holes, doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(from), mm(to));
        scx_make::extrude(&region, &upright(), span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let body = scx_boolean::boolean(
        &layer(holes, 5., 10.),
        &layer(vec![ring(0., 0., 5.)], 0., 5.),
        scx_boolean::BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top = body.face(top_of(&body, 10.)).unwrap();
    assert_eq!(top.loops().count(), 42);
    let foot = body.face(top_of(&body, 0.)).unwrap();
    let wall = (body.faces())
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == 5.))
        .unwrap();
    let res = doc.resolution();
    let zone = res.zone().mm();
    let run = |faces: &[Face<'_>], limit: u64, at: Option<u64>| {
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        let steps = at.map(|k| (Step::Charged(k), LocalError::Stopped));
        let (out, seen) = with_errors(&stop, steps.into_iter().collect(), || {
            let of = (res, res.xsect().mm());
            let mut work = planning(&body, of, &mut budget, &stop, Distances::Automatic);
            let held: Vec<_> = faces
                .iter()
                .map(|f| {
                    (
                        *f,
                        work.held.corners_over(&work.held.face(*f, zone).unwrap()),
                    )
                })
                .collect();
            counted(|| beyond_fill(&mut work, top, &held, res.xsect().mm()))
        });
        (out, budget.used(), seen)
    };
    let gone = [wall, wall];
    let (out, total, seen) = run(&gone, u64::MAX, None);
    assert!(matches!(out, Ok(true)), "{out:?}");
    // the flat's rim twice (its records, its edges), the first face for its axis, and of both the
    // points and the rims
    let rim = top.uses().count() as u64;
    let own: u64 = gone.iter().map(|f| f.uses().count() as u64).sum();
    assert_eq!(seen, 2 * rim + 1 + 16 + 2 * own);
    let mut heard = Vec::new();
    for k in 0..total {
        let (out, _, seen) = run(&gone, k, None);
        assert!(ran_out(&out, k) && seen <= k, "{k}: {seen}, {out:?}");
        match run(&gone, u64::MAX, Some(k)) {
            (Err(LocalError::Stopped), used, seen) => {
                assert!(used == k && seen <= k, "{k}: {used}, {seen}");
                heard.push(k);
            }
            (out, ..) => assert!(matches!(out, Ok(true)), "{k}: {out:?}"),
        }
    }
    // it is heard before every use of the flat's edges, the last one too
    assert_eq!(heard.last(), Some(&(total - 1)));
    assert!(heard.len() as u64 > 2 * rim);
    // no face with an axis: each is paid for though none tells
    let flats = vec![foot; 500];
    assert!(matches!(run(&flats, u64::MAX, None), (Ok(false), 500, 500)));
    let (out, _, seen) = run(&flats, 300, None);
    assert!(ran_out(&out, 300) && seen == 300);
    assert!(matches!(
        run(&flats, u64::MAX, Some(499)),
        (Err(LocalError::Stopped), 499, 499)
    ));
}

/// The region a flat face of the made body bounds is read on the deletion's grant: its loop, its
/// uses and the pieces, any shorter grant spent and a stop set by then told.
#[test]
fn the_region_a_flat_bounds_is_read_on_the_grant() {
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let body = scx_make::block(&Frame::WORLD, [Length::from_mm(4.0); 3], &mut cx.cx(&doc))
        .unwrap()
        .body;
    let f = body.faces().next().unwrap().id();
    let run = |limit, set: bool| {
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        if set {
            stop.set();
        }
        let res = doc.resolution();
        let at = (res, res.xsect().mm());
        let mut work = planning(&body, at, &mut budget, &stop, Distances::Automatic);
        let out = bounds_region(&mut work, &body, f);
        (out, budget.used())
    };
    let (out, full) = run(u64::MAX, false);
    assert!(matches!(out, Ok(Bounds::Region)), "{out:?}");
    assert_eq!(full, 1 + 4 + 4);
    for limit in 0..full {
        let (out, _) = run(limit, false);
        assert!(ran_out(&out, limit), "{limit}: {out:?}");
    }
    let (out, used) = run(full, true);
    assert!(matches!(out, Err(LocalError::Stopped)), "{out:?}");
    assert_eq!(used, 0);
}

/// A rail on splines marks its flat at the first arc, the arcs' records not held to each other,
/// whether they are equal or part at the last pole. One circle in two arcs is still held to the new
/// rail, and a flat it leaves more of is not marked.
#[test]
fn a_rail_on_splines_marks_its_flat_unread() {
    let doc = Document::default();
    let round = scx_make::cylinder(&upright(), mm(10.0), mm(5.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let foot = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } if c.frame().origin().z.abs() < 1e-9 => Some((e.id(), *interval)),
        _ => None,
    };
    let (rim, whole) = round.edges().find_map(|e| foot(&e)).unwrap();
    let mut d = round.edit();
    d.split_edge_at(rim, &[whole.mid()]).unwrap();
    let arcs = d.finish(&doc).unwrap().0;
    // Each arc on a record of its own, the second's last pole `off` out.
    let splined = |off: f64| {
        let mut d = arcs.edit();
        let mut faces = BTreeSet::new();
        for (k, e) in arcs.edges().filter(|e| foot(e).is_some()).enumerate() {
            let Curve::Nurbs(n) = clamped_circle(0.0) else {
                unreachable!()
            };
            let mut poles = n.points().to_vec();
            if k == 1 {
                poles.last_mut().unwrap()[0] += off;
            }
            let weights = n.weights().map(<[f64]>::to_vec);
            let n = NurbsCurve::new(
                KnotVector::new(2, n.knots().to_vec()).unwrap(),
                poles,
                weights,
            )
            .unwrap();
            // The spline runs the circle's way round, from the same point.
            let low = e.ends().map(|v| arcs.vertex(v).unwrap().point().x)[0] > 0.0;
            let interval = if low { [0.0, 0.5] } else { [0.5, 1.0] };
            d.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
                curve: Curve::Nurbs(n.into()),
                interval: Extent1d::new(interval[0], interval[1]).unwrap(),
            };
            faces.extend(e.fins().map(|f| f.face));
        }
        for f in faces {
            d.write_pcurves(f, &doc).unwrap();
        }
        d.finish(&doc).unwrap().0
    };
    let wider = Curve::Circle(Circle::new(upright(), mm(12.0), Sense::Forward).unwrap());
    for (name, body, used, marks) in [
        ("one circle", arcs.clone(), 2, false),
        ("equal records", splined(0.0), 1, true),
        ("last pole", splined(0.5_f64 / 536_870_912.0), 1, true),
    ] {
        let f = body
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && f.uses().all(|u| u.start().point().z.abs() < 1e-9)
            })
            .unwrap();
        let bounds: Vec<Bound> = f.record().loops[0]
            .uses
            .iter()
            .enumerate()
            .map(|(pos, u)| {
                let [from, to] = body.edge(u.edge).unwrap().ends();
                Bound {
                    face: f.id(),
                    lp: 0,
                    pos,
                    sense: u.sense,
                    from,
                    to,
                }
            })
            .collect();
        assert_eq!(bounds.len(), 2, "{name}");
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let res = doc.resolution();
        let at = (res, res.xsect().mm());
        let mut work = planning(&body, at, &mut budget, &stop, Distances::Automatic);
        let mut plan = Plan::default();
        eats_flat(&mut work, (&bounds[0], &bounds[1..]), &wider, &mut plan).unwrap();
        assert_eq!(plan.rings.contains(&f.id()), marks, "{name}");
        assert_eq!(budget.used(), used, "{name}");
    }
}

/// The chamfer of a post's corner deleted on a plate with a row of `n` holes: the plate's top is
/// marked where a hole lies in the sharp corner, and not where the nearest is clear of it. Every use
/// of the top is paid for before it is read: each shorter grant is exhausted, a stop is told at the
/// unit it is set at, and four times the holes cost no more than five times the work.
#[test]
fn a_flat_a_corner_runs_on_over_is_marked_on_the_grant() {
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let p = Point2::new;
    let solid = |at: &[Point2], holes, from: f64, to: f64| {
        let sides = (0..at.len())
            .map(|i| Segment::line(at[i], at[(i + 1) % at.len()]))
            .collect();
        let region = Region::new(sides, holes, doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(from), mm(to));
        scx_make::extrude(&region, &upright(), span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let post = [p(4., 0.), p(20., 0.), p(20., 20.), p(0., 20.), p(0., 4.)];
    let made = |n: u32, first: f64| {
        let hole = |x: f64, y: f64| vec![Segment::circle(p(x, y), 0.3, Sense::Reversed)];
        let mut holes = vec![hole(first, first)];
        holes.extend((1..n).map(|i| hole(-40. + f64::from(i), -20.)));
        let square = [p(-50., -50.), p(50., -50.), p(50., 50.), p(-50., 50.)];
        let plate = solid(&square, holes, 0., 10.);
        let post = solid(&post, vec![], 10., 20.);
        both(&plate, &post, scx_boolean::BooleanOp::Union, doc)
    };
    let run = |body: &Brep, limit: u64, at: Option<u64>| {
        let top = (body.faces().filter(|f| f.loops().count() > 2))
            .find(|f| f.uses().all(|u| (u.start().point().z - 10.).abs() < 1e-9))
            .unwrap()
            .id();
        let off = |q: Point3| (q.x + q.y - 4.).abs() < 1e-9;
        let chamfer = (body.faces())
            .find(|f| f.uses().all(|u| off(u.start().point())))
            .unwrap()
            .id();
        let gone = BTreeSet::from([chamfer]);
        let res = doc.resolution();
        let of = (res, res.xsect().mm());
        let mut free = Budget::unlimited();
        let quiet = Stop::new();
        let mut work = planning(body, of, &mut free, &quiet, Distances::Automatic);
        let extend = (super::Rebuild::Extend, &[][..]);
        let mut cx = PlainCx::new();
        let cx = &mut cx.cx(&doc);
        let mut plan = super::plan(&mut work, &gone, &BTreeMap::new(), true, extend, cx).unwrap();
        near_outlines(&mut work, &mut plan).unwrap();
        let marked = plan.near.contains(&top);
        plan.near.clear();
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        let steps = at.map(|k| (Step::Charged(k), LocalError::Stopped));
        let out = with_errors(&stop, steps.into_iter().collect(), || {
            let mut work = planning(body, of, &mut budget, &stop, Distances::Automatic);
            near_outlines(&mut work, &mut plan)
        });
        if out.is_ok() {
            assert_eq!(plan.near.contains(&top), marked);
        }
        (out, budget.used(), marked)
    };
    for (first, marks) in [(1.0, true), (-1.0, false)] {
        let few = made(10, first);
        let (out, total, marked) = run(&few, u64::MAX, None);
        assert!(out.is_ok() && marked == marks, "{first}: {out:?}");
        for k in 0..total {
            let (out, ..) = run(&few, k, None);
            assert!(ran_out(&out, k), "{first} {k}: {out:?}");
        }
        assert!(run(&few, total, None).0.is_ok());
        let (out, used, _) = run(&few, u64::MAX, Some(0));
        assert!(matches!(out, Err(LocalError::Stopped)) && used == 0);
        let (out, used, _) = run(&few, u64::MAX, Some(total / 2));
        assert!(matches!(out, Err(LocalError::Stopped)) && used < total);
        let (_, more, _) = run(&made(40, first), u64::MAX, None);
        assert!(more <= 5 * total, "{first}: {total} {more}");
    }
}

/// A stop set while the region is made ends the deletion, whether its loops hold or not.
#[test]
fn a_stop_set_while_a_region_is_made_is_told_before_its_answer() {
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let body = scx_make::block(&Frame::WORLD, [Length::from_mm(4.0); 3], &mut cx.cx(&doc))
        .unwrap()
        .body;
    let res = doc.resolution();
    let square = |far: f64| {
        let at = [[0.0, 0.0], [far, 0.0], [far, 4.0], [0.0, 4.0]].map(|[x, y]| Point2::new(x, y));
        let side = |i: usize| scx_planar::Segment::line(at[i], at[(i + 1) % 4]);
        (0..4).map(side).collect::<Vec<_>>()
    };
    for (hole, says) in [(2.0, Bounds::Crossed), (0.0, Bounds::Region)] {
        for set in [false, true] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let at = (res, res.xsect().mm());
            let work = planning(&body, at, &mut budget, &stop, Distances::Automatic);
            let holes = if hole > 0.0 {
                vec![square(hole)]
            } else {
                vec![]
            };
            let out = judged(&work, || {
                let made = scx_planar::Region::drawn(square(4.0), holes, res);
                assert_eq!(made.is_ok(), says == Bounds::Region);
                if set {
                    stop.set();
                }
                made
            });
            if set {
                assert!(matches!(out, Err(LocalError::Stopped)), "{out:?}");
            } else {
                assert!(matches!(out, Ok(b) if b == says), "{out:?}");
            }
        }
    }
}

/// Whether `out` says that `limit` units of work ran out.
fn ran_out<T>(out: &Result<T, LocalError>, limit: u64) -> bool {
    matches!(
        out,
        Err(LocalError::Defect(LocalDefect::Curve(CurveError::Exhausted(x)))) if x.limit == limit
    )
}

/// A cylinder's wall beside a box clear of it is shown apart on its control net, for one unit
/// of work a patch. A limit short of that is an exhausted budget, never a face that is met.
#[test]
fn a_net_scan_cut_short_is_exhausted_not_a_contact() {
    let doc = Document::default();
    let body = scx_make::cylinder(&upright(), mm(1.0), mm(2.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let away = Extent3d::hull([Point3::new(3.0, -1.0, 0.0), Point3::new(4.0, 1.0, 2.0)]).unwrap();
    let run = |mut budget: Budget| {
        let (res, stop) = (doc.resolution(), Stop::new());
        let mut work = planning(
            &body,
            (res, res.xsect().mm()),
            &mut budget,
            &stop,
            Distances::Automatic,
        );
        let out = net_apart(&mut work, wall.id(), &[away], 0.0);
        (out, budget.used())
    };
    let (out, total) = run(Budget::unlimited());
    assert!(matches!(out, Ok(true)), "{out:?}");
    assert!(total > 1, "{total}");
    for limit in 0..total {
        let (out, _) = run(Budget::new(limit));
        assert!(ran_out(&out, limit), "limit {limit} of {total}: {out:?}");
    }
    let (out, used) = run(Budget::new(total));
    assert!(matches!(out, Ok(true)), "{out:?}");
    assert_eq!(used, total);
}

/// Reading a ring in pieces under any limit short of the whole is an exhausted budget, never
/// the one box over the whole ring, which can name a face the pieces clear.
#[test]
fn a_ring_scan_cut_short_is_exhausted_not_one_box() {
    let (s, over) = ring_net(0);
    let mut full = Budget::unlimited();
    let whole = pieces_within(&s, over, &mut full).unwrap().unwrap();
    let total = full.used();
    // One unit a patch, and a piece for each: the feet are had in closed form.
    assert_eq!(total, whole.len() as u64);
    for limit in 0..total {
        let out = pieces_within(&s, over, &mut Budget::new(limit));
        assert!(ran_out(&out, limit), "limit {limit} of {total}: {out:?}");
    }
    let exact = pieces_within(&s, over, &mut Budget::new(total));
    assert_eq!(exact.unwrap().unwrap().len(), whole.len());
}

/// Row `PF6607`: the arc between two ranges on one circle is the same however many turns off
/// zero either is written, and what it went on by is those turns. Two arcs of a circle of
/// radius 10 from 0.2 to 2.9 and from 3.3 to 6.1: 0.4 is open between them.
#[test]
fn an_open_arc_does_not_depend_on_the_turns_its_ranges_are_written_at() {
    use core::f64::consts::TAU;
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let circle = Curve::Circle(Circle::new(at, mm(10.0), Sense::Forward).unwrap());
    let over = |a: f64, b: f64, off: f64| Extent1d::new(a + off, b + off).unwrap();
    for turns in [0.0, 1.0, -1.0, 1.0e3, -1.0e3, 1.0e6, -1.0e6] {
        let off = turns * TAU;
        // what the far parameter itself rounds by, and the turns
        let eps = 1e-13 + 8.0 * f64::EPSILON * (off.abs() + TAU);
        let near = |a: f64, b: f64| assert!((a - b).abs() <= eps, "{turns}: {a} against {b}");
        for (stops, starts, went) in [
            (over(0.2, 2.9, 0.0), over(3.3, 6.1, off), -off),
            (over(0.2, 2.9, off), over(3.3, 6.1, 0.0), off),
        ] {
            let (ivl, on) = arc_between(&circle, &stops, &starts, 1e-5)
                .unwrap()
                .unwrap();
            assert_eq!(ivl.min().to_bits(), stops.max().to_bits(), "{turns}");
            near(ivl.length(), 0.4);
            near(on, went);
        }
    }
    // Taken in the other order the arc is the 3.9 or so left on the other side, `TAU - 5.9`.
    let (a, b) = (over(0.2, 2.9, 0.0), over(3.3, 6.1, 0.0));
    let (ivl, on) = arc_between(&circle, &b, &a, 1e-5).unwrap().unwrap();
    assert_eq!((ivl.min(), on), (6.1, ivl.max() - 0.2));
    assert!((ivl.max() - (0.2 + TAU)).abs() < 1e-14);
    // The pieces of the arc past the seam go back by the same turns, to run on into the edge.
    let mid = ivl.min() + 0.75 * ivl.length();
    assert!((mid - on - (0.2 - 0.25 * ivl.length())).abs() < 1e-14);
    assert!((ivl.max() - on - 0.2).abs() < 1e-14);
    // An arc that starts where it stops is empty, or the whole turn: neither is given, on
    // either side of the written end and however many turns off it is written.
    for turns in [0.0, 1.0, -1.0, 2.0, -3.0, 1.0e3, -1.0e3, 1.0e6, -1.0e6] {
        for stop in [0.1, 0.2, 2.9] {
            let end = stop + turns * TAU;
            for start in [end, end.next_up(), end.next_down()] {
                let stops = over(stop - 1.0, stop, 0.0);
                let starts = over(start, start + 1.0, 0.0);
                assert_eq!(
                    arc_between(&circle, &stops, &starts, 1e-5),
                    Ok(None),
                    "{stop} {turns}"
                );
            }
        }
    }
    // Out where the parameter cannot hold the tolerance there is no arc to give.
    let home = over(0.2, 2.9, 0.0);
    for far in [1.0e17, -1.0e17] {
        let out = over(0.0, 64.0, far);
        assert_eq!(arc_between(&circle, &home, &out, 1e-5), Ok(None), "{far}");
        assert_eq!(arc_between(&circle, &out, &home, 1e-5), Ok(None), "{far}");
        assert!((0.0..TAU).contains(&within(&circle, 0.0, far)), "{far}");
    }
}

/// Row `PF6607`: an open arc is none by its length, not by the speed at an end. The ellipse
/// `(100 cos t, 0.01 sin t)` leaves its tip at speed 0.01, so 1e-5 there is 1e-3 of parameter,
/// but its arc from the tip to `t` is `1e-6 g(1e4 t)`, `g(u) = (u sqrt(1 + u^2) + asinh u) / 2`
/// (`sin t` for `t`, within 1e-6 of itself): 9.29e-6 at 4e-4, 1.014e-5 at 4.2e-4 (its chord
/// 9.77e-6) and 3.36e-5 at 8e-4.
#[test]
fn an_open_arc_at_an_ellipse_tip_is_told_by_its_length() {
    use core::f64::consts::{FRAC_PI_2, PI, TAU};
    const TOL: f64 = 1e-5;
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ellipse = Curve::Ellipse(Ellipse::new(at, mm(100.0), mm(0.01), Sense::Forward).unwrap());
    let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    // the ends of the short arc, and whether it is longer than the tolerance
    let cases = [
        (0.0, 8.0e-4, true),
        (0.0, 4.2e-4, true),
        (0.0, 4.0e-4, false),
        (-8.0e-4, 0.0, true),
        (-4.0e-4, 0.0, false),
        // about the tip the chord is 8e-6, the arc twice 9.29e-6
        (-4.0e-4, 4.0e-4, true),
        (-2.0e-4, 2.0e-4, false),
        (PI, PI + 8.0e-4, true),
        (PI, PI + 4.0e-4, false),
        // the fast quarter, at speed 100
        (FRAC_PI_2, FRAC_PI_2 + 1.1e-7, true),
        (FRAC_PI_2, FRAC_PI_2 + 0.9e-7, false),
    ];
    for turns in [0.0, 1.0, -1.0, 1.0e3, -1.0e3] {
        let off = turns * TAU;
        let eps = 1e-14 + 8.0 * f64::EPSILON * (off.abs() + TAU);
        for (a, b, longer) in cases {
            for (off_a, off_b) in [(0.0, off), (off, 0.0), (off, off)] {
                let (a, b) = (a + off_a, b + off_b);
                let why = format!("{a} to {b}");
                // the short arc, then what is left of the turn beside it
                for (stop, start, long) in [(a, b, false), (b, a, true)] {
                    let (stops, starts) = (over(stop - 1.0, stop), over(start, start + 1.0));
                    let got = arc_between(&ellipse, &stops, &starts, TOL).unwrap();
                    assert_eq!(got.is_some(), longer, "{why}, long {long}");
                    let Some((ivl, on)) = got else { continue };
                    assert_eq!(ivl.min().to_bits(), stop.to_bits(), "{why}");
                    let short = (b - off_b) - (a - off_a);
                    let want = if long { TAU - short } else { short };
                    assert!((ivl.length() - want).abs() <= eps, "{why}, long {long}");
                    assert!((ivl.max() - on - start).abs() <= eps, "{why}");
                }
            }
        }
    }
    // A written full turn stays none, a million turns off too, at the tip and beside it.
    for turns in [0.0, 1.0, -1.0, 1.0e6, -1.0e6] {
        for stop in [0.0, 8.0e-4, 0.2, FRAC_PI_2] {
            let start = stop + turns * TAU;
            let (stops, starts) = (over(stop - 1.0, stop), over(start, start + 1.0));
            let got = arc_between(&ellipse, &stops, &starts, TOL);
            assert_eq!(got, Ok(None), "{stop} {turns}");
        }
    }
}

/// A diagnosis can spend only the part of the heal budget still
/// available, even when a second disconnected round remains to read.
#[test]
fn an_incomplete_chain_diagnosis_shares_the_heal_budget() {
    use scx_planar::{Region, Segment};
    let p = Point2::new;
    let doc = Document::default();
    let profile = Region::new(
        vec![
            Segment::line(p(0., 0.), p(10., 0.)),
            Segment::line(p(10., 0.), p(10., 9.)),
            Segment::arc(p(9., 9.), p(10., 9.), p(9., 10.), Sense::Forward),
            Segment::line(p(9., 10.), p(1., 10.)),
            Segment::arc(p(1., 9.), p(1., 10.), p(0., 9.), Sense::Forward),
            Segment::line(p(0., 9.), p(0., 0.)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let body = scx_make::extrude(
        &profile,
        &upright(),
        scx_make::Span::new(mm(0.), mm(5.)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let gone: BTreeSet<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(Face::id)
        .collect();
    assert_eq!(gone.len(), 2);
    let mut first = PlainCx::new();
    let id = *gone.first().unwrap();
    assert!(matches!(
        crate::blend::identify(&body, id, &mut first.cx(&doc)).unwrap(),
        crate::blend::Recognised::Found(_)
    ));
    let cost = first.charged();
    assert!(cost > 0);
    for left in [0, cost] {
        let mut budget = Budget::new(2 * cost);
        budget.charge(2 * cost - left).unwrap();
        let mut plain = PlainCx::new();
        let result =
            super::incomplete_chain(&body, &gone, &mut budget, &mut plain.cx(&doc)).unwrap();
        assert_eq!(result, None);
        assert_eq!(plain.charged(), left);
        assert_eq!(budget.remaining(), 0);
    }
    // A nonzero remainder can still be too little for the first
    // projection on a rational round. Keep the original refusal.
    let f = body.face(id).unwrap();
    let Surface::Cylinder(c) = f.surface() else {
        unreachable!()
    };
    let net = c.to_nurbs(&f.uv_box().unwrap()).unwrap();
    let mut edit = body.edit();
    edit.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    let rounded = edit.finish(&doc).unwrap().0;
    assert!(matches!(
        crate::blend::identify(&rounded, id, &mut PlainCx::with_budget(1).cx(&doc)),
        Err(LocalError::RailProjectionExhausted(_))
    ));
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let mut budget = Budget::new(1);
    assert_eq!(
        super::incomplete_chain(&rounded, &gone, &mut budget, &mut cx),
        Ok(None)
    );
    cx.stop.set();
    assert_eq!(
        super::incomplete_chain(&rounded, &gone, &mut budget, &mut cx),
        Err(LocalError::Stopped)
    );
}

/// A new arc takes an old edge's end parameter at a vertex that stays ([`super::anchored`]) on
/// the very same circle and within what the vertex states, on the turn it was built in; never
/// from a circle one rounding away, nor where the vertex moves.
#[test]
fn a_new_arc_starts_at_the_old_ones_end_only_within_the_vertex_s_reach() {
    use scx_brep::EdgeShape;
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;
    let doc = Document::default();
    let made = scx_make::cylinder(&upright(), mm(10.0), mm(4.0), &mut PlainCx::new().cx(&doc));
    let body = made.unwrap().body;
    let rim = body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && e.start().point().z == 0.0
        })
        .unwrap();
    let EdgeShape::Curve { curve, .. } = rim.shape().clone() else {
        unreachable!()
    };
    let mut d = body.edit();
    let (v, _) = d.split_edge(rim.id(), 1.0).unwrap();
    // The vertex `off` along the rim from the arcs' end, stating `acc`.
    let with = |off: f64, acc: Option<f64>| {
        let mut d = d.clone();
        let r = d.vertex_mut(v).unwrap();
        r.point = curve.point(1.0 + off / 10.0);
        r.accuracy = acc.map(|a| {
            Arc::new(Recorded {
                acc: Accuracy::new(mm(a)).unwrap(),
                basis: Basis::Stated,
            })
        });
        d.finish(&doc).unwrap().0
    };
    let end = |b: &Brep, plan: &Plan, c: &Curve, t: f64| {
        let far = b.edges().map(|e| e.end().id()).find(|&w| w != v).unwrap();
        let ivl = Extent1d::new(t, t + 1.0).unwrap();
        let got = anchored(b, plan, c, ivl, [v, far]);
        assert_eq!(got.max(), ivl.max(), "the far end is on no such arc there");
        got.min()
    };
    let stays = Plan::default();
    let exact = with(0.0, None);
    let turn = core::f64::consts::TAU;
    assert_eq!(end(&exact, &stays, &curve, 1.0 + 1e-13), 1.0);
    assert_eq!(end(&exact, &stays, &curve, 1.0 + turn + 1e-13), 1.0 + turn);

    // Further along the curve than two zones: another place.
    let t = 1.0 + 3e-6;
    assert_eq!(end(&exact, &stays, &curve, t), t);

    // A circle one rounding wider is another curve.
    let t = 1.0 + 1e-13;
    let wider =
        Curve::Circle(Circle::new(upright(), mm(10.0_f64.next_up()), Sense::Forward).unwrap());
    assert_ne!(wider, curve);
    assert_eq!(end(&exact, &stays, &wider, t), t);

    // The vertex moves, or goes into another.
    let mut moved = Plan::default();
    moved.points.insert(v, exact.vertex(v).unwrap().point());
    assert_eq!(end(&exact, &moved, &curve, t), t);
    let mut merged = Plan::default();
    merged.merges.insert(v, rim.start().id());
    assert_eq!(end(&exact, &merged, &curve, t), t);

    // The old end 1.5 zones off its vertex: the vertex states one zone, or two.
    let t = 1.0 + 1.5e-6;
    assert_eq!(end(&with(1.5e-5, None), &stays, &curve, t), t);
    assert_eq!(end(&with(1.5e-5, Some(2e-5)), &stays, &curve, t), 1.0);
    assert_eq!(end(&with(0.5e-5, None), &stays, &curve, 1.0 + 0.5e-6), 1.0);
}

/// The circle of radius 10 about the origin as an exact closed net clamped at the angle `cut`,
/// over `[0, 1]`: no period, its start and end one point.
fn clamped_circle(cut: f64) -> Curve {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for k in 0..8 {
        let (r, w) = if k % 2 == 0 {
            (10.0, 1.0)
        } else {
            (10.0 / half, half)
        };
        let a = cut + f64::from(k) * core::f64::consts::FRAC_PI_4;
        points.push([r * fmath::cos(a), r * fmath::sin(a), 0.0]);
        weights.push(w);
    }
    points.push(points[0]);
    weights.push(1.0);
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let knots = KnotVector::new(2, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(weights)).unwrap(),
    ))
}

/// A stretch of two fifths of a closed section, from .8 to .2 of a turn, holds the one from .85
/// to .95 and shares nothing with the one from .4 to .6, wherever the section is cut and
/// whichever way it and the edges run. Two that share an end are apart.
#[test]
fn stretches_of_a_closed_section_are_told_apart_by_the_arc_each_runs_over() {
    let doc = Document::default();
    let made = scx_make::cylinder(&upright(), mm(10.0), mm(4.0), &mut PlainCx::new().cx(&doc));
    let body = made.unwrap().body;
    let face = body.faces().next().unwrap().id();
    let res = doc.resolution();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        &body,
        (res, res.xsect().mm()),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    // in turns, from a direction off the axes
    let angle = |t: f64| 0.3 + t * core::f64::consts::TAU;
    let on = |t: f64| {
        let a = angle(t);
        Point3::new(10.0 * fmath::cos(a), 10.0 * fmath::sin(a), 0.0)
    };
    let circle = Curve::Circle(Circle::new(upright(), mm(10.0), Sense::Forward).unwrap());
    let mut sections = vec![circle];
    // the cut in the long stretch, in the one inside it, in the one across, and in none
    sections.extend([0.0, 0.9, 0.5, 0.3].map(|t| clamped_circle(angle(t))));
    let (long, inside, across, next) = ([0.8, 1.2], [0.85, 0.95], [0.4, 0.6], [0.2, 0.3]);
    for c in sections.iter().flat_map(|c| [c.clone(), c.reversed()]) {
        for turned in [false, true] {
            let mut stretch = |[a, b]: [f64; 2]| {
                let (from, to) = if turned {
                    (on(b), on(a))
                } else {
                    (on(a), on(b))
                };
                let middle = on(0.5 * (a + b));
                let (run, against) = nearest_run(&mut work, &c, from, to, &[middle])
                    .unwrap()
                    .unwrap();
                let edge = run.build(&mut work).unwrap().unwrap();
                assert!(edge.0.point(edge.1.mid()).distance(middle) < 1.0);
                let ends = if against { [to, from] } else { [from, to] };
                Stretch::of(&mut work, face, &c, ends).unwrap()
            };
            let [l, i, a, n] = [long, inside, across, next].map(&mut stretch);
            for (s, o, want) in [(&l, &i, false), (&l, &a, true), (&l, &n, true)] {
                assert_eq!(s.clear_of(o), want, "{c:?} {turned}");
                assert_eq!(o.clear_of(s), want, "{c:?} {turned}");
            }
        }
    }
}

#[test]
fn cap_separation_is_strict_through_contact_and_respects_the_band() {
    let cap = Frame::new(Point3::new(0., 0., 8.), Vec3::Z, Vec3::X).unwrap();
    let apart = |height, tol| {
        let other = Frame::new(Point3::new(0., 0., height), -Vec3::Z, Vec3::X).unwrap();
        super::cap_misses_plane(&Frame::WORLD, 10., &cap, false, &other, tol).is_some()
    };
    // The cap is the ball's part from 8 up to 10: a plane in it or on its base meets it, one
    // below it or past the ball does not, by twice the band.
    assert!(!apart(9., 0.));
    assert!(!apart(8., 0.));
    assert!(apart(7.999, 1e-6));
    assert!(!apart(7.999_999, 1e-6));
    assert!(apart(12., 0.));
    assert!(apart(10.001, 1e-6));
    assert!(!apart(10.000_001, 1e-6));
    let contact = Frame::new(Point3::new(6., 0., 0.), Vec3::X, Vec3::Y).unwrap();
    assert!(super::cap_misses_plane(&Frame::WORLD, 10., &cap, false, &contact, 0.).is_none());
    // Intersecting perpendicular cuts cannot separate on the diagonal.
    let crossing = Frame::new(Point3::new(5., 0., 0.), Vec3::X, Vec3::Y).unwrap();
    assert!(super::cap_misses_plane(&Frame::WORLD, 10., &cap, false, &crossing, 1e-6).is_none());
}

#[test]
fn cap_clearance_uses_the_plane_spanned_by_the_recorded_axes() {
    let h = 707_106_781_186.547_6;
    let cap = Frame::from_axes(Point3::new(0., 0., h), Vec3::X, Vec3::Z).unwrap();
    let apart = |skew| {
        let plane =
            Frame::from_axes(Point3::new(h, 0., 0.), Vec3::new(skew, 0., 1.), Vec3::X).unwrap();
        super::cap_misses_plane(&Frame::WORLD, 1e12, &cap, false, &plane, 2e-5).is_some()
    };
    assert!(apart(0.));
    assert!(!apart(-1.5e-15));
}

/// Sound for every frame a record may hold: the axes lean and stretch by up to the eight
/// roundings `Frame::from_axes` takes, the ball is up to 1e15, the planes' origins lie far
/// along them, and the two planes' line runs just inside, on and just outside the ball. The
/// truth is that line's distance from the centre, by exact arithmetic on the stored spans.
#[test]
fn cap_separation_never_passes_a_plane_that_crosses_the_cap() {
    use scx_num::expansion::Expansion;
    let of = Expansion::of;
    let span = |f: &Frame| {
        let (x, y) = (*f.x(), *f.y());
        let minor = |a, b, c, d| of(a).mul(&of(d)).sub(&of(b).mul(&of(c)));
        [
            minor(x.y, x.z, y.y, y.z),
            minor(x.z, x.x, y.z, y.x),
            minor(x.x, x.y, y.x, y.y),
        ]
    };
    let dot = |a: &[Expansion; 3], b: &[Expansion; 3]| {
        let mut out = of(0.0);
        for (a, b) in a.iter().zip(b) {
            out = out.add(&a.mul(b));
        }
        out
    };
    let place = |f: &Frame| f.origin().to_vec().to_array().map(of);
    // The line is nearer the centre than `radius`.
    let crosses = |p: &Frame, q: &Frame, radius: f64| {
        let (n, m) = (span(p), span(q));
        let (h, k) = (dot(&n, &place(p)), dot(&m, &place(q)));
        let (nn, mm, nm) = (dot(&n, &n), dot(&m, &m), dot(&n, &m));
        let near = h.mul(&h).mul(&mm).add(&k.mul(&k).mul(&nn));
        let near = near.sub(&h.mul(&k).mul(&nm).mul(&of(2.0)));
        let sine = nn.mul(&mm).sub(&nm.mul(&nm));
        near.sub(&of(radius).mul(&of(radius)).mul(&sine)).sign() < 0
    };
    let lean = 7.0 * f64::EPSILON;
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let (mut crossed, mut passed) = (0, 0);
    for radius in [0.25, 10.0, 1e6, 1e9, 1e12, 1e15] {
        for past in [
            -1e-3, -1e-9, -1e-12, -1e-14, -1e-15, -3e-16, 0.0, 3e-16, 1e-15, 1e-14, 1e-12, 1e-9,
            1e-3,
        ] {
            let d = radius * half * (1.0 + past);
            for (a, b) in [-lean, 0.0, lean]
                .into_iter()
                .flat_map(|a| [-lean, 0.0, lean].map(|b| (a, b)))
            {
                for (slide, long) in [(0.0, 1.0), (1e3, 1.0), (-1e3, 1.0), (0.0, 1.0 + lean / 2.0)]
                {
                    let (x, z) = (Vec3::new(1.0, 0.0, a), Vec3::Z * long);
                    let o = Point3::ORIGIN + Vec3::Z * d + x * (slide * radius);
                    let p = Frame::from_axes(o, x, z).unwrap();
                    let (x, z) = (Vec3::new(b, 0.0, 1.0), Vec3::X * long);
                    let o = Point3::ORIGIN + Vec3::X * d + x * (slide * radius);
                    let q = Frame::from_axes(o, x, z).unwrap();
                    let apart = super::cap_misses_plane(&Frame::WORLD, radius, &p, false, &q, 2e-5)
                        .is_some();
                    let meets = crosses(&p, &q, radius);
                    assert!(!(apart && meets), "{radius} {past} {a} {b} {slide} {long}");
                    crossed += usize::from(meets);
                    passed += usize::from(apart);
                    if past == 1e-3 && radius > 1.0 {
                        assert!(apart, "clear of it: {radius} {a} {b} {slide} {long}");
                    }
                }
            }
        }
    }
    assert!(crossed > 1000 && passed > 180, "{crossed} {passed}");
}

/// Two flats 0.04 clear of each other on a ball, off its seam, are apart, but not where the rim of the one
/// deleted states 0.05: its cap may start that much lower.
#[test]
fn a_cap_starts_as_low_as_its_rim_states() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;
    let doc = Document::default();
    let mut body = scx_make::sphere(&Frame::WORLD, mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    for corner in [
        Point3::new(-20.0, -20.0, 8.0),
        Point3::new(-46.2, -20.0, -20.0),
    ] {
        let at = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
        let tool = scx_make::block(&at, [mm(40.0); 3], &mut PlainCx::new().cx(&doc)).unwrap();
        let cut = boolean(
            &body,
            &tool.body,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        );
        body = cut.unwrap().body;
    }
    let flat = |b: &Brep, n: Vec3| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n).abs() > 0.99))
            .unwrap()
            .id()
    };
    let (top, side) = (flat(&body, Vec3::Z), flat(&body, Vec3::X));
    assert!(super::apart_on_ball(&body, &[top], side, 1e-5).is_some());
    assert!(super::apart_on_ball(&body, &[side], top, 1e-5).is_some());
    let rim = body.face(top).unwrap().uses().next().unwrap().edge().id();
    let mut d = body.edit();
    d.edge_mut(rim).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(mm(0.05)).unwrap(),
        basis: Basis::Stated,
    }));
    let stated = d.finish(&doc).unwrap().0;
    assert!(super::apart_on_ball(&stated, &[top], side, 1e-5).is_none());
    assert!(super::apart_on_ball(&stated, &[side], top, 1e-5).is_none());
}

/// A net of degree one both ways that peaks at its middle point, a pyramid 2 x 2 x 1: no
/// segment of it runs straight from rim to rim, and its rim's box, flat, does not hold it. The
/// box of a face on it does.
#[test]
fn a_degree_one_net_that_bends_inside_is_not_bounded_by_its_rim() {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let points = (0..9)
        .map(|k| {
            [
                f64::from(k / 3),
                f64::from(k % 3),
                f64::from(u8::from(k == 4)),
            ]
        })
        .collect();
    let points = Net::new(3, 3, points).unwrap();
    let net = NurbsSurface::new(kv.clone(), kv, points, None).unwrap();
    assert!(!super::ruled(&Surface::Nurbs(Arc::new(net.clone()))));
    let sheet = scx_make::nurbs_sheet(net, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body;
    let face = sheet.faces().next().unwrap().id();
    let b = super::gap_box(&sheet, Held::WORLD, face).unwrap();
    assert!(b.z_max() >= 1.0, "{b:?}");
    for z in [Vec3::new(1.0, 2.0, 3.0), Vec3::new(0.3, -0.2, 1.0)] {
        let z = *z.normalized().unwrap();
        let x = *z.cross(Vec3::X).normalized().unwrap();
        let held = Held::along([x, z.cross(x), z]);
        let b = super::gap_box(&sheet, held, face).unwrap();
        let peak = Point3::new(1.0, 1.0, 1.0);
        assert!(held.contains(&b, peak, 0.0), "{z:?}: {b:?}");
    }
}

/// A pcurve that runs on past its net's last knot is held where it goes, on the continuation: the
/// box over its loop is not cut off at the knot.
#[test]
fn a_loop_past_its_nets_last_knot_is_covered_to_where_it_runs() {
    let (s, over) = ring_net(0);
    let end = over.y_max();
    let on = 0.02 * over.y_length();
    // out over the end and back, its middle control twice as far as the curve goes
    let mid = over.x_min() + 0.3 * over.x_length();
    let bow = |to: f64| [[mid, end - on], [mid + 0.05, to], [mid + 0.1, end - on]];
    let boxed = |points: &[[f64; 2]]| {
        let c = bezier2(points);
        let ivl = Extent1d::new(0.0, 1.0).unwrap();
        super::pcurve_box(&c, ivl, &s).unwrap()
    };
    let past = boxed(&bow(end + 3.0 * on));
    assert!(past.y_max() >= end + on && past.y_max() <= end + 2.0 * on + 1e-9);
    // a curve that turns just short of the end, its control past it, is not taken over it
    let short = boxed(&bow(end + 0.9 * on));
    assert!(short.y_max() >= end - 0.05 * on - 1e-12);
    assert!(short.y_max() <= end + super::ROOT_EPSILON * over.y_length());

    let body = turned_block(0.0);
    let mut lp = body.faces().next().unwrap().record().loops[0].clone();
    lp.uses.truncate(1);
    lp.uses[0].geom = UseGeom::Pcurve {
        curve: bezier2(&bow(end + 3.0 * on)),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    let cover = super::loop_cover(&body, Held::WORLD, &s, &lp).unwrap();
    let out = s.point(Point2::new(mid + 0.05, end + on));
    let last = s.point(Point2::new(mid + 0.05, end));
    assert!(out.distance(last) > 1e-3);
    assert!(cover.contains_point(out, 0.0), "{out:?} {cover:?}");
}

/// A rim that comes near a ball's pole, its control polygon far past it: the box keeps to the
/// ball's range within the root of the rounding, and the ball over it has one.
#[test]
fn a_loose_rim_near_a_pole_is_covered_within_the_balls_range() {
    let ball = Surface::Sphere(Sphere::new(upright(), mm(10.0), Sense::Forward).unwrap());
    let ivl = Extent1d::new(0.0, 1.0).unwrap();
    let c = bezier2(&[[0.1, 0.1], [0.3, 1.85], [0.5, 0.1]]);
    let top = c.point(0.5).y;
    // the latitude runs from 0 to 1
    assert!(top < 1.0 && top > 0.97 && c.enclose_over(0.0, 1.0).y.hi > 1.8);
    let uv = super::pcurve_box(&c, ivl, &ball).unwrap();
    assert!(uv.y_max() >= top && uv.y_max() <= 1.0 + super::ROOT_EPSILON);
    assert!(ball.box_over(uv).is_some());
}

/// The polynomial curve over 0 to 1 with these control points in uv.
fn bezier2(points: &[[f64; 2]]) -> Curve2 {
    let p = points.len() - 1;
    let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    let knots = KnotVector::new(p, knots).unwrap();
    Curve2::Nurbs(Arc::new(
        NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
    ))
}

/// The angle, less than a half turn, between the ends of each piece `s` turns through about `z`
/// over `breaks`.
fn pieces_about_z(s: &Surface, turn: ParamAxis, across: f64, breaks: &[f64]) -> Vec<f64> {
    let at = |t: f64| {
        let p = s.point(match turn {
            ParamAxis::U => Point2::new(t, across),
            ParamAxis::V => Point2::new(across, t),
        });
        Vec3::new(p.x, p.y, 0.0)
    };
    let angle = |a: f64, b: f64| {
        let (p, q) = (at(a), at(b));
        fmath::atan2(p.cross(q).length(), p.dot(q))
    };
    let pairs = breaks.iter().zip(breaks.iter().skip(1));
    pairs.map(|(a, b)| angle(*a, *b)).collect()
}

/// A net of part of a turn is continued past each end by half the rest of the turn, or up to an
/// end piece of 170 degrees where that is less; a whole turn is not, and a flat net does not turn.
#[test]
fn a_net_s_turn_is_continued_neither_over_itself_nor_past_a_half_turn() {
    use core::f64::consts::TAU;
    let wall = Surface::Cylinder(Cylinder::new(upright(), mm(5.0), Sense::Forward).unwrap());
    // whole quarters, a piece each: the 170 degrees halved between the ends of the one piece, an
    // end piece's own 80, half the rest of the turn, and none
    for (quarters, want) in [(1.0, 40.0_f64), (2.0, 80.0), (3.0, 45.0), (4.0, 0.0)] {
        // `u` is a length along the wall
        let over = Extent2d::from_bounds(0.0, 0.0, 0.25 * quarters * TAU * 5.0, 20.0).unwrap();
        let net = wall.to_nurbs(&over).unwrap();
        let s = Surface::Nurbs(Arc::new(net.clone()));
        let (axis, to) = super::turn_ends(&s, &net, 1.0e3).unwrap();
        assert_eq!(axis, ParamAxis::U);
        let d = net.domain();
        if want == 0.0 {
            assert_eq!(to, d.x_interval());
            continue;
        }
        let want = want.to_radians();
        let grown = scx_surface::extend(&s, Extent2d::from_intervals(to, d.y_interval()));
        let grown = grown.unwrap().surface;
        for ends in [[to.min(), d.min().x], [d.max().x, to.max()]] {
            let by = pieces_about_z(&grown, axis, 0.0, &ends)[0];
            assert!(
                by <= want && by > want - 1e-6,
                "{quarters}: {by} for {want}"
            );
        }
        // asked for less than there is room for, it takes that
        let (_, to) = super::turn_ends(&s, &net, 0.01).unwrap();
        let by = 0.01 * d.x_interval().length();
        assert!((d.min().x - to.min() - by).abs() < 1e-12);
        assert!((to.max() - d.max().x - by).abs() < 1e-12);
    }
    let flat = Surface::Plane(Plane::new(upright()));
    let flat = flat.to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 4.0, 3.0).unwrap());
    let flat = flat.unwrap();
    assert!(super::turn_ends(&Surface::Nurbs(Arc::new(flat.clone())), &flat, 2.0).is_none());
}

/// Three quarters of a turn from `a`, a quarter every `step`, height 10 along the other
/// parameter; `swapped`, turning along `v`.
fn three_quarters(a: f64, step: f64, swapped: bool) -> NurbsSurface<3> {
    let k = |i: f64| a + i * step;
    let u = [0., 0., 0., 1., 1., 2., 2., 3., 3., 3.].map(k).to_vec();
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let around = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
    ];
    let points = around
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 10.0]]);
    let weights = (0..7).flat_map(|i| [if i % 2 == 0 { 1.0 } else { h }; 2]);
    let net = NurbsSurface::new(
        KnotVector::new(2, u).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(7, 2, points.collect()).unwrap(),
        Some(Net::new(7, 2, weights.collect()).unwrap()),
    )
    .unwrap();
    if swapped { net.swapped() } else { net }
}

/// Parameters so far from zero (2^52 and a million) that they stand 1 apart: the end of the room, 2.83 past the
/// net's, is no parameter and the nearest one, 3, is past it, so both ends would run over each
/// other. The ends taken are parameters inside the room, whatever the scale, on either axis;
/// where none stands inside it the net keeps its range.
#[test]
fn a_turn_is_continued_to_parameters_inside_its_room() {
    use core::f64::consts::TAU;
    let far = 4_503_599_627_370_496.0 + 1.0e6;
    let cases = [
        (0.0, 1.0),
        (far, 1.0),
        (far, 2.0),
        (far, 4.0),
        (far, 32.0),
        (far, 128.0),
        (-far, 4.0),
    ];
    for (a, step) in cases {
        for swapped in [false, true] {
            let net = three_quarters(a, step, swapped);
            let s = Surface::Nurbs(Arc::new(net.clone()));
            let (axis, to) = super::turn_ends(&s, &net, 2.0).unwrap();
            assert_eq!(axis, if swapped { ParamAxis::V } else { ParamAxis::U });
            let (own, across) = (net.domain().x_interval(), net.domain().y_interval());
            let (own, across) = if swapped {
                (across, own)
            } else {
                (own, across)
            };
            let over = if swapped {
                Extent2d::from_intervals(across, to)
            } else {
                Extent2d::from_intervals(to, across)
            };
            let grown = scx_surface::extend(&s, over).unwrap().surface;
            let breaks = [to.min(), a + step, a + 2.0 * step, to.max()];
            let turned: f64 = pieces_about_z(&grown, axis, 0.5, &breaks).iter().sum();
            assert!(turned <= TAU, "{a} {step} {swapped}: {turned}");
            assert!(to.min() <= own.min() && to.max() >= own.max());
            if step >= 4.0 || a == 0.0 {
                assert!(turned > 0.76 * TAU, "{a} {step} {swapped}: {turned}");
            }
            if a == far && step == 4.0 {
                assert_eq!([own.min() - to.min(), to.max() - own.max()], [2.0; 2]);
            }
        }
    }
}

/// A net keeps the part of its continuation its uses reach, on all four sides at once: a
/// millionth of its range past one end, a good part of it past the others. A side run past by
/// less than the parameter allowance is left where it is.
#[test]
fn a_continued_net_keeps_what_its_uses_reach_on_every_side() {
    let net = three_quarters(0.0, 1.0, false);
    let own = Surface::Nurbs(Arc::new(net));
    let along = |a: Point2, b: Point2| {
        let line = scx_curve::Line2::through(a, b).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        LoopRecord::new(vec![EdgeUse::new(
            EdgeId::from_raw(0),
            Sense::Forward,
            geom,
        )])
    };
    let kept = |a: [f64; 2], b: [f64; 2]| {
        let uses = [along(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))];
        let kept = super::continued_to_uses(&uses, &own, &mut Budget::unlimited())
            .unwrap()
            .unwrap();
        let Surface::Nurbs(n) = &kept else { panic!() };
        // the same points where the net already was
        for uv in [[0.0, 0.0], [1.3, 0.4], [3.0, 1.0]] {
            let uv = Point2::new(uv[0], uv[1]);
            assert!(kept.point(uv).distance(own.point(uv)) < 1e-13);
        }
        let d = n.domain();
        [d.min().x, d.min().y, d.max().x, d.max().y]
    };
    let near = |got: [f64; 4], want: [f64; 4]| {
        assert!(
            got.iter().zip(want).all(|(g, w)| (g - w).abs() < 1e-12),
            "{got:?}"
        );
    };
    near(
        kept([-3e-6, -0.2], [3.2, 1.0 + 1e-6]),
        [-3e-6, -0.2, 3.2, 1.0 + 1e-6],
    );
    assert_eq!(
        kept([-1e-10, 0.0], [3.0 + 1e-10, 1.0]),
        [0.0, 0.0, 3.0, 1.0]
    );
}

/// A strip of a net's continuation the check would take for a pole goes on until it takes it for none, and no
/// further: measured on the strip itself, not by the net's length over its range. In a net of 1 mm over the
/// first millionth of its range and 1 mm over the rest, a use 1e-7 past the first end asks for 0.1 mm and
/// gets that; past the last one the same asks for 1e-7 mm, and gets some millionths of a millimetre. So too
/// with a weight of 4 at one end, and on either axis.
#[test]
fn a_sliver_of_a_continued_net_grows_by_its_own_width() {
    for swapped in [false, true] {
        for weights in [None, Some([1.0, 1.0, 4.0]), Some([4.0, 1.0, 1.0])] {
            let along = KnotVector::new(1, vec![0.0, 0.0, 1e-6, 1.0, 1.0]).unwrap();
            let across = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
            let at = |i: usize, j: usize| [[0.0, 1.0, 2.0][i], [0.0, 2.5, 5.0][j], 0.0];
            let mut points = Vec::new();
            let mut of = Vec::new();
            let w = weights.unwrap_or([1.0; 3]);
            let (rows, cols) = (3, 3);
            for a in 0..rows {
                for b in 0..cols {
                    let (i, j) = if swapped { (b, a) } else { (a, b) };
                    points.push(at(i, j));
                    of.push(w[i]);
                }
            }
            let (u, v) = if swapped {
                (across, along)
            } else {
                (along, across)
            };
            let net = Net::new(rows, cols, points).unwrap();
            let of = weights.map(|_| Net::new(rows, cols, of).unwrap());
            let n = NurbsSurface::new(u, v, net, of).unwrap();
            let own = Surface::Nurbs(Arc::new(n));
            let uv = |t: f64, s: f64| {
                if swapped {
                    Point2::new(s, t)
                } else {
                    Point2::new(t, s)
                }
            };
            for (from, to, end, least, most) in [
                (-1e-7, 1.0, 0.0, 0.02, 0.5),
                (0.0, 1.0 + 1e-7, 1.0, 1e-6, 2e-5),
            ] {
                let line = scx_curve::Line2::through(uv(from, 0.5), uv(to, 0.5)).unwrap();
                let geom = UseGeom::Pcurve {
                    curve: Curve2::Line(line),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let used = EdgeUse::new(EdgeId::from_raw(0), Sense::Forward, geom);
                let uses = [LoopRecord::new(vec![used])];
                let kept = super::continued_to_uses(&uses, &own, &mut Budget::unlimited());
                let Some(Surface::Nurbs(k)) = kept.unwrap() else {
                    panic!()
                };
                assert!(scx_surface::internal_pole_of(&k).is_none());
                let d = k.domain();
                let far = match (swapped, end > 0.5) {
                    (false, false) => d.min().x,
                    (false, true) => d.max().x,
                    (true, false) => d.min().y,
                    (true, true) => d.max().y,
                };
                let grew = Surface::Nurbs(k)
                    .point(uv(far, 0.5))
                    .distance(own.point(uv(end, 0.5)));
                assert!(
                    grew >= least && grew <= most,
                    "{swapped} {weights:?} at {end}: {grew}"
                );
            }
        }
    }
}

/// A wall up `z` from 0 to 10 over the circle of radius 2 about `(5, 0)`, a net that repeats
/// every 1 in `u`, whose cut stands at the angle `cut` (radians) round the circle.
fn closed_wall(cut: f64) -> NurbsSurface<3> {
    let knots = |t: &[f64], p| KnotVector::new(p, t.to_vec()).unwrap();
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for k in 0..9 {
        let a = cut + f64::from(k % 8) * std::f64::consts::FRAC_PI_4;
        let (r, w) = if k % 2 == 0 { (2.0, 1.0) } else { (2.0 / h, h) };
        for z in [0.0, 10.0] {
            points.push([5.0 + r * fmath::cos(a), r * fmath::sin(a), z]);
            weights.push(w);
        }
    }
    let u = [
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsSurface::new(
        knots(&u, 2),
        knots(&[0.0, 0.0, 1.0, 1.0], 1),
        Net::new(9, 2, points).unwrap(),
        Some(Net::new(9, 2, weights).unwrap()),
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap()
}

/// A trim that runs over the cut of a closed net has its nearest part past the cut: a hole
/// that touches the wall there, or clears it by less than the tolerance, is never shown clear,
/// wherever the net is cut (1253W on row PF7689: the box cut to the domain dropped that part).
#[test]
fn a_trim_over_the_cut_of_a_closed_wall_is_read_past_it() {
    let clear = |net: &NurbsSurface<3>, trim: [f64; 2], r: f64, from: f64| {
        let over = Extent2d::from_bounds(trim[0], 0.0, trim[1], 1.0).unwrap();
        let tube = Tube {
            at: Frame::new(Point3::new(0.0, 0.0, from), Vec3::Z, Vec3::X).unwrap(),
            radius: r,
            t0: -1.0 - from,
            t1: 11.0 - from,
        };
        let reach = Ivl::from(r) + Ivl::from(1e-6);
        net_keeps_off(net, over, &tube, reach, 1e-6, &mut || Ok(())).unwrap()
    };
    // The same part of the wall, three quarters of a turn about the point (3, 0) nearest the
    // axis: over the cut at (7, 0), and clear of a cut a quarter turn before it.
    let pi = std::f64::consts::PI;
    let over_cut = (closed_wall(0.0), [0.875, 1.625]);
    let beside = (closed_wall(1.5 * pi), [0.125, 0.875]);
    for (net, trim) in [&over_cut, &beside] {
        for from in [0.0, 3e4] {
            for r in [3.0 - 5e-7, 3.0, 3.001] {
                assert!(!clear(net, *trim, r, from), "{trim:?}, r {r}, from {from}");
            }
            assert!(clear(net, *trim, 2.9, from), "{trim:?}, from {from}");
        }
    }
    // Far from the axis and clear of the cut, the trim alone is read; up to the cut or past
    // it, the whole turn.
    let net = &over_cut.0;
    assert!(clear(net, [0.8, 0.95], 3.2, 0.0));
    assert!(!clear(net, [0.8, 1.0], 3.2, 0.0));
    assert!(!clear(net, [0.8, 1.05], 3.2, 0.0));
    // A trim past the end of a net that does not repeat is not read at all.
    let open = net.clone().opened([true, false]);
    assert!(clear(&open, [0.8, 1.0], 3.2, 0.0));
    assert!(!clear(&open, [0.8, 1.05], 2.0, 0.0));
}

/// A face whose loop runs over its closed net's cut by less than the uv box's allowance there is
/// read past the cut (1264P on row PF7689). The net's knots run from -2^34 to about 0.1, where the
/// allowance is 0.017 and the first knot and the period fall 2^-22 short of the last knot, by the
/// period's rounding. The uv box ends at the last knot, and the loop 1/128 past it, where the polygon's
/// first side has come from (4, 0) to 3.875 from the hole's axis, all of its last side 4 or more. Both
/// sides run at one speed, so the trim's edges are lines.
#[test]
fn a_face_a_little_over_a_far_nets_cut_is_read_past_it() {
    let first = -17_179_869_184.0; // -2^34
    // 0.1 to a 2^-18, the spacing of numbers at the first knot, and 2^-22 more.
    let last = 26_215.0 / 262_144.0 + 1.0 / 4_194_304.0;
    let round = [
        [4.0, 0.0],
        [2.0, 0.0],
        [2.0, -8.0],
        [8.0, -8.0],
        [8.0, 0.0],
        [4.0, 0.0],
    ];
    let points = round
        .iter()
        .flat_map(|p| [0.0, 10.0].map(|z| [p[0], p[1], z]))
        .collect();
    let u = [
        first,
        first,
        first + 0.125,
        -3.0,
        -2.0,
        last - 0.25,
        last,
        last,
    ];
    let net = NurbsSurface::new(
        KnotVector::new(1, u.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(6, 2, points).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    let rounded = first + net.period(ParamAxis::U).unwrap();
    assert!(rounded < last);

    let tol = Document::default().resolution().xsect().mm();
    let clear = |end: f64, r: f64| wall_clear(&net, ParamAxis::U, [-0.1, end], r, tol);
    let past = last + 1.0 / 128.0;
    let (boxed, off) = clear(past, 3.95);
    assert_eq!(boxed, last, "the uv box is cut at the last knot");
    assert!(!off);
    // Short of the cut only the last side is read; up to it, or between its two places, the
    // whole turn.
    assert!(clear(0.05, 3.95).1);
    for end in [rounded, 0.5 * (rounded + last), last] {
        assert!(!clear(end, 3.95).1, "{end}");
    }
    assert!(clear(past, 1.9).1);
}

/// A body with a face laid on `net`: a block's side, laid over `far..=near` along `axis` (`near` the end
/// nearer the z axis) and a quarter to three quarters the other way. The net stands in the plane y = 0,
/// its other direction straight up, ten high.
fn laid_on(net: &NurbsSurface<3>, axis: ParamAxis, [far, near]: [f64; 2]) -> (Brep, FaceId) {
    let doc = Document::default();
    let order = |along: f64, up: f64| match axis {
        ParamAxis::U => [along, up],
        ParamAxis::V => [up, along],
    };
    let wall = Surface::Nurbs(Arc::new(net.clone()));
    let [fx, nx] = [far, near].map(|t| wall.point(Point2::from_array(order(t, 0.25))).x);
    // The net's normal, out of the block, is +y led along u and -y along v.
    let behind = match axis {
        ParamAxis::U => -1.0,
        ParamAxis::V => 0.0,
    };
    let frame = Frame::new(Point3::new(nx, behind, 2.5), Vec3::Z, Vec3::X).unwrap();
    let size = [mm(fx - nx), mm(1.0), mm(5.0)];
    let made = scx_make::block(&frame, size, &mut PlainCx::new().cx(&doc)).unwrap();
    let body = made.body;
    let on_line = |f: &Face<'_, Finished>| f.uses().all(|u| u.start().point().y.abs() < 1e-9);
    let side = body.faces().find(on_line).unwrap();
    let id = side.id();
    let laid: Vec<UseGeom> = side
        .uses()
        .map(|u| {
            let e = u.edge();
            let [p, q] = [e.start(), e.end()].map(|v| {
                let x = v.point();
                let along = if x.x - nx < fx - x.x { near } else { far };
                order(along, x.z / 10.0)
            });
            let EdgeShape::Curve { interval: ivl, .. } = e.shape() else {
                panic!("a block's edges are lines")
            };
            let (a, b) = (ivl.min(), ivl.max());
            let knots = KnotVector::new(1, vec![a, a, b, b]).unwrap();
            let c = NurbsCurve::new(knots, vec![p, q], None).unwrap();
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(Arc::new(c)),
                interval: *ivl,
            }
        })
        .collect();
    let mut d = body.into_draft();
    let f = d.face_mut(id).unwrap();
    f.surface = wall;
    for (u, geom) in f.loops[0].uses.iter_mut().zip(laid) {
        u.geom = geom;
    }
    (
        d.finish_unoriented(&doc).map_err(|u| u.cause).unwrap().0,
        id,
    )
}

/// The largest parameter along `axis` of the uv box of a face laid on `net` ([`laid_on`]), and whether
/// the net is shown clear of a bore of radius `r` about the z axis there by more than `clear`.
fn wall_clear(
    net: &NurbsSurface<3>,
    axis: ParamAxis,
    along: [f64; 2],
    r: f64,
    clear: f64,
) -> (f64, bool) {
    let doc = Document::default();
    let (body, id) = laid_on(net, axis, along);
    let face = body.face(id).unwrap();
    let about = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let hole = scx_make::cylinder(&about, mm(r), mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let faces: Vec<_> = hole
        .faces()
        .map(|f| (f, Held::WORLD.corners_over(&f.bounding_box().unwrap())))
        .collect();
    let (res, stop) = (doc.resolution(), Stop::new());
    let mut budget = Budget::unlimited();
    let at = (res, res.xsect().mm());
    let mut work = planning(&body, at, &mut budget, &stop, Distances::Automatic);
    let most = face.uv_box().unwrap().max();
    let boxed = match axis {
        ParamAxis::U => most.x,
        ParamAxis::V => most.y,
    };
    let off = super::net_off_tube(&mut work, face, net, &faces, clear).unwrap();
    (boxed, off)
}

/// A wall on an open net that runs on a little past the net's end is not shown clear (1280S on row
/// PF7689). The wall leans to the bore as it goes: 2e-6 clear at the net's end, and 6e-6 short of
/// clear where the face ends, 8e-6 past it. The uv box is cut to the net, and shows only the first.
#[test]
fn a_wall_run_past_its_nets_open_end_is_not_shown_clear() {
    let r = 5.0;
    let tol = Document::default().resolution().xsect().mm();
    let least = r + tol;
    for axis in [ParamAxis::U, ParamAxis::V] {
        let at = |along: f64, up: f64| [least + 2e-6 + (1.0 - along), 0.0, 10.0 * up];
        let points = match axis {
            ParamAxis::U => vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)],
            ParamAxis::V => vec![at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0), at(1.0, 1.0)],
        };
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 2, points).unwrap();
        let net = NurbsSurface::new(line(), line(), net, None).unwrap();
        // The block's faces carry no error of their own; up to the end the wall is clear, and past it
        // by a rounding, as a loop written on the end may be.
        for near in [0.95, 1.0, 1.0 + 2.0 * f64::EPSILON] {
            let clear = |by: f64| wall_clear(&net, axis, [0.9, near], r, by).1;
            assert!(clear(tol), "{axis:?} {near}");
            // the clearance asked is the caller's, not the operation's tolerance (1313C)
            assert!(
                !clear(tol + 4e-6 + (1.0 - near).max(0.0)),
                "{axis:?} {near}"
            );
        }
        let (boxed, off) = wall_clear(&net, axis, [0.9, 1.0 + 8e-6], r, tol);
        assert_eq!(boxed, 1.0, "{axis:?}: the uv box is cut to the net");
        assert!(!off, "{axis:?}");
    }
}

/// What the face laid on `net` ([`laid_on`]) is read as, a plane: how far it may stand off it and
/// whether it folds nowhere over it ([`read_as`]), and [`off_rim`]'s bound.
fn read_flat(
    net: &NurbsSurface<3>,
    axis: ParamAxis,
    along: [f64; 2],
) -> (Option<(f64, bool)>, Option<f64>) {
    let (body, id) = laid_on(net, axis, along);
    let face = body.face(id).unwrap();
    let (res, stop) = (Document::default().resolution(), Stop::new());
    let mut budget = Budget::unlimited();
    let at = (res, res.xsect().mm());
    let mut work = planning(&body, at, &mut budget, &stop, Distances::Automatic);
    let read = read_as(&mut work, face, net, RecognizeKinds::Plane).unwrap();
    let rim = off_rim(&mut work, face, net).unwrap();
    (read.map(|r| (r.off, r.sided)), rim)
}

/// A net's face is read as a plane only where all of it is on one (row PF9445). The wall is closed and
/// cut far from zero, flat up to the cut and 8e-6 off that plane where the face ends, past the cut by
/// less than the uv box's allowance: the uv box ends at the last knot and shows only the flat side.
#[test]
fn a_face_over_a_far_nets_cut_is_read_as_a_plane_with_its_strip() {
    let first = -17_179_869_184.0; // -2^34
    let last = 26_215.0 / 262_144.0 + 1.0 / 4_194_304.0;
    let round = [
        [4.0, 0.0],
        [2.0, -1.28e-4],
        [2.0, -8.0],
        [8.0, -8.0],
        [8.0, 0.0],
        [4.0, 0.0],
    ];
    let points = round
        .iter()
        .flat_map(|p| [0.0, 10.0].map(|z| [p[0], p[1], z]))
        .collect();
    let u = [
        first,
        first,
        first + 0.125,
        -3.0,
        -2.0,
        last - 0.25,
        last,
        last,
    ];
    let net = NurbsSurface::new(
        KnotVector::new(1, u.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(6, 2, points).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    let (short, rim) = read_flat(&net, ParamAxis::U, [-0.1, 0.05]);
    assert!(short.is_some_and(|(off, sided)| off < 1e-9 && sided));
    assert!(rim.is_some());
    let end = last + 1.0 / 128.0;
    let (body, id) = laid_on(&net, ParamAxis::U, [-0.1, end]);
    let face = body.face(id).unwrap();
    assert_eq!(face.uv_box().unwrap().x_max(), last);
    assert!(face.uv_cover().unwrap().x_max() >= end);
    assert_eq!(read_flat(&net, ParamAxis::U, [-0.1, end]), (None, None));
}

/// A face that runs on past its net's open end stands off what the net is read as by as much as it may
/// leave the net there, and is not held by its rim (row PF9445).
#[test]
fn a_face_past_its_nets_open_end_is_not_read_as_the_net() {
    for axis in [ParamAxis::U, ParamAxis::V] {
        let at = |along: f64, up: f64| [6.0 - along, 0.0, 10.0 * up];
        let points = match axis {
            ParamAxis::U => vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)],
            ParamAxis::V => vec![at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0), at(1.0, 1.0)],
        };
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 2, points).unwrap();
        let net = NurbsSurface::new(line(), line(), net, None).unwrap();
        for near in [0.95, 1.0] {
            let (read, rim) = read_flat(&net, axis, [0.9, near]);
            assert!(read.is_some_and(|(off, sided)| off < 1e-9 && sided));
            assert!(rim.is_some(), "{axis:?} {near}");
        }
        let past = 8e-6;
        let (read, rim) = read_flat(&net, axis, [0.9, 1.0 + past]);
        assert!(read.is_some_and(|(off, sided)| off >= past && !sided));
        assert_eq!(rim, None, "{axis:?}");
    }
}

/// A flat stretch read by its rim alone may have the rim off its plane to one side and its middle to
/// the other (row PF9445): both count. The net's middle stands 6e-6 off its four sides.
#[test]
fn a_rim_and_its_middle_may_stand_off_the_plane_on_opposite_sides() {
    let points = (0..3)
        .flat_map(|i| (0..3).map(move |j| (i, j)))
        .map(|(i, j)| {
            let y = if (i, j) == (1, 1) { 3e-6 } else { -3e-6 };
            [6.0 - f64::from(i), y, 5.0 * f64::from(j)]
        })
        .collect();
    let line = || KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let net = Net::new(3, 3, points).unwrap();
    let net = NurbsSurface::new(line(), line(), net, None).unwrap();
    let (read, rim) = read_flat(&net, ParamAxis::U, [0.0, 1.0]);
    let (off, sided) = read.unwrap();
    assert!(sided && off < 6e-6, "{off}");
    assert!(rim.unwrap() >= 6e-6 + 2.0 * (off - 3e-6), "{rim:?}");
}

/// A plane that cuts a box is not shown beside it, however far off the plane's own origin (1311P on row
/// PF9445): the way to an origin 2^42 off is rounded by more than the tolerance, and plain numbers put
/// all four corners on one side. A disc's circle and a box beside a plane with its origin near are
/// shown so, and by the disc's rim only as far as its records say.
#[test]
fn a_plane_with_a_far_origin_is_not_shown_beside_a_box_it_cuts() {
    let far = 1_099_511_627_776.0; // 2^40
    let made = |f: &Frame, r: f64, h: f64| {
        let cx = &mut PlainCx::new();
        let doc = Document::default();
        scx_make::cylinder(f, mm(r), mm(h), &mut cx.cx(&doc))
            .unwrap()
            .body
    };
    let n = Vec3::new(0.6, 0.0, 0.8);
    let plane = |o: Point3| Plane::new(Frame::new(o, n, Vec3::new(0.8, 0.0, -0.6)).unwrap());
    let (zone, tol) = (5e-6, 1e-5);
    let any = made(&upright(), 1.0, 1.0);
    let wall = (any.faces())
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let mid = Point3::new(-0.005_859_375, 0.0, 0.004_699_707_031_25);
    let small = Extent3d::hull([-1.0, 1.0].map(|s| mid + Vec3::new(s, s, s) * 0.000_04)).unwrap();
    let held = |b: &Extent3d| vec![(wall, Held::WORLD.corners_over(b))];
    let cut = plane(Point3::new(-4.0 * far, 0.0, 3.0 * far));
    assert!(!beside_plane(&held(&small), &cut, zone, tol));
    // the same plane by an origin near the box is cut by it, and one 0.001 off is not
    let off = |by: f64| plane(mid + n * by);
    assert!(!beside_plane(&held(&small), &off(0.0), zone, tol));
    assert!(beside_plane(&held(&small), &off(0.001), zone, tol));
    // a slim disc square to the plane's normal: its box along the axes crosses the plane, its circles do
    // not. From the far origin its circles are no better read than a box.
    let disc = |o: Point3| made(&Frame::new(o, n, Vec3::Y).unwrap(), 1.0, 0.001);
    let faces = |b: &Brep, id: FaceId| {
        let f = b.face(id).unwrap();
        let bb = f.bounding_box().unwrap();
        Held::WORLD.corners_over(&bb)
    };
    let all = |b: &Brep, p: &Plane| {
        let held: Vec<_> = (b.faces()).map(|f| (f, faces(b, f.id()))).collect();
        beside_plane(&held, p, zone, tol)
    };
    let at = Point3::new(1.0, 2.0, 3.0);
    let d = disc(at);
    assert!(all(&d, &plane(at + n * 0.002)));
    assert!(!all(&d, &plane(at + n * 0.0005)));
    // the far origin on the plane 0.002 above the disc, moved along it
    let along = Vec3::new(-0.8, 0.0, 0.6) * (5.0 * far);
    assert!(!all(&d, &plane(at + n * 0.002 + along)));
}

/// A cone's apex is on the side its wall narrows to in a mirrored body too: 10 wide at the foot and 5
/// at the height 10, it is at 20. Read along the frame's z with the slope as stored, it was at -20.
#[test]
fn a_mirrored_cones_apex_is_where_it_narrows_to() {
    let doc = Document::default();
    let made = scx_make::cone(
        &upright(),
        [10.0, 5.0].map(mm),
        mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let image = |n: Vec3| {
        let mut draft = made.edit();
        let mirror = Affine::reflection(Point3::ORIGIN, n).unwrap();
        draft.transform(&mirror, &doc).unwrap();
        draft.finish(&doc).unwrap().0
    };
    let bodies = [
        (made.clone(), 1.0),
        (image(Vec3::Y), 1.0),
        (image(Vec3::Z), -1.0),
    ];
    for (b, up) in &bodies {
        let wall = (b.faces())
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap();
        // every point of the cone from its foot to `top`, and its rims' heights
        let within = |top: f64| {
            super::ruled_within(
                wall,
                5e-6,
                |p, by| {
                    let h = p.z * Ivl::from(*up);
                    (h - by).lo > -0.1 && (h + by).hi < top
                },
                |c, _| (-0.1..top).contains(&(c.frame().origin().z * up)),
            )
        };
        assert!(within(20.1), "{up}");
        assert!(!within(19.9), "{up}");
    }
}

/// Two cylinders of radius 1 are shown apart by where they stand, not by where their axes are written
/// down (1313C on row PF9445). With origins some 2^43 out, plain numbers put axes 1.9997 apart 2.001
/// apart. By origins near by the same pair is not shown apart either, and a pair 2.001 apart is.
#[test]
fn two_cylinders_that_meet_are_not_shown_apart_by_far_origins() {
    let doc = Document::default();
    let (z, x) = (Vec3::new(0.6, 0.0, 0.8), Vec3::new(0.8, 0.0, -0.6));
    let shown = |hole: Point3, other: Point3, along: Vec3| {
        let f = Frame::new(hole, z, x).unwrap();
        let made = scx_make::cylinder(&f, mm(1.0), mm(3.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let faces: Vec<_> = (made.body.faces())
            .map(|f| (f, Held::WORLD.corners_over(&f.bounding_box().unwrap())))
            .collect();
        let other = Frame::new(other, along, Vec3::Y).unwrap();
        off_tube(
            &faces,
            &Cylinder::new(other, mm(1.0), Sense::Forward).unwrap(),
            1e-5,
        )
    };
    let hole = Point3::new(1.6001, 0.0, -1.2002);
    let t = 2_199_023_255_552.0; // 2^41
    let far = Point3::new(3.0 * t, 0.0, 4.0 * t);
    assert!(!shown(hole, far, z));
    // the same line by its point nearest the hole's origin: the exact products of the stored numbers
    // put the two 1.999711... apart
    let from = far - hole;
    let least = 1.999_711;
    let near = hole - x * least;
    assert!(from.dot(x) < 0.0 && !shown(hole, near, z));
    // apart by more than the radii and the tolerance, near by: beside each other, and leaning
    let lean = Vec3::new(0.6, 0.1, 0.8);
    for by in [2.001, 3.0, 50.0] {
        assert!(shown(hole, hole - x * by, z), "{by}");
        assert!(shown(hole, hole - x * by + z * 1e3, z), "{by}");
        assert!(shown(hole, hole + Vec3::Y * by, x), "{by}");
        assert!(shown(hole, hole - x * by, lean), "{by}");
    }
    for by in [1.999, 2.0, 2.0 + 5e-6] {
        assert!(!shown(hole, hole - x * by, z), "{by}");
        assert!(!shown(hole, hole - x * by, lean), "{by}");
    }
}

/// A hole's tube is shown inside a cone by where the two stand: with the cone's origin written far off
/// along its axis nothing is shown (1313C on row PF9445), near by all but the tolerance is.
#[test]
fn a_tube_is_shown_inside_a_cone_only_near_its_origin() {
    let doc = Document::default();
    let (z, x) = (Vec3::new(0.6, 0.0, 0.8), Vec3::new(0.8, 0.0, -0.6));
    // the cone of radius 10 at the origin, 45 degrees wide, its frame moved `along` its axis
    let shown = |off: f64, along: f64| {
        let f = Frame::new(Point3::ORIGIN + x * off, z, x).unwrap();
        let made = scx_make::cylinder(&f, mm(1.0), mm(3.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let faces: Vec<_> = (made.body.faces())
            .map(|f| (f, Held::WORLD.corners_over(&f.bounding_box().unwrap())))
            .collect();
        let at = Frame::new(Point3::ORIGIN + z * along, z, x).unwrap();
        let half = std::f64::consts::FRAC_PI_4;
        let cone = Cone::new(at, mm(10.0 + along), half, Sense::Forward).unwrap();
        in_cone(&faces, &cone, 1e-5)
    };
    for along in [0.0, 100.0] {
        // the tube's foot is where the cone is narrowest over it, its boxes a little below that
        assert!(shown(5.0, along) && !shown(9.0 + 1e-4, along), "{along}");
    }
    // 2^46 along the axis its heights are read to 0.01 at best
    let far = 70_368_744_177_664.0;
    for off in [8.999, 9.0, 9.001] {
        assert!(!shown(off, far), "{off}");
    }
}

/// A net's face too long to be read in pieces is held with what runs past the cut (1313C on row
/// PF9445): its box is read over the whole period, where the uv box, the face's stored box and a turned
/// frame's box all end at the cut.
#[test]
fn a_far_nets_strip_is_held_past_the_most_pieces() {
    let first = -17_179_869_184.0; // -2^34
    let last = 26_215.0 / 262_144.0 + 1.0 / 4_194_304.0;
    // past the cut the wall leaves its plane by 8e-6 over the face's 1/128
    let step = 1_100;
    let mut round = vec![[4.0, 0.0], [2.0, -1.28e-4], [2.0, -8.0]];
    let mut u = vec![first, first, first + 0.125, -3.0];
    for k in 1..=step {
        let t = f64::from(k) / f64::from(step);
        round.push([2.0 + 6.0 * t, -8.0]);
        u.push(-3.0 + t);
    }
    round.extend([[8.0, 0.0], [4.0, 0.0]]);
    u.extend([last - 0.25, last, last]);
    let points: Vec<_> = round
        .iter()
        .flat_map(|p| [0.0, 10.0].map(|z| [p[0], p[1], z]))
        .collect();
    let net = NurbsSurface::new(
        KnotVector::new(1, u).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(round.len(), 2, points).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    let (body, id) = laid_on(&net, ParamAxis::U, [-0.1, last + 1.0 / 128.0]);
    let face = body.face(id).unwrap();
    let (res, stop) = (Document::default().resolution(), Stop::new());
    let mut budget = Budget::unlimited();
    let at = (res, res.xsect().mm());
    let mut work = planning(&body, at, &mut budget, &stop, Distances::Automatic);
    assert!(super::net_points(&mut work, face, &net).unwrap().is_none());
    // a frame turned about y, and a plane square to y that cuts the strip half way
    let (c, s) = (fmath::cos(0.3), fmath::sin(0.3));
    let turned = Held::along([Vec3::new(c, 0.0, -s), Vec3::Y, Vec3::new(s, 0.0, c)]);
    let cut = Frame::new(Point3::new(0.0, -4e-6, 0.0), Vec3::Y, Vec3::X).unwrap();
    let least = |points: &[Vec3<Ivl>]| points.iter().map(|p| p.y.lo).fold(f64::INFINITY, f64::min);
    let boxed = Held::WORLD.corners_over(&face.surface_box().unwrap());
    assert!(least(&boxed) > -4e-6, "the stored box ends at the cut");
    let boxed = turned.corners_over(&turned.face(face, 0.0).unwrap());
    assert!(least(&boxed) > -4e-6, "and so does a turned one");
    let (held, off) = net_held(&mut work, face, &net).unwrap().unwrap();
    assert!(least(&held) <= -8e-6 + 1e-9);
    let plane = Plane::new(cut);
    assert!(!beside_plane(&[(face, held)], &plane, 0.0, off));
}

/// A face's reach read on its edges counts what its rim's records say (1311P on row PF9445).
#[test]
fn a_bound_read_on_the_edges_counts_their_records() {
    let doc = Document::default();
    let lean = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(0.6, 0.8, 0.0)).unwrap();
    let disc = scx_make::cylinder(&lean, mm(1.0), mm(1.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let shown = |b: &Brep| {
        let held: Vec<_> = (b.faces())
            .filter(|f| matches!(f.surface(), Surface::Plane(_)))
            .map(|f| (f, Held::WORLD.corners_over(&f.bounding_box().unwrap())))
            .collect();
        let bar = Cylinder::new(upright(), mm(1.01), Sense::Forward).unwrap();
        in_tube(&held, &bar, 5e-6, 1e-5)
    };
    assert!(shown(&disc));
    let record = Arc::new(Recorded {
        acc: Accuracy::new(mm(0.005)).unwrap(),
        basis: Basis::Certified(Cert {
            claim: Claim::CurveToIntersection,
            bound: mm(0.005),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    });
    let edges: Vec<EdgeId> = disc.edges().map(scx_brep::Edge::id).collect();
    let mut d = disc.into_draft();
    for e in edges {
        d.edge_mut(e).unwrap().accuracy = Some(record.clone());
    }
    let loose = d.finish_unoriented(&doc).map_err(|u| u.cause).unwrap().0;
    assert!(!shown(&loose));
}

/// The straight piece from `p` to `q`.
fn straight(p: [f64; 3], q: [f64; 3], contact: Contact) -> IntersectionCurve {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    IntersectionCurve {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, vec![p, q], None).unwrap())),
        span: Extent1d::new(0.0, 1.0).unwrap(),
        contact,
        near: mm(0.0),
        on_surfaces: None,
        to_branch: None,
        pcurves: [None, None],
    }
}

/// Two pieces are joined at a cut only where nothing else goes on from it, whichever order the
/// pieces come in (1253W on row PF7689).
#[test]
fn a_section_goes_on_over_a_cut_by_its_only_continuation() {
    let (o, at) = ([0.0; 3], [1.0, 0.0, 0.0]);
    let ends = [Point3::new(0.5, 0.0, 0.0), Point3::new(1.5, 0.0, 0.0)];
    let joined = |pieces: &[&IntersectionCurve], ends: [Point3; 2]| {
        let pieces: Vec<IntersectionCurve> = pieces.iter().map(|p| (*p).clone()).collect();
        let mut near = |pc: &IntersectionCurve, p: Point3| {
            let foot = pc.curve.invert_within(
                p,
                Some(&pc.span),
                &mut Budget::unlimited(),
                &Stop::new(),
            )?;
            Ok(foot.foot().distance <= 1e-6)
        };
        only_joints(&pieces, ends, 1e-6, &mut near)
            .unwrap()
            .into_iter()
            .map(|(pair, cut)| (pair.map(|pc| pc.curve.point(0.5)), cut))
            .collect::<Vec<_>>()
    };
    let joint = |pieces: &[&IntersectionCurve]| joined(pieces, ends);
    let cross = Contact::Transversal;
    let a = straight(o, at, cross);
    let b = straight(at, [2.0, 0.0, 0.0], cross);
    let want = vec![(ends, Point3::new(1.0, 0.0, 0.0))];
    assert_eq!(joint(&[&a, &b]), want);
    assert_eq!(joint(&[&b, &a]), want);
    // Another piece leaving the cut, running into it, running through it, or touching it.
    let others = [
        straight(at, [1.0, 1.0, 0.0], cross),
        straight([1.0, 1.0, 0.0], at, cross),
        straight([1.0, -1.0, 0.0], [1.0, 1.0, 0.0], cross),
        straight([1.0, -1.0, 0.0], [1.0, 1.0, 0.0], Contact::Tangent),
    ];
    for c in &others {
        for order in [[&a, &b, c], [&a, c, &b], [c, &a, &b], [&b, c, &a]] {
            assert_eq!(joint(&order), vec![]);
        }
    }
    // One further off does not count.
    let far = straight([1.0, 0.1, 0.0], [1.0, 1.0, 0.0], cross);
    assert_eq!(joint(&[&far, &a, &b]), want);
    // An end on two pieces, on none but a tangent one, and two pieces that start at the cut.
    assert_eq!(joint(&[&a, &b, &b]), vec![]);
    let touching = straight(at, [2.0, 0.0, 0.0], Contact::Tangent);
    assert_eq!(joint(&[&a, &touching]), vec![]);
    // A loop cut twice goes on at each cut; a third piece at either leaves no way.
    let bent = |mid: [f64; 3]| {
        let mut pc = straight(o, at, cross);
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let points = vec![[2.0, 0.0, 0.0], mid, o];
        pc.curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        pc
    };
    let to = [2.0, 0.0, 0.0];
    let long = straight(o, to, cross);
    let round = bent([1.0, 1.0, 0.0]);
    let over = [Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0)];
    let cuts = |pieces: &[&IntersectionCurve]| -> Vec<Point3> {
        let found = joined(pieces, over);
        found.into_iter().map(|(_, cut)| cut).collect()
    };
    let (far_cut, near_cut) = (Point3::from_array(to), Point3::from_array(o));
    assert_eq!(cuts(&[&long, &round]), vec![far_cut, near_cut]);
    assert_eq!(cuts(&[&round, &long]), vec![far_cut, near_cut]);
    let third = straight(o, [-1.0, 0.0, 0.0], cross);
    assert_eq!(cuts(&[&long, &round, &third]), vec![]);
    assert_eq!(cuts(&[&third, &round, &long]), vec![]);
    let back = straight(at, o, cross);
    assert_eq!(joint(&[&back, &b]), vec![]);
}

/// A ball's seam is the meridian its turns start at, and no other line on it.
#[test]
fn a_cut_is_on_a_balls_seam_only_at_the_start_of_its_turn() {
    let ball = Surface::Sphere(Sphere::new(upright(), mm(5.0), Sense::Forward).unwrap());
    let (base, period) = match ball.domain().u {
        scx_num::domain::ParamDomain::Periodic { base, period, .. } => (base, period),
        d => panic!("{d:?}"),
    };
    for (turn, want) in [(0.0, true), (1e-3, false), (0.5, false), (1.0, true)] {
        let uv = Point2::new(base + turn * period, 0.1);
        assert_eq!(on_seam(&ball, uv, ball.point(uv), 1e-6), want, "{turn}");
    }
}

/// A piece far along a bore is boxed about the bore's own axis (1290H on row PF7689): a point of the
/// cylinder is never shown clear of it, however far out, the cylinder where it was made, moved or
/// tilted; one a radius off it is.
#[test]
fn a_point_of_a_far_cylinder_is_not_shown_clear_of_it() {
    let zs = [Vec3::new(0.6, 0.8, 0.0), Vec3::new(1.0, 2.0, 3.0), Vec3::Z];
    let origins = [Point3::ORIGIN, Point3::new(3e5, -2e5, 1e5)];
    for (z, o) in zs.iter().flat_map(|z| origins.map(|o| (*z, o))) {
        for (hint, h) in [
            (Vec3::new(0.8, -0.6, 0.0), 1e6),
            (Vec3::new(0.3, 0.5, -0.7), -7.3e5),
            (Vec3::new(-0.2, 0.1, 0.9), 12.0),
        ] {
            let f = Frame::new(o, z, hint).unwrap();
            let c = Surface::Cylinder(Cylinder::new(f, mm(1.0), Sense::Forward).unwrap());
            for turn in 0..16 {
                let a = f64::from(turn) * 0.4;
                let out = f.x().as_vec() * fmath::cos(a) + f.y().as_vec() * fmath::sin(a);
                let clear = |r: f64| {
                    let p = o + f.z().as_vec() * h + out * r;
                    let held = held_toward(&f, p).unwrap();
                    let b = held.hull([p]).unwrap().expanded(1e-5).unwrap();
                    misses_boxes(&c, held, &[b], 2e-5)
                };
                assert!(!clear(1.0), "{z:?} {o:?} {h} turn {turn}");
                assert!(clear(2.0), "{z:?} {o:?} {h} turn {turn}");
            }
        }
    }
}

/// Row PF9763: the first of two pieces holds both points. Where the budget runs out, or the
/// caller stops, while it is read, it is not passed over for the second, nor for none.
#[test]
fn a_piece_not_read_out_is_not_passed_over() {
    let arch = |top: f64| {
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0, 0.0], [1.0, top, 0.0], [2.0, 0.0, 0.0]];
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(kv, pts, None).unwrap()));
        IntersectionCurve::new(c, Extent1d::new(0.0, 1.0).unwrap(), Contact::Transversal)
    };
    let pieces = [arch(1.0), arch(-1.0)];
    let on = [0.3, 0.6].map(|t| (pieces[0].curve.point(t), 1e-9));
    let doc = Document::default();
    let side = Length::from_mm(10.0);
    let body = scx_make::block(&Frame::WORLD, [side; 3], &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let face = body.faces().next().unwrap().id();
    let ask = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let mut work = crate::replace::reach_extent_tests::beside_open(
            &body,
            BTreeMap::new(),
            face,
            &mut budget,
            stop,
        );
        let first = super::piece_through(&mut work, &pieces, &on).map(|found| {
            found.is_some_and(|pc| core::ptr::from_ref(pc) == core::ptr::from_ref(&pieces[0]))
        });
        (first, budget.used())
    };
    let (first, all) = ask(u64::MAX, &Stop::new());
    assert!(first.unwrap());
    for limit in [0, all / 2, all - 1] {
        let e = ask(limit, &Stop::new()).0.unwrap_err();
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{limit}: {e:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(ask(u64::MAX, &stop).0, Err(LocalError::Stopped));
}

/// A quarter round of radius 2 and length 4 along x, as a stored blend and as its net, each
/// continued along its length and its unchanged edges' pcurves fitted again there. The net's
/// continuation is the same polynomials, so those uses ask for no more of it; the blend's has a
/// formula of its own past the old end, so there every use counts.
#[test]
fn an_old_edge_asks_for_no_more_of_a_net_and_counts_on_a_blend() {
    use scx_curve::{Line, Line2};
    use scx_num::vector2d::Vec2;
    use scx_surface::blend::{Blend, NetFit, Section, Side, Size, Support};
    use scx_surface::{BlendSurface, ContinueAs, Procedural};
    let (doc, stop) = (Document::default(), Stop::new());
    let wall = |z: Vec3| {
        let plane = Plane::new(Frame::new(Point3::ORIGIN, z, Vec3::X).unwrap());
        let rail = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        Support::new(
            Arc::new(Surface::Plane(plane)),
            Side::Front,
            Curve2::Line(rail),
        )
    };
    let round = Blend::new(
        [wall(Vec3::Z), wall(Vec3::Y)],
        Curve::Line(Line::new(Point3::new(0.0, 2.0, 2.0), Vec3::X).unwrap()),
        Size::Constant(mm(2.0)),
        Section::Circle,
    )
    .unwrap()
    .to_nurbs(
        Extent1d::new(0.0, 4.0).unwrap(),
        1e-6,
        NetFit::Exact,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    let net = round.net().clone();
    let over = net.domain();
    let stored = Surface::Procedural(Arc::new(
        Procedural::new(BlendSurface::from(round)).unwrap(),
    ));
    let long = scx_surface::extend_sides_over_by(
        &stored,
        over,
        ContinueAs::Tangent,
        [Some(4.0), Some(4.0), None, None],
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .surface;
    let as_net = Surface::Nurbs(Arc::new(net.clone()));
    let u = over.x_interval();
    let by = Extent1d::new(u.min() - 4.0, u.max() + 4.0).unwrap();
    let long_net = scx_surface::extend(&as_net, Extent2d::from_intervals(by, over.y_interval()))
        .unwrap()
        .surface;
    for (own, wide, count) in [(as_net, long_net, 0), (stored, long, 4)] {
        let sheet = scx_brep::iso_face::iso_sheet(
            &own,
            &net,
            scx_brep::iso_face::box_loops(&over).unwrap(),
            true,
            &mut Budget::unlimited(),
            Document::default(),
        )
        .unwrap()
        .0;
        let f = sheet.faces().next().unwrap().id();
        let mut draft = sheet.edit();
        draft.edit_face(f, |rec| rec.surface = wide).unwrap();
        draft
            .write_pcurves_fitting(
                f,
                &doc,
                scx_brep::op::Proofs::Sample,
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap();
        let left = changed_uses(&sheet, &draft, f).unwrap();
        assert_eq!(left.iter().map(|l| l.uses.len()).sum::<usize>(), count);
    }
}

/// A quarter round a torus (major radius 4.5, minor 0.4), from the top of its tube in to the throat, is held
/// by the box of its edges in any frame; one that runs on over the top is not, and keeps the box it came
/// with. A grant one short is spent, and a stop is heard.
#[test]
fn a_round_that_looks_at_its_axis_is_held_by_its_rim() {
    let doc = Document::default();
    let torus = Surface::Torus(Torus::new(upright(), mm(4.5), mm(0.4), Sense::Forward).unwrap());
    for (v, held_by_rim) in [
        ([0.25, 0.5], true),
        ([0.5, 0.75], true),
        ([1.25, 1.5], true),
        ([0.2, 0.5], false),
        ([0.5, 0.8], false),
        ([0.0, 0.25], false),
    ] {
        let over = Extent2d::from_bounds(0.1, v[0], 0.35, v[1]).unwrap();
        let net = torus.to_nurbs(&over).unwrap();
        let sheet = scx_brep::iso_face::iso_sheet(
            &torus,
            &net,
            scx_brep::iso_face::box_loops(&over).unwrap(),
            true,
            &mut Budget::unlimited(),
            doc,
        )
        .unwrap()
        .0;
        let face = sheet.faces().next().unwrap();
        let ask = |mut budget: Budget, stop: &Stop, held: Held| {
            let near = (doc.resolution(), 2e-5);
            let mut work = planning(&sheet, near, &mut budget, stop, Distances::Automatic);
            work.held = held;
            let loose = held.face(face, 1e-5).unwrap().expanded(1.0).unwrap();
            let got = in_its_rim(&mut work, face.id(), loose);
            (got, loose, budget.used())
        };
        let go = Stop::new();
        for z in [Vec3::new(1.0, 2.0, 3.0), Vec3::new(0.3, -0.2, 1.0)] {
            let z = *z.normalized().unwrap();
            let x = *z.cross(Vec3::X).normalized().unwrap();
            for held in [Held::WORLD, Held::along([x, z.cross(x), z])] {
                let (got, loose, _) = ask(Budget::unlimited(), &go, held);
                let got = got.unwrap();
                assert_eq!(got != loose, held_by_rim, "{v:?}");
                for i in 0..=40 {
                    for j in 0..=40 {
                        let at = |k: i32, lo: f64, hi: f64| lo + (hi - lo) * f64::from(k) / 40.0;
                        let p = torus.point(Point2::new(at(i, 0.1, 0.35), at(j, v[0], v[1])));
                        assert!(held.contains(&got, p, 0.0), "{v:?} {p:?} {got:?}");
                    }
                }
            }
        }
        let (got, _, used) = ask(Budget::unlimited(), &go, Held::WORLD);
        assert_eq!(
            ask(Budget::new(used), &go, Held::WORLD).0.unwrap(),
            got.unwrap()
        );
        let short = ask(Budget::new(used - 1), &go, Held::WORLD).0.unwrap_err();
        assert!(
            short.spent() && !matches!(short, LocalError::Stopped),
            "{short:?}"
        );
        let halt = Stop::new();
        halt.set();
        let stopped = ask(Budget::unlimited(), &halt, Held::WORLD).0.unwrap_err();
        assert!(matches!(stopped, LocalError::Stopped), "{stopped:?}");
    }
}

#[test]
fn rejected_pairs_leave_only_the_nearest_proposal_until_a_spoke_fits() {
    let doc = Document::default();
    let body = block(&upright(), [1.; 3], doc);
    let res = doc.resolution();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        &body,
        (res, res.xsect().mm()),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let edge = body.edges().next().unwrap();
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        unreachable!()
    };
    let spokes = [(edge.id(), curve.clone())];
    let (a, b) = (edge.start(), edge.end());
    let shift = |k| BTreeMap::from([(a.id(), a.point() + (b.point() - a.point()) * k)]);
    let prior = BTreeMap::new();
    let earlier = BTreeMap::from([(b.id(), b.point())]);
    work.proposed = Some(vec![earlier.clone()]);
    // Both positions leave the spoke no length or turn it back.
    for k in [1., 2.] {
        assert!(
            super::try_spokes(&mut work, &spokes, shift(k), &prior, 1)
                .unwrap()
                .is_none()
        );
    }
    let seen = work.proposed.as_ref().unwrap();
    assert_eq!(seen, &[earlier.clone(), shift(1.)]);
    assert_eq!(
        super::unambiguous(seen, res.xsect().mm()).get(&a.id()),
        Some(&b.point())
    );
    assert!(
        super::try_spokes(&mut work, &spokes, shift(0.5), &prior, 1)
            .unwrap()
            .is_some()
    );
    assert_eq!(work.proposed.unwrap(), [earlier]);
}

/// A flat ellipse trimmed just past its tip, which is therefore outside the trim: its speed there
/// is so small that the tolerance in parameters reaches back over it (t2's case).
#[test]
fn a_point_past_a_trims_end_is_not_inside_it() {
    use super::Proved;
    use core::f64::consts::TAU;
    let doc = Document::default();
    let body = block(&upright(), [1.; 3], doc);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        &body,
        (doc.resolution(), 2e-5),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let tip = Point3::new(10., 0., 0.);
    let span = |lo, hi| Extent1d::new(lo, hi).unwrap();
    let flat = Ellipse::new(upright(), mm(10.), mm(0.001), Sense::Forward).unwrap();
    let ellipse = Curve::Ellipse(flat);
    let back = ellipse.reversed();
    assert!(back.point(-0.3).distance(ellipse.point(0.3)) < 1e-12);
    // On both copies of a trim, and on the curve run backwards.
    for turn in [-TAU, 0., TAU] {
        for (curve, past, over) in [
            (&ellipse, [0.005, 0.3], [-0.3, 0.3]),
            (&back, [-0.3, -0.005], [-0.3, 0.3]),
        ] {
            let past = span(past[0] + turn, past[1] + turn);
            assert!(work.on_run(curve, &past, 0.), "the slack this is about");
            assert_eq!(
                super::inside_trim(&mut work, curve, past, tip).unwrap(),
                Proved::No
            );
            let over = span(over[0] + turn, over[1] + turn);
            assert_eq!(
                super::inside_trim(&mut work, curve, over, tip).unwrap(),
                Proved::Yes
            );
        }
    }
    // The tip on a trim's own end is no crossing, and neither is a point off the curve.
    assert_eq!(
        super::inside_trim(&mut work, &ellipse, span(0., 0.3), tip).unwrap(),
        Proved::No
    );
    let off = Point3::new(10.001, 0., 0.);
    assert_eq!(
        super::inside_trim(&mut work, &ellipse, span(-0.3, 0.3), off).unwrap(),
        Proved::No
    );
    // A line through the tip, and the same line stopped short of it.
    let line = scx_curve::Line::through(tip, Point3::new(11., 1., 0.)).unwrap();
    let line = Curve::Line(line);
    let at = work.foot_on(&line, tip).unwrap().foot().at;
    assert_eq!(
        super::inside_trim(&mut work, &line, span(at - 1., at + 1.), tip).unwrap(),
        Proved::Yes
    );
    assert_eq!(
        super::inside_trim(&mut work, &line, span(at + 1e-4, at + 1.), tip).unwrap(),
        Proved::No
    );
}

/// Far from the origin the evaluated point rounds by more than what tells a crossing from a miss.
/// A closure may be ruled out only by a crossing proved inside its trims, the converse ruled out
/// too, whichever of the two comes first (t2's two controls).
#[test]
fn an_unproved_crossing_does_not_choose_a_closure() {
    use super::{Candidate, Proved, Run};
    use core::f64::consts::TAU;
    let doc = Document::default();
    let body = block(&upright(), [1.; 3], doc);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        &body,
        (doc.resolution(), 2e-5),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let span = |lo, hi| Extent1d::new(lo, hi).unwrap();
    let flat = |h: f64, a: f64| {
        let at = Frame::new(Point3::new(h, 0., 0.), Vec3::Z, Vec3::X).unwrap();
        Curve::Ellipse(Ellipse::new(at, mm(a), mm(0.001), Sense::Forward).unwrap())
    };
    let tip = |h: f64, x: f64| Point3::new(h + x, 0., 0.);
    let (far24, far26, far) = (16_777_216., 67_108_864., 68_719_476_736.);
    let line = |h: f64| {
        let knots = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let ends = vec![[h, -8., 0.], [h, 8., 0.]];
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, ends, None).unwrap()))
    };
    let whole = [span(-0.3, 0.3), span(TAU - 0.3, TAU + 0.3)];
    let short = span(TAU - 0.3, 6.285_180_257_179_586_5);
    let mut cases = vec![
        // An end 1.99988708e-5 from the point, which the evaluated points put past 2e-5.
        (flat(far24, 10.), short, tip(far24, 10.), Proved::No),
        (flat(far24, 10.), whole[1], tip(far24, 10.), Proved::Yes),
        // A spline's point carries its coordinates' rounding, which near the origin is nothing.
        (line(far), span(0., 1.), tip(far, 0.), Proved::Open),
        (line(0.), span(0., 1.), tip(0., 0.), Proved::Yes),
    ];
    for on in whole {
        // The whole ellipse is more than 2.1e-5 from the point, and evaluates to 1.5e-5.
        let (h, a) = (far, 10. - 6e-6);
        cases.push((flat(h, a), on, tip(h, 10. + 1. / 65_536.), Proved::No));
        cases.push((flat(h, a), on, tip(h, 10.), Proved::Yes));
        let (h, a) = (far26, 10. - 5e-9);
        let past = tip(h, 10. + 1342. / far26);
        cases.push((flat(h, a), on, past, Proved::No));
        cases.push((flat(h, a), on, tip(h, 10.), Proved::Yes));
    }
    let edges: Vec<_> = body.edges().take(4).collect();
    let corner: Vec<_> = body.vertices().take(4).map(scx_brep::Vertex::id).collect();
    let face = body.faces().next().unwrap().id();
    let runs: Vec<_> = corner
        .iter()
        .map(|&junction| Run {
            face,
            bounds: Vec::new(),
            junction,
        })
        .collect();
    // Every spoke on one curve and trim, both new vertices at one point.
    let closure = |curve: &Curve, on: Extent1d, place: Point3| Candidate {
        survivor: corner
            .iter()
            .enumerate()
            .map(|(i, &j)| (j, corner[i / 2 * 2]))
            .collect(),
        places: [corner[0], corner[2]].map(|v| (v, place)).into(),
        spokes: edges
            .iter()
            .map(|e| (e.id(), (curve.clone(), on)))
            .collect(),
        edges: Vec::new(),
    };
    let own = flat(0., 10.);
    for (i, (curve, on, point, want)) in cases.into_iter().enumerate() {
        let read = super::inside_trim(&mut work, &curve, on, point).unwrap();
        assert_eq!(read, want, "case {i}");
        let spokes: Vec<_> = edges.iter().map(|e| (e.id(), own.clone())).collect();
        // The other closure's trims miss this one's places, or cross them.
        let clear = tip(0., 500.);
        for (place, choice) in [(clear, want == Proved::Yes), (tip(0., 10.), false)] {
            // Crossed for certain the other way, an answer needs a certain no here.
            let turned = place != clear && want == Proved::No;
            let pair = || [closure(&curve, on, place), closure(&own, whole[0], point)];
            let [a, b] = pair();
            let got = super::met_first(&mut work, &runs, &spokes, &[a, b]).unwrap();
            let expect = if choice { Some(1) } else { turned.then_some(0) };
            assert_eq!(got, expect, "case {i}");
            let [a, b] = pair();
            let got = super::met_first(&mut work, &runs, &spokes, &[b, a]).unwrap();
            assert_eq!(got, expect.map(|k| 1 - k), "case {i} swapped");
        }
    }
}

/// A trim of thousands of spans is read a few spans at a time, each read charged and the stop
/// asked before it: a budget one unit short and a stop on the way are the answer.
#[test]
fn a_dense_trim_is_read_on_the_callers_budget_and_stop() {
    use super::{Proved, inside_trim, metered, trim_passes};
    let doc = Document::default();
    let body = block(&upright(), [1.; 3], doc);
    let (tol, near) = (2e-5, Point3::new(0.01, 0., 0.));
    let whole = Extent1d::new(0., 1.).unwrap();
    let mut last = 0;
    for (n, rational) in [(64_u32, true), (512, true), (4096, true), (4096, false)] {
        let at = |i: u32| f64::from(i) / f64::from(n);
        let mut knots = vec![0.];
        knots.extend((0..=n).map(at));
        knots.push(1.);
        let poles = (0..=n).map(|i| [0., -8. + 16. * at(i), 0.]).collect();
        let weights = rational.then(|| (0..=n).map(|i| f64::from(1 + i % 2)).collect());
        let knots = KnotVector::new(1, knots).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, weights).unwrap()));
        let ask = |mut budget: Budget, stop: &Stop, point| {
            let mut work = planning(
                &body,
                (doc.resolution(), tol),
                &mut budget,
                stop,
                Distances::Automatic,
            );
            let read = inside_trim(&mut work, &curve, whole, point);
            (read, budget.used())
        };
        let go = Stop::new();
        let (read, used) = ask(Budget::unlimited(), &go, near);
        assert_eq!(read.unwrap(), Proved::No);
        assert_eq!(ask(Budget::new(used), &go, near).0.unwrap(), Proved::No);
        let short = ask(Budget::new(used - 1), &go, near).0.unwrap_err();
        assert!(
            short.spent() && !matches!(short, LocalError::Stopped),
            "{short:?}"
        );
        let on = Point3::new(0., 0.1, 0.);
        assert_eq!(ask(Budget::unlimited(), &go, on).0.unwrap(), Proved::Yes);

        // The walk alone, stopped on the way.
        let mut budget = Budget::unlimited();
        let mut reads = 0;
        let mut walk = |stop_at: u32| {
            let stop = Stop::new();
            reads = 0;
            let before = budget.used();
            let read = trim_passes(&curve, whole, 0.5, near, tol, &mut |units| {
                assert!(units <= 17, "{units} spans in one read");
                reads += 1;
                if reads == stop_at {
                    stop.set();
                }
                metered(&mut budget, &stop, units)
            });
            (read, reads, budget.used() - before)
        };
        let (read, _, spans) = walk(0);
        assert_eq!(read.unwrap(), Proved::No);
        assert!(spans >= u64::from(n), "{spans} units for {n} spans");
        if rational {
            assert!(spans > last, "{spans} after {last}");
            last = spans;
        }
        let stop_at = if n == 64 { 5 } else { 10 };
        let (read, reads, _) = walk(stop_at);
        assert!(matches!(read, Err(LocalError::Stopped)), "{read:?}");
        assert_eq!(reads, stop_at);
    }
}

/// Two pairs of places 0.00016 apart in what they move, just within the tie, on a gap 1024 long:
/// a plain sum says past it or within it with the end that comes first (t2's numbers).
#[test]
fn a_tie_does_not_turn_on_the_end_named_first() {
    let body = block(&upright(), [1.; 3], Document::default());
    let (tol, p) = (2e-5, |x, y| Point3::new(x, y, 0.));
    let a = [p(0., 0.), p(0.000_113_137_085_170_866_94, 1.)];
    let b = [p(-512., 3.), p(512., 3.)];
    let (at_a, at_b) = ([p(1., 0.), p(-1., 0.)], [p(0., 3.)]);
    let plain = |x: Point3, first: [Point3; 2], y: Point3, then: [Point3; 2]| {
        x.distance(first[0]) + x.distance(first[1]) + y.distance(then[0]) + y.distance(then[1])
    };
    let by = |x: f64, y: f64| x - y > 8. * tol;
    let one = by(plain(at_a[1], a, at_b[0], b), plain(at_a[0], a, at_b[0], b));
    let two = by(plain(at_b[0], b, at_a[1], a), plain(at_b[0], b, at_a[0], a));
    assert!(one && !two, "the plain sums this is about");
    let back = |x: [Point3; 2]| [x[1], x[0]];
    for (old, places) in [
        ([a, b], [&at_a[..], &at_b[..]]),
        ([b, a], [&at_b[..], &at_a[..]]),
        ([back(a), back(b)], [&back(at_a)[..], &at_b[..]]),
        ([back(b), a], [&at_b[..], &back(at_a)[..]]),
    ] {
        let pairs = in_order(&body, old, places, tol);
        let (kept, other) = (pairs[0], pairs[1]);
        assert!([kept.a.x, kept.b.x].contains(&1.), "{kept:?}");
        assert!(!other.past(&kept, tol), "{other:?}");
    }
    // Four tolerances more, and the other is out whichever end comes first.
    let a = [a[0], p(a[1].x + 4. * tol, 1.)];
    for (old, places) in [
        ([a, b], [&at_a[..], &at_b[..]]),
        ([b, a], [&at_b[..], &at_a[..]]),
    ] {
        let pairs = in_order(&body, old, places, tol);
        assert!(pairs[1].past(&pairs[0], tol));
    }
}

/// One spoke whose old end stands half way between the two places it could close at, both on the
/// section and both leaving it a length: neither is the answer. Moved a little, or with the other
/// place off the section or past the spoke's far end, there is one.
#[test]
fn two_places_that_close_as_well_are_rivals() {
    use super::slide::tests::{Step, with_errors};
    use super::{Closing, Ranked, closing};
    let doc = Document::default();
    let body = block(&upright(), [1.; 3], doc);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        &body,
        (doc.resolution(), 2e-5),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let edge = body.edges().next().unwrap();
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        unreachable!()
    };
    let spokes = [(edge.id(), curve.clone())];
    let (a, b) = (edge.start(), edge.end());
    let along = b.point() - a.point();
    let aside = Vec3::new(along.y, along.z, along.x);
    let on = |k: f64| a.point() + along * k;
    let xyz = |q: Point3| [q.x, q.y, q.z];
    let found = [straight(xyz(on(-4.)), xyz(on(4.)), Contact::Transversal)];
    let old = [[a.point(); 2], [b.point(); 2]];
    let ids = [[a.id(); 2], [b.id(); 2]];
    for (other, rival) in [
        (on(-0.25), true),
        (on(-0.25 - 7e-5), true),
        (on(-0.25 - 9e-5), false),
        (on(-0.25) + aside * 1e-4, false),
    ] {
        for at_a in [[on(0.25), other], [other, on(0.25)]] {
            for swap in [false, true] {
                let (mut old, mut ids) = (old, ids);
                let at_b = [b.point()];
                let mut places = [&at_a[..], &at_b[..]];
                if swap {
                    old.reverse();
                    ids.reverse();
                    places.reverse();
                }
                let (mut budget, tol) = (Budget::unlimited(), work.tol);
                let pairs = Ranked::new(&mut budget, &stop, old, ids, places, tol).unwrap();
                let prior = BTreeMap::new();
                let got = closing(&mut work, &found, &spokes, &prior, ids, &pairs, true);
                match got.unwrap() {
                    Closing::Tied => assert!(rival, "{other:?}"),
                    Closing::One(p, _) => {
                        assert!(!rival && [p.a, p.b].contains(&on(0.25)), "{other:?}");
                    }
                    Closing::None => panic!("{other:?}"),
                }
            }
        }
    }
    // A place past the far end turns the spoke back and leaves it nothing. As near as the one at 0.5
    // it is no rival; no farther one stands in for it.
    for (from, want) in [(1.2, "half"), (1.25, "half"), (1.3, "none")] {
        let old = [[on(from); 2], [b.point(); 2]];
        let places = [&[on(0.5), on(2.)][..], &[b.point()]];
        let mut budget = Budget::unlimited();
        let pairs = Ranked::new(&mut budget, &stop, old, ids, places, work.tol).unwrap();
        let prior = BTreeMap::new();
        let got = closing(&mut work, &found, &spokes, &prior, ids, &pairs, true).unwrap();
        let is = match got {
            Closing::One(p, _) if p.a == on(0.5) => "half",
            Closing::One(..) => "past the end",
            Closing::Tied => "tied",
            Closing::None => "none",
        };
        assert_eq!(is, want, "from {from}");
    }
    // Three places, each as near as the one before by the tie, the last farther than the first: at the
    // first nothing is left, at the second the ends pass each other. Those as near as the first are
    // asked, and the last is not, though it closes. As near as the first it is the answer.
    let tol = work.tol;
    let (none, half) = (on(2.), on(0.5));
    for (step, want) in [(3.5, "refused"), (1.5, "half")] {
        let (from, mid) = (on(1.25 + step * tol), on(0.5 + step * tol));
        let at_mid = Step::Moved(a.id(), [mid.x, mid.y, mid.z].map(f64::to_bits));
        for passed in [
            ReplaceRefusal::EndsPassed { edge: edge.id() },
            ReplaceRefusal::SeamPassed { vertex: a.id() },
        ] {
            for (swap, trimmed) in [(false, true), (true, true), (false, false), (true, false)] {
                let (mut old, mut ids) = ([[from; 2], [b.point(); 2]], ids);
                let (at_a, at_b) = ([half, none, mid], [b.point()]);
                let mut places = [&at_a[..], &at_b[..]];
                if swap {
                    old.reverse();
                    ids.reverse();
                    places.reverse();
                }
                let mut own = Budget::unlimited();
                let pairs = Ranked::new(&mut own, &stop, old, ids, places, tol).unwrap();
                let mut walk = pairs.walk();
                let mut next = || walk.next(&mut own, &stop).unwrap().unwrap();
                let [first, second, third] = [next(), next(), next()];
                assert!([first.a, first.b].contains(&none) && [second.a, second.b].contains(&mid));
                assert!(!second.past(&first, tol) && !third.past(&second, tol));
                assert_eq!(third.past(&first, tol), want == "refused");
                let prior = BTreeMap::new();
                let given = vec![(at_mid, passed.clone().into())];
                let got = with_errors(&stop, given, || {
                    closing(&mut work, &found, &spokes, &prior, ids, &pairs, trimmed)
                });
                let is = match &got {
                    Ok(Closing::One(p, _)) if [p.a, p.b].contains(&half) => "half",
                    // for the caller's own trims to refuse
                    Ok(Closing::One(p, None)) if !trimmed && [p.a, p.b].contains(&mid) => "refused",
                    Err(LocalError::Refused(LocalRefusal::Replace(e))) if *e == passed => "refused",
                    _ => "another",
                };
                assert_eq!(is, want, "{passed:?} {swap} {trimmed}: {got:?}");
            }
        }
    }
}

/// One spoke whose moved end could go to its other end, where nothing is left of it, or half way
/// there. No farther place stands in for the one that leaves nothing, and one as near that closes is
/// the answer.
#[test]
fn no_farther_place_stands_in_where_a_spoke_shrinks_to_nothing() {
    use super::{Closing, Ranked, closing};
    let doc = Document::default();
    let body = block(&upright(), [1.; 3], doc);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        &body,
        (doc.resolution(), 2e-5),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let edge = body.edges().next().unwrap();
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        unreachable!()
    };
    let spokes = [(edge.id(), curve.clone())];
    let (a, c) = (edge.start(), edge.end());
    let b = body
        .vertices()
        .find(|v| ![a.id(), c.id()].contains(&v.id()));
    let b = b.unwrap();
    let on = |k: f64| a.point() + (c.point() - a.point()) * k;
    let xyz = |q: Point3| [q.x, q.y, q.z];
    let (none, half) = (c.point(), on(0.5));
    let found = [none, half].map(|q| straight(xyz(q), xyz(b.point()), Contact::Transversal));
    let ids = [[a.id(); 2], [b.id(); 2]];
    // With the spokes trimmed later, the place that leaves nothing is given for those trims to refuse.
    // A carried vertex that moves the far end on gives it a length: it is a place like any other.
    let on_further = BTreeMap::from([(c.id(), on(2.))]);
    for (prior, trimmed, wants) in [
        (BTreeMap::new(), true, ["half", "half", "none"]),
        (BTreeMap::new(), false, ["half", "half", "the end"]),
        (on_further.clone(), true, ["half", "tied", "the end"]),
        (on_further, false, ["half", "tied", "the end"]),
    ] {
        for (from, want) in [0.7, 0.75, 0.8].into_iter().zip(wants) {
            let old = [[on(from); 2], [b.point(); 2]];
            for at_a in [[none, half], [half, none]] {
                for swap in [false, true] {
                    let (mut old, mut ids, at_b) = (old, ids, [b.point()]);
                    let mut places = [&at_a[..], &at_b[..]];
                    if swap {
                        old.reverse();
                        ids.reverse();
                        places.reverse();
                    }
                    let mut own = Budget::unlimited();
                    let pairs = Ranked::new(&mut own, &stop, old, ids, places, work.tol).unwrap();
                    let got = closing(&mut work, &found, &spokes, &prior, ids, &pairs, trimmed);
                    let is = match got.unwrap() {
                        Closing::One(p, _) if [p.a, p.b].contains(&half) => "half",
                        Closing::One(..) => "the end",
                        Closing::Tied => "tied",
                        Closing::None => "none",
                    };
                    assert_eq!(is, want, "from {from}, trimmed {trimmed}");
                }
            }
        }
    }
}

/// What `meet_edge` says of the gap `cap` leaves in `body`, a run for each of its four sides, between
/// the side `on` and the one across; the lift of the carried seams given `error`. With `stray` a seam
/// is carried that stands on neither side. `apart` are places of the spokes' far ends already moved.
fn met_on(
    body: &Brep,
    cap: FaceId,
    on: FaceId,
    apart: &[(Point3, Point3)],
    (stray, error): (bool, Option<LocalError>),
) -> Result<bool, LocalError> {
    use super::slide::tests::{Step, with_errors};
    let doc = Document::default();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let of = (doc.resolution(), doc.resolution().xsect().mm());
    let mut work = planning(body, of, &mut budget, &stop, Distances::Automatic);
    work.held = Held::of(body, &[cap]);
    let gone = BTreeSet::from([cap]);
    let cycles = super::cycles(&super::bounds(&work, &gone).unwrap().0).unwrap();
    let runs: Vec<super::Run> = cycles[0]
        .iter()
        .map(|b| super::Run {
            face: b.face,
            bounds: vec![*b],
            junction: b.to,
        })
        .collect();
    assert_eq!(runs.len(), 4);
    let spokes: Vec<(EdgeId, Curve)> = runs
        .iter()
        .map(|r| {
            let off = |e: &scx_brep::Edge<'_>| {
                e.ends().contains(&r.junction) && e.fins().all(|f| f.face != cap)
            };
            let e = body.edges().find(off).unwrap();
            let EdgeShape::Curve { curve, .. } = e.shape() else {
                unreachable!()
            };
            (e.id(), curve.clone())
        })
        .collect();
    let t = runs.iter().position(|r| r.face == on).unwrap() % 2;
    let carried: Vec<super::Carry> = stray
        .then(|| super::Carry {
            run: t + 1,
            after: 0,
            vertex: runs[t].junction,
            seam: spokes[t].0,
            curve: spokes[t].1.clone(),
        })
        .into_iter()
        .collect();
    let corners = work.work_box(&BTreeSet::new()).unwrap();
    let prior: BTreeMap<_, _> = apart
        .iter()
        .map(|(from, to)| {
            let mut all = body.vertices();
            let v = all.find(|v| v.point().distance(*from) < 1e-6).unwrap();
            (v.id(), *to)
        })
        .collect();
    let errors = error.into_iter().map(|e| (Step::Lift, e)).collect();
    with_errors(&stop, errors, || {
        super::meet_edge(&mut work, &runs, &spokes, &carried, &corners, t, &prior)
    })
    .map(|made| made.is_some())
}

/// An error met while the carried seams are run on is the answer, though the pairs alone would have
/// said there is no edge (the four sides of a cut pyramid meet in a point) or no one edge (half of a
/// drum with a flat, cut through the flat's middle, its far ends moved past both crossings of the
/// flat and the drum: as near, both close). Seams that reach no new edge are no error, and leave both
/// answers as they are.
#[test]
fn an_error_of_the_carried_seams_is_told_before_any_answer_of_the_pairs() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let at =
        |s: f64, z: f64| [(-s, -s), (s, -s), (s, s), (-s, s)].map(|(x, y)| Point3::new(x, y, z));
    let points = [at(4., 0.), at(2., 4.)].concat();
    let mut rings = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
    rings.extend((0..4).map(|i| vec![i, (i + 1) % 4, (i + 1) % 4 + 4, i + 4]));
    let cut = scx_make::polyhedron(&points, &rings, cx).unwrap().body;
    let mm = Length::from_mm;
    let drum = scx_make::cylinder(&upright(), mm(5.), mm(4.), cx)
        .unwrap()
        .body;
    let frame = Frame::new(Point3::new(0., 3., -1.), Vec3::Z, Vec3::X).unwrap();
    let corner = block(&frame, [3.5, 20., 6.], doc);
    let half = both(&drum, &corner, scx_boolean::BooleanOp::Intersect, doc);
    let up = 12.75_f64.sqrt();
    let apart: Vec<(Point3, Point3)> = [0., 4.]
        .into_iter()
        .flat_map(|z| {
            let p = |x, y| Point3::new(x, y, z);
            [(p(3.5, 3.), p(6., 3.)), (p(3.5, up), p(5., 0.))]
        })
        .collect();
    let face = |b: &Brep, test: &dyn Fn(Point3) -> bool| {
        let on = |f: &Face<'_, Finished>| f.uses().all(|u| test(u.start().point()));
        b.faces().find(on).unwrap().id()
    };
    let top = face(&cut, &|p| p.z > 3.9);
    let side = face(&cut, &|p| p.x > 1.9 && (p.x - 4. + p.z / 2.).abs() < 1e-9);
    let middle = face(&half, &|p| p.x.abs() < 1e-9);
    let flat = face(&half, &|p| (p.y - 3.).abs() < 1e-9);

    let spent = Budget::new(0).charge(1).unwrap_err();
    let errors: [LocalError; 3] = [
        LocalError::Stopped,
        CurveError::Exhausted(spent).into(),
        LocalDefect::NoBox.into(),
    ];
    assert!(errors[1].spent());
    for stray in [false, true] {
        let none = met_on(&cut, top, side, &[], (stray, None));
        assert!(matches!(none, Ok(false)), "{none:?}");
        let tied = met_on(&half, middle, flat, &apart, (stray, None));
        assert!(format!("{tied:?}").contains("Ambiguous"), "{tied:?}");
        for e in &errors {
            for (b, cap, on, apart) in [
                (&cut, top, side, &[][..]),
                (&half, middle, flat, &apart[..]),
            ] {
                let got = met_on(b, cap, on, apart, (stray, Some(e.clone())));
                assert_eq!(format!("{:?}", got.unwrap_err()), format!("{e:?}"));
            }
        }
    }
}

/// Every pair of places in [`super::Ranked`]'s order, the ends' junctions two of `body`'s.
fn in_order(
    body: &Brep,
    old: [[Point3; 2]; 2],
    places: [&[Point3]; 2],
    tol: f64,
) -> Vec<super::Pair> {
    let v: Vec<_> = body.vertices().take(2).map(scx_brep::Vertex::id).collect();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let ids = [[v[0]; 2], [v[1]; 2]];
    let pairs = super::Ranked::new(&mut budget, &stop, old, ids, places, tol).unwrap();
    let mut walk = pairs.walk();
    core::iter::from_fn(|| walk.next(&mut budget, &stop).unwrap()).collect()
}

/// A thousand places at each end make a million pairs. They are read one at a time, each on the
/// caller's budget and stop, and only as many are held as one end has places.
#[test]
fn pairs_of_places_are_read_on_the_callers_budget_and_stop() {
    use super::Ranked;
    let body = block(&upright(), [1.; 3], Document::default());
    let v: Vec<_> = body.vertices().take(2).map(scx_brep::Vertex::id).collect();
    let ids = [[v[0]; 2], [v[1]; 2]];
    let x = |x: f64| Point3::new(x, 0., 0.);
    let old = [[x(0.), x(1.)], [x(1.), x(2.)]];
    let lists = |n: u32| {
        let at = |by: f64| {
            (0..n)
                .map(|i| x(f64::from(i) / 8. + by))
                .collect::<Vec<_>>()
        };
        [at(0.), at(1. / 16.)]
    };
    let tol = 2e-5;
    let spent = |e: &LocalError| e.spent() && !matches!(e, LocalError::Stopped);
    let n = 1024_u32;
    let [a, b] = lists(n);
    let go = Stop::new();
    let new = |budget: &mut Budget, stop: &Stop| Ranked::new(budget, stop, old, ids, [&a, &b], tol);
    // Too little for the places, then for ten pairs.
    let places = u64::from(2 * n);
    let short = new(&mut Budget::new(places - 1), &go).err().unwrap();
    assert!(spent(&short), "{short:?}");
    let mut budget = Budget::new(places + 10);
    let pairs = new(&mut budget, &go).unwrap();
    let mut walk = pairs.walk();
    for _ in 0..10 {
        assert!(walk.next(&mut budget, &go).unwrap().is_some());
        assert!(walk.next.len() <= a.len());
    }
    let short = walk.next(&mut budget, &go).unwrap_err();
    assert!(spent(&short), "{short:?}");
    // Stopped on the way, and before the first place.
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let mut walk = pairs.walk();
    assert!(walk.next(&mut budget, &stop).unwrap().is_some());
    stop.set();
    assert!(matches!(
        walk.next(&mut budget, &stop),
        Err(LocalError::Stopped)
    ));
    assert_eq!(budget.used(), 1);
    assert!(matches!(new(&mut budget, &stop), Err(LocalError::Stopped)));

    // Small lists whole: a unit a place and a pair, in the order the pairs' own moves give.
    let [a, b] = lists(12);
    let read = |limit: u64| {
        let mut budget = Budget::new(limit);
        let pairs = Ranked::new(&mut budget, &go, old, ids, [&a, &b], tol)?;
        let (mut walk, mut all) = (pairs.walk(), Vec::new());
        while let Some(p) = walk.next(&mut budget, &go)? {
            all.push(p);
        }
        Ok::<_, LocalError>(all)
    };
    let all = read(24 + 144).unwrap();
    assert_eq!(all.len(), 144);
    assert!(all.windows(2).all(|w| w[0].moves.lo <= w[1].moves.lo));
    let seen: BTreeSet<_> = all
        .iter()
        .map(|p| [p.a.x.to_bits(), p.b.x.to_bits()])
        .collect();
    assert_eq!(seen.len(), 144);
    assert!(spent(&read(24 + 143).unwrap_err()));
}

/// Two places that either end could take, the same move both ways round, on an arc whose ends
/// pass each other one way round (t2's case). The other way is the answer, whatever the order of
/// the places or the ends. Two places alike that both make the ends pass are refused.
#[test]
fn of_two_places_alike_the_one_that_closes_is_taken() {
    use super::slide::tests::{Step, with_errors};
    use super::{Closing, DeleteUnsupported, Ranked, closing};
    let doc = Document::default();
    let mm = Length::from_mm;
    let mut pc = PlainCx::new();
    let drum = scx_make::cylinder(&upright(), mm(10.), mm(4.), &mut pc.cx(&doc)).unwrap();
    // Half the drum, y > 0: an arc over it from x = 10 to x = -10.
    let at = Frame::new(Point3::new(-20., 0., -1.), Vec3::Z, Vec3::X).unwrap();
    let half = block(&at, [40., 20., 6.], doc);
    let body = both(&drum.body, &half, scx_boolean::BooleanOp::Intersect, doc);
    let arc = body
        .edges()
        .find(|e| {
            let curve = matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            );
            curve && e.start().point().z.abs() < 1e-9 && e.end().point().z.abs() < 1e-9
        })
        .unwrap();
    let EdgeShape::Curve { curve, .. } = arc.shape() else {
        unreachable!()
    };
    let spokes = [(arc.id(), curve.clone())];
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut work = planning(
        &body,
        (doc.resolution(), 2e-5),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let (left, right) = (Point3::new(-6., 8., 0.), Point3::new(6., 8., 0.));
    let low = Point3::new(75_f64.sqrt(), 5., 0.);
    let xyz = |q: Point3| [q.x, q.y, q.z];
    let found = [(left, right), (left, low), (right, low)]
        .map(|(p, q)| straight(xyz(p), xyz(q), Contact::Transversal));
    let old = |y: f64| [Point3::new(0., y, -1.), Point3::new(0., y, 1.)];
    let prior = BTreeMap::new();
    let (s, e) = (arc.start().id(), arc.end().id());
    let both_ways = [left, right];
    // Which of the arc's ends leaves the end that was at y = 7, and where the other may go.
    for (ids, other, want) in [
        ([s, e], &both_ways[..], Some(right)),
        ([e, s], &both_ways[..], Some(right)),
        ([s, e], &[low][..], None),
    ] {
        let ids = ids.map(|v| [v; 2]);
        for turned in [false, true] {
            for (a_back, b_back) in [(false, false), (false, true), (true, false), (true, true)] {
                let (mut a, mut b) = (both_ways.to_vec(), other.to_vec());
                if a_back {
                    a.reverse();
                }
                if b_back {
                    b.reverse();
                }
                let (mut old, mut ids) = ([old(7.), old(9.)], ids);
                let mut places = [&a[..], &b[..]];
                if turned {
                    old.reverse();
                    ids.reverse();
                    places.reverse();
                }
                let mut own = Budget::unlimited();
                let pairs = Ranked::new(&mut own, &stop, old, ids, places, 2e-5).unwrap();
                match closing(&mut work, &found, &spokes, &prior, ids, &pairs, true) {
                    Ok(Closing::One(p, Some(_))) => {
                        let start = if ids[0][0] == s { p.a } else { p.b };
                        assert_eq!(Some(start), want);
                    }
                    Err(e) => assert!(
                        want.is_none() && format!("{e:?}").contains("EndsPassed"),
                        "{e:?}"
                    ),
                    got => panic!("{got:?}"),
                }
            }
        }
    }
    // The way the ends pass gives another error in place of that: undecided, it is the answer
    // beside the way that closes, asked first or second, with the spokes trimmed here or later.
    let gone = Step::Moved(s, [left.x, left.y, left.z].map(f64::to_bits));
    let errors: [LocalError; 2] = [
        LocalDefect::Boundary.into(),
        DeleteUnsupported::Junction { vertex: s }.into(),
    ];
    let mut first = BTreeSet::new();
    for ids in [[s, e], [e, s]] {
        let ids = ids.map(|v| [v; 2]);
        let mut own = Budget::unlimited();
        let places = [&both_ways[..]; 2];
        let pairs = Ranked::new(&mut own, &stop, [old(7.), old(9.)], ids, places, 2e-5).unwrap();
        let top = pairs.walk().next(&mut own, &stop).unwrap().unwrap();
        first.insert((if ids[0][0] == s { top.a } else { top.b }) == left);
        for trimmed in [false, true] {
            let mut ask = || closing(&mut work, &found, &spokes, &prior, ids, &pairs, trimmed);
            let Ok(Closing::One(p, trims)) = ask() else {
                panic!("{ids:?}")
            };
            assert_eq!(if ids[0][0] == s { p.a } else { p.b }, right);
            assert_eq!(trims.is_some(), trimmed);
            for error in &errors {
                let got = with_errors(&stop, vec![(gone, error.clone())], &mut ask);
                assert_eq!(format!("{:?}", got.unwrap_err()), format!("{error:?}"));
            }
        }
    }
    assert_eq!(first.len(), 2, "each way is asked first once");
}

#[test]
fn a_split_wall_must_clear_the_whole_heal_including_its_seam() {
    let doc = Document::default();
    let frame = Frame::new(Point3::new(1., 2., 3.), Vec3::Z, Vec3::X).unwrap();
    // At z=4 all four walls have radius 1.65. The last cone also
    // touches the axis at its apex, which must never be cleared.
    let cone = |r, s| {
        scx_make::cone(&frame, [mm(r), mm(s)], mm(5.), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    for b in [
        cylinder_side(Vec3::Z, Vec3::X),
        cone(1.55, 2.05),
        cone(1.75, 1.25),
        cone(2.0625, 0.),
    ] {
        check_wall_clearance(&b);
    }
}

fn check_wall_clearance(b: &Brep) {
    let id = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
        .unwrap()
        .id();
    let res = b.resolution();
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let mut work = planning(
        b,
        (res, res.xsect().mm()),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let point = |x, y| Extent3d::hull([Point3::new(x, y, 4.)]).unwrap();
    // The full box covers the centre, but the wall does not.
    let middle = point(1., 2.);
    assert!(apart(&mut work, id, &middle).unwrap());
    for contact in [
        point(2.65, 2.),
        point(1., 3.65),
        point(-0.65, 2.),
        point(1., 0.35),
    ] {
        assert!(!apart(&mut work, id, &contact).unwrap());
        assert!(!apart(&mut work, id, &middle.union(contact)).unwrap());
    }
    let top = Extent3d::hull([Point3::new(1., 2., 8.)]).unwrap();
    let at_apex = b.vertices().any(|v| v.point() == Point3::new(1., 2., 8.));
    assert_eq!(apart(&mut work, id, &top).unwrap(), !at_apex);
    let mut none = Budget::new(0);
    let mut limited = planning(
        b,
        (res, res.xsect().mm()),
        &mut none,
        &stop,
        Distances::Automatic,
    );
    assert!(apart(&mut limited, id, &middle).is_err());
    stop.set();
    assert!(matches!(
        apart(&mut work, id, &middle),
        Err(LocalError::Stopped)
    ));
}

/// The clearance in world coordinates of a heal that adds the box `hull` and no edge.
fn apart(work: &mut Work<'_, '_>, id: FaceId, hull: &Extent3d) -> Result<bool, LocalError> {
    super::split_wall_apart(work, id, (Held::WORLD, hull), (&[], &Plan::default()))
}

/// The wall of `b`.
fn curled(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
        .unwrap()
        .id()
}

/// Each use of the wall is polled and paid before its rim is read, so a rim cut in many edges
/// neither runs past a short grant nor past a stop.
#[test]
fn a_split_walls_rim_is_paid_and_polled_before_it_is_read() {
    let mut b = cylinder_side(Vec3::Z, Vec3::X);
    for i in 1..12 {
        let rim = b.edges().find_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                interval,
            } if interval.length() > 0.3 => Some((e.id(), interval.mid())),
            _ => None,
        });
        let Some((e, at)) = rim else { panic!("{i}") };
        let mut d = b.edit();
        d.split_edge(e, at).unwrap();
        b = d.finish(&Document::default()).unwrap().0;
    }
    let id = curled(&b);
    let uses = b.face(id).unwrap().uses().count() as u64;
    assert!(uses > 12, "{uses}");
    let res = b.resolution();
    let middle = Extent3d::hull([Point3::new(1., 2., 4.)]).unwrap();
    let stop = Stop::new();
    let ask = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let mut work = planning(
            &b,
            (res, res.xsect().mm()),
            &mut budget,
            stop,
            Distances::Automatic,
        );
        let got = apart(&mut work, id, &middle);
        (got, budget.used())
    };
    let (got, whole) = ask(u64::MAX, &stop);
    assert!(got.unwrap());
    // the uses, then at least one halving
    assert!(whole > uses);
    // a grant that ends inside the walk ends it at the next use, not after the reading
    for limit in [0, 1, uses - 1] {
        let (got, used) = ask(limit, &stop);
        assert!(got.is_err());
        assert_eq!(used, limit + 1);
    }
    // one that covers the walk alone ends at the first halving, and the exact one is enough
    let (got, used) = ask(uses, &stop);
    assert!(got.is_err());
    assert_eq!(used, uses + 1);
    assert!(ask(whole, &stop).0.unwrap());
    stop.set();
    let (got, used) = ask(u64::MAX, &stop);
    assert!(matches!(got, Err(LocalError::Stopped)));
    assert_eq!(used, 0);
}

/// Neither a wall that encloses the heal's box from all sides nor one inside it is told apart by
/// its vertices or its own box alone: round a small heal it is clear, and one the heal's box
/// swallows never is.
#[test]
fn a_wall_round_a_heal_is_clear_and_one_inside_it_is_not() {
    let b = cylinder_side(Vec3::Z, Vec3::X);
    let id = curled(&b);
    let res = b.resolution();
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let mut work = planning(
        &b,
        (res, res.xsect().mm()),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let cube = |half: f64| {
        let c = Point3::new(1., 2., 5.5);
        let d = Vec3::new(half, half, half);
        Extent3d::hull([c - d, c + d]).unwrap()
    };
    // The wall of radius 1.65 goes round the cube of half side 0.5, and the cube of 3 holds it.
    assert!(apart(&mut work, id, &cube(0.5)).unwrap());
    assert!(!apart(&mut work, id, &cube(3.)).unwrap());
    // One wholly inside the heal's box that no part's box crosses the side of.
    assert!(!apart(&mut work, id, &cube(300.)).unwrap());
}

/// The gap asked for grows with how far out the body stands, by the rounding of the boxes and,
/// in a turned frame, of the turn: a gap the rounding could have made proves nothing.
#[test]
fn a_split_wall_far_out_needs_the_gap_its_rounding_could_make() {
    for turned in [false, true] {
        let mut first = None;
        for out in [0., 1e5, 5e6, 1_073_741_824.] {
            let doc = Document::default();
            let at = Point3::new(out, -out, 0.);
            let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let b = scx_make::cylinder(&f, mm(2.), mm(5.), &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            let (s, c) = (fmath::sin(0.3), fmath::cos(0.3));
            let held = if turned {
                Held::along([Vec3::new(c, s, 0.), Vec3::new(-s, c, 0.), Vec3::Z])
            } else {
                Held::WORLD
            };
            let id = curled(&b);
            let res = b.resolution();
            let (stop, mut budget) = (Stop::new(), Budget::unlimited());
            let mut work = planning(
                &b,
                (res, res.xsect().mm()),
                &mut budget,
                &stop,
                Distances::Automatic,
            );
            if out > 1e9 {
                // The axis is 2 mm from the wall, but a rail fitted there would fail the check.
                let hull = held.hull([at + Vec3::Z * 2.]).unwrap();
                let plan = (&[][..], &Plan::default());
                let clear = super::split_wall_apart(&mut work, id, (held, &hull), plan);
                assert!(!clear.unwrap(), "{turned}");
                continue;
            }
            // The least gap taken, a point inside the wall towards the frame's own x: halved to
            // far below the figures compared.
            let along = if turned { Vec3::new(c, s, 0.) } else { Vec3::X };
            let mut gap = [0., 1.];
            for _ in 0..60 {
                let mid = 0.5 * (gap[0] + gap[1]);
                let p = at + along * (2. - mid) + Vec3::Z * 2.;
                let hull = held.hull([p]).unwrap();
                let plan = Plan::default();
                let clear =
                    super::split_wall_apart(&mut work, id, (held, &hull), (&[], &plan)).unwrap();
                gap[usize::from(clear)] = mid;
            }
            assert!(gap[1] < 0.5, "{turned} {out}: {gap:?}");
            // The arcs' own boxes cost the same wherever the body stands but for their rounding;
            // the rest is the heal's drift, of at least twice the origin's coordinates as the
            // frame has them.
            let near = *first.get_or_insert(gap[1]);
            let more = gap[1] - near;
            assert!(more >= held.drift(3.5 * out), "{turned} {out}: {more:e}");
            assert!(
                more <= held.drift(40. * out) + 1e-12,
                "{turned} {out}: {more:e}"
            );
        }
    }
}

/// A cylinder's `u` is a length: scaled with its radius by a turn whose axes are a rounding off
/// unit, a `u` of `2^40` stands at another angle, and a box of the turned cylinder missed the
/// wall by 1.4e-4 mm (t2's case). The parts of a wall are enclosed on its own parameters, and a
/// turned box holds the places it had.
#[test]
fn a_wall_many_turns_round_is_not_lost_in_a_turned_frame() {
    let far = 1_099_511_627_776.0; // 2^40
    let c = Cylinder::new(Frame::WORLD, mm(10.), Sense::Forward).unwrap();
    let wall = Surface::Cylinder(c);
    let uv = Extent2d::from_bounds(far, 0., far + 0.25, 1.).unwrap();
    let k = 1. + 4. * f64::EPSILON;
    let f = Frame::from_axes(
        Point3::ORIGIN,
        Vec3::new(0.6 * k, 0.8 * k, 0.),
        Vec3::new(0., 0., k),
    )
    .unwrap();
    let held = Held::along([*f.x(), *f.y(), *f.z()]);
    let on = c.point(uv.min());
    let seen = held.point(on);
    assert!((seen.x + 7.766_927_843_743_141).abs() < 1e-13, "{seen:?}");
    let [first, second] = super::halves(&uv, 0).map(Option::unwrap);
    // The point is the first part's own corner, and the two share the middle.
    for (part, at) in [
        (first, uv.min()),
        (first, Point2::new(first.max().x, 1.)),
        (second, second.min()),
        (second, uv.max()),
    ] {
        let p = held.point(c.point(at));
        for b in [
            held.surface_grown(&wall, part, 0.).unwrap(),
            held.surface(&wall, part).unwrap(),
        ] {
            assert!(b.contains_point(p, 1e-13), "{p:?} {b:?}");
            // tight still: the part is an eighth of a millimetre of arc
            assert!(b.size().x < 0.13 && b.size().y < 0.13, "{b:?}");
        }
    }
    // A heal at the point is met at any allowance; one 1e-3 mm off the wall on either side is
    // clear by the 3e-5 asked for.
    let body = block(&upright(), [1.; 3], Document::default());
    let res = body.resolution();
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let mut work = planning(
        &body,
        (res, res.xsect().mm()),
        &mut budget,
        &stop,
        Distances::Automatic,
    );
    let mut ask = |p: Point3, grow: f64| {
        let over = held.hull([p]).unwrap();
        super::parts_apart(&mut work, held, (&wall, uv), grow, &over).unwrap()
    };
    let out = Vec3::new(on.x, on.y, 0.) * 0.1;
    assert!(!ask(on, 3e-5));
    assert!(!ask(on + out * 2e-5, 3e-5));
    assert!(ask(on + out * 1e-3, 3e-5));
    assert!(ask(on - out * 1e-3, 3e-5));
    // no number is no allowance
    for grow in [f64::NAN, f64::INFINITY, -1.] {
        assert!(!ask(on + out * 1e-3, grow));
    }
}

/// Every control point the clearance reads in a turned frame is paid and polled before it is
/// read: a new edge's, and a deleted net's.
#[test]
fn a_heals_control_points_are_paid_before_they_are_read() {
    let turned = Held::along([Vec3::new(0.6, 0.8, 0.), Vec3::new(-0.8, 0.6, 0.), Vec3::Z]);
    let mut b = cylinder_side(Vec3::Z, Vec3::X);
    let id = curled(&b);
    let face = b.face(id).unwrap();
    let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
    let mut poles = net.points().points().len();
    let edges = face.uses().count();
    let mut d = b.edit();
    d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    b = d.finish(&Document::default()).unwrap().0;
    // a spline of 201 control points as a new edge
    let n = 201_u32;
    let points = (0..n).map(|i| [f64::from(i), 0., 0.]).collect();
    let knots = std::iter::once(0.)
        .chain((0..n).map(f64::from))
        .chain([f64::from(n - 1)])
        .collect();
    let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
    let ends = b.vertices().next().unwrap().id();
    let plan = Plan {
        edges: vec![(
            Curve::Nurbs(Arc::new(line)),
            Extent1d::new(0., 200.).unwrap(),
            [ends; 2],
        )],
        ..Plan::default()
    };
    poles += 201;
    let res = b.resolution();
    let hull = Extent3d::hull([Point3::new(1., 2., 4.)]).unwrap();
    let ask = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let mut work = planning(
            &b,
            (res, res.xsect().mm()),
            &mut budget,
            stop,
            Distances::Automatic,
        );
        let got = super::heal_reach(&mut work, &[id], &plan, (turned, &hull));
        (got.map(|r| r.is_some()), budget.used())
    };
    let stop = Stop::new();
    let (got, whole) = ask(u64::MAX, &stop);
    assert!(got.unwrap());
    // the new edge, the face and its edges, and every control point
    assert_eq!(whole, (1 + 1 + edges + poles) as u64);
    // The new edge's unit, then its points in blocks of 64: a grant ends at the block it does
    // not cover.
    for (limit, used) in [(0, 1), (1, 65), (64, 65), (65, 129), (201, 202)] {
        let (got, spent) = ask(limit, &stop);
        assert!(got.is_err());
        assert_eq!(spent, used, "{limit}");
    }
    let (got, spent) = ask(whole - 1, &stop);
    assert!(got.is_err() && spent == whole);
    assert!(ask(whole, &stop).0.unwrap());
    stop.set();
    let (got, spent) = ask(u64::MAX, &stop);
    assert!(matches!(got, Err(LocalError::Stopped)));
    assert_eq!(spent, 0);
}

/// The largest record of a plan's new edges is kept as they are added, in any order.
#[test]
fn a_plan_keeps_the_largest_record_of_its_new_edges() {
    let of = |x: f64| Arc::new(Recorded::measured(mm(x)).unwrap());
    let mut plan = Plan::default();
    assert_eq!(plan.records.most(), 0.);
    for (i, (own, most)) in [(2e-6, 2e-6), (5e-5, 5e-5), (3e-6, 5e-5)]
        .into_iter()
        .enumerate()
    {
        plan.records.insert(i, of(own));
        assert_eq!(plan.records.most(), most);
        assert_eq!(plan.records.get(i).unwrap().acc.length().mm(), own);
    }
}

/// PF11365. Of the places an open band's end could take, the one that moves its two junctions least
/// counts, unless any other place, not only the next one, moves them alike.
#[test]
fn a_bands_end_is_the_place_that_moves_its_junctions_least() {
    use super::least_moved;
    type Case<'a> = (&'a [(f64, Point3)], Option<Point3>);
    let (tol, p) = (2e-5, |x: f64| Point3::new(x, 0., 0.));
    let ask = |near: &[(f64, Point3)], limit, stop: &Stop| {
        let mut budget = Budget::new(limit);
        (least_moved(near, tol, (&mut budget, stop)), budget.used())
    };
    let go = Stop::new();
    let (near, far) = ((1., p(0.)), (3., p(5.)));
    // the place found again a whole period on
    let again = (1. + 1e-6, p(1e-6));
    // another place as good as the first
    let alike = (1. + 5e-5, p(2.));
    let cases: [Case<'_>; 7] = [
        (&[], None),
        (&[near], Some(near.1)),
        (&[near, far], Some(near.1)),
        (&[far, near], Some(near.1)),
        (&[near, again, far], Some(near.1)),
        (&[near, alike], None),
        (&[near, again, alike], None),
    ];
    for (i, (places, want)) in cases.into_iter().enumerate() {
        let (got, used) = ask(places, u64::MAX, &go);
        assert_eq!(got.unwrap(), want, "case {i}");
        assert_eq!(used, places.len() as u64, "case {i}");
    }
    let three = [near, again, far];
    assert_eq!(ask(&three, 3, &go).0.unwrap(), Some(near.1));
    let short = ask(&three, 2, &go).0.unwrap_err();
    assert!(short.spent(), "{short:?}");
    // the last of a long list ties, and the second look at it is not paid again
    let mut long = vec![far; 1000];
    long[0] = near;
    assert_eq!(ask(&long, 1000, &go).0.unwrap(), Some(near.1));
    long[999] = alike;
    assert_eq!(ask(&long, 1000, &go).0.unwrap(), None);
    let set = Stop::new();
    set.set();
    let stopped = ask(&three, u64::MAX, &set).0;
    assert!(matches!(stopped, Err(LocalError::Stopped)), "{stopped:?}");
}

/// PF11365. Whether one band's spokes run on past another's end is asked at its two ends alone, and
/// every question is paid, one that says no as well.
#[test]
fn a_bands_spokes_pass_an_end_only_together() {
    use super::{Proved, passes_ends};
    let doc = Document::default();
    let body = block(&upright(), [1.; 3], doc);
    let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).take(4).collect();
    // four spokes from the plane x = 0: the first two cross at (4, 0, 0), the others stay apart
    let line = |y: f64, slope: f64| {
        let way = Vec3::new(1., slope, 0.);
        Curve::Line(scx_curve::Line::new(Point3::new(0., y, 0.), way).unwrap())
    };
    let spokes = [
        line(-1., 0.25),
        line(1., -0.25),
        line(5., 0.),
        line(-5., 0.),
    ];
    let trims = |long: [f64; 4]| -> super::Extended {
        let each = edges.iter().zip(&spokes).zip(long);
        each.map(|((e, c), l)| (*e, (c.clone(), Extent1d::new(0., l).unwrap())))
            .collect()
    };
    let cross = (Point3::new(4., 0., 0.), [edges[0], edges[1]]);
    let apart = (Point3::new(4., 5., 0.), [edges[2], edges[3]]);
    let ask = |long, ends: &[(Point3, [EdgeId; 2])], limit, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let at = (doc.resolution(), 2e-5);
        let mut work = planning(&body, at, &mut budget, stop, Distances::Automatic);
        let read = passes_ends(&mut work, &trims(long), ends);
        (read, budget.used())
    };
    let go = Stop::new();
    let both = [apart, cross];
    for (long, want) in [
        ([9., 9., 9., 9.], Proved::Yes),
        // one spoke ends short of the place, or both do
        ([9., 2., 9., 9.], Proved::No),
        ([2., 2., 9., 9.], Proved::No),
    ] {
        let (read, used) = ask(long, &both, u64::MAX, &go);
        assert_eq!(read.unwrap(), want, "{long:?}");
        assert_eq!(ask(long, &both, used, &go).0.unwrap(), want, "{long:?}");
        let short = ask(long, &both, used - 1, &go).0.unwrap_err();
        assert!(short.spent(), "{long:?}: {short:?}");
    }
    // a long run of questions that all say no
    let many = vec![apart; 1000];
    let (read, used) = ask([9.; 4], &many, u64::MAX, &go);
    assert_eq!(read.unwrap(), Proved::No);
    assert!(used >= 2000, "{used}");
    let set = Stop::new();
    set.set();
    let stopped = ask([9.; 4], &both, u64::MAX, &set).0;
    assert!(matches!(stopped, Err(LocalError::Stopped)), "{stopped:?}");
}

/// PF11365. The starts of a gap's open bands are those the repeated faces leave, for every order of up to
/// eight runs of up to eight faces, against each start read run by run.
#[test]
fn a_gaps_bands_start_where_no_face_comes_round_twice() {
    use super::lone::{Orders, orders};
    // each order once but for the faces' names: a new face has the least number not used yet, and
    // either kind
    fn each(round: &mut Vec<usize>, n: usize, tell: &mut impl FnMut(&[usize])) {
        if round.len() == n {
            if round.first() != round.last() {
                tell(round);
            }
            return;
        }
        let new = round.iter().map(|f| f / 2 + 1).max().unwrap_or(0);
        for f in 0..2 * new + 2 {
            let other = f ^ 1;
            if round.last() != Some(&f) && !round.contains(&other) {
                round.push(f);
                each(round, n, tell);
                round.pop();
            }
        }
    }
    // as the closure reads the runs from one start, a face of even number a plane
    let read = |round: &[usize], t: usize| -> Option<bool> {
        let n = round.len();
        let at = |i: usize| round[(t + i) % n];
        let mut seen = BTreeSet::from([at(0)]);
        let mut back = false;
        for i in 2..n - 1 {
            if !seen.insert(at(i)) {
                back = i == n - 2 && at(i) == at(2) && at(i).is_multiple_of(2);
                if !back {
                    return None;
                }
            }
        }
        (!seen.contains(&at(1)) && !seen.contains(&at(n - 1))).then_some(back)
    };
    let mut count = [0_usize; 3];
    for n in 2..=8 {
        each(&mut Vec::new(), n, &mut |round| {
            let got = orders(round, |f| f.is_multiple_of(2), &mut || Ok(())).unwrap();
            let want: Vec<(usize, bool)> = if n < 5 {
                Vec::new()
            } else {
                (0..n)
                    .filter_map(|t| read(round, t).map(|b| (t, b)))
                    .collect()
            };
            let got = match got {
                Orders::Every => (0..n).map(|t| (t, false)).collect(),
                Orders::Only(starts) => starts,
            };
            assert_eq!(got, want, "{round:?}");
            count[want.len().min(2)] += 1;
        });
    }
    assert!(count.iter().all(|c| *c > 100), "{count:?}");
}

/// PF11365. A long gap whose last runs rule every band out costs one step a run, and is short or stopped
/// at any of them.
#[test]
fn a_long_gaps_late_miss_is_paid_and_stopped() {
    use super::lone::{Orders, orders};
    let n = 20_000;
    let mut round: Vec<usize> = (0..n).collect();
    round[n - 1] = 7;
    let mut used = 0;
    let got = orders(&round, |_| true, &mut || {
        used += 1;
        Ok(())
    });
    assert_eq!(got.unwrap(), Orders::Only(Vec::new()));
    assert_eq!(used, n);
    for cut in [0, 1, n / 2, n - 1] {
        let (mut budget, stop) = (Budget::new(cut as u64), Stop::new());
        let short = orders(&round, |_| true, &mut || {
            super::metered(&mut budget, &stop, 1)
        });
        assert!(short.unwrap_err().spent(), "{cut}");
        // the stop set after `cut` runs ends the walk at the next
        let (mut budget, mut used) = (Budget::unlimited(), 0);
        let stopped = orders(&round, |_| true, &mut || {
            if used == cut {
                stop.set();
            }
            used += 1;
            super::metered(&mut budget, &stop, 1)
        });
        assert!(matches!(stopped, Err(LocalError::Stopped)), "{cut}");
        assert_eq!(used, cut + 1);
    }
}

/// PF11365. A gap is read once however often it is asked, on its own edges alone, and a short grant or a
/// stop at any step of the read is the answer.
#[test]
fn a_gap_is_read_once_for_all_that_ask() {
    use super::lone::alone;
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let n = 200;
    let at = |i: usize| {
        let (s, c) = fmath::sin_cos(core::f64::consts::TAU * (i % n) as f64 / n as f64);
        Point2::new(50. * c, 50. * s)
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let body = scx_make::extrude(
        &Region::new(sides, vec![], doc.resolution()).unwrap(),
        &upright(),
        scx_make::Span::new(mm(0.), mm(5.)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top = body
        .faces()
        .find(|f| f.uses().count() == n && f.uses().all(|u| u.edge().start().point().z > 4.))
        .unwrap()
        .id();
    let steps = |of: &[FaceId]| {
        let mut used = 0_usize;
        let read = alone(&body, &[top], of, &mut || {
            used += 1;
            Ok(())
        });
        assert_eq!(read.unwrap(), None);
        used
    };
    let once = steps(&[top]);
    assert!(once > 3 * n && once < 6 * n, "{once}");
    assert_eq!(steps(&[top; 1000]), once + 999);
    assert_eq!(steps(&[]), 0);
    let go = Stop::new();
    for cut in 0..once {
        let mut budget = Budget::new(cut as u64);
        let short = super::one_band_alone(&body, &[top], &[top], &mut budget, &go);
        assert!(short.unwrap_err().spent(), "{cut}");
        let (stop, mut budget, mut used) = (Stop::new(), Budget::unlimited(), 0);
        let stopped = alone(&body, &[top], &[top], &mut || {
            if used == cut {
                stop.set();
            }
            used += 1;
            super::metered(&mut budget, &stop, 1)
        });
        assert!(matches!(stopped, Err(LocalError::Stopped)), "{cut}");
        assert_eq!(used, cut + 1);
    }
    let mut budget = Budget::new(once as u64);
    let whole = super::one_band_alone(&body, &[top], &[top], &mut budget, &go);
    assert_eq!(whole.unwrap(), None);
}

/// Groups come off in turn, and what one says is kept past the next (row `PF3482`). The groups are
/// given by hand, two rounds of a pocket apart from each other: the wedge that sharpens one corner
/// opens the film over a ball hollow under it, and says so whichever group goes first.
#[test]
fn groups_taken_off_in_turn_keep_what_each_says() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Removal, WarningKind};
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let p = Point2::new;
    // a box of the plan with its corners rounded as asked, counterclockwise from the lower left
    let rounded = |lo: [f64; 2], hi: [f64; 2], r: [f64; 4]| {
        let corners = [lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]];
        let along = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]];
        let mut out: Vec<Segment> = Vec::new();
        for i in 0..4 {
            let (c, d, j) = (corners[i], along[i], (i + 1) % 4);
            let (n, e) = (corners[j], along[j]);
            let from = p(c[0] + d[0] * r[i], c[1] + d[1] * r[i]);
            let to = p(n[0] - d[0] * r[j], n[1] - d[1] * r[j]);
            out.push(Segment::line(from, to));
            if r[j] > 0.0 {
                let mid = p(to.x + e[0] * r[j], to.y + e[1] * r[j]);
                let end = p(n[0] + e[0] * r[j], n[1] + e[1] * r[j]);
                out.push(Segment::arc(mid, to, end, Sense::Forward));
            }
        }
        Region::new(out, vec![], doc.resolution()).unwrap()
    };
    let mut slab = |region: &Region, z: [f64; 2]| {
        let span = scx_make::Span::new(mm(z[0]), mm(z[1]));
        scx_make::extrude(region, &upright(), span, cx)
            .unwrap()
            .body
    };
    let plate = slab(
        &rounded([0.0; 2], [40.0, 20.0], [0.0, 0.0, 0.0, 5.0]),
        [0.0, 4.0],
    );
    let pocket = slab(
        &rounded([1.0, 1.0], [30.0, 19.0], [2.0, 0.0, 0.0, 2.0]),
        [3.0, 5.0],
    );
    let at = Frame::new(Point3::new(1.9, 18.8, 2.95), Vec3::Z, Vec3::X).unwrap();
    let ball = scx_make::sphere(&at, mm(0.05), cx).unwrap().body;
    let mut b = plate;
    for tool in [pocket, ball] {
        b = boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    let round = |y: f64| {
        let on = |f: &Face<'_>| {
            matches!(f.surface(), Surface::Cylinder(c)
                if c.radius().mm() < 3.0 && (c.frame().origin().y - y).abs() < 1e-9)
        };
        vec![b.faces().find(on).unwrap().id()]
    };
    let (through, inside) = (round(17.0), round(3.0));
    for groups in [
        [through.clone(), inside.clone()],
        [inside.clone(), through.clone()],
    ] {
        let (done, _) = super::delete_groups(
            &b,
            &groups,
            &BTreeMap::new(),
            true,
            (super::Rebuild::Extend, &[]),
            (super::Facing::Out, Distances::Automatic, super::Flats::Read),
            cx,
        )
        .unwrap();
        let how = Removal::Opened;
        let said = done.report.warnings.iter();
        let said = said.filter(|w| w.kind == WarningKind::FeatureRemoved { how });
        assert_eq!(said.count(), 1, "{:?}", done.report.warnings);
    }
}

/// PF10639. Every plane a flat heal is held against is paid for by itself, whether the heal keeps to
/// one side of it or not: each edge, use and control point read. A grant one short of the last plane
/// is spent, and a stop in its walk is heard.
#[test]
fn each_plane_a_heal_is_held_against_is_paid_for() {
    use super::slide::tests::{Step, with_errors};
    let doc = Document::default();
    let up = |r: f64, h: f64| Frame::new(Point3::new(r, r, h), Vec3::Z, Vec3::X).unwrap();
    let mut cx = PlainCx::new();
    let block = scx_make::block(&up(0.0, 0.0), [mm(10.0); 3], &mut cx.cx(&doc)).unwrap();
    let rod = scx_make::cylinder(&up(5.0, -1.0), mm(2.0), mm(12.0), &mut cx.cx(&doc)).unwrap();
    let op = scx_boolean::BooleanOp::Subtract;
    let flat = scx_boolean::boolean(&block.body, &rod.body, op, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let wall = |b: &Brep| -> Vec<FaceId> {
        let round = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        b.faces().filter(round).map(Face::id).collect()
    };
    let gone = wall(&flat);
    assert_eq!(gone.len(), 1);
    let net = scx_bodyq::nurbs_twin_of(&flat, &gone).unwrap().body;
    let mut costs = Vec::new();
    for body in [&flat, &net] {
        // Four sides clear of the hole, and the two ends it opens in.
        let planes: Vec<FaceId> = body
            .faces()
            .map(Face::id)
            .filter(|f| !gone.contains(f))
            .collect();
        assert_eq!(planes.len(), 6);
        let run = |rounds: usize, limit: u64, at: Option<u64>| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let steps = at.map(|k| (Step::Paid(k), LocalError::Stopped));
            let out = with_errors(&stop, steps.into_iter().collect(), || {
                let res = doc.resolution();
                let of = (res, res.xsect().mm());
                let mut work = planning(body, of, &mut budget, &stop, Distances::Automatic);
                let tips = [Point3::new(5.0, 5.0, 5.0)];
                let mut clear = 0;
                for &f in planes.iter().cycle().take(6 * rounds) {
                    clear += usize::from(plane_apart(&mut work, f, &gone, &tips, 1e-6)?);
                }
                Ok::<_, LocalError>(clear)
            });
            (out, budget.used())
        };
        let (out, once) = run(1, u64::MAX, None);
        assert_eq!(out.unwrap(), 4);
        assert_eq!(once % 6, 0, "every plane costs the same");
        for rounds in [2, 5, 20] {
            let (out, full) = run(rounds, u64::MAX, None);
            assert_eq!((out.unwrap(), full), (4 * rounds, once * rounds as u64));
            assert!(run(rounds, full, None).0.is_ok());
            for limit in [0, full / 2, full - once / 6, full - 1] {
                assert!(run(rounds, limit, None).0.unwrap_err().spent(), "{limit}");
            }
            let (out, used) = run(rounds, u64::MAX, Some(full - 1));
            assert!(matches!(out, Err(LocalError::Stopped)), "{out:?}");
            assert_eq!(used, full - 1);
        }
        costs.push(once);
    }
    assert!(
        costs[1] > costs[0],
        "the net's points are paid for: {costs:?}"
    );
}

/// PF14096. The cone at a hole's mouth inside a plate's rounded corner: its box reaches past the
/// corner, the cone does not. Read piece by piece it is clear of the healed corner, analytic and as a
/// net, and is not once it cuts the round. The work is paid for: a grant one short is spent, and a stop
/// is heard at the start and on the way, where the pieces are read at the last one too.
#[test]
fn a_cone_inside_a_rounded_corner_is_clear_of_the_heal() {
    use super::chord::clear_by_pieces;
    let doc = Document::default();
    for (gap, want) in [(1., true), (0.01, true), (-0.01, false), (-0.5, false)] {
        let (flat, cone, round) = mouth_in_a_corner(gap);
        let net = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
        for body in [&flat, &net] {
            let run = |limit: u64, at: Option<u64>| {
                let (mut budget, stop) = (Budget::new(limit), Stop::new());
                let steps = at.map(|k| (Step::Charged(k), LocalError::Stopped));
                let out = with_errors(&stop, steps.into_iter().collect(), || {
                    let res = doc.resolution();
                    let of = (res, res.xsect().mm());
                    let mut work = planning(body, of, &mut budget, &stop, Distances::Automatic);
                    clear_by_pieces(&mut work, &[cone], &[round], &BTreeMap::new())
                });
                (out, budget.used())
            };
            let (out, full) = run(u64::MAX, None);
            assert_eq!(out.unwrap().contains(&cone), want, "{gap}");
            assert_eq!(run(full, None).0.unwrap().contains(&cone), want);
            for limit in [0, full / 2, full - 1] {
                assert!(run(limit, None).0.unwrap_err().spent(), "{gap}: {limit}");
            }
            let stopped = |k: u64| matches!(run(full, Some(k)), (Err(LocalError::Stopped), used) if used == k);
            assert!(stopped(0), "{gap}");
            // a mouth that cuts the round ends the search before any piece is read
            assert!(!want || stopped(full - 1), "{gap}");
            // (a unit the nets' proofs charge is asked at a stop of their own)
            assert!((1..full - 1).any(stopped), "{gap}");
        }
    }
}

/// A plate 30 x 30 x 10, its corner at `(30, 30)` rounded by 10, with a conical mouth 3 wide on its top, the
/// rim `gap` short of the round on the corner's diagonal; the mouth and the round.
fn mouth_in_a_corner(gap: f64) -> (Brep, FaceId, FaceId) {
    use scx_planar::{Region, Segment};
    let doc = Document::default();
    let mut cx = PlainCx::new();
    let p = Point2::new;
    let outline = vec![
        Segment::line(p(0., 0.), p(30., 0.)),
        Segment::line(p(30., 0.), p(30., 20.)),
        Segment::arc(p(20., 20.), p(30., 20.), p(20., 30.), Sense::Forward),
        Segment::line(p(20., 30.), p(0., 30.)),
        Segment::line(p(0., 30.), p(0., 0.)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.), mm(10.));
    let plate = scx_make::extrude(&region, &upright(), span, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let face = |b: &Brep, kind: fn(&Surface) -> bool| {
        let id = b.faces().find(|f| kind(f.surface())).map(Face::id);
        id.unwrap()
    };
    let at = 20. + (7. - gap) / 2.0_f64.sqrt();
    let on = Frame::new(Point3::new(at, at, 8.), Vec3::Z, Vec3::new(0.8, 0.6, 0.)).unwrap();
    let tool = scx_make::cone(&on, [mm(1.), mm(4.)], mm(3.), &mut cx.cx(&doc)).unwrap();
    let op = scx_boolean::BooleanOp::Subtract;
    let b = scx_boolean::boolean(&plate, &tool.body, op, &mut cx.cx(&doc))
        .unwrap()
        .body;
    let cone = face(&b, |s| matches!(s, Surface::Cone(_)));
    let round = face(&b, |s| matches!(s, Surface::Cylinder(_)));
    (b, cone, round)
}

/// PF14096. Of the net of the mouth, of the deleted round and of a plate's side beside it, no control point is
/// scanned or copied before all of them are paid for, however many there are: a grant spent on the way
/// there buys no such read, and each of the two passes waits for its own pay.
#[test]
fn a_mouths_net_is_paid_before_it_is_read() {
    use super::chord::clear_by_pieces;
    let doc = Document::default();
    let (flat, cone, round) = mouth_in_a_corner(1.);
    let side = flat.faces().find(|f| {
        let over = f.bounding_box().unwrap();
        over.min().x > 29.9
    });
    for face in [cone, round, side.unwrap().id()] {
        for knots in [0, 20, 90] {
            let mut body = scx_bodyq::nurbs_twin_of(&flat, &[face]).unwrap().body;
            let Surface::Nurbs(net) = body.face(face).unwrap().surface() else {
                panic!("a net");
            };
            let mut net = NurbsSurface::clone(net);
            let over = net.domain();
            for (axis, at) in [
                (ParamAxis::U, over.x_interval()),
                (ParamAxis::V, over.y_interval()),
            ] {
                for i in 0..knots {
                    let t = at.min() + at.length() * (f64::from(i) + 0.234) / f64::from(knots);
                    net = net.insert_knot(axis, t, 1).unwrap();
                }
            }
            let poles = net.points().points().len() as u64;
            let mut d = body.edit();
            d.face_mut(face).unwrap().surface = Surface::Nurbs(Arc::new(net));
            body = d.finish(&doc).unwrap().0;
            let run = |limit: u64| {
                let (mut budget, stop) = (Budget::new(limit), Stop::new());
                let (out, read) = counted(|| {
                    let res = doc.resolution();
                    let of = (res, res.xsect().mm());
                    let mut work = planning(&body, of, &mut budget, &stop, Distances::Automatic);
                    clear_by_pieces(&mut work, &[cone], &[round], &BTreeMap::new())
                });
                (out, read, budget.used())
            };
            let (out, read, full) = run(u64::MAX);
            assert!(out.unwrap().contains(&cone), "{knots}");
            assert_eq!(read, 2 * poles, "{knots}");
            let (out, read, _) = run(14);
            assert!(out.unwrap_err().spent() && read == 0, "{knots}");
            // the least grants the two passes start on
            let least = |want: u64| {
                let (mut lo, mut hi) = (0, full);
                while hi - lo > 1 {
                    let mid = u64::midpoint(lo, hi);
                    *(if run(mid).1 >= want { &mut hi } else { &mut lo }) = mid;
                }
                hi
            };
            let (first, second) = (least(poles), least(2 * poles));
            assert!(first > poles && second >= first + poles, "{first} {second}");
        }
    }
}

/// PF14096. The mouth as a spline turned about the hole's axis, its generator of 0, 20 or 90 knots more: the net
/// it is turned into is paid for before it is made. The face's box passes the cut of the net the surface stores
/// by a rounding, so one is built anew. The payment covers the stored one as well, and one over a box that
/// passes the cut by a good part of a turn; no grant short of it starts the work.
#[test]
fn a_turned_mouth_is_paid_before_it_is_made_a_net() {
    use super::chord::clear_by_pieces;
    use scx_surface::{Procedural, Revolution};
    let doc = Document::default();
    let (flat, cone, round) = mouth_in_a_corner(1.);
    let at = 20. + 6. / 2.0_f64.sqrt();
    for knots in [0_u32, 20, 90] {
        let mut body = scx_bodyq::nurbs_twin_of(&flat, &[cone]).unwrap().body;
        let Surface::Nurbs(net) = body.face(cone).unwrap().surface() else {
            panic!("a net");
        };
        let over = net.domain();
        let along = over.y_interval();
        let mut line = net.iso(ParamAxis::U, over.x_min()).unwrap();
        for i in 0..knots {
            let t = along.min() + along.length() * (f64::from(i) + 0.234) / f64::from(knots);
            line = line.insert_knot(t, 1).unwrap();
        }
        let (line, from) = (Curve::Nurbs(Arc::new(line)), Point3::new(at, at, 8.));
        let turned = Revolution::new(&line, along, from, Vec3::Z).unwrap();
        let mut d = body.edit();
        d.face_mut(cone).unwrap().surface = Surface::from(Procedural::new(turned).unwrap());
        body = d.finish(&doc).unwrap().0;
        let face = body.face(cone).unwrap();
        let Surface::Procedural(p) = face.surface() else {
            panic!("a turned spline");
        };
        let over = face.uv_cover().unwrap();
        assert!(p.net_over(&over).is_none(), "{over:?}");
        let over = crate::blend::one_turn(face.surface(), over);
        let mut poles = p.net().points().points().len() as u64;
        for by in [0., 0.3, -0.6] {
            let (lo, hi) = (over.x_min() + by, over.x_max() + by);
            let over = Extent2d::from_bounds(lo, over.y_min(), hi, over.y_max()).unwrap();
            let over = crate::blend::one_turn(face.surface(), over);
            let made = face.surface().to_nurbs(&over).unwrap();
            poles = poles.max(made.points().points().len() as u64);
        }
        assert!(poles > 9 * (2 + u64::from(knots)), "{poles}");
        let run = |limit: u64| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            counted(|| {
                let res = doc.resolution();
                let of = (res, res.xsect().mm());
                let mut work = planning(&body, of, &mut budget, &stop, Distances::Automatic);
                clear_by_pieces(&mut work, &[cone], &[round], &BTreeMap::new())
            })
        };
        let (out, most) = run(u64::MAX);
        assert!(out.unwrap().contains(&cone), "{knots}");
        assert!(most >= poles, "{most} paid for {poles}");
        for limit in [0, 14, 32, poles / 2, poles, most - 1, most] {
            let (out, made) = run(limit);
            assert!(out.unwrap_err().spent() && made == 0, "{knots}: {limit}");
        }
    }
}
