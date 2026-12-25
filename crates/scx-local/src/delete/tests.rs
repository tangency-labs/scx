// Written for solidcorex. Apache-2.0.
//! A ring's reach in pieces ([`super::surface_pieces`], test-gaps BRM19a): the grouping past
//! [`super::RING_PIECES`] patches and the one-box fallback. A plane face held in its own plane
//! ([`super::flat::Flat`], PF808). A coaxial ring's band ([`super::Band`]) and a box outside
//! a cylinder ([`super::misses_boxes`]), PF1841. A ring's box past a cylinder's seam on its face's
//! period (PF2370).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, Face, Finished, UseGeom};
use scx_curve::{Circle, Curve, Curve2, CurveError, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

use super::Held;
use super::flat::Flat;
use super::{
    Band, Distances, Plan, RING_PIECES, Stretch, anchored, arc_between, keeps_out, misses_boxes,
    nearest_run, net_apart, outside_trim, planning, surface_pieces, within,
};
use crate::error::{LocalDefect, LocalError};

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
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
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
    // Holding the axis and the band: not cleared.
    assert!(!band.misses(&bore(0.0, 2.0, up), tol));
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
    faces: &[scx_brep::FaceId],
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
    let mut cycles = super::cycles(&super::bounds(&work, &gone).unwrap()).unwrap();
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
fn cut_half_disc(at: &Frame, doc: Document) -> (Brep, Vec<scx_brep::FaceId>) {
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

/// A cell beside a square face clears its trim for one unit of work a face use. One unit
/// short is an exhausted budget, never a face that is met.
#[test]
fn a_trim_scan_cut_short_is_exhausted_not_a_contact() {
    let doc = Document::default();
    let body = scx_make::block(
        &upright(),
        [mm(1.0), mm(1.0), mm(1.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top = body
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 1.0).abs() < 1e-12))
        .unwrap();
    let uses = top.uses().count() as u64;
    assert_eq!(uses, 4);
    let cell = Extent3d::hull([Point3::new(2.0, 0.0, 0.5), Point3::new(3.0, 1.0, 1.5)]).unwrap();
    let run = |limit| {
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        let res = doc.resolution();
        let mut work = planning(
            &body,
            (res, res.xsect().mm()),
            &mut budget,
            &stop,
            Distances::Automatic,
        );
        let out = outside_trim(&mut work, top.id(), Held::WORLD, &cell);
        (out, budget.used())
    };
    let (out, _) = run(uses - 1);
    assert!(
        matches!(
            out,
            Err(LocalError::Defect(LocalDefect::Curve(
                CurveError::Exhausted(x)
            ))) if x.limit == uses - 1
        ),
        "{out:?}"
    );
    let (out, used) = run(uses);
    assert!(matches!(out, Ok(true)), "{out:?}");
    assert_eq!(used, uses);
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
/// whichever way it and the edges run. Two that share an end are apart on a circle; a net's
/// section may cross itself for all its parameters say, so there it is not shown.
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
        let conic = matches!(c, Curve::Circle(_));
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
                Stretch::of(&mut work, face, &c, edge, ends).unwrap()
            };
            let [l, i, a, n] = [long, inside, across, next].map(&mut stretch);
            for (s, o, want) in [(&l, &i, false), (&l, &a, true), (&l, &n, conic)] {
                assert_eq!(s.clear_of(o, &work.held).unwrap(), want, "{c:?} {turned}");
                assert_eq!(o.clear_of(s, &work.held).unwrap(), want, "{c:?} {turned}");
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
    let points = scx_nurbs_surface::Net::new(3, 3, points).unwrap();
    let net = scx_nurbs_surface::NurbsSurface::new(kv.clone(), kv, points, None).unwrap();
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
