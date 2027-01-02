// Written for solidcorex. Apache-2.0.
//! Ruled strips off a body's edge chain (`scx_surfacing::ruled`, row `KC-23`), judged against
//! closed forms: the pin's (SolidCraft kernel `surface_ruled`) tests carried over, a straight
//! edge in every mode, a circle in every mode, a closed chain round a block's top mitred and
//! rounded, an inside corner cut back, a free strip's far curve and its handles, the close
//! strips of the law extension (refined to a tolerance, folds refused; widths: `ruled_width.rs`), and the refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_bodyq::face_normal_at;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::ruled_strip::{STRAY_SAMPLES, far_tolerance, ruling_angle};
use scx_surfacing::ruled::{
    Corners, Piece, RuledStrip, Rulings, StripError, StripRefusal, StripUnsupported, far_handles,
    ruled_strip, ruled_strip_close,
};
use scx_testkit::bodies::made::{Span, block, cylinder, extrude};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge of `b` whose middle is nearest `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let m = curve.point(0.5 * (interval.min() + interval.max()));
            Some((m.distance(q), e.id()))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The edges of `b` with a point within 1e-6 of each of `qs`, once each.
fn edges_through(b: &Brep, qs: &[Point3]) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for &q in qs {
        let e = edge_at(b, q);
        if !out.contains(&e) {
            out.push(e);
        }
    }
    out
}

/// The face of `b` whose surface passes through `q` (the first in id order).
fn face_through(b: &Brep, q: Point3) -> FaceId {
    b.faces()
        .map(scx_brep::Face::id)
        .find(|&f| {
            face_normal_at(b, f, q, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .is_some()
        })
        .unwrap()
}

fn strip(rulings: Rulings, distance: f64, face: FaceId) -> RuledStrip {
    RuledStrip {
        face: Some(face),
        ..RuledStrip::new(distance, rulings)
    }
}

fn cube() -> Brep {
    block(&Frame::WORLD, [mm(10.0); 3], &doc()).unwrap().body
}

/// The box of a body's vertices.
fn vertex_box(b: &Brep) -> (Point3, Point3) {
    let mut lo = p(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = p(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for vx in b.vertices() {
        let q = vx.point();
        lo = p(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
        hi = p(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
    }
    (lo, hi)
}

/// Edges with two faces.
fn shared(b: &Brep) -> usize {
    b.edges().filter(|e| e.fins().len() == 2).count()
}

/// A straight edge (a block's top front edge, 10 long) with a strip 4 wide in every mode: a
/// 10 x 4 plane each time, leaving the edge the way the mode says (the pin's
/// `a_straight_edge_in_every_mode`).
#[test]
fn a_straight_edge_in_every_mode() {
    let b = cube();
    let edge = [edge_at(&b, p(5.0, 0.0, 10.0))];
    let (top, front) = (
        face_through(&b, p(5.0, 5.0, 10.0)),
        face_through(&b, p(5.0, 0.0, 5.0)),
    );
    let (s30, c30) = (30f64.to_radians().sin(), 30f64.to_radians().cos());
    let (s10, c10) = (10f64.to_radians().sin(), 10f64.to_radians().cos());
    let cases: [(RuledStrip, Point3, Point3); 7] = [
        (
            strip(Rulings::Normal, 4.0, top),
            p(0.0, 0.0, 10.0),
            p(10.0, 0.0, 14.0),
        ),
        (
            strip(Rulings::Tangent, 4.0, top),
            p(0.0, -4.0, 10.0),
            p(10.0, 0.0, 10.0),
        ),
        (
            strip(
                Rulings::Angle {
                    angle: 30f64.to_radians(),
                    reference: None,
                },
                4.0,
                top,
            ),
            p(0.0, -4.0 * s30, 10.0),
            p(10.0, 0.0, 10.0 + 4.0 * c30),
        ),
        (
            strip(
                Rulings::Angle {
                    angle: 10f64.to_radians(),
                    reference: Some(Vec3::Z),
                },
                4.0,
                front,
            ),
            p(0.0, -4.0 * s10, 10.0),
            p(10.0, 0.0, 10.0 + 4.0 * c10),
        ),
        (
            strip(Rulings::Direction(v(0.0, -3.0, 3.0)), 4.0, top),
            p(0.0, -4.0 * FRAC_1_SQRT_2, 10.0),
            p(10.0, 0.0, 10.0 + 4.0 * FRAC_1_SQRT_2),
        ),
        (
            strip(Rulings::Normal, 4.0, front),
            p(0.0, -4.0, 10.0),
            p(10.0, 0.0, 10.0),
        ),
        (
            RuledStrip {
                flip: true,
                ..strip(Rulings::Normal, 4.0, top)
            },
            p(0.0, 0.0, 6.0),
            p(10.0, 0.0, 10.0),
        ),
    ];
    for (r, lo, hi) in cases {
        let s = with_cx(|cx| ruled_strip(&b, &edge, &r, cx)).unwrap();
        let body = &s.done.body;
        assert_eq!(body.faces().len(), 1, "{r:?}");
        assert!(rel(area_of(body), 40.0) < 1e-9, "{r:?}: {}", area_of(body));
        let (l, h) = vertex_box(body);
        assert!(
            l.distance(lo) < 1e-9 && h.distance(hi) < 1e-9,
            "{r:?}: {l:?} {h:?}"
        );
        assert!(
            matches!(
                body.faces().next().unwrap().surface(),
                scx_surface::Surface::Plane(_)
            ),
            "{r:?}"
        );
        assert_eq!(s.free, vec![false]);
        assert_eq!(s.pieces, vec![Piece::Strip(edge[0])]);
    }
}

/// A circle (a cylinder's top rim, radius 10) with a strip 4 wide in every mode, from the top
/// face: a cylinder 2 pi 10 4 up its normal, a ring pi (14^2 - 10^2) across it, a cone
/// pi 4 (2 10 + 4 sin 30) at 30 degrees, the cylinder again along +Z; from the side face its
/// normal makes the ring and its tangent the cylinder (the pin's `a_circle_in_every_mode`).
/// A strip on a closed edge is two halves here, sharing their sides.
#[test]
fn a_circle_in_every_mode() {
    let made = cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &doc()).unwrap();
    let c = made.body;
    let (top, side) = (made.faces.top, made.faces.wall);
    // the top face's rim
    let rim: Vec<EdgeId> = c.face(top).unwrap().uses().map(|u| u.edge().id()).collect();
    let cylinder_area = 2.0 * PI * 10.0 * 4.0;
    let ring = PI * (14.0 * 14.0 - 100.0);
    let cases = [
        (strip(Rulings::Normal, 4.0, top), cylinder_area),
        (strip(Rulings::Tangent, 4.0, top), ring),
        (
            strip(
                Rulings::Angle {
                    angle: 30f64.to_radians(),
                    reference: None,
                },
                4.0,
                top,
            ),
            PI * 4.0 * 22.0,
        ),
        (
            strip(Rulings::Direction(v(0.0, 0.0, 2.0)), 4.0, top),
            cylinder_area,
        ),
        (strip(Rulings::Normal, 4.0, side), ring),
        (strip(Rulings::Tangent, 4.0, side), cylinder_area),
    ];
    for (r, want) in cases {
        let s = with_cx(|cx| ruled_strip(&c, &rim, &r, cx)).unwrap();
        let body = &s.done.body;
        assert!(
            rel(area_of(body), want) < 1e-6,
            "{r:?}: {} vs {want}",
            area_of(body)
        );
        assert!(s.free.iter().all(|f| !f), "{r:?}");
        // the strip closes round: every side edge is shared
        let faces = body.faces().len();
        assert_eq!(shared(body), faces, "{r:?}");
        // the rim moved along the axis is the cylinder itself, not its ruled NURBS form
        let along = matches!(r.rulings, Rulings::Direction(_))
            || (matches!(r.rulings, Rulings::Normal) && r.face == Some(top))
            || (matches!(r.rulings, Rulings::Tangent) && r.face == Some(side));
        assert_eq!(
            body.faces()
                .all(|f| matches!(f.record().surface, scx_surface::Surface::Cylinder(_))),
            along,
            "{r:?}"
        );
    }
}

/// The arc a cylinder (radius 40, its axis along y at z = 50) cuts in a 28 x 28 x 20 block's
/// side `y = -14`, from `x = -14` to `14`: a strip 3 wide off it along the side's normal, and
/// one continuing the cut face, are the same piece of the cylinder's surface, 3 x the arc
/// 80 asin(14/40), out to `y = -17` (the pin's `an_edge_a_cut_left`, there measured on meshes
/// to 2e-3; here exact).
#[test]
fn an_edge_a_cut_left() {
    let d = doc();
    let block = block(
        &Frame::new(p(-14.0, -14.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        [mm(28.0), mm(28.0), mm(20.0)],
        &d,
    )
    .unwrap()
    .body;
    let tool = cylinder(
        &Frame::new(p(0.0, -60.0, 50.0), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0)).unwrap(),
        mm(40.0),
        mm(120.0),
        &d,
    )
    .unwrap()
    .body;
    let cup = with_cx(|cx| boolean(&block, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let z = 50.0 - 40.0;
    let rim = [edge_at(&cup, p(0.0, -14.0, z))];
    let (side, cut) = (
        face_through(&cup, p(0.0, -14.0, 5.0)),
        face_through(&cup, p(0.0, 0.0, z)),
    );
    let want = 3.0 * 80.0 * (14.0f64 / 40.0).asin();
    for r in [
        strip(Rulings::Normal, 3.0, side),
        strip(Rulings::Tangent, 3.0, cut),
    ] {
        let s = with_cx(|cx| ruled_strip(&cup, &rim, &r, cx)).unwrap();
        let body = &s.done.body;
        assert!(
            rel(area_of(body), want) < 1e-9,
            "{r:?}: {} vs {want}",
            area_of(body)
        );
        let (lo, hi) = vertex_box(body);
        assert!(
            (lo.y + 17.0).abs() < 1e-9 && (hi.y + 14.0).abs() < 1e-9,
            "{r:?}: {lo:?} {hi:?}"
        );
    }
}

/// The curve of `e` (a NURBS edge).
fn nurbs_of(b: &Brep, e: EdgeId) -> NurbsCurve<3> {
    let EdgeShape::Curve { curve, .. } = b.edge(e).unwrap().shape() else {
        panic!("a curve edge")
    };
    let scx_curve::Curve::Nurbs(c) = curve else {
        panic!("a NURBS edge: {curve:?}")
    };
    (**c).clone()
}

/// The interior knots of `c` repeated to its degree, once each.
fn joints(c: &NurbsCurve<3>) -> Vec<f64> {
    let d = c.domain();
    let mut out: Vec<f64> = c
        .knots()
        .iter()
        .copied()
        .filter(|&k| k > d.min() && k < d.max() && c.knot_vector().multiplicity(k) >= c.degree())
        .collect();
    out.dedup();
    out
}

/// The tangents of `c` just before and just after `t`.
fn sides(c: &NurbsCurve<3>, t: f64) -> (Vec3, Vec3) {
    let tan = |side| {
        let [_, d] = c.derivs::<2>(t, side).unwrap();
        v(d[0], d[1], d[2])
    };
    (tan(Approach::Below), tan(Approach::Above))
}

/// A sheet whose edge along u repeats its knot at 1/2 to the curve's degree (two cubic
/// spans, as a loft's run through three sections is made of Béziers) and is smooth there (the
/// rows C1 across 1/2). Off it the sheet's normal turns, so a strip is free (a far curve of its
/// own). The strip takes the edge without that joint: one copy of the knot fewer, so one
/// control point fewer, and its far curve has no corner at 1/2 (its one-sided tangents
/// parallel, their lengths in the edge's ratio), along the normal and continuing the sheet
/// alike. (More knots follow, for the far curve to follow its rulings.) Handles for the edge's own control points are still taken, on its own knots. Two
/// twists, one leaving the edge in no plane (the pin's
/// `a_far_curve_is_smooth_where_its_edge_repeats_a_knot`, there on a loft: scx's `loft_blend`
/// interpolates the run in one span, so the sheet is built here).
#[test]
fn a_far_curve_is_smooth_where_its_edge_repeats_a_knot() {
    let u = || {
        KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0],
        )
        .unwrap()
    };
    let v = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let twists = [
        [0.0, 0.2, 0.5, f64::NAN, 0.9, 1.1, 1.2],
        [0.3, -0.1, 0.4, f64::NAN, 1.0, 0.6, 1.3],
    ];
    for (n, turns) in twists.into_iter().enumerate() {
        let lift = [
            0.0,
            10.0 * n as f64,
            0.0,
            f64::NAN,
            5.0,
            -8.0 * n as f64,
            3.0,
        ];
        let row = |i: usize| -> [[f64; 3]; 4] {
            let (t, c) = (turns[i], lift[i]);
            core::array::from_fn(|j| {
                let j = j as f64;
                [
                    100.0 * i as f64,
                    40.0 * j * t.cos(),
                    40.0 * j * t.sin() + 5.0 * j * j + c,
                ]
            })
        };
        let mut rows: Vec<[[f64; 3]; 4]> =
            (0..7).map(|i| row(if i == 3 { 2 } else { i })).collect();
        // the middle row halfway between its neighbours: C1 across the joint at 1/2
        rows[3] = core::array::from_fn(|j| {
            core::array::from_fn(|k| 0.5 * (rows[2][j][k] + rows[4][j][k]))
        });
        let net = Net::new(7, 4, rows.concat()).unwrap();
        let surface = NurbsSurface::new(u(), v(), net, None).unwrap();
        let made = with_cx(|cx| scx_make::nurbs_sheet(surface, None, cx)).unwrap();
        let (b, face) = (made.body, made.faces);
        assert_eq!(b.faces().len(), 1);
        // the edge v = 1, through the middle row's last point at u = 1/2
        let [mx, my, mz] = rows[3][3];
        let e = edge_at(&b, p(mx, my, mz));
        let own = nurbs_of(&b, e);
        let half = 0.5 * (own.domain().min() + own.domain().max());
        assert_eq!(joints(&own), [half], "twist {n}: {:?}", own.knots());
        let (before, after) = sides(&own, half);
        let edge_ratio = before.length() / after.length();
        let ends = [own.domain().min(), own.domain().max()]
            .map(|t| own.point(t, Approach::Above).unwrap())
            .map(|q| p(q[0], q[1], q[2]));
        for rulings in [Rulings::Normal, Rulings::Tangent] {
            let r = strip(rulings, 20.0, face);
            let s = with_cx(|cx| ruled_strip(&b, &[e], &r, cx)).unwrap();
            assert_eq!(s.free, [true], "{rulings:?} twist {n}");
            let body = &s.done.body;
            assert_eq!(body.faces().len(), 1, "{rulings:?} twist {n}");
            // the far edge: neither end on the skin's edge
            let far = body
                .edges()
                .find(|x| {
                    [x.start().point(), x.end().point()]
                        .iter()
                        .all(|vx| ends.iter().all(|q| vx.distance(*q) > 1e-6))
                })
                .unwrap()
                .id();
            let far = nurbs_of(body, far);
            assert!(
                joints(&far).is_empty(),
                "{rulings:?} twist {n}: {:?}",
                far.knots()
            );
            assert!(
                far.points().len() + 1 >= own.points().len(),
                "{rulings:?} twist {n}"
            );
            let t = 0.5 * (far.domain().min() + far.domain().max());
            let (fb, fa) = sides(&far, t);
            let kink = fb.cross(fa).length() / (fb.length() * fa.length());
            assert!(
                kink <= 1e-6 && fb.dot(fa) > 0.0,
                "{rulings:?} twist {n}: turns {kink} rad"
            );
            assert!(
                rel(fb.length() / fa.length(), edge_ratio) <= 1e-6,
                "{rulings:?} twist {n}: speeds {} vs {edge_ratio}",
                fb.length() / fa.length()
            );
            let handles = with_cx(|cx| far_handles(&b, &[e], &r, cx)).unwrap();
            let [Some(h)] = handles.as_slice() else {
                panic!("one free strip: {handles:?}")
            };
            assert_eq!(h.len() + 2, far.points().len());
            // handles for the edge's own control points: the edge's interior moved out to the
            // default far curve's start, taken as they are on the edge's own knots
            let shift = p(far.points()[0][0], far.points()[0][1], far.points()[0][2]) - ends[0];
            let old: Vec<Point3> = own.points()[1..own.points().len() - 1]
                .iter()
                .map(|q| p(q[0], q[1], q[2]) + shift)
                .collect();
            let given = RuledStrip {
                handles: vec![Some(old.clone())],
                ..r.clone()
            };
            let kept = with_cx(|cx| ruled_strip(&b, &[e], &given, cx)).unwrap();
            let kb = &kept.done.body;
            let top = kb
                .edges()
                .find(|x| {
                    [x.start().point(), x.end().point()]
                        .iter()
                        .all(|vx| ends.iter().all(|q| vx.distance(*q) > 1e-6))
                })
                .unwrap()
                .id();
            let top = nurbs_of(kb, top);
            assert_eq!(top.knots(), own.knots(), "{rulings:?} twist {n}");
            let inner = &top.points()[1..top.points().len() - 1];
            assert!(
                inner
                    .iter()
                    .zip(&old)
                    .all(|(a, q)| p(a[0], a[1], a[2]).distance(*q) < 1e-9),
                "{rulings:?} twist {n}: {inner:?}"
            );
        }
    }
}

/// A closed chain round a block's top (10 x 10), 2 wide: corners join with no gap or overlap.
/// Up the normal the strips share their corner edges (area 4 10 2). Across the top, mitred
/// they make a 14 x 14 frame less the top; rounded, 4 10 2 plus a quarter disc at each
/// corner. At 45 degrees mitred, four trapezoids 2 (10 + sqrt 2); rounded, quarter cones
/// pi sqrt 2 2 (the pin's `a_closed_chain_round_a_box_top`).
#[test]
fn a_closed_chain_round_a_box_top() {
    let b = cube();
    let rim = edges_through(
        &b,
        &[
            p(5.0, 0.0, 10.0),
            p(10.0, 5.0, 10.0),
            p(5.0, 10.0, 10.0),
            p(0.0, 5.0, 10.0),
        ],
    );
    let top = face_through(&b, p(5.0, 5.0, 10.0));
    let round = |m: Rulings| RuledStrip {
        corners: Corners::Round,
        ..strip(m, 2.0, top)
    };
    let angle = Rulings::Angle {
        angle: PI / 4.0,
        reference: None,
    };
    let h = 2.0 * FRAC_1_SQRT_2;
    let cases = [
        (strip(Rulings::Normal, 2.0, top), 80.0, 4, 4),
        (strip(Rulings::Tangent, 2.0, top), 14.0 * 14.0 - 100.0, 4, 4),
        (round(Rulings::Tangent), 80.0 + PI * 4.0, 8, 8),
        (strip(angle, 2.0, top), 80.0 + 4.0 * 2.0 * h, 4, 4),
        (round(angle), 80.0 + PI * h * 2.0, 8, 8),
    ];
    for (r, want, faces, joins) in cases {
        let s = with_cx(|cx| ruled_strip(&b, &rim, &r, cx)).unwrap();
        let body = &s.done.body;
        assert!(
            rel(area_of(body), want) < 1e-6,
            "{r:?}: {} vs {want}",
            area_of(body)
        );
        assert_eq!((body.faces().len(), shared(body)), (faces, joins), "{r:?}");
        assert_eq!(s.pieces.len(), faces);
    }
}

/// An inside corner (an L-shaped prism's top: 20 x 10 and 10 x 10) is cut back, mitred or
/// rounded: across the top 2 wide, the mitred frame is 24 x 24 less a 10 x 10 notch less the
/// L (476 - 300); rounded, the five outside corners are quarter discs and the inside one stays
/// mitred (80 2 - 2^2 + 5 pi 2^2 / 4) (the pin's `an_inside_corner_is_cut_back`).
#[test]
fn an_inside_corner_is_cut_back() {
    let d = doc();
    let pts = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0),
        (10.0, 10.0),
        (10.0, 20.0),
        (0.0, 20.0),
    ];
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::Line {
                start: Point2::new(a.0, a.1),
                end: Point2::new(b.0, b.1),
            }
        })
        .collect();
    let region = Region::new(segs, Vec::new(), d.resolution()).unwrap();
    let made = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &d).unwrap();
    let ell = made.body;
    let rim = edges_through(
        &ell,
        &[
            (10.0, 0.0),
            (20.0, 5.0),
            (15.0, 10.0),
            (10.0, 15.0),
            (5.0, 20.0),
            (0.0, 10.0),
        ]
        .map(|(x, y)| p(x, y, 10.0)),
    );
    let top = made.faces.end;
    let mitre =
        with_cx(|cx| ruled_strip(&ell, &rim, &strip(Rulings::Tangent, 2.0, top), cx)).unwrap();
    assert!(
        rel(area_of(&mitre.done.body), 176.0) < 1e-9,
        "{}",
        area_of(&mitre.done.body)
    );
    let r = RuledStrip {
        corners: Corners::Round,
        ..strip(Rulings::Tangent, 2.0, top)
    };
    let round = with_cx(|cx| ruled_strip(&ell, &rim, &r, cx)).unwrap();
    let want = 156.0 + 5.0 * PI;
    assert!(
        rel(area_of(&round.done.body), want) < 1e-6,
        "{} vs {want}",
        area_of(&round.done.body)
    );
}

/// A saddle (the bilinear patch of a twisted quadrilateral): its normal turns along a straight
/// edge, so the strip up it is ruled to a far curve of its own, from corner to corner, which
/// its handles move (the pin's `a_strip_off_a_curved_face_is_ruled_to_its_far_curve`, on a
/// saddle in place of the pin's patched cup). The fit is Sampled (`Owed::RuledFarCurve`); its
/// distance from the rulings' ends is measured here.
#[test]
fn a_strip_off_a_curved_face_is_ruled_to_its_far_curve() {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 5.0],
        ],
    )
    .unwrap();
    let surface = NurbsSurface::new(k(), k(), net, None).unwrap();
    let saddle = with_cx(|cx| scx_make::nurbs_sheet(surface, None, cx)).unwrap();
    let (b, face) = (saddle.body, saddle.faces);
    // the edge v = 0 (y = 0, z = 0): the normal there turns from +z towards -y as x grows
    let edge = [edge_at(&b, p(5.0, 0.0, 0.0))];
    let r = strip(Rulings::Normal, 3.0, face);
    let s = with_cx(|cx| ruled_strip(&b, &edge, &r, cx)).unwrap();
    assert_eq!(s.done.body.faces().len(), 1);
    assert_eq!(s.free, vec![true]);
    let owed = s
        .done
        .report
        .warnings
        .iter()
        .any(|w| format!("{w:?}").contains("RuledFarCurve"));
    assert!(
        owed,
        "the fit is recorded owed: {:?}",
        s.done.report.warnings
    );
    let handles = with_cx(|cx| far_handles(&b, &edge, &r, cx)).unwrap();
    let [Some(h)] = handles.as_slice() else {
        panic!("one free strip: {handles:?}")
    };
    // the far curve's ends are the rulings' ends: the normal at each end times 3
    let ends = [
        p(0.0, 0.0, 3.0),
        p(10.0, 0.0, 0.0) + v(0.0, -5.0, 10.0) * (3.0 / 125f64.sqrt()),
    ];
    let far_ends: Vec<Point3> = s
        .done
        .body
        .vertices()
        .map(scx_brep::Vertex::point)
        .filter(|q| q.z > 1e-9 || q.y < -1e-9)
        .collect();
    for e in ends {
        assert!(
            far_ends.iter().any(|q| q.distance(e) < 1e-9),
            "{e:?} in {far_ends:?}"
        );
    }
    // the fit's distance from the rulings' ends (10u, -3u/r, 6/r), r = sqrt(u^2 + 4), over the
    // edge: the far edge is the one edge whose ends are both off the base
    let far = s
        .done
        .body
        .edges()
        .find_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            (a.z > 1e-9 && b.z > 1e-9).then(|| (curve.clone(), interval))
        })
        .unwrap();
    let on_far: Vec<Point3> = (0..=4000)
        .map(|i| {
            far.0
                .point(far.1.min() + (far.1.max() - far.1.min()) * f64::from(i) / 4000.0)
        })
        .collect();
    let deviation = (0..=100)
        .map(|i| {
            let u = f64::from(i) / 100.0;
            let r = (u * u + 4.0).sqrt();
            let want = p(10.0 * u, -3.0 * u / r, 6.0 / r);
            on_far
                .iter()
                .map(|q| q.distance(want))
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max);
    println!("far curve deviation from the rulings' ends: {deviation:e}");
    // the approximation tolerance, and what the polyline's points lie apart
    assert!(deviation < 1.3e-3, "{deviation}");
    assert!(far_deviation(&s.done.body, 1000) < 6e-6);
    // the given handles are taken as they are: lifting them 1 mm in z moves the far edge
    let lifted: Vec<Point3> = h.iter().map(|q| *q + v(0.0, 0.0, 1.0)).collect();
    let moved = RuledStrip {
        handles: vec![Some(lifted.clone())],
        ..r.clone()
    };
    let again = with_cx(|cx| far_handles(&b, &edge, &moved, cx)).unwrap();
    assert_eq!(again, vec![Some(lifted)]);
    let built = with_cx(|cx| ruled_strip(&b, &edge, &moved, cx)).unwrap();
    assert!(area_of(&built.done.body) > 0.0);
    // wrong handle counts and handles for an exact strip are refused
    let short = RuledStrip {
        handles: vec![Some(vec![p(0.0, 0.0, 0.0)])],
        ..r
    };
    assert_eq!(
        with_cx(|cx| ruled_strip(&b, &edge, &short, cx)).unwrap_err(),
        StripError::Refused(StripRefusal::Handles { strip: 0, want: 2 })
    );
    let c = cube();
    let e = [edge_at(&c, p(5.0, 0.0, 10.0))];
    let exact = RuledStrip {
        handles: vec![Some(vec![p(0.0, 0.0, 0.0)])],
        ..strip(Rulings::Normal, 2.0, face_through(&c, p(5.0, 5.0, 10.0)))
    };
    assert_eq!(
        with_cx(|cx| ruled_strip(&c, &e, &exact, cx)).unwrap_err(),
        StripError::Refused(StripRefusal::HandlesForExact { strip: 0 })
    );
}

/// Settings the pin refuses are refused here, typed (the pin's
/// `hostile_settings_are_refused`).
#[test]
fn hostile_settings_are_refused() {
    let b = cube();
    let edge = [edge_at(&b, p(5.0, 0.0, 10.0))];
    let top = face_through(&b, p(5.0, 5.0, 10.0));
    let refusal =
        |r: RuledStrip, edges: &[EdgeId]| with_cx(|cx| ruled_strip(&b, edges, &r, cx)).unwrap_err();
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e7] {
        assert!(matches!(
            refusal(strip(Rulings::Normal, d, top), &edge),
            StripError::Refused(StripRefusal::Distance(_))
        ));
    }
    for a in [f64::NAN, 7.0, -7.0] {
        let r = strip(
            Rulings::Angle {
                angle: a,
                reference: None,
            },
            2.0,
            top,
        );
        assert!(matches!(
            refusal(r, &edge),
            StripError::Refused(StripRefusal::Angle(_))
        ));
    }
    assert_eq!(
        refusal(strip(Rulings::Direction(Vec3::ZERO), 2.0, top), &edge),
        StripError::Refused(StripRefusal::NoDirection)
    );
    // a fixed direction along the edge
    assert_eq!(
        refusal(strip(Rulings::Direction(Vec3::X), 2.0, top), &edge),
        StripError::Refused(StripRefusal::RulingAlongEdge(edge[0]))
    );
    assert_eq!(
        refusal(strip(Rulings::Normal, 2.0, top), &[]),
        StripError::Refused(StripRefusal::Edges(0))
    );
    // three edges at a corner branch
    let corner = edges_through(
        &b,
        &[p(5.0, 0.0, 10.0), p(0.0, 5.0, 10.0), p(0.0, 0.0, 5.0)],
    );
    assert!(matches!(
        refusal(strip(Rulings::Normal, 2.0, top), &corner),
        StripError::Refused(StripRefusal::Branches(_))
    ));
    // two edges that do not meet
    let apart = edges_through(&b, &[p(5.0, 0.0, 10.0), p(5.0, 10.0, 0.0)]);
    assert_eq!(
        refusal(strip(Rulings::Normal, 2.0, top), &apart),
        StripError::Refused(StripRefusal::NotOneChain)
    );
}

/// The saddle `z = xy / 20` over the 10 x 10 square, as one bilinear sheet, and its edge
/// `y = 0` (where the normal turns from +z towards -y as x grows).
fn saddle() -> (Brep, FaceId, [EdgeId; 1]) {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 5.0],
        ],
    )
    .unwrap();
    let surface = NurbsSurface::new(k(), k(), net, None).unwrap();
    let made = with_cx(|cx| scx_make::nurbs_sheet(surface, None, cx)).unwrap();
    let edge = [edge_at(&made.body, p(5.0, 0.0, 0.0))];
    (made.body, made.faces, edge)
}

/// The ruling's end over the saddle's edge at `u` (x = 10u), 3 along the unit normal:
/// (10u, -3u/r, 6/r), r = sqrt(u^2 + 4).
fn saddle_end(u: f64) -> Point3 {
    let r = (u * u + 4.0).sqrt();
    p(10.0 * u, -3.0 * u / r, 6.0 / r)
}

/// The far edge of a one-strip sheet off the saddle's edge (the edge whose ends are both
/// off the base): 20 001 even points along it, and its control point count.
fn far_edge(b: &Brep) -> (Vec<Point3>, usize) {
    b.edges()
        .find_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let iv = *interval;
            let (a, z) = (curve.point(iv.min()), curve.point(iv.max()));
            if !(a.z > 1e-9 && z.z > 1e-9) {
                return None;
            }
            let count = curve.nurbs_over(iv).map_or(0, |n| n.points().len());
            let pts = (0..=20_000)
                .map(|i| curve.point(iv.min() + (iv.max() - iv.min()) * f64::from(i) / 20_000.0))
                .collect();
            Some((pts, count))
        })
        .unwrap()
}

/// The largest distance from the rulings' ends at `samples` + 1 even parameters of the edge
/// to the far edge (by a dense polyline of it, 20 000 chords, each off the curve by far less
/// than the tolerance).
fn far_deviation(b: &Brep, samples: u32) -> f64 {
    let (on_far, _) = far_edge(b);
    (0..=samples)
        .map(|i| {
            let want = saddle_end(f64::from(i) / f64::from(samples));
            on_far
                .windows(2)
                .map(|w| segment_distance(w[0], w[1], want))
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max)
}

/// The distance from `q` to the segment `a`-`b`.
fn segment_distance(a: Point3, b: Point3, q: Point3) -> f64 {
    let ab = b - a;
    let t = ((q - a).dot(ab) / ab.dot(ab).max(1e-300)).clamp(0.0, 1.0);
    q.distance(a + ab * t)
}

/// The law extension's strip off a free-form edge (the pin's `ruled_surface_close`, from
/// `a_law_extension_of_a_trimmed_curved_edge`: "the far edge follows the rulings' ends, to the
/// law tolerance, 1e-5 of size + length"): the saddle's edge, 3 along the normal. The strip's edge
/// is taken on more knots until its far curve passes within
/// the tolerance at the samples, and within it plus the pin's 1e-4 slack between them. It
/// stays one face, free, owed as the pin's fit.
#[test]
fn a_close_strip_follows_its_rulings_ends() {
    let (b, face, edge) = saddle();
    let r = strip(Rulings::Normal, 3.0, face);
    let size = 225f64.sqrt();
    let tol = far_tolerance(size, 3.0);
    let s = with_cx(|cx| ruled_strip_close(&b, &edge, &r, tol, cx)).unwrap();
    assert_eq!(s.done.body.faces().len(), 1);
    assert_eq!(s.free, vec![true]);
    assert!(
        s.done
            .report
            .warnings
            .iter()
            .any(|w| format!("{w:?}").contains("RuledFarCurve")),
        "the fit is recorded owed: {:?}",
        s.done.report.warnings
    );
    let at_samples = far_deviation(&s.done.body, u32::try_from(STRAY_SAMPLES).unwrap());
    let between = far_deviation(&s.done.body, 1000);
    let (_, count) = far_edge(&s.done.body);
    println!(
        "close far curve: {count} control points, {at_samples:e} at the samples, {between:e} between (tol {tol:e})"
    );
    assert!(at_samples <= tol * 1.01, "{at_samples} vs {tol}");
    assert!(between < tol + 1e-4, "{between} vs {tol}");
    // the cubic's 4 control points did not reach it
    assert!(count > 4, "{count}");
    // with no tolerance given it follows them to the approximation tolerance
    let plain = with_cx(|cx| ruled_strip(&b, &edge, &r, cx)).unwrap();
    assert!(far_deviation(&plain.done.body, 1000) < 6e-6);
    // the same strip as the faired one in its corners: the rulings' ends at the edge's ends
    for q in [saddle_end(0.0), saddle_end(1.0)] {
        assert!(
            s.done
                .body
                .vertices()
                .any(|vx| vx.point().distance(q) < 1e-9),
            "{q:?}"
        );
    }
}

/// A close strip asked for more than the halvings can give is refused, typed, never built
/// loose; a tolerance not finite and positive and handles are refused up front.
#[test]
fn a_close_strip_refuses_what_it_cannot_follow() {
    let (b, face, edge) = saddle();
    let r = strip(Rulings::Normal, 3.0, face);
    let close = |r: &RuledStrip, tol: f64| with_cx(|cx| ruled_strip_close(&b, &edge, r, tol, cx));
    // under the rounding of a coordinate: no number of knots gives it
    assert_eq!(
        close(&r, 1e-17).unwrap_err(),
        StripError::Refused(StripRefusal::FarStrays {
            strip: 0,
            tol: 1e-17
        })
    );
    for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            close(&r, tol).unwrap_err(),
            StripError::Refused(StripRefusal::Tolerance(_))
        ));
    }
    let handles = RuledStrip {
        handles: vec![Some(vec![p(0.0, 0.0, 0.0); 2])],
        ..r.clone()
    };
    assert_eq!(
        close(&handles, 1e-3).unwrap_err(),
        StripError::Refused(StripRefusal::HandlesForClose)
    );
    // no handles given, `None` per strip, is the default
    let none = RuledStrip {
        handles: vec![None],
        ..r
    };
    assert!(close(&none, 1e-3).is_ok());
}

/// The law extension off a cylinder's top rim (radius 10), its wall the face beside it (the
/// pin's `a_law_extension_off_a_cylinder` and `law_extensions_refused`, the strip alone): at
/// 0 degrees the wall continued 5 up, 2 pi 10 5; at 30 degrees toward the wall's normal the
/// cone frustum out to radius 12.5, slant 5, pi (10 + 12.5) 5; at -60 degrees leaning in, 5
/// long it reaches radius 10 - 5 sin 60 (pi (10 + 5.67) 5), but 15 long its rulings cross the
/// axis and the strip folds: refused.
#[test]
fn a_close_strip_off_a_rim_folds_past_its_axis() {
    let made = cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &doc()).unwrap();
    let c = made.body;
    let (top, wall) = (made.faces.top, made.faces.wall);
    let rim: Vec<EdgeId> = c.face(top).unwrap().uses().map(|u| u.edge().id()).collect();
    let law = |deg: f64, d: f64| {
        strip(
            Rulings::Angle {
                angle: ruling_angle(deg.to_radians()).unwrap(),
                reference: None,
            },
            d,
            wall,
        )
    };
    let tol = far_tolerance(30.0, 5.0);
    let s60 = 60f64.to_radians().sin();
    for (deg, want, top_z) in [
        (0.0, 2.0 * PI * 10.0 * 5.0, 25.0),
        (30.0, PI * 22.5 * 5.0, 20.0 + 5.0 * 30f64.to_radians().cos()),
        (-60.0, PI * (20.0 - 5.0 * s60) * 5.0, 22.5),
    ] {
        let s = with_cx(|cx| ruled_strip_close(&c, &rim, &law(deg, 5.0), tol, cx)).unwrap();
        let body = &s.done.body;
        assert!(
            rel(area_of(body), want) < 1e-6,
            "{deg}: {} vs {want}",
            area_of(body)
        );
        assert!(s.free.iter().all(|f| !f), "{deg}: exact");
        let (_, hi) = vertex_box(body);
        assert!((hi.z - top_z).abs() < 1e-9, "{deg}: {hi:?}");
    }
    assert_eq!(
        with_cx(|cx| ruled_strip_close(&c, &rim, &law(-60.0, 15.0), tol, cx)).unwrap_err(),
        StripError::Refused(StripRefusal::Folds { strip: 0 })
    );
    // nor is one built that way without a tolerance
    assert_eq!(
        with_cx(|cx| ruled_strip(&c, &rim, &law(-60.0, 15.0), cx)).unwrap_err(),
        StripError::Refused(StripRefusal::Folds { strip: 0 })
    );
}

/// The prism 10 high on the piece of a disc of radius `r` about the origin above `y = c`, and
/// the two edges round its top: the chord and the arc.
fn cap_prism(r: f64, c: f64) -> (Brep, FaceId, [EdgeId; 2]) {
    let d = doc();
    let x = (r * r - c * c).sqrt();
    let segs = vec![
        Segment::Line {
            start: Point2::new(-x, c),
            end: Point2::new(x, c),
        },
        Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: Point2::new(x, c),
            end: Point2::new(-x, c),
            sense: scx_num::frame::Sense::Forward,
        },
    ];
    let region = Region::new(segs, Vec::new(), d.resolution()).unwrap();
    let made = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &d).unwrap();
    let rim = [p(0.0, c, 10.0), p(0.0, r, 10.0)].map(|q| edge_at(&made.body, q));
    (made.body, made.faces.end, rim)
}

/// Every edge of a finished strip has two faces but the ones round its outside, and no check
/// finds anything, faces that cross among them. Returns how many of its questions the full
/// check left open.
#[track_caller]
fn sound(b: &Brep, what: &str) -> usize {
    let bad = scx_testkit::bodies::check::violations(
        &b.edit(),
        scx_testkit::bodies::check::Tolerance::default(),
    );
    assert!(bad.is_empty(), "{what}: {bad:?}");
    let full = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(full.list.is_empty(), "{what}: {:?}", full.list);
    full.undecided.len()
}

/// A chord and an arc round one top, whose outside corners turn by `t = pi - acos(c / R)`: a
/// strip `d` wide off both, for a small, a half and a large piece of the disc.
///
/// Across the top, mitred, each strip is its own plane, carried on by `d tan(t / 2)` at each
/// end: `d L` and the ring `((R + d)^2 - R^2) f / 2` over the arc's angle `f = 2 (pi - t)`, and
/// four triangles `d^2 tan(t / 2) / 2`. Rounded, two sectors `t d^2 / 2` in their place.
///
/// At `a` from the normal the chord's strip stays a plane and the arc's is a cone, that keeps
/// its own sides, so that each corner has a triangle of its own from the cone's side to the
/// mitre: with `g = d sin a` the reach outward, `d` high seen square to its base
/// `g tan(t / 2)`. The cone is `d f (R + g / 2)`. Rounded, two pieces `t d g / 2` of cones.
#[test]
fn a_chord_and_its_arc_meet_at_their_corners() {
    let (r, d) = (5.0_f64, 2.0_f64);
    for c in [3.0_f64, 0.0, -3.0] {
        let (b, top, rim) = cap_prism(r, c);
        let half = (c / r).acos();
        let (f, t, chord) = (2.0 * half, PI - half, 2.0 * (r * r - c * c).sqrt());
        let k = (0.5 * t).tan();
        for a in [30f64.to_radians(), PI / 4.0, PI / 2.0] {
            let g = d * a.sin();
            let flat = (a - PI / 2.0).abs() < 1e-12;
            let modes: &[Rulings] = if flat {
                &[
                    Rulings::Tangent,
                    Rulings::Angle {
                        angle: PI / 2.0,
                        reference: None,
                    },
                ]
            } else {
                &[Rulings::Angle {
                    angle: a,
                    reference: None,
                }]
            };
            let strips = d * chord + d * f * (r + 0.5 * g);
            // the chord's two triangles, and the arc's two
            let (mitred, rounded) = (strips + 2.0 * d * g * k, strips + t * d * g);
            for &m in modes {
                let what = format!("c {c}, {m:?}");
                let s = with_cx(|cx| ruled_strip(&b, &rim, &strip(m, d, top), cx)).unwrap();
                let body = &s.done.body;
                assert!(
                    rel(area_of(body), mitred) < 1e-6,
                    "{what}: {} vs {mitred}",
                    area_of(body)
                );
                let corners = s
                    .pieces
                    .iter()
                    .filter(|q| matches!(q, Piece::Corner(_)))
                    .count();
                assert_eq!(corners, if flat { 0 } else { 2 }, "{what}");
                assert_eq!(body.faces().len(), 2 + corners, "{what}");
                assert_eq!(shared(body), 2 + corners, "{what}");
                assert_eq!(sound(body, &what), 0, "{what}, mitred: left open");
                let round = RuledStrip {
                    corners: Corners::Round,
                    ..strip(m, d, top)
                };
                let s = with_cx(|cx| ruled_strip(&b, &rim, &round, cx)).unwrap();
                let body = &s.done.body;
                assert!(
                    rel(area_of(body), rounded) < 1e-6,
                    "{what}: {} vs {rounded}",
                    area_of(body)
                );
                assert_eq!((body.faces().len(), shared(body)), (4, 4), "{what}");
                // at 30 degrees round the large piece the check leaves one question open
                let allowed = usize::from(c < 0.0 && a < 0.6);
                let open = sound(body, &what);
                assert!(open <= allowed, "{what}, rounded: {open} left open");
            }
        }
    }
}

/// Two edges at a cube's corner whose strips leave them along the normals of two different
/// faces, in one plane: at the corner the strips stand a quarter turn apart. Rounded, a
/// quarter disc joins them (area `2 (10 2) + pi`), mitred, a square (`2 (10 2) + 4`).
///
/// Every pair of edges, under every face. A face beside both, or beside neither (then the one
/// they share is taken), gives them one normal, and nothing is to join. A face beside one leaves
/// the other its own two, that agree with it equally well: for one of them the strips are in one
/// plane, for the other their far edges pass each other, and there is no corner. Of the 48 it is
/// 24 each.
#[test]
fn strips_along_two_faces_normals_are_joined_by_a_quarter_disc() {
    let b = cube();
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let ends = |e: EdgeId| {
        let e = b.edge(e).unwrap();
        [e.start(), e.end()].map(|v| (v.id(), v.point()))
    };
    let (mut one_plane, mut joined, mut passing) = (0, 0, 0);
    for (i, &e) in edges.iter().enumerate() {
        for &g in &edges[i + 1..] {
            let shared = ends(e).into_iter().find(|v| ends(g).contains(v));
            for &f in &faces {
                let what = format!("{e:?} and {g:?} under {f:?}");
                let asked = strip(Rulings::Normal, 2.0, f);
                let round = RuledStrip {
                    corners: Corners::Round,
                    ..asked.clone()
                };
                let mitre = with_cx(|cx| ruled_strip(&b, &[e, g], &asked, cx));
                let Some((_, corner)) = shared else {
                    let apart = Err(StripError::Refused(StripRefusal::NotOneChain));
                    assert_eq!(mitre.map(|_| ()), apart, "{what}");
                    continue;
                };
                let beside = [e, g].map(|e| b.edge_faces(e).contains(&f));
                if beside[0] == beside[1] {
                    let body = mitre.unwrap().done.body;
                    assert!(rel(area_of(&body), 40.0) < 1e-6, "{what}");
                    assert_eq!(sound(&body, &what), 0, "{what}");
                    one_plane += 1;
                    continue;
                }
                match mitre {
                    Ok(mitre) => {
                        let body = &mitre.done.body;
                        assert!(rel(area_of(body), 44.0) < 1e-6, "{what}");
                        assert_eq!(sound(body, &what), 0, "{what}");
                        let s = with_cx(|cx| ruled_strip(&b, &[e, g], &round, cx)).unwrap();
                        let body = &s.done.body;
                        assert!(rel(area_of(body), 40.0 + PI) < 1e-6, "{what}");
                        assert_eq!((body.faces().len(), self::shared(body)), (3, 2), "{what}");
                        assert_eq!(sound(body, &what), 0, "{what}");
                        joined += 1;
                    }
                    Err(refused) => {
                        let far = StripError::Refused(StripRefusal::FarEdgesApart(corner));
                        assert_eq!(refused, far, "{what}");
                        passing += 1;
                    }
                }
            }
        }
    }
    assert_eq!((one_plane, joined, passing), (96, 24, 24));
}

/// Two strips along a cube's top edges, each `lean` off the normal of its own side of the cube, so that both lean
/// alike out of the plane of the two normals. Up to the lean at which the cone about the line halfway between the
/// normals turns by the most a corner may, the corner is the flat sector, a quarter disc; past it that cone, `sqrt(2)`
/// as large. Both sides of that jump, near 3.54e-7 rad.
#[test]
fn a_lean_past_the_turn_limit_takes_the_cone_between_the_normals() {
    let b = cube();
    let ends = [p(10.0, 5.0, 10.0), p(5.0, 10.0, 10.0)].map(|q| edge_at(&b, q));
    for (lean, corner) in [
        (0.0, PI),
        (2e-7, PI),
        (-2e-7, PI),
        (4e-7, PI * 2f64.sqrt()),
        (-4e-7, PI * 2f64.sqrt()),
    ] {
        let along = Rulings::Angle {
            angle: lean,
            reference: None,
        };
        let mut round = 0;
        for f in b.faces().map(scx_brep::Face::id) {
            let asked = RuledStrip {
                corners: Corners::Round,
                ..strip(along, 2.0, f)
            };
            let Ok(s) = with_cx(|cx| ruled_strip(&b, &ends, &asked, cx)) else {
                continue;
            };
            let got = area_of(&s.done.body) - 40.0;
            // both along the top's normal: nothing between them
            if got.abs() > 1e-3 {
                assert!((got - corner).abs() < 1e-3, "{lean}: {got} for {corner}");
                round += 1;
            }
        }
        assert!(round > 0, "{lean}");
    }
}

/// The corners no strip is made for, each named at its vertex.
#[test]
fn a_corner_its_strips_cannot_meet_at_is_named() {
    // a half disc on a wider block: the arc meets the block's top in an inside corner
    let d = doc();
    let line = |a: (f64, f64), b: (f64, f64)| Segment::Line {
        start: Point2::new(a.0, a.1),
        end: Point2::new(b.0, b.1),
    };
    let segs = vec![
        line((-10.0, -4.0), (10.0, -4.0)),
        line((10.0, -4.0), (10.0, 0.0)),
        line((10.0, 0.0), (5.0, 0.0)),
        Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: Point2::new(5.0, 0.0),
            end: Point2::new(-5.0, 0.0),
            sense: scx_num::frame::Sense::Forward,
        },
        line((-5.0, 0.0), (-10.0, 0.0)),
        line((-10.0, 0.0), (-10.0, -4.0)),
    ];
    let region = Region::new(segs, Vec::new(), d.resolution()).unwrap();
    let made = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &d).unwrap();
    let pair = [p(7.5, 0.0, 10.0), p(0.0, 5.0, 10.0)].map(|q| edge_at(&made.body, q));
    let is = |at: Point3, want: Point3| at.distance(want) < 1e-9;
    for corners in [Corners::Mitre, Corners::Round] {
        let asked = RuledStrip {
            corners,
            ..strip(Rulings::Tangent, 2.0, made.faces.end)
        };
        let got = with_cx(|cx| ruled_strip(&made.body, &pair, &asked, cx)).unwrap_err();
        assert!(
            matches!(got, StripError::Unsupported(StripUnsupported::CutBackCurved(at)) if is(at, p(5.0, 0.0, 10.0))),
            "{corners:?}: {got:?}"
        );
    }
    // an angle from one fixed direction leaves the two edges at different heights: the far
    // edges pass each other
    let b = cube();
    let pair = [p(5.0, 0.0, 10.0), p(10.0, 5.0, 10.0)].map(|q| edge_at(&b, q));
    let top = face_through(&b, p(5.0, 5.0, 10.0));
    let askew = Rulings::Angle {
        angle: PI / 4.0,
        reference: Some(v(1.0, 0.3, 0.2)),
    };
    let got = with_cx(|cx| ruled_strip(&b, &pair, &strip(askew, 2.0, top), cx)).unwrap_err();
    assert!(
        matches!(got, StripError::Refused(StripRefusal::FarEdgesApart(at)) if is(at, p(10.0, 0.0, 10.0))),
        "{got:?}"
    );
    // a direction along the bisector of the two edges, the strips laid along it in the top: at
    // the corner one side turns right back on the other, and no way round is named to join them
    for corners in [Corners::Mitre, Corners::Round] {
        let along = Rulings::Angle {
            angle: 0.0,
            reference: Some(v(1.0, 1.0, 0.0)),
        };
        let asked = RuledStrip {
            corners,
            ..strip(along, 2.0, top)
        };
        let got = with_cx(|cx| ruled_strip(&b, &pair, &asked, cx)).unwrap_err();
        let at = match (corners, &got) {
            (Corners::Mitre, StripError::Refused(StripRefusal::StripsCross(at)))
            | (Corners::Round, StripError::Refused(StripRefusal::TurnBack(at))) => *at,
            _ => panic!("{corners:?}: {got:?}"),
        };
        assert!(is(at, p(10.0, 0.0, 10.0)), "{corners:?}: {got:?}");
    }
    // angles from a direction in the top itself, to one side of it: the chord's strip leaves
    // toward its own end, the arc's away from its, and the far edges carried on cross
    let (cap, _, rim) = cap_prism(5.0, 1.5);
    let wall = face_through(&cap, p(0.0, 1.5, 5.0));
    for a in [-120.0_f64, -45.0, 0.0, 45.0, 180.0] {
        let mut asked = strip(
            Rulings::Angle {
                angle: a.to_radians(),
                reference: Some(Vec3::Y),
            },
            2.0,
            wall,
        );
        let got = with_cx(|cx| ruled_strip(&cap, &rim, &asked, cx)).unwrap_err();
        assert!(
            matches!(got, StripError::Refused(StripRefusal::StripsCross(at)) if is(at, p(22.75_f64.sqrt(), 1.5, 10.0))),
            "{a}: {got:?}"
        );
        // rounded, a sector joins them all the same
        asked.corners = Corners::Round;
        let s = with_cx(|cx| ruled_strip(&cap, &rim, &asked, cx)).unwrap();
        assert_eq!(
            (s.done.body.faces().len(), shared(&s.done.body)),
            (4, 4),
            "{a}"
        );
    }
}
