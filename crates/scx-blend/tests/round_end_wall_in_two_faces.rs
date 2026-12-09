// Written for solidcorex. Apache-2.0.
//! The pin's `a_round_ends_on_a_taller_wall_held_as_two_faces` (solidcore-ops tests/blend.rs,
//! #25596, SolidCraft #24512): a round along an arm's top edge ends on a taller cylinder that
//! the arm's wall runs into, where the cylinder's wall is held as two faces, cut at the level
//! of the arm's top as a part built in layers holds it.
//!
//! The body: a cylinder of radius 30 about the z axis, 7 tall, with an arm 3 tall along +x
//! (to x = 55) whose side walls join the cylinder on concave arcs of radius 8. The arcs pass
//! through the points where arcs tangent to the cylinder would touch it, turned about them by
//! 2e-6 rad, as arcs drawn through three points are. The cylinder's wall is then cut by the
//! plane z = 3, so four edges meet at the touch point: the arm's top edge, the vertical seam
//! between the arm's wall and the lower wall face, the foot of the upper wall face on the
//! arm's top, and the cut between the two wall faces. The pin's corner takes the two wall
//! faces as one wall there (`wall_in_two_faces`, `continued_face_holds_edge`); before #25596
//! it built the end as a plain end on the upper face and failed. scx needs no such test: the
//! rail on the arm's wall leaves onto the lower wall face, the rail on the top onto the upper,
//! and the two share the cut, so the round is cut by one face up to the cut and by the other
//! past it (row `BL14h`, `corner::two_end_faces`, a `FaceEnd::Cuts`). Both are the one cylinder,
//! so the end is the pin's.
//!
//! A round of radius 0.8 on the arm's upper top edge (the arc and the straight wall) ends on
//! the cylinder's wall carried down. Truth, the pin test's closed form: with d the distance in
//! from the edge, the round takes off the height h(d) = r - sqrt(2 r d - d^2) over the band
//! 0 <= d <= r of the top face, and nothing under the cylinder. Over the arc, about its centre
//! A with rho = 8 + d, the band outside the cylinder ends at
//! d*(phi) = min(r, -A.e - sqrt((A.e)^2 - |A|^2 + 30^2) - 8) along e = (cos phi, sin phi), and
//! the volume is the integral over phi of H(d*), H(d) the integral of h(x) (8 + x) from 0 to d,
//! in closed form; along the straight wall it is (1 - pi/4) r^2 per unit length.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

const R_BIG: f64 = 30.0;
const RC: f64 = 8.0;
const HALF: f64 = 18.0;
const LEN: f64 = 55.0;
const TOP: f64 = 3.0;
const TALL: f64 = 7.0;
const R: f64 = 0.8;
const THETA: f64 = 2e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn at(c: Point2, p: Point2) -> f64 {
    fmath::atan2(p.y - c.y, p.x - c.x)
}

/// The arc's centre for an arc tangent to the cylinder turned about the touch point by
/// `THETA` (away from the cylinder), and the touch point.
fn centre() -> (Point2, Point2) {
    let ax = ((R_BIG + RC) * (R_BIG + RC) - (HALF + RC) * (HALF + RC)).sqrt();
    let touch = Point2::new(
        ax * R_BIG / (R_BIG + RC),
        (HALF + RC) * R_BIG / (R_BIG + RC),
    );
    let out = [(ax - touch.x) / RC, (HALF + RC - touch.y) / RC];
    let (s, c) = fmath::sin_cos(THETA);
    (
        Point2::new(
            touch.x + RC * (out[0] * c - out[1] * s),
            touch.y + RC * (out[0] * s + out[1] * c),
        ),
        touch,
    )
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

/// The arm and the cylinder joined, the cylinder's wall cut at z = 3; with the round's two
/// edges (the upper arc's and the straight wall's top edges).
fn body() -> (Brep, Vec<EdgeId>) {
    let (a1, t) = centre();
    let j = Point2::new(a1.x, a1.y - RC);
    let flip = |p: Point2| Point2::new(p.x, -p.y);
    let segs = vec![
        Segment::arc(a1, j, t, Sense::Reversed),
        Segment::arc(Point2::new(0.0, 0.0), t, flip(t), Sense::Forward),
        Segment::arc(flip(a1), flip(t), flip(j), Sense::Reversed),
        Segment::line(flip(j), Point2::new(LEN, -j.y)),
        Segment::line(Point2::new(LEN, -j.y), Point2::new(LEN, j.y)),
        Segment::line(Point2::new(LEN, j.y), j),
    ];
    let doc = Document::default();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let span = Span {
        start: mm(0.0),
        end: mm(TOP),
    };
    let arm = with_cx(|cx| scx_make::extrude(&region, &Frame::WORLD, span, cx))
        .unwrap()
        .body;
    let disc = with_cx(|cx| scx_make::cylinder(&Frame::WORLD, mm(R_BIG), mm(TALL), cx))
        .unwrap()
        .body;
    let whole = with_cx(|cx| boolean(&arm, &disc, BooleanOp::Union, cx))
        .unwrap()
        .body;
    // bottom, arm's top, cylinder's top, its wall, two arcs, two side walls, the arm's end
    assert_eq!(whole.faces().count(), 9);
    let wall = whole
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - R_BIG).abs() < 1e-9))
        .unwrap()
        .id();
    let cut = Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, TOP), Vec3::Z, Vec3::X).unwrap(),
    ));
    let b = with_cx(|cx| split_faces(&whole, &[wall], &[Tool::Surface(&cut)], cx))
        .unwrap()
        .body;
    // the wall is two faces
    assert_eq!(b.faces().count(), 10);
    let mid = 0.5 * (-PI / 2.0 + at(a1, t));
    let (s, c) = fmath::sin_cos(mid);
    let edges = vec![
        edge_at(&b, Point3::new(a1.x + RC * c, a1.y + RC * s, TOP)),
        edge_at(&b, Point3::new(0.5 * (j.x + LEN), j.y, TOP)),
    ];
    (b, edges)
}

/// The pin test's closed form of the volume the round takes off.
fn removed_truth() -> f64 {
    let (centre, touch) = centre();
    let r = R;
    // int of (r - sqrt(r^2 - y^2)) (rc + r - y) dy: H(d) = f(r) - f(r - d), with y = r - x
    let f = |y: f64| {
        let q = (r * r - y * y).max(0.0).sqrt();
        let i_sqrt = 0.5 * (y * q + r * r * fmath::asin((y / r).clamp(-1.0, 1.0)));
        r * ((RC + r) * y - y * y / 2.0) - ((RC + r) * i_sqrt + q * q * q / 3.0)
    };
    let depth = |phi: f64| {
        let (s, c) = fmath::sin_cos(phi);
        let along = centre.x * c + centre.y * s;
        let disc = along * along - (centre.x * centre.x + centre.y * centre.y - R_BIG * R_BIG);
        if disc <= 0.0 {
            r
        } else {
            (-along - disc.sqrt() - RC).clamp(0.0, r)
        }
    };
    // Simpson over the arc's angle, from the straight wall to the touch point
    let (from, to, steps) = (-PI / 2.0, at(centre, touch), 4000_u32);
    let mut sum = 0.0;
    for i in 0..=steps {
        let phi = from + (to - from) * f64::from(i) / f64::from(steps);
        let weight = if i == 0 || i == steps {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += weight * (f(r) - f(r - depth(phi)));
    }
    let over_arc = (to - from).abs() / f64::from(steps) / 3.0 * sum;
    let along_wall = (1.0 - PI / 4.0) * r * r * (LEN - centre.x);
    over_arc + along_wall
}

#[test]
fn a_round_ends_on_a_taller_wall_held_as_two_faces() {
    let (b, edges) = body();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    let got = with_cx(|cx| blend(&b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let f = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
    assert!(f.list.is_empty(), "{:?}", f.list);
    // the two rounds; the wall carried down is the lower wall face's
    assert_eq!(got.faces().count(), 12);
    let (removed, truth) = (vol(&b) - vol(&got), removed_truth());
    assert!((removed - truth).abs() < 1e-6, "{removed} against {truth}");
}
