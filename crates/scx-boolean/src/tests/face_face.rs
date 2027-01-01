// Written for solidcorex. Apache-2.0.
//! Stage 4 on blocks, cylinders and spheres: every answer worked by hand from the geometry.

use core::f64::consts::{PI, TAU};

use scx_brep::Brep;
use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_ssi::analytic::Contact;
use scx_testkit::bodies::made::{cylinder, sphere};

use super::{cuboid, pt, run, unit};
use crate::boolean::{Interference, interfere};
use crate::faceface::{FaceFace, Section, face_face};
use crate::geom::{Operands, Side};

fn ff(a: &Brep, b: &Brep) -> (Interference, FaceFace) {
    let mut i = run(a, b).unwrap();
    let f = face_face(
        Operands { a, b },
        &mut i,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (i, f)
}

fn r(x: f64) -> f64 {
    let y = (x * 1e6).round() / 1e6;
    if y == 0.0 { 0.0 } else { y }
}

/// A section's length, by a fine polyline (the curves here are lines and circles).
fn length(s: &Section) -> f64 {
    let n = 4096;
    let at = |k: usize| {
        #[expect(clippy::cast_precision_loss, reason = "small counts")]
        let f = k as f64 / n as f64;
        s.curve.point(s.t.min() + f * s.t.length())
    };
    (0..n).map(|k| at(k).distance(at(k + 1))).sum()
}

/// A section as the tests compare it: length, then its end points (sorted), then contact.
#[derive(Debug, PartialEq, PartialOrd)]
struct Cut {
    len: f64,
    ends: Option<[[f64; 3]; 2]>,
    tangent: bool,
}

fn cuts(i: &Interference, f: &FaceFace) -> Vec<Cut> {
    let p = |k: usize| {
        let q = i.points[k].at;
        [r(q.x), r(q.y), r(q.z)]
    };
    // The ends are merged points, and the curve runs between them.
    for s in &f.sections {
        if let Some([e0, e1]) = s.ends {
            assert!(s.curve.point(s.t.min()).distance(i.points[e0].at) < 1e-9);
            assert!(s.curve.point(s.t.max()).distance(i.points[e1].at) < 1e-9);
        }
    }
    let mut out: Vec<Cut> = f
        .sections
        .iter()
        .map(|s| Cut {
            len: r(length(s)),
            ends: s.ends.map(|[a, b]| {
                let mut e = [p(a), p(b)];
                e.sort_by(|x, y| x.partial_cmp(y).unwrap());
                e
            }),
            tangent: s.contact == Contact::Tangent,
        })
        .collect();
    out.sort_by(|x, y| x.partial_cmp(y).unwrap());
    out
}

fn cut(len: f64, ends: [[f64; 3]; 2]) -> Cut {
    let mut ends = ends.map(|e| e.map(r));
    ends.sort_by(|x, y| x.partial_cmp(y).unwrap());
    Cut {
        len: r(len),
        ends: Some(ends),
        tangent: false,
    }
}

fn sorted(mut v: Vec<Cut>) -> Vec<Cut> {
    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
    v
}

/// The lying pieces as (side, length, along a boundary edge), sorted.
fn lying(a: &Brep, b: &Brep, f: &FaceFace) -> Vec<(Side, f64, bool)> {
    let mut v: Vec<(Side, f64, bool)> = f
        .lying
        .iter()
        .map(|l| {
            let body = if l.side == Side::A { a } else { b };
            let ed = body.edge(l.edge).unwrap();
            let scx_brep::EdgeShape::Curve { curve, .. } = ed.shape() else {
                panic!("a lying edge has a curve");
            };
            let len = curve.point(l.t.min()).distance(curve.point(l.t.max()));
            (l.side, r(len), l.along.is_some())
        })
        .collect();
    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
    v
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        pt(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

pub(super) const Z: [f64; 3] = [0.0, 0.0, 1.0];
pub(super) const X: [f64; 3] = [1.0, 0.0, 0.0];

pub(super) fn cyl(
    o: [f64; 3],
    z: [f64; 3],
    x: [f64; 3],
    radius: f64,
    h: f64,
    doc: Document,
) -> Brep {
    cylinder(
        &frame(o, z, x),
        Length::from_mm(radius),
        Length::from_mm(h),
        &doc,
    )
    .unwrap()
    .body
}

pub(super) fn ball(o: [f64; 3], radius: f64, doc: Document) -> Brep {
    sphere(&frame(o, Z, X), Length::from_mm(radius), &doc)
        .unwrap()
        .body
}

#[test]
fn overlapping_cubes_meet_in_six_half_unit_lines() {
    // b = a + (0.5, 0.5, 0.5). Each face of a's corner (1, 1, 1) meets the two faces of
    // b's corner (0.5, 0.5, 0.5) it is not parallel to in a line from the edge-face
    // point where b's edge enters it to the one where a's edge leaves b's face: 0.5 long.
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([0.5; 3], [1.5; 3], doc));
    let (i, f) = ff(&a, &b);
    let want = sorted(vec![
        cut(0.5, [[1.0, 0.5, 0.5], [1.0, 0.5, 1.0]]),
        cut(0.5, [[1.0, 0.5, 0.5], [1.0, 1.0, 0.5]]),
        cut(0.5, [[0.5, 1.0, 0.5], [1.0, 1.0, 0.5]]),
        cut(0.5, [[0.5, 1.0, 0.5], [0.5, 1.0, 1.0]]),
        cut(0.5, [[0.5, 0.5, 1.0], [1.0, 0.5, 1.0]]),
        cut(0.5, [[0.5, 0.5, 1.0], [0.5, 1.0, 1.0]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
    assert!(f.coincident.is_empty());
    assert!(f.lying.is_empty());
    assert!(f.touches.is_empty());
}

#[test]
fn a_block_through_a_side_meets_in_three_lines_and_shares_its_top() {
    // b = [0.25, 0.75] x [-0.5, 0.5] x [0.5, 1] enters a's front face y = 0 through a
    // rectangle's three sides: x = 0.25 and x = 0.75 for z in [0.5, 1], and z = 0.5 for x
    // in [0.25, 0.75]. Its top lies in a's top, both facing +z; the top's other crossings
    // run along an edge of one of the faces, so they are lying pieces, not sections:
    // a's front top edge on b's top over x in [0.25, 0.75], b's x = 0.25 and x = 0.75 top
    // edges on a's top over y in [0, 0.5], and b's back top edge whole (0.5 long).
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([0.25, -0.5, 0.5], [0.75, 0.5, 1.0], doc));
    let (i, f) = ff(&a, &b);
    let want = sorted(vec![
        cut(0.5, [[0.25, 0.0, 0.5], [0.25, 0.0, 1.0]]),
        cut(0.5, [[0.75, 0.0, 0.5], [0.75, 0.0, 1.0]]),
        cut(0.5, [[0.25, 0.0, 0.5], [0.75, 0.0, 0.5]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
    assert_eq!(f.coincident.len(), 1);
    assert!(f.coincident[0].same);
    assert_eq!(
        lying(&a, &b, &f),
        vec![
            (Side::A, 0.5, false),
            (Side::B, 0.5, false),
            (Side::B, 0.5, false),
            (Side::B, 0.5, false),
        ]
    );
}

#[test]
fn blocks_sharing_a_face_coincide_there_facing_apart() {
    // b = a + (1, 0, 0): a's x = 1 face is b's x = 1 face, the normals opposite. The other
    // pairs meet only along the shared face's edges: no sections, and no coincidence of
    // width between the tops (or bottoms, fronts, backs), which only touch along a line.
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0], doc));
    let (_, f) = ff(&a, &b);
    assert!(f.sections.is_empty());
    assert_eq!(f.coincident.len(), 1);
    assert!(!f.coincident[0].same);
    // Every lying edge runs along an edge of the face it lies on: the shared square's
    // four edges, each of both operands, each 1 long.
    let l = lying(&a, &b, &f);
    assert!(!l.is_empty());
    // Each edge of the square lies on two faces of the other: the shared one and the one
    // beyond its edge. 4 edges, 2 faces, 2 operands.
    assert_eq!(l.len(), 16);
    assert!(
        l.iter().all(|&(_, len, along)| along && len == 1.0),
        "{l:?}"
    );
    // The other pairs touch only at the square's corners, on both faces' boundaries.
    assert!(f.touches.is_empty(), "{:?}", f.touches);
}

#[test]
fn a_cylinder_through_a_block_meets_its_top_and_bottom_in_whole_circles() {
    // The unit cylinder from z = -1 to 2 through [-2, 2]^2 x [0, 1]: the wall meets the
    // top and bottom in unit circles inside both faces. Each is cut once, where the wall's
    // seam ruling (at +x) crosses the face, so each is one turn from that point to itself.
    let doc = Document::default();
    let a = cuboid([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0], doc);
    let b = cyl([0.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let (i, f) = ff(&a, &b);
    let want = sorted(vec![
        cut(TAU, [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]),
        cut(TAU, [[1.0, 0.0, 1.0], [1.0, 0.0, 1.0]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
    assert!(f.coincident.is_empty());
}

#[test]
fn a_cylinder_on_a_blocks_side_meets_it_in_half_circles_and_two_rulings() {
    // The unit cylinder about x = 2, y = 0 from z = -1 to 2, against [-2, 2]^2 x [0, 1]:
    // the top and bottom keep the half of each circle with x < 2 (pi long), cut where the
    // block's x = 2 edges cross the wall at y = +-1; the side x = 2 holds the axis, so it
    // meets the wall in the rulings y = +-1 over the face's z in [0, 1].
    let doc = Document::default();
    let a = cuboid([-2.0, -2.0, 0.0], [2.0, 2.0, 1.0], doc);
    let b = cyl([2.0, 0.0, -1.0], Z, X, 1.0, 3.0, doc);
    let (i, f) = ff(&a, &b);
    let want = sorted(vec![
        cut(PI, [[2.0, -1.0, 0.0], [2.0, 1.0, 0.0]]),
        cut(PI, [[2.0, -1.0, 1.0], [2.0, 1.0, 1.0]]),
        cut(1.0, [[2.0, -1.0, 0.0], [2.0, -1.0, 1.0]]),
        cut(1.0, [[2.0, 1.0, 0.0], [2.0, 1.0, 1.0]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
}

#[test]
fn a_plane_through_a_spheres_centre_meets_it_in_two_half_great_circles() {
    // The unit sphere against [0, 2] x [-2, 2]^2: the face x = 0 holds the centre and the
    // poles (0, 0, +-1), which are the sphere's vertices on that face, so the great circle
    // is cut there into two halves, pi each.
    let doc = Document::default();
    let a = ball([0.0; 3], 1.0, doc);
    let b = cuboid([0.0, -2.0, -2.0], [2.0, 2.0, 2.0], doc);
    let (i, f) = ff(&a, &b);
    let want = sorted(vec![
        cut(PI, [[0.0, 0.0, -1.0], [0.0, 0.0, 1.0]]),
        cut(PI, [[0.0, 0.0, -1.0], [0.0, 0.0, 1.0]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
}

#[test]
fn two_spheres_meet_in_a_circle_cut_at_a_seam() {
    // Unit spheres about the origin and (1, 0, 0) meet in the circle x = 1/2 of radius
    // sqrt(3)/2. a's seam meridian (y = 0, x > 0) crosses it at (1/2, 0, +-sqrt(3)/2);
    // b's (y = 0, x > 1) and both pairs of poles miss it. So two arcs between those
    // points, each half the circle: sqrt(3)/2 pi long.
    let doc = Document::default();
    let (a, b) = (ball([0.0; 3], 1.0, doc), ball([1.0, 0.0, 0.0], 1.0, doc));
    let (i, f) = ff(&a, &b);
    let h = 3.0_f64.sqrt() / 2.0;
    let want = sorted(vec![
        cut(h * PI, [[0.5, 0.0, -h], [0.5, 0.0, h]]),
        cut(h * PI, [[0.5, 0.0, -h], [0.5, 0.0, h]]),
    ]);
    assert_eq!(cuts(&i, &f), want);
}

#[test]
fn a_plane_tangent_to_a_cylinder_meets_it_in_one_tangent_ruling() {
    // The unit cylinder from z = 0 to 1, seam turned to -x, against [1, 2] x [-1, 1] x
    // [0, 1]: the face x = 1 touches the wall along the ruling x = 1, y = 0, from rim to
    // rim. The caps lie in the block's bottom and top but share only that line with them,
    // and the rims touch the block's bottom and top only along the cylinder's own edges.
    let doc = Document::default();
    let a = cyl([0.0; 3], Z, [-1.0, 0.0, 0.0], 1.0, 1.0, doc);
    let b = cuboid([1.0, -1.0, 0.0], [2.0, 1.0, 1.0], doc);
    let (i, f) = ff(&a, &b);
    let mut want = cut(1.0, [[1.0, 0.0, 0.0], [1.0, 0.0, 1.0]]);
    want.tangent = true;
    assert_eq!(cuts(&i, &f), vec![want]);
    assert!(f.coincident.is_empty(), "{:?}", f.coincident);
    // The wall meets the block's top and bottom only where the rims touch its x = 1 edges.
    assert!(f.touches.is_empty(), "{:?}", f.touches);
}

#[test]
fn crossed_cylinders_are_traced_into_two_loops() {
    // Perpendicular cylinders of unlike radii meet in a quartic: no closed form, so the
    // marcher traces it. The thin one passes through the wall in two loops, x = +-sqrt(1 -
    // y^2), which cross both seams where they meet at (1, 0, 1); the traced pieces lie on
    // both walls and add up to the two loops' length (73 §27). The thin wall also
    // touches the caps along the rulings y = 0, z = 0 and 1: closed-form lines.
    let doc = Document::default();
    let a = cyl([0.0; 3], Z, X, 1.0, 1.0, doc);
    let b = cyl([-2.0, 0.0, 0.5], X, Z, 0.5, 4.0, doc);
    let (_, f) = ff(&a, &b);
    let mut total = 0.0;
    for s in &f.sections {
        let n = 256;
        #[expect(clippy::cast_precision_loss, reason = "small counts")]
        let at = |k: usize| {
            s.curve
                .point(s.t.min() + s.t.length() * k as f64 / n as f64)
        };
        let wall = (fmath::hypot(at(n / 2).x, at(n / 2).y) - 1.0).abs() < 1e-5;
        for k in 0..=n {
            let p = at(k);
            assert!((fmath::hypot(p.y, p.z - 0.5) - 0.5).abs() < 1e-5, "{p:?}");
            if wall {
                assert!((fmath::hypot(p.x, p.y) - 1.0).abs() < 1e-5, "{p:?}");
            } else {
                let cap = p.z.abs().min((p.z - 1.0).abs());
                assert!(p.y.abs() < 1e-9 && cap < 1e-9 && p.x.abs() <= 1.0, "{p:?}");
            }
        }
        if wall {
            total += length(s);
        }
    }
    // One loop: y = cos(u) / 2, z = (1 + sin(u)) / 2, x = sqrt(1 - y^2).
    let n = 1 << 16;
    let at = |k: usize| {
        #[expect(clippy::cast_precision_loss, reason = "small counts")]
        let u = TAU * k as f64 / n as f64;
        let (y, z) = (0.5 * fmath::cos(u), 0.5 + 0.5 * fmath::sin(u));
        pt([(1.0 - y * y).sqrt(), y, z])
    };
    let one: f64 = (0..n).map(|k| at(k).distance(at(k + 1))).sum();
    assert!((total - 2.0 * one).abs() < 1e-4, "{total} vs {}", 2.0 * one);
}

#[test]
fn face_face_is_deterministic_and_mirrors_under_a_swap() {
    let doc = Document::default();
    let a = ball([0.0; 3], 1.0, doc);
    let b = cuboid([0.0, -2.0, -2.0], [2.0, 2.0, 2.0], doc);
    let once = |a: &Brep, b: &Brep| {
        let mut budget = Budget::unlimited();
        let ops = Operands { a, b };
        let mut i = interfere(ops, &mut budget, &Stop::new()).unwrap();
        let f = face_face(ops, &mut i, &mut budget, &Stop::new()).unwrap();
        (i, f, budget.used())
    };
    let (i1, f1, w1) = once(&a, &b);
    let (i2, f2, w2) = once(&a, &b);
    assert_eq!((&i1, &f1, w1), (&i2, &f2, w2));
    // Swapped, the same curves (the cuts compare positions, not ids or sides).
    let (j, g, _) = once(&b, &a);
    assert_eq!(cuts(&i1, &f1), cuts(&j, &g));
    for (s, t) in f1.sections.iter().zip(&g.sections) {
        assert_eq!(s.faces, [t.faces[1], t.faces[0]]);
    }
}

#[test]
fn a_plane_tangent_to_a_sphere_touches_it_at_one_point() {
    // The unit sphere against [-2, 2] x [1, 2] x [-2, 2]: the face y = 1 touches it at
    // (0, 1, 0), inside both faces and away from every edge, so no merged point is there.
    let doc = Document::default();
    let a = ball([0.0; 3], 1.0, doc);
    let b = cuboid([-2.0, 1.0, -2.0], [2.0, 2.0, 2.0], doc);
    let (_, f) = ff(&a, &b);
    assert!(f.sections.is_empty(), "{:?}", f.sections);
    assert_eq!(f.touches.len(), 1);
    let t = f.touches[0];
    assert!(t.at.distance(pt([0.0, 1.0, 0.0])) < 1e-9);
    assert_eq!(t.point, None);
}

/// `MR1e`: a circle along a circular boundary edge is a touch by certificate. The rim
/// `r 2` about `z` at height 5 lies on a cap's quarter arc of the same circle written in
/// another frame (turned a third of a turn, normal reversed): the quarter of the rim over
/// the arc is on it, the half that runs past it is not, and a rim `1e-6` wider is not on a
/// cap within `1e-7` but is within `1e-5`.
#[test]
fn circle_on_arc_is_certified_by_its_gap_and_angles() {
    use scx_curve::Circle;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    use scx_curve::circle_gap::circle_on_arc;

    let at = |z: f64, x: Vec3| Frame::new(pt([0.0, 0.0, 5.0]), Vec3::new(0.0, 0.0, z), x).unwrap();
    let circle = |f, r| Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    let rim = circle(at(1.0, Vec3::new(1.0, 0.0, 0.0)), 2.0);
    // The cap's frame: `x` at 120 degrees, `z` down, so its angle `u` is the rim's `120 - u`.
    let (c, s) = (fmath::cos(TAU / 3.0), fmath::sin(TAU / 3.0));
    let cap = circle(at(-1.0, Vec3::new(c, s, 0.0)), 2.0);
    // The cap's arc over `u` in [0, pi/2] is the rim's [30, 120] degrees.
    let arc = Extent1d::new(0.0, PI / 2.0).unwrap();
    let q = |a: f64, b: f64| Extent1d::new(a.to_radians(), b.to_radians()).unwrap();
    assert!(circle_on_arc(&rim, q(30.0, 120.0), &cap, arc, 1e-7));
    assert!(circle_on_arc(&rim, q(40.0, 100.0), &cap, arc, 1e-7));
    assert!(!circle_on_arc(&rim, q(30.0, 210.0), &cap, arc, 1e-7));
    assert!(!circle_on_arc(&rim, q(0.0, 90.0), &cap, arc, 1e-7));
    // A period on, the same piece.
    assert!(circle_on_arc(&rim, q(390.0, 480.0), &cap, arc, 1e-7));
    let whole = Extent1d::new(0.0, TAU).unwrap();
    let wide = circle(at(1.0, Vec3::new(1.0, 0.0, 0.0)), 2.0 + 1e-6);
    assert!(circle_on_arc(&rim, q(0.0, 360.0), &cap, whole, 1e-7));
    assert!(!circle_on_arc(&wide, q(0.0, 360.0), &cap, whole, 1e-7));
    assert!(circle_on_arc(&wide, q(0.0, 360.0), &cap, whole, 1e-5));
}

/// PF6779: the ellipse a plane leaning 30 degrees cuts a unit cylinder in, where it runs up to the
/// cylinder's rim at z = 0. The plane is 4e-6 short of touching the rim, so the ellipse is 6.9e-6
/// over it at the rim's nearest point and meets it 0.0028 away. That piece is within 1.2e-5 of the rim and
/// not within 6e-6; a piece as long again, a quarter turn from there, or a rim that ends before it, is not.
#[test]
fn ellipse_on_arc_bounds_a_short_piece_by_its_ends_and_sagittas() {
    use scx_curve::circle_gap::ellipse_on_arc;
    use scx_curve::{Circle, Ellipse};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    let up = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let rim = Circle::new(
        Frame::new(pt([0.0; 3]), up, x).unwrap(),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    // the plane z = sqrt(3) (x - 1 + 4e-6), along (1, 0, sqrt(3)) and y
    let (off, lean) = (4e-6, 3.0_f64.sqrt());
    let frame = Frame::new(
        pt([0.0, 0.0, lean * (off - 1.0)]),
        Vec3::new(-lean, 0.0, 1.0),
        Vec3::new(1.0, 0.0, lean),
    )
    .unwrap();
    let cut = Ellipse::new(
        frame,
        Length::from_mm(2.0),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let meet = fmath::acos(1.0 - off);
    let q = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let whole = q(0.0, TAU);
    assert!((cut.point(meet) - pt([1.0 - off, fmath::sin(meet), 0.0])).length() < 1e-9);
    assert!(ellipse_on_arc(&cut, q(0.0, meet), &rim, whole, 1.2e-5));
    assert!(!ellipse_on_arc(&cut, q(0.0, meet), &rim, whole, 6e-6));
    assert!(!ellipse_on_arc(
        &cut,
        q(0.0, 2.0 * meet),
        &rim,
        whole,
        1.2e-5
    ));
    assert!(!ellipse_on_arc(&cut, q(0.0, PI / 2.0), &rim, whole, 1.2e-5));
    assert!(ellipse_on_arc(
        &cut,
        q(0.0, meet),
        &rim,
        q(-0.1, 0.1),
        1.2e-5
    ));
    assert!(!ellipse_on_arc(
        &cut,
        q(0.0, meet),
        &rim,
        q(0.001, 1.0),
        1.2e-5
    ));
}

/// #649: a spline that climbs off a rim of radius 5 at a slope of 0.1, along the rim's tangent. Over
/// 5e-5 it is 5e-6 up, which is within 1e-5 and not within 4e-6; over 2e-4 it is 2e-5 up. A rim that
/// ends before the piece does not hold it, and one of the size of the reach holds nothing.
#[test]
fn piece_on_arc_bounds_a_short_spline_by_its_hull() {
    use scx_curve::circle_gap::piece_on_arc;
    use scx_curve::{Circle, Curve};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    let rim = |r: f64| {
        let axes = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(pt([0.0; 3]), axes.0, axes.1).unwrap();
        Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
    };
    // `(5, t, t / 10)`, the parameter the length along the tangent
    let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![[5.0, 0.0, 0.0], [5.0, 1.0, 0.1]];
    let net = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
    let curve = Curve::Nurbs(std::sync::Arc::new(net));
    let q = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let on = |to: f64, r: f64, arc: Extent1d, reach: f64| {
        let (mut budget, stop) = (Budget::new(1 << 10), Stop::new());
        piece_on_arc(&curve, q(0.0, to), &rim(r), arc, reach, &mut budget, &stop).unwrap()
    };
    let whole = q(0.0, TAU);
    assert!(on(5e-5, 5.0, whole, 1e-5));
    assert!(!on(5e-5, 5.0, whole, 4e-6));
    assert!(!on(2e-4, 5.0, whole, 1e-5));
    assert!(on(5e-5, 5.0, q(-0.1, 0.1), 1e-5));
    assert!(!on(5e-5, 5.0, q(1e-4, 1.0), 1e-5));
    assert!(!on(5e-5, 5.0, q(-1.0, 0.0), 1e-5));
    assert!(!on(5e-5, 1e-5, whole, 1e-5));
}

/// #649: a gap a twentieth of a micron long with many knots in it. The read is charged for each knot, a miss
/// ends where the spline leaves the arc, and one the ends rule out is not walked. A short grant and a stop
/// are errors, never "not on the edge".
#[test]
fn a_gap_of_many_spans_is_paid_and_can_be_stopped() {
    use crate::error::BooleanError;
    use crate::faceface::gap_on_arc;
    use scx_curve::{Circle, Curve};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    let axes = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(pt([0.0; 3]), axes.0, axes.1).unwrap();
    let rim = Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
    // `n` spans along the rim's tangent, up and down by 1e-6, and one point `bump` up at span `at`
    let zigzag = |n: usize, at: usize, bump: f64| {
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(|i| i as f64));
        knots.push(n as f64);
        let point = |i: usize| {
            let z = if i == at { bump } else { 1e-6 * (i % 2) as f64 };
            [5.0, 5e-5 * i as f64 / n as f64, z]
        };
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let net = scx_nurbs::NurbsCurve::new(knots, (0..=n).map(point).collect(), None).unwrap();
        Curve::Nurbs(std::sync::Arc::new(net))
    };
    let q = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let arc = q(-0.1, 0.1);
    let read = |curve: &Curve, n: usize, arc: Extent1d, grant: u64, stop: &Stop| {
        let mut budget = Budget::new(grant);
        let held = gap_on_arc(curve, q(0.0, n as f64), &rim, arc, 1e-5, &mut budget, stop);
        (held, budget.used())
    };
    let (go, halted) = (Stop::new(), Stop::new());
    halted.set();
    let plenty = 1 << 20;
    for n in [64, 8192] {
        let spans = n as u64;
        // a hit: one unit for each break and one for each span
        let flat = zigzag(n, 0, 0.0);
        let (held, paid) = read(&flat, n, arc, plenty, &go);
        assert!(held.unwrap(), "{n}");
        assert!((2 * spans..=2 * spans + 2).contains(&paid), "{n}: {paid}");
        // that grant is enough, one unit less is not, and says so
        assert!(read(&flat, n, arc, paid, &go).0.unwrap(), "{n}");
        for short in [0, spans, paid - 1] {
            let (held, _) = read(&flat, n, arc, short, &go);
            assert!(
                matches!(held, Err(BooleanError::Exhausted { .. })),
                "{n}: {short}"
            );
        }
        // a stop
        let (held, used) = read(&flat, n, arc, plenty, &halted);
        assert!(matches!(held, Err(BooleanError::Cancelled)), "{n}");
        assert!(used <= spans + 2, "{n}: {used}");
        // a miss at the far end pays for the way there, one in the middle for half of it
        for (at, spans_read) in [(n - 1, spans - 1), (n / 2, spans / 2)] {
            let (held, paid) = read(&zigzag(n, at, 2e-5), n, arc, plenty, &go);
            assert!(!held.unwrap(), "{n}: {at}");
            let most = spans + 2 + spans_read;
            assert!((most - 2..=most).contains(&paid), "{n}: {at}: {paid}");
        }
        // the arc starts past the piece's first end: told without a walk
        let (held, paid) = read(&flat, n, q(1e-4, 0.1), plenty, &go);
        assert!(!held.unwrap() && paid == 0, "{n}: {paid}");
    }
}

/// PF6779 (t2, 1222rI): an ellipse of semi-axes 1e12 and 1e6, its centre 1e12 to the side, that passes
/// 5e-6 inside a rim of radius 10. Its cosine is 1 to rounding a hundred-millionth of a turn on, where it
/// is truly 4.5e-5 inside: the place is lost, so it is not on the rim. The same ellipse a million times
/// smaller has its place, and is told both ways.
#[test]
fn ellipse_on_arc_refuses_a_place_lost_in_rounding() {
    use scx_curve::circle_gap::ellipse_on_arc;
    use scx_curve::{Circle, Ellipse};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let at = |c: f64| Frame::new(pt([c, 0.0, 0.0]), up, x).unwrap();
    let rim = Circle::new(at(0.0), Length::from_mm(10.0), Sense::Forward).unwrap();
    let q = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let whole = q(0.0, TAU);
    let cut = |a: f64| {
        let (a, b) = (Length::from_mm(a), Length::from_mm(a * 1e-6));
        Ellipse::new(at(10.0 - a.mm()), a, b, Sense::Forward).unwrap()
    };
    // `10 - 2 a sin^2(t / 2)` across and `1e-6 a sin(t)` up, from the rim
    let off = |a: f64, t: f64| {
        let s = fmath::sin(t / 2.0);
        let (x, y) = (10.0 - 2.0 * a * s * s, 1e-6 * a * fmath::sin(t));
        (fmath::hypot(x, y) - 10.0).abs()
    };
    assert!((off(1e12, 1e-8) - 4.5e-5).abs() < 1e-9);
    assert!(!ellipse_on_arc(
        &cut(1e12),
        q(1e-8, 1.01e-8),
        &rim,
        whole,
        1e-5
    ));
    assert!(off(1e6, 1e-6) < 6e-7 && off(1e6, 1e-5) > 4.9e-5);
    assert!(ellipse_on_arc(
        &cut(1e6),
        q(1e-6, 1.01e-6),
        &rim,
        whole,
        1e-5
    ));
    assert!(!ellipse_on_arc(
        &cut(1e6),
        q(1e-5, 1.01e-5),
        &rim,
        whole,
        1e-5
    ));
}

/// PF7180 (t2, 1222rI): a rim's arc counted from 2^52, two radians long. It starts 2.0777712 past a whole
/// number of turns (in 40 digits), and doubles there are 1 apart, so a place on it is told only once the turns
/// are taken off: a piece just inside either end is on it, and one a tenth outside either is not. The angle
/// -2 is 2.2054 past its start, a fifth outside.
#[test]
fn a_piece_on_an_arc_far_from_zero_is_told_by_its_place_in_the_turn() {
    use scx_curve::circle_gap::{circle_on_arc, ellipse_on_arc};
    use scx_curve::{Circle, Ellipse};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    let far = 4_503_599_627_370_496.0_f64;
    let start = fmath::atan2(fmath::sin(far), fmath::cos(far));
    assert!((start - 2.077_771_2).abs() < 1e-6);
    let frame = Frame::new(
        pt([0.0; 3]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let (r, near) = (Length::from_mm(10.0), Length::from_mm(10.0 - 1e-6));
    let rim = Circle::new(frame, r, Sense::Forward).unwrap();
    let oval = Ellipse::new(frame, r, near, Sense::Forward).unwrap();
    let q = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let arc = q(far, far + 2.0);
    for (at, on) in [
        (start + 1e-3, true),
        (start + 1.0, true),
        (start + 1.998, true),
        (start - 0.1, false),
        (start + 2.1, false),
        (-2.0, false),
        (start - 5e-4, false),
        (start + 1.9995, false),
    ] {
        let piece = q(at, at + 1e-3);
        assert_eq!(circle_on_arc(&rim, piece, &rim, arc, 1e-5), on, "{at}");
        assert_eq!(ellipse_on_arc(&oval, piece, &rim, arc, 1e-5), on, "{at}");
    }
}

/// `circle_on_arc` against t2's first control (1222rI): a circle of radius 1e12 whose centre is as far to the
/// side cancels the same way, and its bound counts that rounding.
#[test]
fn circle_on_arc_refuses_a_place_lost_in_rounding() {
    use scx_curve::Circle;
    use scx_curve::circle_gap::circle_on_arc;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    let circle = |c: f64, r: f64| {
        let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(pt([c, 0.0, 0.0]), up, x).unwrap();
        Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
    };
    let q = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let (rim, wide) = (circle(0.0, 10.0), circle(10.0 - 1e12, 1e12));
    let whole = q(0.0, TAU);
    for t in [q(1e-8, 1.01e-8), q(0.0, 1e-14)] {
        assert!(!circle_on_arc(&wide, t, &rim, whole, 1e-5));
    }
}

/// PF6779 (t2, 1222tM): two rims round one centre whose x axes are stored 8 units of `2^-53` long and short,
/// as [`Frame::from_axes`] allows. The radii are 1e-5 and 3e-14 apart, inside the reach, but the stored points
/// are 1.000000004758306e-5 apart, outside it. With exact axes the same radii are one rim within that reach.
/// The bound is never under the stored points' distance, nor the lower bound over it.
#[test]
fn circle_on_arc_counts_how_far_the_axes_are_off_unit() {
    use scx_curve::Circle;
    use scx_curve::circle_gap::{arc_apart, arc_gap, circle_on_arc};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::tol::rounding_of_copies;

    let u = f64::EPSILON / 2.0;
    let circle = |x: f64, r: f64| {
        let (x, z) = (Vec3::new(x, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let frame = Frame::from_axes(pt([0.0; 3]), x, z).unwrap();
        Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
    };
    let q = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let (piece, arc) = (q(0.0, 1e-3), q(-1.0, 1.0));
    let (wide, rim) = (10.000_010_000_000_03, 10.0);
    let reach = 1e-5 + rounding_of_copies(wide).mm();
    let (long, short) = (1.0 + 8.0 * u, 1.0 - 8.0 * u);
    let stored = circle(long, wide).point(0.0).x - circle(short, rim).point(0.0).x;
    assert!(stored > reach, "{stored:e} {reach:e}");
    for (xa, xb, on) in [
        (1.0, 1.0, true),
        (long, long, true),
        (short, long, true),
        (long, short, false),
    ] {
        let (a, b) = (circle(xa, wide), circle(xb, rim));
        let apart = a.point(0.0).x - b.point(0.0).x;
        let gap = arc_gap(&a, piece, &b);
        // (the difference is exact; each point is rounded by half a unit at 10)
        assert!(gap >= apart - 2.0 * f64::EPSILON * 8.0, "{gap:e} {apart:e}");
        let least = arc_apart(&a, piece, &b);
        assert!(least <= apart + 16.0 * f64::EPSILON, "{least:e} {apart:e}");
        assert_eq!(
            circle_on_arc(&a, piece, &b, arc, reach),
            on,
            "{xa} {xb} {gap:e}"
        );
    }
}

/// PF6779 (t2, 1222vQ): a circle is on itself, with nothing between, however far its stored axes are from
/// square: x leans 6 units of `2^-53` along z, as [`Frame::from_axes`] allows. So is the same circle reversed,
/// or stored with an axis the other way round. A rim that ends before the piece still does not hold it.
#[test]
fn a_circle_whose_axes_are_not_square_is_on_itself() {
    use scx_curve::Circle;
    use scx_curve::circle_gap::{arc_gap, circle_on_arc, same_circle};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::tol::rounding_of_copies;

    let lean = 3.0 * f64::EPSILON;
    let circle = |flip: [f64; 2], r: f64, sense| {
        let x = Vec3::new(1.0, 0.0, lean) * flip[0];
        let z = Vec3::new(0.0, 0.0, 1.0) * flip[1];
        let frame = Frame::from_axes(pt([0.0; 3]), x, z).unwrap();
        Circle::new(frame, Length::from_mm(r), sense).unwrap()
    };
    let q = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let piece = q(0.0, 1e-3);
    for (r, reach) in [(10.0, rounding_of_copies(10.0).mm()), (3e9, 1e-5)] {
        let c = circle([1.0, 1.0], r, Sense::Forward);
        for flip in [[1.0, 1.0], [-1.0, 1.0], [1.0, -1.0], [-1.0, -1.0]] {
            for sense in [Sense::Forward, Sense::Reversed] {
                let d = circle(flip, r, sense);
                assert!(same_circle(&c, &d, reach), "{r} {flip:?} {sense:?}");
                let gap = arc_gap(&c, piece, &d).max(arc_gap(&d, piece, &c));
                assert!(gap <= 0.0, "{gap:e}");
            }
        }
    }
    let (c, reach) = (
        circle([1.0, 1.0], 10.0, Sense::Forward),
        rounding_of_copies(10.0).mm(),
    );
    assert!(circle_on_arc(&c, piece, &c, q(-1.0, 1.0), reach));
    assert!(!circle_on_arc(&c, piece, &c, q(0.5, 1.0), reach));
}

/// PF6779 (t2, 1222vQ): two circles of radius 1e154, 4e153 apart, whose squares overflow: the bound is
/// infinite, not 0, and neither lies on the other.
#[test]
fn a_bound_that_overflows_is_no_proof() {
    use scx_curve::Circle;
    use scx_curve::circle_gap::{arc_gap, circle_on_arc, same_circle};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::tol::rounding_of_copies;

    let circle = |c: f64| {
        let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(pt([c, 0.0, 0.0]), up, x).unwrap();
        Circle::new(frame, Length::from_mm(1e154), Sense::Forward).unwrap()
    };
    let q = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let (a, b) = (circle(4e153), circle(0.0));
    let reach = 1e-5 + rounding_of_copies(1.4e154).mm();
    let (piece, whole) = (q(0.0, 1e-3), q(0.0, TAU));
    let gap = arc_gap(&a, piece, &b);
    assert!(gap >= 4e153, "{gap:e}");
    assert!(!circle_on_arc(&a, piece, &b, whole, reach));
    assert!(!same_circle(&a, &b, reach));
}

/// PF6779 (t2, 1222tM): a unit circle that leaves a rim of radius 10 square to it, its x axis stored 8 units
/// of `2^-53` short. Its angle about the rim's centre goes at the rate `r^2 - r cos(s) + 10 r sin(s)`, `r` that
/// length, so it starts backward and turns at about 1e-16: not proved to go one way. A
/// micrometre on it goes one way by far, and is on the rim.
#[test]
fn circle_on_arc_declines_a_piece_that_may_turn_back() {
    use scx_curve::Circle;
    use scx_curve::circle_gap::circle_on_arc;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    let circle = |c: [f64; 3], x: f64, r: f64| {
        let (x, z) = (Vec3::new(x, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let frame = Frame::from_axes(pt(c), x, z).unwrap();
        Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
    };
    let q = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let rim = circle([0.0; 3], 1.0, 10.0);
    let across = circle([-1.0, 10.0, 0.0], 1.0 - 4.0 * f64::EPSILON, 1.0);
    let arc = q(1.0, 2.0);
    assert!(!circle_on_arc(&across, q(0.0, 2e-6), &rim, arc, 1e-5));
    assert!(circle_on_arc(&across, q(1e-6, 2e-6), &rim, arc, 1e-5));
}

/// `PF1179`: a bore's rim exactly the tolerance inside a clipped sphere's rim, one plane, one
/// centre away from the origin, is on the rim's whole arc at the coincidence reach (the
/// tolerance plus the rounding of copies at the operands' size): `circle_on_arc`'s certified
/// bound reads the radii's difference within a few units of its own last place, nothing at
/// the centres' coordinates. Two tolerances inside is not on it, and with the planes a
/// hair apart the bound still holds the height.
#[test]
fn circle_on_arc_decides_a_tie_at_the_reach() {
    use scx_curve::Circle;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::tol::rounding_of_copies;

    use scx_curve::circle_gap::circle_on_arc;

    let at = |z: f64| {
        Frame::new(
            pt([0.0, 0.0, z]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let circle = |z, r| Circle::new(at(z), Length::from_mm(r), Sense::Forward).unwrap();
    let rim = circle(-6.0, 8.0);
    let whole = Extent1d::new(0.0, TAU).unwrap();
    // The operands of the bore case reach 17 from the origin.
    let reach = 1e-5 + rounding_of_copies(17.0).mm();
    assert!(circle_on_arc(
        &circle(-6.0, 8.0 - 1e-5),
        whole,
        &rim,
        whole,
        reach
    ));
    assert!(circle_on_arc(
        &circle(-6.0, 8.0 + 1e-5),
        whole,
        &rim,
        whole,
        reach
    ));
    assert!(!circle_on_arc(
        &circle(-6.0, 8.0 - 2e-5),
        whole,
        &rim,
        whole,
        reach
    ));
    assert!(!circle_on_arc(
        &circle(-6.0 + 1e-5, 8.0 - 1e-5),
        whole,
        &rim,
        whole,
        reach
    ));
    assert!(circle_on_arc(
        &circle(-6.0 + 6e-6, 8.0 - 6e-6),
        whole,
        &rim,
        whole,
        reach
    ));
}

/// `PF872`: a traced curve whose ends are one place within the bar is a loop only if it leaves
/// that place. A round loop larger than the bar stays one, one whose ends alone are at the
/// point too; a speck is the merged point's only where its whole length is within reach.
#[test]
fn a_speck_is_not_a_loop() {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use crate::faceface::{Speck, speck};
    use crate::points::Point;

    const TOL: f64 = 5e-6;
    const REACH: f64 = 1e-5;
    // A closed cubic: from the origin out to 3/4 of `size` and back (`size` the control
    // points' height), with `open` between its ends.
    let hook = |size: f64, open: f64| {
        let c = [
            [0.0; 3],
            [0.0, size, 0.0],
            [open, size, 0.0],
            [open, 0.0, 0.0],
        ];
        let knots = [[0.0; 4], [1.0; 4]].concat();
        let knots = KnotVector::new(3, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, c.to_vec(), None).unwrap()))
    };
    let span = Extent1d::new(0.0, 1.0).unwrap();
    let at = |x: f64| Point {
        at: pt([x, 0.0, 0.0]),
        anchor: None,
        gap: 0.0,
        on: Default::default(),
        tangent: false,
        banded: false,
        crossed: 0.0,
        inside: Vec::new(),
    };
    let is = |c: &Curve, closed, p: &[Point]| speck(c, &span, closed, TOL, REACH, p);
    for size in [4.0 * TOL, 1.0] {
        assert_eq!(
            is(&hook(size, 0.0), true, &[at(0.0)]),
            Speck::Not,
            "{size:e}"
        );
    }
    let small = hook(1e-11, 2.5e-11);
    assert_eq!(is(&small, true, &[at(1.0), at(0.0)]), Speck::AtPoint);
    assert_eq!(is(&small, true, &[at(0.99 * REACH)]), Speck::AtPoint);
    assert_eq!(is(&small, true, &[at(1.01 * REACH)]), Speck::Loose);
    assert_eq!(is(&small, true, &[]), Speck::Loose);
    // An open curve is not asked.
    assert_eq!(is(&small, false, &[at(0.0)]), Speck::Not);
    // Both ends within reach of the point, the middle not.
    let tall = hook(TOL, 0.0);
    assert_eq!(is(&tall, true, &[at(0.99 * REACH)]), Speck::Loose);
}

/// `PF745`: an open end of a span beside a boundary edge, at the distance `READ` stage 2 read
/// the span at. The face is the plane `z = 0` over `y >= 0`, its edge the `x` axis, and the
/// piece a line along the edge, 10 long, that leaves both. Its end is accepted just under,
/// at and just over `READ` (the window's outer bound), at either end and in either direction.
/// It is not where the piece leaves the edge onto the face, or where no place beside the end is
/// within `READ` of the edge. Where the piece leaves the edge before the face, the pin's reading
/// of the last place on the face decides ([`ends_along`], row PF8602).
#[test]
fn an_open_end_beside_an_edge_is_judged_at_the_distance_it_was_read_at() {
    use core::convert::Infallible;

    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;

    use crate::faceface::{ends_along, ends_beside};

    const READ: f64 = 1.45e-5;
    // The coincidence: a point as near the face is on it.
    const ONE: f64 = 1e-5;
    // Twice the zone: the pin's intersection tolerance of two exact entities.
    const BAND: f64 = 2e-5;
    // The edge, its vertices clear of the piece.
    let rim = Curve::Line(Line::new(pt([0.0; 3]), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let over = Extent1d::new(-5.0, 15.0).unwrap();
    // The piece from `(0, 0, 0)` to `(10, y, z)`, its far end the open one.
    // `off` is how much too far from the face its points are read.
    let judged_off = |y: f64, z: f64, off: f64| -> bool {
        let far = pt([10.0, y, z]);
        let answers = [false, true].map(|turned| {
            let (a, b) = if turned {
                (far, pt([0.0; 3]))
            } else {
                (pt([0.0; 3]), far)
            };
            let curve = Curve::Line(Line::new(a, b - a).unwrap());
            let t = Extent1d::new(0.0, 1.0).unwrap();
            let end = if turned { t.min() } else { t.max() };
            let face = |t: f64, _: &mut Budget| Ok::<_, Infallible>(curve.point(t).z.abs() + off);
            let edge = |t: f64, _: &mut Budget| {
                let p = curve.point(t);
                Ok(fmath::hypot(p.y, p.z) <= READ)
            };
            let mut budget = Budget::unlimited();
            let other = if turned { t.max() } else { t.min() };
            let along = |at: f64, budget: &mut Budget| {
                let on = (&rim, over);
                Ok(ends_along(&curve, [other, at], on, BAND, budget, &Stop::new()).unwrap())
            };
            let stub = |_: f64, _: f64| false;
            ends_beside(t, end, [READ, ONE], &mut budget, edge, face, stub, along).unwrap()
        });
        assert_eq!(
            answers[0], answers[1],
            "y {y:e} z {z:e}: one answer both ways"
        );
        answers[0]
    };
    let judged = |y: f64, z: f64| judged_off(y, z, 0.0);
    for z in [0.5 * READ, READ - 4e-13, READ, READ + 4e-13] {
        assert!(judged(0.0, z), "z {z:e}");
        assert!(judged(0.0, -z), "z {:e}", -z);
    }
    // Off the edge and still on the face: the piece goes on over it.
    assert!(!judged(READ + 4e-13, 0.0));
    assert!(!judged(1.1 * READ, 0.5 * READ));
    // Off the edge at 0.9 of the way, off the face at 0.95: two places 0.5 apart. The piece is
    // straight, so at 0.95 it stands `0.95 / 0.9 READ = 1.5306e-5` from the edge, inside twice the
    // zone, and makes `READ / 0.9 / 10 = 1.61e-6` with it, parallel within half a degree.
    let off_at = |edge: f64, z: f64| ((READ / edge) * (READ / edge) - z * z).sqrt();
    let z = ONE / 0.95;
    let y = off_at(0.9, z);
    assert!((0.95 * fmath::hypot(y, z) - 1.530_555_6e-5).abs() < 1e-12);
    assert!(judged(y, z));
    // Off the edge at 0.95 of the way, `READ` from the face at 0.99: on neither at its end.
    let z = READ / 0.99;
    assert!(judged(off_at(0.95, z), z));
    // Off the edge, its end between the coincidence and `READ` from the face: off that too. An
    // end as near as the coincidence is on the face, and the piece goes on over it.
    assert!(judged(off_at(0.95, 1.01 * ONE), 1.01 * ONE));
    assert!(!judged(off_at(0.95, 0.99 * ONE), 0.99 * ONE));
    // One just inside the coincidence, read just outside: the pin's reading of the edge decides it
    // alone, and `READ / 0.95 = 1.526e-5` from the edge the piece ends there.
    let (z, wrong) = (0.9999 * ONE, 2e-8);
    assert!(judged_off(off_at(0.95, z), z, wrong));
    // Past `READ` from the edge at the last sample too: not an end beside it.
    assert!(!judged(0.0, 1.2 * READ));
}

/// `PF8602`: a piece that leaves an edge at its vertex. The edge is the negative `x` axis, its
/// vertex the origin, and the face the plane `z = 0`, which goes on past the vertex. A stub that
/// leaves both together ends on the vertex, by however little its end is past the distance read.
/// One that leaves the vertex square across the edge and stays by the face does not: where it is
/// last on the face, `z = R`, it is `sqrt(1 + 2.1^2) R = 2.326 R` from the vertex, past the sum of
/// the zones, though within `R` of its last place within `1.45 R` of the vertex.
#[test]
fn a_piece_leaves_an_edge_at_its_vertex_only_where_it_leaves_the_face_too() {
    use core::convert::Infallible;

    use scx_curve::{Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use crate::faceface::{ends_along, ends_beside, leaves_at_vertex};

    const R: f64 = 1e-5;
    const BAND: f64 = 2.0 * R;
    let rim = Curve::Line(Line::new(pt([-1.0, 0.0, 0.0]), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let vertices = [0.0, 1.0].map(|v| rim.point(v));
    // The straight piece from the origin to `far`, most of its parameters spent beside the origin:
    // at `t` it is `t / (100 - 99 t)` of the way.
    let ends = |far: [f64; 3], read: f64| -> bool {
        let answers = [false, true].map(|turned| {
            let (mut points, mut weights) = (vec![[0.0; 3], far], vec![100.0, 1.0]);
            if turned {
                points.reverse();
                weights.reverse();
            }
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let curve = Curve::Nurbs(std::sync::Arc::new(
                NurbsCurve::new(knots, points, Some(weights)).unwrap(),
            ));
            let t = Extent1d::new(0.0, 1.0).unwrap();
            let (end, other) = if turned { (0.0, 1.0) } else { (1.0, 0.0) };
            let from_vertex = |t: f64| curve.point(t).distance(vertices[1]);
            let beside = |t: f64, _: &mut Budget| Ok::<_, Infallible>(from_vertex(t) <= read);
            let face = |t: f64, _: &mut Budget| Ok(curve.point(t).z.abs());
            let stub = |a: f64, b: f64| {
                leaves_at_vertex(vertices, [a, b].map(|t| curve.point(t)), [read, R, BAND])
            };
            let along = |at: f64, budget: &mut Budget| {
                let on = (&rim, over);
                Ok(ends_along(&curve, [other, at], on, BAND, budget, &Stop::new()).unwrap())
            };
            let mut budget = Budget::unlimited();
            ends_beside(t, end, [read, R], &mut budget, beside, face, stub, along).unwrap()
        });
        assert_eq!(answers[0], answers[1], "{far:?}: one answer both ways");
        answers[0]
    };
    for read in [R, 1.45 * R] {
        assert!(ends([0.0, 0.0, read + 4.3e-14], read), "read {read:e}");
        assert!(
            !ends([0.0, 2.1 * 1.46 * R, 1.46 * R], read),
            "read {read:e}"
        );
    }
}

/// `PF12695`: the last place within the distance read of an edge that ends at `z = -2`, where the vertex
/// is a rounding above it: one double past that distance from the vertex, and still at it. 1e-11 past it
/// is not, at either end of the edge.
#[test]
fn a_piece_leaves_an_edge_at_its_vertex_a_rounding_off_the_edge() {
    use crate::faceface::leaves_at_vertex;

    const R: f64 = 1.000_000_014_210_858_4e-5;
    let at = |z: f64| pt([24.0, 32.0, z]);
    let (vertex, far) = (at((-2.0_f64).next_up().next_up()), pt([20.0, 35.0, -2.0]));
    let mut last = -2.0 - R;
    while -2.0 - last > R {
        last = last.next_up();
    }
    while -2.0 - last.next_down() <= R {
        last = last.next_down();
    }
    assert!(vertex.distance(at(last)) > R);
    let ends = |z: f64| {
        [[vertex, far], [far, vertex]]
            .map(|v| leaves_at_vertex(v, [at(z), at(z - 2e-14)], [R, R, 2.0 * R]))
    };
    assert_eq!(ends(last), [true; 2]);
    assert_eq!(ends(last - 1e-11), [false; 2]);
}

/// `PF8602`: where a piece that leaves an edge still ends on it, the pin's `ends_on_edge`. The
/// edge is the `x` axis from 0 to 10; the piece starts on it at `x = 3` and ends at a height and
/// an angle worked out here.
#[test]
fn an_unplaced_end_is_on_the_edge_within_the_band_clear_of_its_vertices_and_parallel_to_it() {
    use scx_curve::{Curve, Line};
    use scx_num::consts::PARALLEL_ANGLE_RAD;
    use scx_num::extent1d::Extent1d;

    use crate::faceface::ends_along;

    const BAND: f64 = 2e-5;
    let rim = Curve::Line(Line::new(pt([0.0; 3]), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let over = Extent1d::new(0.0, 10.0).unwrap();
    // The piece from `(3, 0, 0)` to `to`, asked of either end.
    let on = |to: [f64; 3]| -> bool {
        let (a, b) = (pt([3.0, 0.0, 0.0]), pt(to));
        let answers = [(a, b, [0.0, 1.0]), (b, a, [1.0, 0.0])].map(|(p, q, ends)| {
            let curve = Curve::Line(Line::new(p, q - p).unwrap());
            let mut budget = Budget::unlimited();
            ends_along(&curve, ends, (&rim, over), BAND, &mut budget, &Stop::new()).unwrap()
        });
        assert_eq!(answers[0], answers[1], "{to:?}: one answer both ways");
        answers[0]
    };
    // Just inside twice the zone, level or leaning off the edge at 60 degrees, and just past it.
    let lean = |d: f64| [4.0, d * 0.75_f64.sqrt(), d * 0.5];
    for (d, is) in [(BAND * (1.0 - 1e-6), true), (BAND * (1.0 + 1e-6), false)] {
        assert_eq!(on([4.0, 0.0, d]), is, "{d:e}");
        assert_eq!(on(lean(d)), is, "{d:e} leaning");
    }
    // Inside the band all along, but crossing the edge where it starts: `1.5e-5` high after a run
    // that makes the angle just under and just over half a degree with it.
    let high = 1.5e-5;
    let run = |angle: f64| 3.0 + high / fmath::tan(angle);
    assert!(on([run(PARALLEL_ANGLE_RAD * 0.999), 0.0, high]));
    assert!(!on([run(PARALLEL_ANGLE_RAD * 1.001), 0.0, high]));
    // Within the band of the edge's vertex, on that vertex or past the edge.
    assert!(!on([10.0 - 0.5 * BAND, 0.0, 0.0]));
    assert!(!on([10.0 + 0.5 * BAND, 0.0, 0.0]));
    assert!(on([10.0 - 2.0 * BAND, 0.0, 0.0]));
    // Past the edge altogether.
    assert!(!on([11.0, 0.0, 0.0]));
}

/// `PF740`: only the piece is bounded, the whole of it. Two circles of radius 0.07 in one
/// plane, their centres 0.139985 apart, part by 0.14 on their far sides and lie within 1e-5 of
/// each other for a few degrees about the centre line. The farthest point of a piece is read
/// against the distance to the other circle in closed form.
#[test]
fn circle_on_arc_bounds_the_piece_and_not_the_circle() {
    use scx_curve::Circle;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;

    use scx_curve::circle_gap::circle_on_arc;

    let (r, reach) = (0.07, 1e-5);
    let circle = |o: Vec3, z: Vec3, x: Vec3, r: f64| {
        Circle::new(
            Frame::new(pt([o.x, o.y, o.z]), z, x).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap()
    };
    let (ex, ey, ez) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let piece = |from: f64, to: f64| Extent1d::new(from, to).unwrap();
    let whole = piece(0.0, TAU);

    // `a` about the origin, `b` beyond its x side; `a`'s angle `s` is `pi - s` on `b`.
    let c = 2.0 * r - reach / 2.0;
    let a = circle(ez * 0.0, ez, ex, r);
    let b = circle(ex * c, ez, ex, r);
    let off = |s: f64| (fmath::hypot(c - r * fmath::cos(s), r * fmath::sin(s)) - r).abs();
    // The angle where `a` leaves the reach, by bisection of the closed form.
    let (mut lo, mut hi) = (0.005_f64, 0.1_f64);
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if off(m) <= reach { lo = m } else { hi = m }
    }
    assert!(lo > 0.012 && off(0.0) <= reach);
    for (w, on) in [(lo * (1.0 - 1e-6), true), (lo * (1.0 + 1e-6), false)] {
        assert_eq!(circle_on_arc(&a, piece(-w, 0.002), &b, whole, reach), on);
        assert_eq!(circle_on_arc(&a, piece(-0.002, w), &b, whole, reach), on);
    }
    assert!(!circle_on_arc(&a, whole, &b, whole, reach));

    // Past the arc's end: the arc of `b` stops at the piece's middle, or covers it.
    let on_b = |from: f64, to: f64| piece(PI - to, PI - from);
    assert!(circle_on_arc(
        &a,
        piece(-0.01, 0.01),
        &b,
        on_b(-0.011, 0.011),
        reach
    ));
    assert!(!circle_on_arc(
        &a,
        piece(-0.01, 0.01),
        &b,
        on_b(-0.011, 0.0),
        reach
    ));
    assert!(!circle_on_arc(
        &a,
        piece(-0.01, 0.01),
        &b,
        on_b(0.0, 0.011),
        reach
    ));

    // Leaving the arc inside its span: a flatter arc through two points of `b` a radian apart
    // is on it at both ends and 0.0086 off it between them.
    let (h, flat) = (r * fmath::sin(0.5), 0.5);
    let w = fmath::asin(h / flat);
    let bow = circle(
        ex * (r * fmath::cos(0.5) - flat * fmath::cos(w)),
        ez,
        ex,
        flat,
    );
    assert!(circle_on_arc(&bow, piece(w - 1e-6, w), &a, whole, reach));
    assert!(circle_on_arc(&bow, piece(-w, 1e-6 - w), &a, whole, reach));
    assert!(!circle_on_arc(&bow, piece(-w, w), &a, whole, reach));

    // The same with the planes square to each other, touching at (r, 0, 0): `a`'s height off
    // the other's plane is what parts them.
    let up = circle(ez * 0.0, ey, ex, r);
    assert!(circle_on_arc(&a, piece(-1.4e-4, 1.4e-4), &up, whole, reach));
    assert!(!circle_on_arc(
        &a,
        piece(-1.5e-4, 1.5e-4),
        &up,
        whole,
        reach
    ));

    // A long piece: 350 degrees of the circle itself is on its own 350 degrees, not on 340.
    let long = piece(0.0, 350.0_f64.to_radians());
    assert!(circle_on_arc(&a, long, &a, long, reach));
    assert!(!circle_on_arc(
        &a,
        long,
        &a,
        piece(0.0, 340.0_f64.to_radians()),
        reach
    ));
}

/// One tube of WR-580 (radius 16): `length` along its axis from `base`, the axis Z turned
/// `y_deg` about Y, the seam at X turned `z_deg` about Z and then `y_deg` about Y.
fn wr580_tube(base: [f64; 3], length: f64, z_deg: f64, y_deg: f64) -> Brep {
    let (y, z) = (y_deg.to_radians(), z_deg.to_radians());
    let axis = Vec3::new(fmath::sin(y), 0.0, fmath::cos(y));
    let x = Vec3::new(
        fmath::cos(z) * fmath::cos(y),
        fmath::sin(z),
        -fmath::cos(z) * fmath::sin(y),
    );
    let f = Frame::new(pt(base), axis, x).unwrap();
    cylinder(
        &f,
        Length::from_mm(16.0),
        Length::from_mm(length),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// WR-580 (`PF1124`): the sections' open ends on the seat's end circle are points of their own
/// (`edge_end`), and every pair sees them whatever order the pairs are read in. Read in any
/// rotation, forwards or reversed, stage 4 gives the same sections, lying pieces and added
/// points.
#[test]
fn points_made_at_open_ends_do_not_hang_on_the_pairs_order() {
    let top = wr580_tube(
        [-150.0, 0.0, 820.0],
        751.066,
        125.128_042_419_470_79,
        86.947_097_650_863_74,
    );
    let seat = wr580_tube(
        [0.0, 0.0, 300.0],
        541.202,
        35.128_042_419_470_77,
        -16.090_829_052_954_405,
    );
    let (i, f) = ff(&top, &seat);
    let before = run(&top, &seat).unwrap().points.len();
    // the two open ends, one at each end of the run
    assert_eq!(i.points.len(), before + 2);
    let lying = |f: &FaceFace| {
        let mut v: Vec<_> = f
            .lying
            .iter()
            .map(|l| (l.side, l.edge, l.face, r(l.t.min()), r(l.t.max())))
            .collect();
        v.sort_by(|x, y| x.partial_cmp(y).unwrap());
        v
    };
    // every rotation of the pairs, forwards and reversed
    let n = i.pairs.len();
    for k in 0..n {
        for reversed in [false, true] {
            let mut j = run(&top, &seat).unwrap();
            j.pairs.rotate_left(k);
            if reversed {
                j.pairs.reverse();
            }
            let g = face_face(
                Operands { a: &top, b: &seat },
                &mut j,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let what = format!("rotated {k}, reversed {reversed}");
            assert_eq!(j.points.len(), i.points.len(), "{what}");
            assert_eq!(cuts(&i, &f), cuts(&j, &g), "{what}");
            assert_eq!(lying(&f), lying(&g), "{what}");
        }
    }
}

/// PF3545 (aj-review-1 F2): a piece both of whose ends [`crate::faceface::corner_of`] put at
/// one corner's point is dropped as the touch's sliver only where it lies wholly within the
/// spread recorded there. A short piece from the point out to the crossing `3e-5` away is
/// within a `3.5e-5` spread; a loop from the point out `1e-3` (through a reflex corner) and
/// back to the crossing is not, though both its ends are; nor is the short piece under a
/// spread short of its far end.
#[test]
fn a_corner_sliver_is_dropped_only_within_its_spread() {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use crate::faceface::sliver_within;

    let cubic = |c: [[f64; 3]; 4]| {
        let knots = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, c.to_vec(), None).unwrap()))
    };
    let t = Extent1d::new(0.0, 1.0).unwrap();
    let at = pt([0.0; 3]);
    let short = cubic([
        [0.0; 3],
        [1e-5, 0.0, 0.0],
        [2e-5, 0.0, 0.0],
        [3e-5, 0.0, 0.0],
    ]);
    assert!(sliver_within(&short, t, at, 3.5e-5));
    assert!(!sliver_within(&short, t, at, 2.5e-5));
    let looped = cubic([
        [0.0; 3],
        [0.0, 1.5e-3, 0.0],
        [3e-5, 1.5e-3, 0.0],
        [3e-5, 0.0, 0.0],
    ]);
    assert!(!sliver_within(&looped, t, at, 3.5e-5));
}

/// PF3434: a line 1e-9 inside the tip of a NURBS ellipsoid (semi-axes 5 along x, 4.44 across;
/// the unit ball's net mapped there) and square to its axis crosses it 8.888e-5 either side of
/// its nearest approach. An edge over both crossings dips in between two crossings
/// (`LineDip::Two`); an edge that ends at the nearest approach crosses once, the dip running
/// past its end (`LineDip::Past`: a stem's corner edge ending inside a weld tack's tip).
#[test]
fn a_line_dipping_into_a_net_past_its_end_crosses_once() {
    use crate::faceface::{LineDip, net_line_crossings};
    use scx_num::extent1d::Extent1d;
    use scx_num::math::Affine;
    use scx_num::vector3d::Point3;
    use scx_surface::Surface;
    let doc = Document::default();
    let (h, r) = (5.0, 10.0 / 2.25);
    let ball = sphere(
        &Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(1.0),
        &doc,
    )
    .unwrap()
    .body;
    let map = Affine::from_axes(
        Vec3::new(h, 0.0, 0.0),
        Vec3::new(0.0, r, 0.0),
        Vec3::new(0.0, 0.0, r),
        Point3::new(0.0, 0.0, 0.0),
    );
    let mut d = ball.edit();
    d.transform(&map, &doc).unwrap();
    let tip = d.finish(&doc).unwrap().0;
    let s = tip.faces().next().unwrap().surface().clone();
    assert!(matches!(s, Surface::Nurbs(_)));
    let line =
        scx_curve::Line::new(Point3::new(h - 1e-9, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    // where the line leaves the tip: r sqrt(1 - (1 - 1e-9 / h)^2)
    let x = r * (1.0 - (1.0 - 1e-9 / h) * (1.0 - 1e-9 / h)).sqrt();
    let reach = doc.resolution().zone().mm();
    let dip = |lo: f64, hi: f64| {
        net_line_crossings(
            &line,
            Extent1d::new(lo, hi).unwrap(),
            &s,
            0.0,
            reach,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    match dip(-1.0, 1.0) {
        Some(LineDip::Two([a, b])) => {
            assert!(
                (a.t + x).abs() < 1e-8 && (b.t - x).abs() < 1e-8,
                "{a:?} {b:?}"
            );
        }
        other => panic!("{other:?}"),
    }
    match dip(-1.0, 0.0) {
        Some(LineDip::Past { crossing, end }) => {
            assert_eq!(end, 0.0);
            assert!((crossing.t + x).abs() < 1e-8, "{crossing:?}");
        }
        other => panic!("{other:?}"),
    }
}

/// PF5027: a wall whose section is `y = x^2 / 4` over `x` in `[0, 4]`, flat at `x = 0` where it
/// ends, and the line `y = 1e-9` along `x`. The line crosses the wall at `x = 2 (1e-9)^(1/2)`,
/// 6.3e-5, and the parabola continued past the wall's end at the mirrored place, where there
/// is no wall: one crossing, not a dip between two. On the parabola over `[-4, 4]` both are the
/// wall's, and a line that ends at `x = 0` is in the dip there on either.
#[test]
fn a_line_crosses_a_wall_once_beside_the_end_it_is_flat_at() {
    use crate::faceface::{LineDip, net_line_crossings};
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    // Bezier points of y = x^2 / 4 over [lo, 4], swept 6 along z
    let wall = |lo: f64| {
        let row = [
            [lo, lo * lo / 4.0],
            [f64::midpoint(lo, 4.0), lo],
            [4.0, 4.0],
        ];
        let points = row
            .into_iter()
            .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 6.0]])
            .collect();
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), None);
        Surface::Nurbs(std::sync::Arc::new(net.unwrap()))
    };
    let line = scx_curve::Line::new(Point3::new(0.0, 1e-9, 3.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let x = 4e-9_f64.sqrt();
    let dip = |lo: f64, over: [f64; 2]| {
        let reach = Document::default().resolution().zone().mm();
        net_line_crossings(
            &line,
            Extent1d::new(over[0], over[1]).unwrap(),
            &wall(lo),
            1e-5,
            reach,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    match dip(0.0, [-1.0, 1.0]) {
        Some(LineDip::One(c)) => assert!((c.t - x).abs() < 1e-9, "{c:?}"),
        other => panic!("{other:?}"),
    }
    match dip(-4.0, [-1.0, 1.0]) {
        Some(LineDip::Two([a, b])) => {
            assert!(
                (a.t + x).abs() < 1e-9 && (b.t - x).abs() < 1e-9,
                "{a:?} {b:?}"
            );
        }
        other => panic!("{other:?}"),
    }
    for lo in [0.0, -4.0] {
        match dip(lo, [0.0, 1.0]) {
            Some(LineDip::Past { crossing, end }) => {
                assert_eq!(end, 0.0);
                assert!((crossing.t - x).abs() < 1e-9, "{crossing:?}");
            }
            other => panic!("{other:?}"),
        }
    }
}

/// PF5027: whether a root past a net's side is on the net is decided at the reach by an
/// enclosed distance. The parabola over `[0, 4]` of the test above, whose mirrored root is
/// 6.3e-5 from the wall's end: a reach a millionth over that distance has the wall pass there
/// (two crossings), one a millionth under does not (one), and at the distance itself, inside
/// what the crossing and the foot are known to, neither is said and the touch stands.
#[test]
fn a_root_at_the_reach_from_a_nets_side_is_left_undecided() {
    use crate::faceface::{LineDip, net_line_crossings};
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    let row = [[0.0, 0.0], [2.0, 0.0], [4.0, 4.0]];
    let points = row
        .into_iter()
        .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 6.0]])
        .collect();
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), None).unwrap();
    let wall = Surface::Nurbs(std::sync::Arc::new(net));
    let line = scx_curve::Line::new(Point3::new(0.0, 1e-9, 3.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    // the root (-x, 1e-9) from the wall's end at the origin
    let away = fmath::hypot(4e-9_f64.sqrt(), 1e-9);
    let dip = |reach: f64| {
        net_line_crossings(
            &line,
            Extent1d::new(-1.0, 1.0).unwrap(),
            &wall,
            1e-5,
            reach,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let (over, at, under) = (
        dip(away * (1.0 + 1e-6)),
        dip(away),
        dip(away * (1.0 - 1e-6)),
    );
    assert!(matches!(over, Some(LineDip::Two(_))), "{over:?}");
    assert!(at.is_none(), "{at:?}");
    assert!(matches!(under, Some(LineDip::One(_))), "{under:?}");
}

/// PF5027 (review): a start near the net is no root of it. The wall `y = x^2 / 100 - 2000 x^4`
/// over `x` in `[-0.02, 0.02]`, 4e7 long, rises to 1.25e-8 at most, and the line `y = 1e-6`
/// passes over it and never meets it. The parabola of the wall's bend at `x = 0` puts two
/// crossings at `x = -0.01` and `0.01`, where the wall is 2e-5 under the line: farther than
/// the reach, but within the gap a foot on so long a net is known to. The touch stands,
/// whether both starts are on the line's interval or one is past its end.
#[test]
fn a_line_over_a_long_wall_it_never_meets_is_no_dip() {
    use crate::faceface::net_line_crossings;
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    // Bezier points of the quartic over [-0.02, 0.02], swept along z
    let row = [
        [-0.02, -0.000_316],
        [-0.01, 0.000_32],
        [0.0, -0.000_32 - 0.000_004 / 3.0],
        [0.01, 0.000_32],
        [0.02, -0.000_316],
    ];
    let points = row
        .into_iter()
        .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 4e7]])
        .collect();
    let ku = KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(ku, kv, Net::new(5, 2, points).unwrap(), None).unwrap();
    let wall = Surface::Nurbs(std::sync::Arc::new(net));
    let line = scx_curve::Line::new(Point3::new(0.0, 1e-6, 2e7), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    for over in [[-0.02, 0.02], [-0.02, 0.005], [-0.005, 0.02]] {
        let dip = net_line_crossings(
            &line,
            Extent1d::new(over[0], over[1]).unwrap(),
            &wall,
            0.0,
            1e-5,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(dip.is_none(), "over {over:?}: {dip:?}");
    }
}

/// PF5027 (review): a solve that proves nothing says nothing of where its root is. A wall of
/// three quadratic pieces, at the scale `d = 1/512`: flat at `y = 4 d^2` up to `x = -0.75 d`,
/// straight down through `(-31/84 d, d^2)`, and a parabola from there with its foot at the
/// origin, which the line `y = d^2` crosses at `x = d`. The parabola's bend puts the other
/// crossing at `-d`, over the flat piece, where the solve proves nothing: past the end of the
/// line's interval `[-0.7 d, 2 d]`, though the crossing is inside it. The touch stands there,
/// on `[-2 d, 2 d]`, and on the wall's reflection.
#[test]
fn a_root_not_proved_is_not_past_the_lines_end() {
    use crate::faceface::net_line_crossings;
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    let d = 1.0 / 512.0;
    let row = [
        [-2.0, 4.0],
        [-1.375, 4.0],
        [-0.75, 4.0],
        [-0.5, 2.03125],
        [-0.25, 0.0625],
        [0.875, -0.5],
        [2.0, 4.0],
    ];
    let knots = [0.0, 0.0, 0.0, 1.25, 1.25, 1.75, 1.75, 4.0, 4.0, 4.0];
    for side in [1.0, -1.0] {
        let mut row = row.map(|[x, y]| [side * x * d, y * d * d]);
        let mut ku = knots;
        if side < 0.0 {
            row.reverse();
            ku = knots.map(|k| 4.0 - k);
            ku.reverse();
        }
        let points = row
            .into_iter()
            .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        let ku = KnotVector::new(2, ku.to_vec()).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(ku, kv, Net::new(7, 2, points).unwrap(), None).unwrap();
        let wall = Surface::Nurbs(std::sync::Arc::new(net));
        let line =
            scx_curve::Line::new(Point3::new(0.0, d * d, 0.5), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        for far in [0.7, 2.0] {
            let (a, b) = (-side * far * d, side * 2.0 * d);
            let dip = net_line_crossings(
                &line,
                Extent1d::new(a.min(b), a.max(b)).unwrap(),
                &wall,
                0.0,
                1e-5,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(dip.is_none(), "side {side}, to {far} d: {dip:?}");
        }
    }
}

/// PF5027: a line that runs off a net's side before its own end is not in the dip up to that
/// end. The parabola `y = x^2 / 4` over `[0, 4]` and the line `y = 1e-9`, whose other root,
/// 6.3e-5 past the wall's side, is past the line's end too: with that end 5e-5 past the side
/// there is no wall by it, and the line crosses once; with it 1e-6 past, the wall is within
/// the reach and the dip runs to the end.
#[test]
fn a_line_ending_past_a_nets_side_is_not_in_the_dip_there() {
    use crate::faceface::{LineDip, net_line_crossings};
    use scx_num::extent1d::Extent1d;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    let points = [[0.0, 0.0], [2.0, 0.0], [4.0, 4.0]]
        .into_iter()
        .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 6.0]])
        .collect();
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), None).unwrap();
    let wall = Surface::Nurbs(std::sync::Arc::new(net));
    let line = scx_curve::Line::new(Point3::new(0.0, 1e-9, 3.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let dip = |end: f64| {
        net_line_crossings(
            &line,
            Extent1d::new(end, 1.0).unwrap(),
            &wall,
            1e-5,
            1e-5,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let (off, by) = (dip(-5e-5), dip(-1e-6));
    assert!(matches!(off, Some(LineDip::One(_))), "{off:?}");
    assert!(
        matches!(by, Some(LineDip::Past { end, .. }) if end == -1e-6),
        "{by:?}"
    );
}
