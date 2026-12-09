// Written for solidcorex. Apache-2.0.
//! `face` on a NURBS surface (research 75 MK15b): a sheet of one face over a uv box or a
//! region of iso-lines, judged against truth.
//!
//! - every edge is the surface's iso-curve: its points are the surface's own at the
//!   boundary's parameters (bit for bit where the surface is polynomial and the edge ends
//!   at a knot, within 1e-12 elsewhere and where it is rational);
//! - every pcurve is a line in uv that lifts onto its edge;
//! - the areas are closed forms: a planar bilinear patch (the quadrilateral of its four
//!   corners, by the cross product of its diagonals) and a NURBS cylinder's quarter, half
//!   and L (`pi r h` times the fraction of the turn);
//! - the sheet passes `scx_check::check` as class `Sheet`;
//! - bounds that are not iso-lines, a boundary that meets itself and parameters past the
//!   domain are typed refusals.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceSide, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Bound, MakeError, Refusal, Unsupported, face, nurbs_sheet, nurbs_sheet_on_plane};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn doc() -> Document {
    Document::default()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn bx(u0: f64, u1: f64, v0: f64, v1: f64) -> Bound {
    Bound::Box(Extent2d::from_bounds(u0, v0, u1, v1).unwrap())
}

fn refused(r: Result<impl Sized, MakeError>) -> MakeError {
    match r {
        Err(e) => e,
        Ok(_) => panic!("made"),
    }
}

fn area_of(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .area
}

#[track_caller]
fn is_sheet(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Sheet);
}

/// A bilinear patch with planar corners (a general quadrilateral in a tilted plane).
fn patch() -> (NurbsSurface<3>, [[f64; 3]; 4]) {
    // In the plane z = 0.5 x - 0.25 y + 1: (u, v) -> corners [00, 01, 10, 11].
    let at = |x: f64, y: f64| [x, y, 0.5 * x - 0.25 * y + 1.0];
    let c = [at(0.0, 0.0), at(0.5, 3.0), at(4.0, 0.5), at(5.5, 4.5)];
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 2, vec![c[0], c[1], c[2], c[3]]).unwrap();
    (NurbsSurface::new(k(), k(), net, None).unwrap(), c)
}

/// The bilinear map of the corners, in the order `[00, 01, 10, 11]`.
fn bilinear(c: &[[f64; 3]; 4], u: f64, v: f64) -> [f64; 3] {
    [0, 1, 2].map(|i| {
        (1.0 - u) * (1.0 - v) * c[0][i]
            + (1.0 - u) * v * c[1][i]
            + u * (1.0 - v) * c[2][i]
            + u * v * c[3][i]
    })
}

/// The area of a planar quadrilateral `a b c d` in order: half the cross of its diagonals.
fn quad_area(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let p = [0, 1, 2].map(|i| c[i] - a[i]);
    let q = [0, 1, 2].map(|i| d[i] - b[i]);
    let x = [
        p[1] * q[2] - p[2] * q[1],
        p[2] * q[0] - p[0] * q[2],
        p[0] * q[1] - p[1] * q[0],
    ];
    0.5 * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
}

/// The full-turn NURBS cylinder of radius `r` and height `h`: four rational quadratic quarter
/// arcs (the knots of `u` at the quarters), `v` linear in the height.
fn cylinder(r: f64, h: f64) -> NurbsSurface<3> {
    let s = FRAC_1_SQRT_2;
    let ring = [
        (r, 0.0, 1.0),
        (r, r, s),
        (0.0, r, 1.0),
        (-r, r, s),
        (-r, 0.0, 1.0),
        (-r, -r, s),
        (0.0, -r, 1.0),
        (r, -r, s),
        (r, 0.0, 1.0),
    ];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (x, y, w) in ring {
        for z in [0.0, h] {
            points.push([x, y, z]);
            weights.push(w);
        }
    }
    let u = KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(
        u,
        v,
        Net::new(9, 2, points).unwrap(),
        Some(Net::new(9, 2, weights).unwrap()),
    )
    .unwrap()
}

/// Every edge a NURBS curve on the surface at its own parameters, and every pcurve a line in
/// uv that lifts onto its edge, within `tol`. Returns the number of edges.
#[track_caller]
fn assert_iso_sheet(b: &Brep, tol: f64) -> usize {
    let mut edges = 0;
    for f in b.faces() {
        assert!(f.shell(FaceSide::Front).region().is_outside());
        assert_eq!(f.shell(FaceSide::Front).id(), f.shell(FaceSide::Back).id());
        for u in f.uses() {
            let (UseGeom::Pcurve { curve, interval }, EdgeShape::Curve { curve: c3, .. }) =
                (u.geom(), u.edge().shape())
            else {
                panic!("an iso edge has a curve and a pcurve");
            };
            assert!(
                matches!(c3, Curve::Nurbs(_)),
                "an iso edge is a NURBS curve"
            );
            assert!(matches!(curve, scx_curve::Curve2::Line(_)));
            edges += 1;
            for i in 0..=16 {
                let t = interval.min() + interval.length() * f64::from(i) / 16.0;
                let on = f.surface().point(curve.point(t));
                assert!(
                    on.distance(c3.point(t)) <= tol,
                    "pcurve off its edge at {t}"
                );
            }
        }
    }
    edges
}

/// The boundary of a box on the bilinear patch is its four sides, and they are the patch's
/// points bit for bit (a polynomial surface, corners on its knots).
#[test]
fn a_bilinear_patch_box_has_exact_edges() {
    let (s, c) = patch();
    let surface = Surface::Nurbs(Arc::new(s));
    let m = face(
        &surface,
        &bx(0.0, 1.0, 0.0, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(
        (
            m.body.faces().len(),
            m.body.edges().len(),
            m.body.vertices().len()
        ),
        (1, 4, 4)
    );
    assert_eq!(assert_iso_sheet(&m.body, 1e-12), 4);
    // The whole patch: the vertices are the corners, the edges' ends are them, bit for bit.
    for v in m.body.vertices() {
        let p = v.point();
        assert!(c.contains(&[p.x, p.y, p.z]), "vertex {p:?} is not a corner");
    }
    for e in m.body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!()
        };
        let ends = e.ends().map(|v| m.body.vertex(v).unwrap().point());
        assert_eq!(curve.point(interval.min()), ends[0]);
        assert_eq!(curve.point(interval.max()), ends[1]);
    }
    let want = quad_area(c[0], c[2], c[3], c[1]);
    assert!(rel(area_of(&m.body), want) < 1e-10);
    is_sheet(&m.body);
}

/// Boxes inside the patch: the area is the quadrilateral of the box's four corners, and
/// every edge point is the patch's point (the iso-curve of a bilinear surface is a line, the
/// patch's points on it within 1e-12).
#[test]
fn boxes_on_a_bilinear_patch_have_the_quadrilateral_area() {
    let (s, c) = patch();
    let surface = Surface::Nurbs(Arc::new(s));
    for [u0, u1, v0, v1] in [
        [0.1, 0.9, 0.2, 0.7],
        [0.0, 0.5, 0.0, 1.0],
        [0.3, 0.3125, 0.5, 1.0],
        [0.25, 1.0, 0.125, 0.875],
    ] {
        let m = face(
            &surface,
            &bx(u0, u1, v0, v1),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_eq!(assert_iso_sheet(&m.body, 1e-12), 4);
        for e in m.body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!()
            };
            for i in 0..=8 {
                let t = interval.min() + interval.length() * f64::from(i) / 8.0;
                let p = curve.point(t);
                // On the patch: its distance from the plane is zero, and it is bilinear at
                // the parameters the edge holds.
                let plane = p.z - (0.5 * p.x - 0.25 * p.y + 1.0);
                assert!(plane.abs() < 1e-12, "{p:?} off the plane");
            }
        }
        let want = quad_area(
            bilinear(&c, u0, v0),
            bilinear(&c, u1, v0),
            bilinear(&c, u1, v1),
            bilinear(&c, u0, v1),
        );
        let got = area_of(&m.body);
        assert!(rel(got, want) < 1e-10, "{got} vs {want}");
        is_sheet(&m.body);
    }
}

/// The iso-edges lie on the surface: sampled at the edge's parameter the curve's point is
/// the surface's at the boundary's constant coordinate, within 1e-12 (rational) of it.
#[test]
fn the_cylinder_s_edges_are_its_points_to_1e_12() {
    let (r, h) = (2.5, 3.0);
    let s = cylinder(r, h);
    let surface = Surface::Nurbs(Arc::new(s));
    for [u0, u1, v0, v1] in [
        [0.0, 0.25, 0.0, 1.0],
        [0.1, 0.7, 0.2, 0.9],
        [0.3, 0.55, 0.0, 0.5],
    ] {
        let m = face(
            &surface,
            &bx(u0, u1, v0, v1),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_eq!(assert_iso_sheet(&m.body, 1e-12), 4);
        for f in m.body.faces() {
            for u in f.uses() {
                let (UseGeom::Pcurve { curve, interval }, EdgeShape::Curve { curve: c3, .. }) =
                    (u.geom(), u.edge().shape())
                else {
                    panic!()
                };
                for i in 0..=32 {
                    let t = interval.min() + interval.length() * f64::from(i) / 32.0;
                    let want = surface.point(curve.point(t));
                    assert!(c3.point(t).distance(want) < 1e-12);
                    // Radius r, height in [0, h].
                    let p = c3.point(t);
                    assert!(
                        (scx_num::fmath::hypot(p.x, p.y) - r).abs() < 1e-12,
                        "radius at {t}"
                    );
                    assert!(p.z > -1e-12 && p.z < h + 1e-12);
                }
            }
        }
        is_sheet(&m.body);
    }
}

/// The NURBS cylinder's quarter, half and three quarters are `pi r h` times the fraction of
/// the turn: u at the knots of the quarters is the angle.
#[test]
fn a_nurbs_cylinder_quarter_has_the_closed_form_area() {
    let (r, h) = (2.5, 3.0);
    let surface = Surface::Nurbs(Arc::new(cylinder(r, h)));
    let wall = 2.0 * PI * r * h;
    for (u0, u1, frac) in [
        (0.0, 0.25, 0.25),
        (0.25, 0.5, 0.25),
        (0.0, 0.5, 0.5),
        (0.25, 0.75, 0.5),
        (0.0, 0.75, 0.75),
    ] {
        let m = face(
            &surface,
            &bx(u0, u1, 0.0, 1.0),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let got = area_of(&m.body);
        assert!(rel(got, wall * frac) < 1e-10, "{u0}..{u1}: {got}");
        assert_eq!(
            (
                m.body.faces().len(),
                m.body.edges().len(),
                m.body.vertices().len()
            ),
            (1, 4, 4)
        );
        is_sheet(&m.body);
    }
    // Half the height of the quarter.
    let m = face(
        &surface,
        &bx(0.0, 0.25, 0.0, 0.5),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!(rel(area_of(&m.body), wall * 0.125) < 1e-10);
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

fn rect(a: [f64; 2], b: [f64; 2]) -> Vec<Segment> {
    let p = [a, [b[0], a[1]], b, [a[0], b[1]]];
    (0..4).map(|i| line(p[i], p[(i + 1) % 4])).collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

/// A region of iso-lines on the cylinder: a half with a rectangular hole is the half less the
/// hole's fraction, an L is the half less a quadrant of it.
#[test]
fn a_region_of_iso_lines_on_the_cylinder_has_the_closed_form_area() {
    let (r, h) = (2.0, 4.0);
    let surface = Surface::Nurbs(Arc::new(cylinder(r, h)));
    let wall = 2.0 * PI * r * h;
    // The hole is u in [0.1, 0.2], v in [0.25, 0.75]: its u is not at a knot, so its arc is
    // the surface's own (the angle is not proportional to u), from the points.
    let angle = |u: f64| {
        let p = surface.point(Point2::new(u, 0.0));
        let a = scx_num::fmath::atan2(p.y, p.x);
        a.rem_euclid(2.0 * PI)
    };
    let holed = region(
        rect([0.0, 0.0], [0.5, 1.0]),
        vec![rect([0.1, 0.25], [0.2, 0.75])],
    );
    let m = face(
        &surface,
        &Bound::Region(holed),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(assert_iso_sheet(&m.body, 1e-12), 8);
    let hole = r * (angle(0.2) - angle(0.1)) * h * 0.5;
    let want = wall * 0.5 - hole;
    let got = area_of(&m.body);
    assert!(rel(got, want) < 1e-10, "{got} vs {want}");
    assert_eq!(m.body.faces().next().unwrap().loops().count(), 2);
    is_sheet(&m.body);

    // An L: u in [0, 0.5] by v in [0, 1], less the quadrant u in [0.25, 0.5], v in [0.5, 1].
    let l = vec![
        line([0.0, 0.0], [0.5, 0.0]),
        line([0.5, 0.0], [0.5, 0.5]),
        line([0.5, 0.5], [0.25, 0.5]),
        line([0.25, 0.5], [0.25, 1.0]),
        line([0.25, 1.0], [0.0, 1.0]),
        line([0.0, 1.0], [0.0, 0.0]),
    ];
    let m = face(
        &surface,
        &Bound::Region(region(l, vec![])),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(assert_iso_sheet(&m.body, 1e-12), 6);
    let want = wall * (0.5 - 0.25 * 0.5);
    let got = area_of(&m.body);
    assert!(rel(got, want) < 1e-10, "L {got} vs {want}");
    is_sheet(&m.body);
}

/// A triangle with an oblique side on a parallelogram patch (an affine map of uv): the
/// oblique edge is the patch on that line, and the area is half the parallelogram's
/// (row KC-5, SolidCraft's `nurbs_region_sheet` with a trim that is not an iso line).
#[test]
fn an_oblique_trim_on_a_parallelogram_patch_has_half_its_area() {
    let (o, a, b) = ([1.0, 2.0, 0.5], [4.0, 0.5, 1.0], [0.5, 3.0, -1.0]);
    let at = |s: f64, t: f64| [0, 1, 2].map(|i| o[i] + s * a[i] + t * b[i]);
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)],
    )
    .unwrap();
    let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
    let tri = region(
        vec![
            line([0.0, 0.0], [1.0, 0.0]),
            line([1.0, 0.0], [0.0, 1.0]),
            line([0.0, 1.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let m = face(
        &surface,
        &Bound::Region(tri),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(assert_iso_sheet(&m.body, 1e-12), 3);
    let cross = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let want = 0.5 * (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt();
    let got = area_of(&m.body);
    assert!(rel(got, want) < 1e-10, "triangle {got} vs {want}");
    is_sheet(&m.body);
}

/// An oblique trim across the NURBS cylinder's quarter-arc knot: the edge is the surface on
/// the line (a rational curve in pieces at the knot), on its pcurve to rounding, and the sheet
/// is a valid sheet.
#[test]
fn an_oblique_trim_across_a_knot_of_the_cylinder_lies_on_its_pcurve() {
    let n = cylinder(2.0, 3.0);
    let d = n.domain();
    let surface = Surface::Nurbs(Arc::new(n));
    let (u0, u1) = (d.x_interval().min(), d.x_interval().max());
    let (v0, v1) = (d.y_interval().min(), d.y_interval().max());
    let q = (u1 - u0) / 4.0;
    // A triangle from below the first quarter knot to past it, its slanted side crossing it.
    let tri = region(
        vec![
            line([u0 + 0.5 * q, v0], [u0 + 1.5 * q, v0]),
            line([u0 + 1.5 * q, v0], [u0 + 0.5 * q, v1]),
            line([u0 + 0.5 * q, v1], [u0 + 0.5 * q, v0]),
        ],
        vec![],
    );
    let m = face(
        &surface,
        &Bound::Region(tri),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(assert_iso_sheet(&m.body, 1e-12), 3);
    is_sheet(&m.body);
}

/// Typed refusals: an arc segment, a box past the domain or empty, and a boundary that
/// meets itself (the cylinder's whole turn: the seam).
#[test]
fn what_is_not_an_iso_line_box_is_refused_by_name() {
    let (s, _) = patch();
    let surface = Surface::Nurbs(Arc::new(s));
    let arc = region(
        vec![Segment::circle(
            Point2::new(0.5, 0.5),
            0.25,
            scx_num::frame::Sense::Forward,
        )],
        vec![],
    );
    assert!(matches!(
        refused(face(
            &surface,
            &Bound::Region(arc),
            &mut PlainCx::new().cx(&doc())
        )),
        MakeError::Unsupported(Unsupported::Segment(_))
    ));
    let uvbox = |e: MakeError| matches!(e, MakeError::Refused(Refusal::UvBox { .. }));
    assert!(uvbox(refused(face(
        &surface,
        &bx(0.0, 1.1, 0.0, 1.0),
        &mut PlainCx::new().cx(&doc())
    ))));
    assert!(uvbox(refused(face(
        &surface,
        &bx(-0.1, 1.0, 0.0, 1.0),
        &mut PlainCx::new().cx(&doc())
    ))));
    assert!(uvbox(refused(face(
        &surface,
        &bx(0.5, 0.5, 0.0, 1.0),
        &mut PlainCx::new().cx(&doc())
    ))));
    // A parameter within rounding of the end is the end.
    face(
        &surface,
        &bx(0.0, 1.0 + 1e-14, 0.0, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    // The cylinder's whole turn meets itself at the seam: one seam edge used twice, the two
    // ends each one closed ring, and the area is the lateral surface 2 pi r h. A turn less a
    // sliver has no seam.
    let cyl = Surface::Nurbs(Arc::new(cylinder(2.0, 3.0)));
    let tube = face(
        &cyl,
        &bx(0.0, 1.0, 0.0, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(tube.body.edges().len(), 3, "two rings and the seam");
    let seam_uses = tube.body.edges().map(|e| e.uses().len()).max().unwrap();
    assert_eq!(seam_uses, 2, "the seam is used twice");
    is_sheet(&tube.body);
    assert!(
        rel(area_of(&tube.body), 2.0 * PI * 2.0 * 3.0) < 1e-9,
        "{}",
        area_of(&tube.body)
    );
    face(
        &cyl,
        &bx(0.0, 0.99, 0.0, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    // The same by `nurbs_sheet`.
    let sheet = nurbs_sheet(cylinder(2.0, 3.0), None, &mut PlainCx::new().cx(&doc())).unwrap();
    assert!(rel(area_of(&sheet.body), 2.0 * PI * 2.0 * 3.0) < 1e-9);
}

/// A NURBS plane: the exact form of a plane over a box is a bilinear patch, and its face is
/// the plane's rectangle.
#[test]
fn a_planes_nurbs_form_is_its_rectangle() {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    use scx_surface::Plane;
    let frame = Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.0, 1.0),
    )
    .unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, 6.0, 4.0).unwrap();
    let n = Surface::Plane(Plane::new(frame)).to_nurbs(&over).unwrap();
    let surface = Surface::Nurbs(Arc::new(n));
    let m = face(
        &surface,
        &bx(1.0, 5.0, 0.5, 3.5),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!(rel(area_of(&m.body), 4.0 * 3.0) < 1e-10);
    is_sheet(&m.body);
}

/// A side the surface collapses to a point is a pole: the dome's cap (scx-local, LO9) and any
/// cone's apex have one. Its two ends are one vertex and the edge between them is collapsed,
/// as a sphere's pole edge is, so the face is a closed sheet.
#[test]
fn a_side_collapsed_to_a_point_is_a_pole_edge() {
    // the bilinear patch whose v = 1 row is the one point (0.5, 1, 0): the triangle
    // (0, 0, 0), (1, 0, 0), (0.5, 1, 0), mapped (u, v) -> (u (1 - v) + v / 2, v)
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let apex = [0.5, 1.0, 0.0];
    let net = Net::new(2, 2, vec![[0.0; 3], apex, [1.0, 0.0, 0.0], apex]).unwrap();
    let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()));
    let m = face(
        &surface,
        &bx(0.0, 1.0, 0.0, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let b = &m.body;
    assert_eq!((b.vertices().len(), b.edges().len()), (3, 4));
    let poles = b
        .edges()
        .filter(|e| *e.shape() == EdgeShape::Collapsed)
        .count();
    assert_eq!(poles, 1);
    assert!(rel(area_of(b), 0.5) < 1e-10);
    is_sheet(b);
    // a box that only touches the pole along its top side has one too: its area is
    // the integral of (1 - v) over [0.25, 0.75] x [0.5, 1] = 0.5 * 0.125
    let m = face(
        &surface,
        &bx(0.25, 0.75, 0.5, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!((m.body.vertices().len(), m.body.edges().len()), (3, 4));
    assert!(rel(area_of(&m.body), 0.0625) < 1e-10);
    is_sheet(&m.body);
}

/// The parabolic trough `z = x^2 / 8` over `x` in `[-4, 4]`, `y` in `[0, 10]`: degree 2 in `u`
/// with control points `(-4, 2)`, `(0, -2)`, `(4, 2)` (its quadratic Bezier is the parabola
/// exactly, `x` even in `u`), degree 1 in `v`.
fn trough() -> NurbsSurface<3> {
    let net = Net::new(
        3,
        2,
        vec![
            [-4.0, 0.0, 2.0],
            [-4.0, 10.0, 2.0],
            [0.0, 0.0, -2.0],
            [0.0, 10.0, -2.0],
            [4.0, 0.0, 2.0],
            [4.0, 10.0, 2.0],
        ],
    )
    .unwrap();
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(ku, kv, net, None).unwrap()
}

/// The length of the parabola `z = x^2 / 8` from `x = -x1` to `x = x1`.
fn parabola_length(x1: f64) -> f64 {
    // The arc length of z = k x^2 is x sqrt(1 + 4 k^2 x^2) / 1 + asinh(2 k x) / (2 k), halved:
    // with k = 1/8.
    let k = 0.125;
    let l = |x: f64| {
        0.5 * (x * (1.0 + 4.0 * k * k * x * x).sqrt() + {
            let y = 2.0 * k * x;
            scx_num::fmath::ln(y + (y * y + 1.0).sqrt())
        } / (2.0 * k))
    };
    2.0 * l(x1)
}

#[test]
fn a_bspline_sheet_is_the_whole_surface_or_its_trim() {
    // No trim: the whole domain, whose area is the parabola's length times 10.
    let whole = nurbs_sheet(trough(), None, &mut PlainCx::new().cx(&doc())).unwrap();
    is_sheet(&whole.body);
    assert_eq!(whole.body.faces().len(), 1);
    let want = parabola_length(4.0) * 10.0;
    assert!(
        rel(area_of(&whole.body), want) < 1e-9,
        "{} vs {want}",
        area_of(&whole.body)
    );
    // The same sheet as the `face` of the same surface over the domain's box.
    let by_face = face(
        &Surface::Nurbs(Arc::new(trough())),
        &bx(0.0, 1.0, 0.0, 1.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!(rel(area_of(&by_face.body), want) < 1e-9);
    // A box trim: the half of `u` is `x` in `[-4, 0]`, half the length by symmetry; a
    // fifth of `v` is 2 of the 10.
    let half = nurbs_sheet(
        trough(),
        Some(&bx(0.0, 0.5, 0.0, 0.2)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    is_sheet(&half.body);
    let want = 0.5 * parabola_length(4.0) * 2.0;
    assert!(rel(area_of(&half.body), want) < 1e-9);
    // A trim past the domain is refused.
    let r = nurbs_sheet(
        trough(),
        Some(&bx(0.0, 1.5, 0.0, 1.0)),
        &mut PlainCx::new().cx(&doc()),
    );
    assert!(
        matches!(r, Err(MakeError::Refused(Refusal::UvBox { .. }))),
        "{r:?}"
    );
}

// ---------------------------------------------------------------------------------------
// A planar net's sheet on its plane, and the oblique trims' work (row KS-49: SolidCraft's
// `tspline.rs` `nurbs_region_sheet_with_planar_support` and `nurbs_region_sheet_with_budget`,
// with their tests).

/// Clean under the Full check, and a sheet.
#[track_caller]
fn is_full_clean_sheet(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    assert_eq!(found.class, Class::Sheet);
}

/// A rational biquadratic net in the plane `z = 5 + 0.2 x + 0.75 y`, its interior controls
/// off the middle and its weights `1 + 0.15 (i + j)` (the SolidCraft test's net), on `u` in
/// `[2, 5]` and `v` in `[-3, 7]`.
fn planar_rational() -> NurbsSurface<3> {
    let k = |a: f64, b: f64| KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..3 {
        for j in 0..3 {
            let (x, y) = ([0.0, 0.1, 1.0][i], [0.0, 0.7, 1.0][j]);
            points.push([10.0 * x, 4.0 * y, 5.0 + 2.0 * x + 3.0 * y]);
            weights.push(1.0 + 0.15 * f64::from(u8::try_from(i + j).unwrap()));
        }
    }
    NurbsSurface::new(
        k(2.0, 5.0),
        k(-3.0, 7.0),
        Net::new(3, 3, points).unwrap(),
        Some(Net::new(3, 3, weights).unwrap()),
    )
    .unwrap()
}

/// The diamond through the middles of the planar net's domain sides: four oblique trims.
fn diamond() -> Bound {
    Bound::Region(region(
        vec![
            line([3.5, -3.0], [5.0, 2.0]),
            line([5.0, 2.0], [3.5, 7.0]),
            line([3.5, 7.0], [2.0, 2.0]),
            line([2.0, 2.0], [3.5, -3.0]),
        ],
        vec![],
    ))
}

/// A planar rational net's sheet on its plane, over the whole domain and inside an oblique
/// diamond: a plane face whose pcurves are its edges' rational curves projected into the
/// plane, lifting onto them within 1e-10, the front the net's, the area the net face's, and
/// Full-clean. The net's own sheet keeps the net's map from uv (SolidCraft's
/// `generic_planar_tensor_and_trimmed_sheets_keep_their_original_uv_map` and
/// `fitted_planar_tensor_sheets_use_regular_supports_with_exact_rational_trims`).
#[test]
fn a_planar_nets_sheet_on_its_plane_is_a_plane_face_with_its_edges_projected() {
    let n = planar_rational();
    let normal = |s: &Surface, uv: Point2| s.normal(uv, [scx_nurbs::Approach::Above; 2]).unwrap();
    assert!(
        scx_nurbs_surface::planar_chart::PlanarTensor::of(&n, [[2.0, 5.0], [-3.0, 7.0]]).is_some()
    );
    let net_surface = Surface::Nurbs(Arc::new(n.clone()));
    for trim in [None, Some(diamond())] {
        let on_plane =
            nurbs_sheet_on_plane(n.clone(), trim.as_ref(), &mut PlainCx::new().cx(&doc())).unwrap();
        let on_net = nurbs_sheet(n.clone(), trim.as_ref(), &mut PlainCx::new().cx(&doc())).unwrap();
        let face = on_plane.body.faces().next().unwrap();
        let Surface::Plane(plane) = face.surface() else {
            panic!("a plane face");
        };
        // The front: the net's normal at the middle of the domain.
        let up = normal(&net_surface, Point2::new(3.5, 2.0)).as_vec();
        assert!(plane.frame().z().as_vec().dot(up) > 1.0 - 1e-12);
        for u in face.uses() {
            let (UseGeom::Pcurve { curve, interval }, EdgeShape::Curve { curve: c3, .. }) =
                (u.geom(), u.edge().shape())
            else {
                panic!("an edge with a curve and a pcurve");
            };
            let (scx_curve::Curve2::Nurbs(pc), Curve::Nurbs(e)) = (curve, c3) else {
                panic!("a NURBS edge and pcurve");
            };
            assert!(
                pc.weights().is_some() && e.weights().is_some(),
                "rational, as the net"
            );
            for i in 0..=16 {
                let t = interval.min() + interval.length() * f64::from(i) / 16.0;
                let d = face.surface().point(curve.point(t)).distance(c3.point(t));
                assert!(d < 1e-10, "pcurve {d} off its edge at {t}");
            }
        }
        assert!(rel(area_of(&on_plane.body), area_of(&on_net.body)) < 1e-10);
        is_full_clean_sheet(&on_plane.body);
    }
    // The net's own sheet over a box keeps the net's uv.
    let m = nurbs_sheet(
        n.clone(),
        Some(&bx(2.5, 4.5, -1.0, 6.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let face = m.body.faces().next().unwrap();
    assert!(matches!(face.surface(), Surface::Nurbs(_)));
    for uv in [[2.6, -0.7], [3.1, 2.4], [4.3, 5.8]] {
        let uv = Point2::new(uv[0], uv[1]);
        assert!(face.surface().point(uv).distance(net_surface.point(uv)) < 1e-11);
    }
}

/// A bicubic net on the unit square, flat but for its four interior controls at `z = bump`,
/// moved by `shift` along x.
fn bumped(bump: f64, shift: f64) -> NurbsSurface<3> {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let inner = (1..3).contains(&i) && (1..3).contains(&j);
            let (x, y) = (
                f64::from(u8::try_from(i).unwrap()),
                f64::from(u8::try_from(j).unwrap()),
            );
            points.push([shift + x, y, if inner { bump } else { 0.0 }]);
        }
    }
    NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap()
}

/// A net off a plane is never flattened: a raised interior (unit, and with the corner
/// tangents parallel), a hair of 1e-8, and the hair far along the plane (1e9) all keep the
/// net itself, its points the net's (SolidCraft's
/// `planar_only_regions_preserve_one_face_and_a_nonplanar_singular_chart`,
/// `planar_support_never_flattens_a_nonplanar_tensor_interior` and
/// `planar_support_keeps_curvature_when_translated_far_along_the_plane`). The centre of a
/// hair net stands at `(3/8 + 3/8)^2 bump = 0.5625 bump` (the interior Bernstein weights at
/// the middle).
#[test]
fn a_net_off_its_plane_keeps_its_net() {
    let mut parallel = bumped(1.0, 0.0);
    // The corner's two tangents parallel: control (1, 0) moved onto (0, 1).
    let mut pts: Vec<[f64; 3]> = parallel.points().points().to_vec();
    pts[4] = pts[1];
    parallel = NurbsSurface::new(
        parallel
            .knot_vector(scx_nurbs_surface::ParamAxis::U)
            .clone(),
        parallel
            .knot_vector(scx_nurbs_surface::ParamAxis::V)
            .clone(),
        Net::new(4, 4, pts).unwrap(),
        None,
    )
    .unwrap();
    for (n, centre) in [
        (parallel, None),
        (bumped(1e-8, 0.0), Some(0.5625e-8)),
        (bumped(1e-8, 1e9), Some(0.5625e-8)),
    ] {
        let m = nurbs_sheet_on_plane(
            n.clone(),
            Some(&bx(0.0, 1.0, 0.0, 1.0)),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        let face = m.body.faces().next().unwrap();
        assert!(
            matches!(face.surface(), Surface::Nurbs(_)),
            "kept on its net"
        );
        let own = Surface::Nurbs(Arc::new(n));
        for uv in [[0.1, 0.2], [0.5, 0.5], [0.8, 0.7]] {
            let uv = Point2::new(uv[0], uv[1]);
            assert!(face.surface().point(uv).distance(own.point(uv)) < 1e-12);
        }
        if let Some(z) = centre {
            let c = face.surface().point(Point2::new(0.5, 0.5)).z;
            assert!((c - z).abs() < 1e-20, "centre {c} vs {z}");
        }
    }
}

/// A sheet's oblique trims share the caller's budget: each of the triangle's three slanted
/// sides fits in it alone, the three together do not, and the sheet then answers the
/// budget's kind, not a refusal; with the budget unlimited it is made (SolidCraft's
/// `oblique_trim_edges_share_the_region_extraction_budget`, its 3000 units).
#[test]
fn a_sheets_oblique_trims_share_the_callers_budget() {
    let k = || KnotVector::new(4, vec![0.0; 5].into_iter().chain(vec![1.0; 5]).collect()).unwrap();
    let mut points = Vec::new();
    for i in 0..5 {
        for j in 0..5 {
            points.push([
                f64::from(u8::try_from(i).unwrap()),
                f64::from(u8::try_from(j).unwrap()),
                0.0,
            ]);
        }
    }
    let n = NurbsSurface::new(k(), k(), Net::new(5, 5, points).unwrap(), None).unwrap();
    let (a, b, c) = ([0.1, 0.2], [0.8, 0.3], [0.2, 0.9]);
    let mut used = 0;
    for (s, e) in [(a, b), (b, c), (c, a)] {
        let mut alone = Budget::unlimited();
        scx_nurbs_surface::parameter_line::extract(&n, s, e, &mut alone).unwrap();
        used += alone.used();
        assert!(alone.used() > 0);
    }
    let limit = used - 1;
    let tri = Bound::Region(region(vec![line(a, b), line(b, c), line(c, a)], vec![]));
    for on_plane in [false, true] {
        let make = |budget: u64| {
            let (mut plain, d) = (PlainCx::with_budget(budget), doc());
            let cx = &mut plain.cx(&d);
            if on_plane {
                nurbs_sheet_on_plane(n.clone(), Some(&tri), cx)
            } else {
                nurbs_sheet(n.clone(), Some(&tri), cx)
            }
        };
        let e = refused(make(limit));
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{e}");
        assert_eq!(e.name(), "oblique_trim");
        is_full_clean_sheet(&make(used).unwrap().body);
    }
}
