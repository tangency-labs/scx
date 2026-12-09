// Written for solidcorex. Apache-2.0.
//! A closed shoulder cut by one tangent cliff, against closed forms (row `SE1g`'s truth). A
//! boss of radius `R = 3`, 17 high, on a 12 x 12 x 9 plate spanning `-9 <= x <= 3`,
//! `|y| <= 6`, `-9 <= z <= 0`: the plate's side `x = R` touches the boss's foot circle at
//! `(R, 0, 0)`, where the boss's seam stands, so the shoulder is one closed edge whose
//! vertex is a cliff join. An equal chamfer `d` runs once about the shoulder and is cut by
//! the side at both ends; the two cuts are the branches of the hyperbola the cone
//! `rho + z = R + d` leaves on `x = R`, meeting at `(R, 0, d)` on the boss.
//!
//! The body gains the cone's ring outside the boss, less the cap of it past `x = R`: for
//! `0 <= z <= d` the ring is the annulus `R <= rho <= R + d - z`, and the cap past `x = R` is
//! its segment there. Summed over `z`, the whole ring is `pi d^2 (R + d / 3)` and a ring
//! clipped on both sides `x = +-R` is `F(R + d) - F(R) - pi R^2 d`, with
//! `F(r) = (2/3)(2 R r q + r^3 asin(R / r) - R^3 ln((r + q) / R))`, `q = sqrt(r^2 - R^2)`;
//! one cap off is their mean. The round of the same shoulder (a torus nodal on `x = R`) is
//! cut where the torus touches the side, a tangent end: row `BL7s` marches it, Sampled.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, CornerKind, CornerRoute, InsertError, JoinKind, Size,
    blend, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 3.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn shoulder() -> Brep {
    let pts = [[-9.0, -6.0], [3.0, -6.0], [3.0, 6.0], [-9.0, 6.0]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let plate = prism(segs, -9.0, 0.0);
    let boss = prism(
        vec![Segment::circle(Point2::new(0.0, 0.0), R, Sense::Forward)],
        0.0,
        17.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&plate, &boss, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

/// The shoulder: the closed circle of radius `R` at `z = 0`.
fn foot(body: &Brep) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (fmath::hypot(p.x, p.y) - R).abs() < 1e-9 && p.z.abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

fn chamfer(body: &Brep, d: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: vec![foot(body)],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }]
}

fn round(body: &Brep, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges: vec![foot(body)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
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

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// What the chamfer `d` adds: the cone's ring outside the boss less its cap past `x = R`.
fn added(d: f64) -> f64 {
    let f = |r: f64| {
        let q = (r * r - R * R).sqrt();
        (2.0 / 3.0)
            * (2.0 * R * r * q + fmath::powi(r, 3) * fmath::asin(R / r)
                - fmath::powi(R, 3) * fmath::ln((r + q) / R))
    };
    let whole = PI * d * d * (R + d / 3.0);
    let clipped = f(R + d) - f(R) - PI * R * R * d;
    0.5 * (whole + clipped)
}

fn degree_at(b: &Brep, q: Point3) -> usize {
    let v = b
        .vertices()
        .find(|v| (v.point() - q).length() < 1e-9)
        .unwrap_or_else(|| panic!("no vertex at {q:?}"));
    v.edges().count()
}

#[test]
fn the_closed_shoulder_is_a_cliff_join_this_row_builds() {
    let body = shoulder();
    let asks = chamfer(&body, 0.75);
    let p = plan(
        &body,
        &asks,
        mm(1e-7),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let cliff = p
        .corners()
        .iter()
        .find(|c| c.kind() == CornerKind::Join(JoinKind::Cliff))
        .unwrap();
    assert!(matches!(
        classify(&body, &p, &asks, cliff, &BlendOptions::default()),
        CornerRoute::Built(_)
    ));
}

#[test]
fn a_closed_chamfer_is_cut_twice_by_its_tangent_cliff() {
    let body = shoulder();
    let base = 12.0 * 12.0 * 9.0 + 17.0 * PI * R * R;
    for d in [0.5, 0.75, 1.0] {
        let out = run(&body, &chamfer(&body, d)).unwrap();
        let b = &out.done.body;
        sound(b);
        let v = vol(b);
        let want = base + added(d);
        assert!((v - want).abs() <= 1e-9 * want, "d {d}: {v} != {want}");
        // the two cuts meet on the boss where the side touches it, with the boss's seam and
        // the boss rail, closed there; each cut leaves the plate where the plate's rail
        // ends at a trimmed line
        assert_eq!(degree_at(b, Point3::new(R, 0.0, d)), 4);
        let y = ((R + d) * (R + d) - R * R).sqrt();
        assert_eq!(degree_at(b, Point3::new(R, y, 0.0)), 3);
        assert_eq!(degree_at(b, Point3::new(R, -y, 0.0)), 3);
    }
}

#[test]
fn a_closed_chamfer_is_the_same_bytes_twice() {
    let body = shoulder();
    let asks = chamfer(&body, 0.75);
    let (a, b) = (run(&body, &asks).unwrap(), run(&body, &asks).unwrap());
    assert_eq!(
        scx_record::encode(&a.done.body).unwrap(),
        scx_record::encode(&b.done.body).unwrap()
    );
}

/// The round `d = 2` of the shoulder (row `BL7s`, Sampled, owed `RibTangentEnd`) against
/// the hand-derived volume of the pin's case `12060-round-closed-shoulder-at-tangent-seam`
/// (the circular section `r = R + d - d sin t` at `z = d (1 - cos t)`, its disk clipped as
/// the chamfer's ring is), to that case's 1e-5 mm^3.
#[test]
fn a_closed_round_at_a_tangent_cliff_builds_to_its_truth() {
    let body = shoulder();
    let out = run(&body, &round(&body, 2.0)).unwrap();
    let b = &out.done.body;
    sound(b);
    let v = vol(b);
    let want = 1_792.431_495_939_5;
    assert!((v - want).abs() <= 1e-5, "{v} != {want}");
}

/// The shoulder with its cliff, the plate's side `x = R`, written as the bilinear NURBS
/// patch on its four corners (as a loft writes a flat wall): the same plane.
fn nurbs_cliff_shoulder() -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let body = shoulder();
    let side = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if (Vec3::from(p.frame().z()).x.abs() - 1.0).abs() < 1e-12
                    && (p.frame().origin().x - R).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .unwrap();
    let a = |y: f64, z: f64| [R, y, z];
    let net = Net::new(
        2,
        2,
        vec![a(-6.0, -9.0), a(-6.0, 0.0), a(6.0, -9.0), a(6.0, 0.0)],
    )
    .unwrap();
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let patch = NurbsSurface::new(knots(), knots(), net, None).unwrap();
    let mut draft = body.into_draft();
    draft.face_mut(side).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(patch));
    let doc = Document::default();
    draft
        .write_pcurves_fitting(
            side,
            &doc,
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A tangent cliff written as a NURBS plane (as a loft writes a flat wall) is the plane
/// cliff it lies on (row `PT17`; the pin's `plane_of`, WR-635, reads a planar B-spline face
/// as its plane): the closed chamfer of the shoulder whose side `x = R` is the bilinear
/// patch on its corners is built with the side put on its plane, to the same closed form and
/// the same vertices as [`a_closed_chamfer_is_cut_twice_by_its_tangent_cliff`]. Before, the
/// join was refused (`Corner { kind: Join(Cliff) }`).
#[test]
fn a_closed_chamfer_is_cut_by_a_tangent_cliff_written_as_nurbs() {
    let body = nurbs_cliff_shoulder();
    assert!(
        body.faces()
            .any(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    let base = 12.0 * 12.0 * 9.0 + 17.0 * PI * R * R;
    for d in [0.5, 0.75, 1.0] {
        let out = run(&body, &chamfer(&body, d)).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        let b = &out.done.body;
        sound(b);
        let v = vol(b);
        let want = base + added(d);
        assert!((v - want).abs() <= 1e-9 * want, "d {d}: {v} != {want}");
        assert_eq!(degree_at(b, Point3::new(R, 0.0, d)), 4);
        let y = ((R + d) * (R + d) - R * R).sqrt();
        assert_eq!(degree_at(b, Point3::new(R, y, 0.0)), 3);
        assert_eq!(degree_at(b, Point3::new(R, -y, 0.0)), 3);
        assert!(b.faces().all(|f| !matches!(f.surface(), Surface::Nurbs(_))));
    }
}

/// The shoulder with its rim, the two lines from the touching point along the plate's top on
/// `x = R`, written as NURBS lines of degree 1 over an interval that is not their length, as
/// an import writes a straight edge (the pin's rim is whatever curve the edge carries).
fn nurbs_rim_shoulder() -> Brep {
    use scx_curve::Curve;
    use scx_nurbs::{KnotVector, NurbsCurve};
    let body = shoulder();
    let on_rim = |p: Point3| (p.x - R).abs() < 1e-9 && p.z.abs() < 1e-9;
    let rim: Vec<EdgeId> = body
        .edges()
        .filter(|g| on_rim(g.start().point()) && on_rim(g.end().point()))
        .filter(|g| {
            matches!(
                g.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 2);
    let doc = Document::default();
    let mut draft = body.edit();
    for &x in &rim {
        let g = body.edge(x).unwrap();
        let ends = [g.start().point(), g.end().point()].map(|p| [p.x, p.y, p.z]);
        let knots = KnotVector::new(1, vec![2.5, 2.5, 9.25, 9.25]).unwrap();
        let line = NurbsCurve::new(knots, ends.to_vec(), None).unwrap();
        draft.edge_mut(x).unwrap().shape = EdgeShape::Curve {
            interval: line.domain(),
            curve: Curve::Nurbs(std::sync::Arc::new(line)),
        };
    }
    for f in body.faces() {
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// A rim written as NURBS lines is the same tangent cliff (the pin's `tangent_cliff_join`
/// reads the rim's edges whatever their curve): the chamfer is cut twice to the same
/// closed form.
#[test]
fn a_rim_written_as_nurbs_lines_is_the_same_tangent_cliff() {
    let body = nurbs_rim_shoulder();
    let base = 12.0 * 12.0 * 9.0 + 17.0 * PI * R * R;
    for d in [0.5, 1.0] {
        let out = run(&body, &chamfer(&body, d)).unwrap();
        let b = &out.done.body;
        sound(b);
        let v = vol(b);
        let want = base + added(d);
        assert!((v - want).abs() <= 1e-9 * want, "d {d}: {v} != {want}");
    }
}
