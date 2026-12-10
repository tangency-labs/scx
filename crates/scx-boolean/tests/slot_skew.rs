// Written for solidcorex. Apache-2.0.
//! Rows `PF2683` and `PF2776`: two slots cut through a sheet panel by a tool whose axis is a
//! hair off the panel's normal (SolidCraft's slots cut from a plane a hair off square). Each
//! slot wall's cylinder meets the panel's top and bottom faces in a plane square to its axis
//! only within the tolerance, so its rim is the circle written in the face's plane, within
//! `r s^2 / 2` of the cylinder (scx-ssi `section::cylinder`). Before PF2776 it was written
//! square to the axis, `r s` off the face, and a face edge that leaves its face's plane by
//! more than the zone is not read as a planar arc (`has_parallel_projection` said no at the
//! tilt 2.24e-6). Each tilt gives a solid that checks Full clean, of the closed-form volume,
//! and every rim edge lies in its face's plane and projects onto it as an exact arc.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Curve2};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Seg2, Segment, SketchPiece};
use scx_surface::Surface;
use scx_testkit::bodies::made::{Span, block, extrude};

const R: f64 = 2.5;
const THICK: f64 = 1.5;
/// The slots' end centres (x from, x to, y) in the panel `[0, 80] x [0, 55] x [0, 1.5]`.
const SLOTS: [[f64; 3]; 2] = [[20.0, 35.0, 44.0], [45.0, 60.0, 44.0]];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// A slot's outline: two half circles of radius `R` joined by lines.
fn slot([x0, x1, y]: [f64; 3], doc: Document) -> Region {
    Region::new(
        vec![
            Segment::line(p(x0, y - R), p(x1, y - R)),
            Segment::arc(p(x1, y), p(x1, y - R), p(x1, y + R), Sense::Forward),
            Segment::line(p(x1, y + R), p(x0, y + R)),
            Segment::arc(p(x0, y), p(x0, y + R), p(x0, y - R), Sense::Forward),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap()
}

/// A round hole of radius `BORE` about `(40, 20)`: at the tilt 1e-6 its rim stands `8e-6` off
/// the circle square to the axis, past half the zone.
const BORE: f64 = 8.0;

fn bore(doc: Document) -> Region {
    Region::new(
        vec![Segment::circle(p(40.0, 20.0), BORE, Sense::Forward)],
        vec![],
        doc.resolution(),
    )
    .unwrap()
}

/// The panel less the two slots and the bore, cut by a tool whose axis leans `tilt` off the panel's
/// normal, toward `(cos 0.7, sin 0.7)`.
fn cut(tilt: f64) -> Brep {
    let doc = Document::default();
    let mut body = block(&Frame::WORLD, [mm(80.0), mm(55.0), mm(THICK)], &doc)
        .unwrap()
        .body;
    let (st, ct) = fmath::sin_cos(tilt);
    let (sa, ca) = fmath::sin_cos(0.7);
    let z = Vec3::new(st * ca, st * sa, ct);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let frame = Frame::new(Point3::ORIGIN, z, x).unwrap();
    let tools = SLOTS.map(|s| slot(s, doc));
    for tool in tools.iter().chain([&bore(doc)]) {
        let tool = extrude(tool, &frame, Span::new(mm(-1.0), mm(3.0)), &doc)
            .unwrap()
            .body;
        body = boolean(
            &body,
            &tool,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap_or_else(|e| panic!("tilt {tilt}: {e:?}"))
        .body;
    }
    body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn slots_a_hair_off_square_leave_rims_in_the_faces_planes() {
    let doc = Document::default();
    for tilt in [0.0, 1e-7, 5e-7, 1e-6, 2.24e-6, 3.9e-6, 1e-5] {
        let body = cut(tilt);
        let mut cx = PlainCx::new();
        let found = scx_check::check(&body, &mut cx.cx(&doc), Scope::Full).unwrap();
        assert_eq!(found.class, Class::Solid, "tilt {tilt}: {:?}", found.list);
        assert!(
            found.undecided.is_empty(),
            "tilt {tilt}: {:?}",
            found.undecided
        );
        // A slot's horizontal section has the area of its outline over cos(tilt).
        let slot = 15.0 * 2.0 * R + PI * R * R;
        let want = 80.0 * 55.0 * THICK - (2.0 * slot + PI * BORE * BORE) * THICK / fmath::cos(tilt);
        let v = volume(&body);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "tilt {tilt}: {v} against {want}"
        );
        let mut rims = 0;
        for face in body.faces() {
            let Surface::Plane(plane) = face.surface() else {
                continue;
            };
            let top = plane.frame().origin().z > 0.5 * THICK;
            let flat = (plane.frame().z().z.abs() - 1.0).abs() <= 1e-12;
            if !flat {
                continue;
            }
            for u in face.uses() {
                let e = u.edge().id();
                let EdgeShape::Curve { curve, .. } = u.edge().shape() else {
                    continue;
                };
                if matches!(curve, Curve::Line(_)) {
                    continue;
                }
                rims += 1;
                // The wall's pcurve is a closed form, the plane's section where the rim leans
                // off its parallel: not the parallel a lean away, not a fit or the chart; its
                // certified gap, where the writer records one, a tenth of the zone at most.
                for w in u.edge().uses() {
                    let UseGeom::Pcurve { curve: pc, .. } = w.geom() else {
                        panic!("tilt {tilt}: a point use")
                    };
                    assert!(
                        matches!(
                            pc,
                            Curve2::Line(_)
                                | Curve2::AngleLine(_)
                                | Curve2::AngleWave(_)
                                | Curve2::Circle(_)
                                | Curve2::Ellipse(_)
                        ),
                        "tilt {tilt}: {pc:?}"
                    );
                    if matches!(pc, Curve2::AngleLine(_)) {
                        assert_eq!(tilt, 0.0);
                    }
                    let bound = w.bound().map_or(0.0, |b| b.acc.length().mm());
                    assert!(bound <= 1e-6, "tilt {tilt}: {pc:?} {bound}");
                }
                let mut cx = cx.cx(&doc);
                assert!(
                    scx_bodyq::edge_has_parallel_projection(&body, e, plane.frame(), &mut cx)
                        .unwrap(),
                    "tilt {tilt}, top {top}: {curve:?}"
                );
                if !matches!(curve, Curve::Circle(_)) {
                    // The plane's oblique section past the circle's reach: an ellipse.
                    continue;
                }
                let read = scx_bodyq::project_edges(&body, plane.frame(), &[e], &mut cx).unwrap();
                let [Some(pieces)] = read.as_slice() else {
                    panic!("tilt {tilt}: {read:?}")
                };
                assert!(
                    matches!(pieces.as_slice(), [SketchPiece::Seg(Seg2::Arc { radius, .. })]
                        if (*radius - R).abs() <= 1e-9 || (*radius - BORE).abs() <= 1e-9),
                    "tilt {tilt}, top {top}: {pieces:?}"
                );
            }
        }
        // Two half circles per slot and the bore's circle on each of the two faces.
        assert_eq!(rims, 10, "tilt {tilt}");
    }
}
