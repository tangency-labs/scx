// Written for solidcorex. Apache-2.0.
//! A face that fills its net is moved however the body lies (row `PF8058`). Every vertex and
//! edge middle of such a face is on an end of the net's domain, stored a rounding off it, so
//! which way the moved face looks was told only where the last bits happened to agree.
//!
//! The body: a flat egg of two cubics, 10 high, on NURBS faces. Its section's area is 1020, by
//! the cubics' own polynomial integral.

#![allow(clippy::unwrap_used)]

use scx_bodyq::nurbs_twin_of;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_check::Scope;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const AREA: f64 = 1020.0;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn egg() -> Brep {
    let p = Point2::new;
    let segs = vec![
        Segment::cubic(p(0.0, 0.0), p(8.0, -20.0), p(40.0, -25.0), p(40.0, 0.0)),
        Segment::cubic(p(40.0, 0.0), p(40.0, 25.0), p(8.0, 20.0), p(0.0, 0.0)),
    ];
    under(Proofs::Sample, |cx| {
        let region = Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        scx_make::extrude_joined(&region, &[vec![true; 2]], &frame, span, cx)
            .unwrap()
            .body
    })
}

#[test]
fn a_flat_net_moves_out_however_the_body_lies() {
    let base = egg();
    let cap = base
        .faces()
        .position(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap();
    let mut wrong = Vec::new();
    for turn in 0..7 {
        let k = f64::from(turn);
        let axis = Vec3::new(1.0, sin(1.7 * k), cos(0.9 * k));
        let mut draft = base.edit();
        let doc = Document::default();
        let motion = Affine::rotation(Point3::ORIGIN, axis, 0.37 * k).unwrap();
        draft.transform(&motion, &doc).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        let faces: Vec<FaceId> = body.faces().map(Face::id).collect();
        let body = nurbs_twin_of(&body, &faces).unwrap().body;
        let face = body.faces().nth(cap).unwrap().id();
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for by in [1.0, -2.5] {
                let ask = [(face, Length::from_mm(by))];
                let done = under(proofs, |cx| {
                    let out = offset_faces(&body, &ask, Join::Extend, cx)
                        .map_err(|e| format!("{e}"))?
                        .body;
                    let clean = scx_check::check(&out, cx, Scope::Full).unwrap().is_clean();
                    Ok::<_, String>((out, clean))
                });
                let (out, clean) = match done {
                    Ok(x) => x,
                    Err(e) => {
                        wrong.push(format!("turn {turn} by {by} {proofs:?}: {e}"));
                        continue;
                    }
                };
                let got = volume(
                    &out,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                let want = AREA * (10.0 + by);
                if !clean || (got - want).abs() > 1e-6 {
                    wrong.push(format!(
                        "turn {turn} by {by} {proofs:?}: {got} for {want}, clean {clean}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
