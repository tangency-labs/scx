// Written for solidcorex. Apache-2.0.
//! A hole drilled across the line where a flat runs smoothly into a round, deleted: the line runs
//! on across each opening and the part is the one before the hole was drilled (row PF9349).
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use common::{class, doc, mm, rel, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::delete_faces;
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};

fn vol(b: &Brep) -> f64 {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let rel = RelAccuracy::new(1e-12).unwrap();
    let v = volume(b, rel, &mut Scratch::new(), &mut budget, &stop);
    v.unwrap().value
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// A strip 2 thick and 10 wide, level to `x = 10`, then turned up round `(10, 6)`.
fn strip() -> Brep {
    let p = Point2::new;
    let c = p(10.0, 6.0);
    let sides = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::arc(c, p(10.0, 0.0), p(16.0, 6.0), Sense::Forward),
        Segment::line(p(16.0, 6.0), p(14.0, 6.0)),
        Segment::arc(c, p(14.0, 6.0), p(10.0, 2.0), Sense::Reversed),
        Segment::line(p(10.0, 2.0), p(0.0, 2.0)),
        Segment::line(p(0.0, 2.0), p(0.0, 0.0)),
    ];
    let f = Frame::new(
        Point3::new(0.0, 10.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(10.0)), cx)
            .unwrap()
            .body
    })
}

#[test]
fn a_hole_across_a_smooth_line_closes_on_the_line() {
    let b = strip();
    let mut wrong = Vec::new();
    // across both lines, touching them, and ending in the strip
    for (name, x, z) in [
        ("across", 10.3, -1.0),
        ("touching", 11.0, -1.0),
        ("blind", 10.3, 1.0),
    ] {
        let f = Frame::new(
            Point3::new(x, 5.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let tool = with_cx(|cx| scx_make::cylinder(&f, mm(1.0), mm(9.0), cx).unwrap().body);
        let holed = with_cx(|cx| boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body);
        let walls: Vec<FaceId> = holed
            .faces()
            .filter(|f| b.faces().all(|g| g.surface() != f.surface()))
            .map(scx_brep::Face::id)
            .collect();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let (d, mut scratch, stop) = (doc(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            match delete_faces(&holed, &walls, &mut cx) {
                Ok(done)
                    if class(&done.body) == Class::Solid
                        && counts(&done.body) == counts(&b)
                        && rel(vol(&done.body), vol(&b)) < 1e-12 => {}
                Ok(done) => wrong.push(format!("{name}, {proofs:?}: {:?}", counts(&done.body))),
                Err(e) => wrong.push(format!("{name}, {proofs:?}: {e:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
