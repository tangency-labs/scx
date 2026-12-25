// Written for solidcorex. Apache-2.0.
//! A block standing on one corner on another's top, both on nets (row PF7608): each of the three
//! faces at the corner passes the other's top at that corner alone, within rounding. The point is
//! no crossing: neither body is cut there. From plain values: 4 x 3 x 2 on 30 x 30 x 5.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

/// `body` with each face on the net of its surface over the face's own box.
fn net(body: &Brep) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .map(|f| {
            let image = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).unwrap().surface = s;
    }
    let (body, ..) = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap();
    body
}

fn block(o: [f64; 3], z: [f64; 3], x: [f64; 3], size: [f64; 3]) -> Brep {
    let v = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap();
    made::block(&frame, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

#[test]
fn a_net_block_standing_on_its_corner_cuts_nothing() {
    let mut wrong = Vec::new();
    for far in [0.0, 1000.0] {
        // Every edge from the corner climbs.
        let on = block(
            [far + 3.0, far + 2.0, far],
            [0.5, 0.4, 0.9],
            [-1.26, 0.27, 0.58],
            [4.0, 3.0, 2.0],
        );
        let floor = block(
            [far - 12.0, far - 13.0, far - 5.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            [30.0, 30.0, 5.0],
        );
        let (on, floor) = (net(&on), net(&floor));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (a, b, op, volume, faces) in [
                (&on, &floor, BooleanOp::Subtract, 24.0, 6),
                (&floor, &on, BooleanOp::Subtract, 4500.0, 6),
                (&on, &floor, BooleanOp::Union, 4524.0, 12),
            ] {
                let settings = Settings::new()
                    .with_proofs(proofs)
                    .with_geometry_promotion_disabled(true);
                let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let label = format!("{far} {proofs:?} {op:?} {volume}");
                let body = match boolean(a, b, op, &mut cx) {
                    Ok(done) => done.body,
                    Err(e) => {
                        wrong.push(format!("{label}: {e:?}"));
                        continue;
                    }
                };
                let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
                let got = scx_mass::volume(
                    &body,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                let edges = body.edges().count();
                if (got - volume).abs() > 1e-7 * volume
                    || body.faces().count() != faces
                    || !found.is_clean()
                {
                    let n = body.faces().count();
                    wrong.push(format!(
                        "{label}: {got}, {n} faces, {edges} edges, {found:?}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
