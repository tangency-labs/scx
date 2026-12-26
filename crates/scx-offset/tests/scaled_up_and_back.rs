// Written for solidcorex. Apache-2.0.
//! A block with a bore, scaled up by eight and back, is edited as the block never scaled (row
//! PF8011). Its edges and uses then state the resolution itself, which says no more than no
//! record does.
#![allow(clippy::unwrap_used, clippy::panic)]
use core::f64::consts::PI;

use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces, shell};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A cube of 20 about the origin with a bore of 3 along z.
fn bored(cx: &mut Cx<'_>) -> Brep {
    let at = |z| Frame::new(Point3::new(z, z, z), Vec3::Z, Vec3::X).unwrap();
    let cube = scx_make::block(&at(-10.0), [mm(20.0); 3], cx).unwrap().body;
    let low = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::X).unwrap();
    let rod = scx_make::cylinder(&low, mm(3.0), mm(40.0), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&cube, &rod, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

fn scaled(b: &Brep, k: f64) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    let a = Affine::uniform_scaling(Point3::ORIGIN, k).unwrap();
    d.transform(&a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().as_vec().z.abs() > 0.99 && p.frame().origin().z > 9.0)
        })
        .unwrap()
        .id()
}

#[test]
fn a_body_scaled_up_and_back_is_edited_as_it_was() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let never = bored(cx);
    let back = scaled(&scaled(&never, 8.0), 0.125);
    let zone = back.resolution().zone();
    assert!(
        back.edges()
            .all(|e| e.accuracy().is_some_and(|r| r.acc.length() == zone))
    );
    let turn = Motion::Rotate {
        point: Point3::new(0.0, 0.0, 10.0),
        axis: Vec3::X.normalized().unwrap(),
        angle: 0.1,
    };
    // the bore's section is constant along z; the turned top is level on average over it
    let section = 400.0 - 9.0 * PI;
    for (b, what) in [(&never, "never scaled"), (&back, "scaled and back")] {
        let t = top(b);
        let made = [
            (
                "moved out",
                22.0 * section,
                direct::move_faces(b, &[t], Motion::Offset(mm(2.0)), cx)
                    .unwrap()
                    .body,
            ),
            (
                "turned",
                20.0 * section,
                direct::move_faces(b, &[t], turn, cx).unwrap().body,
            ),
            (
                "offset",
                22.0 * section,
                offset_faces(b, &[(t, mm(2.0))], Join::Extend, cx)
                    .unwrap()
                    .body,
            ),
            // walls of 1 inside the block and about the bore, the top open
            (
                "shelled",
                20.0 * section - 19.0 * (324.0 - 16.0 * PI),
                shell(b, &[t], mm(-1.0), Join::Extend, cx).unwrap().body,
            ),
        ];
        for (op, want, m) in made {
            let c = scx_check::check(&m, cx, scx_check::Scope::Full).unwrap();
            assert!(c.is_clean(), "{what}, {op}: {c:?}");
            let v = scx_mass::volume(
                &m,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert!(
                (v.value - want).abs() <= v.error + 1e-9 * want,
                "{what}, {op}: {} +- {:e}, not {want}",
                v.value,
                v.error
            );
        }
    }
}
