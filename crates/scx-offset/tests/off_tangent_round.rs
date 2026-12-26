// Written for solidcorex. Apache-2.0.
//! A round put beside its supports by less than the tolerance still meets them (row PF9432).
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{BlendAsk, Size};
use scx_brep::{Document, op::PlainCx};
use scx_num::{
    budget::{Budget, Stop},
    fmath,
    frame::Frame,
    math::Affine,
    units::Length,
    vector3d::{Point3 as P, Vec3 as V},
};
use scx_surface::{Surface, blend::Section};

/// A block of 20 with one top edge rounded 4. The lid is turned along the round and the round
/// with it, then put off the side by up to half the tolerance, either way. The touch lines were
/// read as the crossings beside them, which miss the round's ends: `GapDoesNotClose`.
#[test]
fn a_round_put_off_its_side_within_the_tolerance_still_meets_it() {
    for deg in [-10_f64, 10.] {
        for off in [-5e-6, -1e-7, 1e-7, 5e-6] {
            let mut plain = PlainCx::new();
            let doc = Document::default();
            let cx = &mut plain.cx(&doc);
            let at = Frame::new(P::new(-10., -10., -10.), V::Z, V::X).unwrap();
            let cube = scx_make::block(&at, [Length::from_mm(20.); 3], cx)
                .unwrap()
                .body;
            let edge = cube
                .edges()
                .find(|e| {
                    let on = |p: P| (p.y + 10.).abs() < 1e-9 && (p.z - 10.).abs() < 1e-9;
                    on(e.start().point()) && on(e.end().point())
                })
                .unwrap()
                .id();
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Radius(Length::from_mm(4.)),
                section: Section::Circle,
            };
            let b = scx_blend::blend(&cube, &[ask], cx).unwrap().done.body;
            let a = deg.to_radians();
            let turn = Affine::rotation(P::ORIGIN, -V::Y, a).unwrap();
            let lid = b
                .faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Plane(_))
                        && f.bounding_box().is_some_and(|x| x.min().z > 9.)
                })
                .unwrap();
            let round = b
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap();
            let beside = Affine::translation(V::Y * off);
            let turned = |s: &Surface| s.transformed(&turn).unwrap().0;
            let asked = [
                (lid.id(), turned(lid.surface())),
                (
                    round.id(),
                    turned(round.surface()).transformed(&beside).unwrap().0,
                ),
            ];
            let what = format!("{deg} degrees, off {off:e}");
            let out = scx_offset::direct::replace_faces(&b, &asked, cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let full = scx_check::check(&out, cx, scx_check::Scope::Full).unwrap();
            assert!(
                full.is_clean() && full.class == scx_check::Class::Solid,
                "{what}: {full:?}"
            );
            let v = scx_mass::volume(
                &out,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut scx_brep::op::Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            // the lid through (0, 0, 10 / cos a); the round takes 16 (1 - pi/4) off along
            // 20 / cos a, and put off by `off` at most its own height more or less of it
            let want =
                4000. + (4000. - 16. * (1. - core::f64::consts::FRAC_PI_4) * 20.) / fmath::cos(a);
            let slack = 1e-6 + 4. * 20. / fmath::cos(a) * off.abs() * 1.01;
            assert!((v - want).abs() <= slack, "{what}: {v}, not {want}");
            assert_eq!(out.faces().count(), 7, "{what}");
        }
    }
}
