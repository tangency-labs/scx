// Written for solidcorex. Apache-2.0.
//! #656. The line along which a cone lies on a cube ends at the apex. Moving the
//! seam does not change the order around the line, nor does cutting off the tip.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_make::{block, cone};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::sc_b13::volume;

#[test]
fn a_cone_and_a_frustum_rest_on_a_block_along_a_ruling() {
    let mm = Length::from_mm;
    let base = Frame::new(Point3::new(-10., -10., 0.), Vec3::Z, Vec3::X).unwrap();
    let tip = Point3::new(-5., 0., 20.);
    let slant = 125f64.sqrt();
    let axis = Vec3::new(10. / slant, 0., 5. / slant);
    let doc = Document::default();
    for mode in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(mode);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let cube = block(&base, [mm(20.); 3], cx).unwrap().body;
        for (deg, (s, c)) in [
            (0, (0., 1.)),
            (37, fmath::sin_cos(37f64.to_radians())),
            (90, (1., 0.)),
            (180, (0., -1.)),
        ] {
            let x = Vec3::Y * c + axis.cross(Vec3::Y) * s;
            for (cut, faces) in [(0., 8), (2., 9)] {
                let frame = Frame::new(tip + axis * cut, axis, x).unwrap();
                let wall = cone(&frame, [mm(cut * 0.5), mm(5.)], mm(10. - cut), cx)
                    .unwrap()
                    .body;
                let b = boolean(&cube, &wall, BooleanOp::Union, cx).unwrap().body;
                let case = format!("{mode:?}, seam {deg}, tip cut {cut}");
                assert_eq!(b.faces().count(), faces, "{case}");
                assert_eq!(b.lumps().count(), 2, "{case}");
                let lengths: Vec<_> = b
                    .edges()
                    .filter(|e| e.fins().len() == 4)
                    .map(|e| {
                        let [a, b] = e.ends().map(|id| b.vertex(id).unwrap().point());
                        (a - b).length()
                    })
                    .collect();
                let expected = slant * (1. - cut / 10.);
                assert!(
                    matches!(lengths.as_slice(), [l] if (l - expected).abs() < 1e-9),
                    "{case}: {lengths:?}"
                );
                // Subtract the similar tip, radius cut/2 and height cut, from the full cone.
                let want = 8000. + PI * (250. - cut * cut * cut / 4.) / 3.;
                let got = volume(&b);
                assert!((got - want).abs() < 1e-8, "{case}: {got} vs {want}");
                let r = scx_check::check(&b, cx, Scope::Full).unwrap();
                assert_eq!(r.class, Class::Solid, "{case}: {r:?}");
                assert!(r.is_clean() && !r.ran_short(), "{case}: {r:?}");
                if mode == Proofs::Prove {
                    assert!(r.is_proved(), "{case}: {r:?}");
                }
            }
        }
    }
}

/// PF10801: a cone as wide at its foot as it is high, whose section square to the ruling is a
/// parabola, lying on a cube, and the seat it leaves in one: clean, whole and with its tip cut.
#[test]
fn a_cone_as_wide_as_it_is_high_rests_on_a_block_and_leaves_its_seat() {
    let mm = Length::from_mm;
    let doc = Document::default();
    for mode in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(mode);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let base = Frame::new(Point3::new(-10., -10., -20.), Vec3::Z, Vec3::X).unwrap();
        let cube = block(&base, [mm(20.); 3], cx).unwrap().body;
        for (r, cut) in [(5., 0.), (5., 2.), (0.1, 0.)] {
            for (up, op) in [(1., BooleanOp::Union), (-1., BooleanOp::Subtract)] {
                // a seat with a flat end is opened along its line, a sliver removed and recorded
                if cut > 0. && up < 0. {
                    continue;
                }
                let axis = Vec3::new(1., 0., up);
                let tip = Point3::new(-3., 0., 0.);
                let along = axis.normalized().unwrap().as_vec();
                let frame = Frame::new(tip + along * cut, axis, Vec3::new(1., 1., -up)).unwrap();
                let tool = cone(&frame, [mm(cut), mm(r)], mm(r - cut), cx)
                    .unwrap()
                    .body;
                let b = boolean(&cube, &tool, op, cx).unwrap().body;
                let case = format!("{mode:?} {r} {cut} {op:?}");
                let ruling = b.edges().filter(|e| e.fins().len() == 4).count();
                assert_eq!(ruling, 1, "{case}");
                let want = 8000. + up * PI * (r * r * r - cut * cut * cut) / 3.;
                let got = volume(&b);
                assert!((got - want).abs() < 1e-8, "{case}: {got} vs {want}");
                let r = scx_check::check(&b, cx, Scope::Full).unwrap();
                assert!(r.is_clean() && !r.ran_short(), "{case}: {r:?}");
                if mode == Proofs::Prove {
                    assert!(r.is_proved(), "{case}: {r:?}");
                }
            }
        }
    }
}
