// Written for solidcorex. Apache-2.0.
//! The volume of a chamfered notch does not depend on where it stands. A block notched along a
//! leaning wall, the notch's bottom edge rounded, then the short arc where the round meets the
//! wall chamfered: the chamfer's rail on the round is a spline running into the round's seam,
//! and away from the world's origin its angle there rounded to either side of the seam from one
//! sample to the next, so the integral gave up.

#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::BooleanOp;
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// A block 20 a side at `home`, notched from `(12, 12)` by a wall leaning by `lean`, the
/// notch's bottom edge rounded by `r` and the round's end arc chamfered by `d`.
fn notch(home: Point3, lean: f64, r: f64, d: f64) -> Brep {
    notch_on(&Frame::new(home, Vec3::X, Vec3::Y).unwrap(), lean, r, d).1
}

/// [`notch`] on `axes`, before its arc is chamfered and after.
fn notch_on(axes: &Frame, lean: f64, r: f64, d: f64) -> (Brep, Brep) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let mm = Length::from_mm;
    let p = |x, y, z| axes.to_world(Point3::new(x, y, z));
    let v = |x, y, z| axes.dir_to_world(Vec3::new(x, y, z));
    let block = made::block(axes, [mm(20.0); 3], &doc).unwrap().body;
    let wall = Frame::new(p(12.0, 12.0, -2.0), v(-lean, 0.0, 1.0), v(1.0, 0.0, lean)).unwrap();
    let tool = made::block(&wall, [mm(25.0); 3], &doc).unwrap().body;
    let cut = scx_boolean::boolean(&block, &tool, BooleanOp::Subtract, cx).unwrap();
    let ask = |edge, size, section| BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    let middle = p(16.0, 12.0, 0.0);
    let bottom = cut.body.edges().find(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if (curve.point(interval.mid()) - middle).length() < 0.2)
    });
    let round = ask(bottom.unwrap().id(), Size::Radius(mm(r)), Section::Circle);
    let rounded = blend(&cut.body, &[round], cx).unwrap().done.body;
    let corner = p(12.0, 12.0, 0.0);
    let arc = rounded.edges().find(|e| {
        let near = |q: Point3| (q - corner).length() < 2.5 * r + lean.abs();
        near(e.start().point()) && near(e.end().point())
    });
    let bevel = Size::Chamfer(Chamfer::Equal(mm(d)));
    let chamfer = ask(arc.unwrap().id(), bevel, Section::Chord);
    let chamfered = blend(&rounded, &[chamfer], cx).unwrap().done.body;
    (rounded, chamfered)
}

#[test]
fn a_chamfered_notch_measures_wherever_it_stands() {
    for (home, lean, r, d) in [
        (Point3::new(100.0, -200.0, 50.0), -0.06, 0.15, 0.075),
        (Point3::new(1234.567, -987.654, 333.333), -0.06, 0.4, 0.2),
        (
            Point3::new(-262_144.0, 131_072.0, 65_536.0),
            0.06,
            0.05,
            0.025,
        ),
    ] {
        let (near, far) = (notch(Point3::ORIGIN, lean, r, d), notch(home, lean, r, d));
        for accuracy in [1e-8, 1e-10, 1e-12] {
            let measured = |b: &Brep| {
                let accuracy = RelAccuracy::new(accuracy).unwrap();
                let budget = &mut Budget::new(20_000_000);
                volume(b, accuracy, &mut Scratch::new(), budget, &Stop::new()).unwrap()
            };
            let (here, there) = (measured(&near), measured(&far));
            // each is built from its own rounded coordinates: a unit in the last place of the
            // farthest, over the 2,400 mm^2 of its faces, a few times over
            let built = 8.0 * 2400.0 * f64::EPSILON * 262_144.0;
            let miss = (here.value - there.value).abs();
            assert!(
                miss <= here.error + there.error + built,
                "{home:?} at {accuracy:e}: {here:?} and {there:?}"
            );
            assert!(there.error <= 1e-10 * there.value, "{home:?}: {there:?}");
        }
    }
}

/// These notches' chamfers stand on their short arc's own turn: the foot's rail runs on past the
/// arc's end to the notch's wall, and a run let on for the body's length instead of the turn
/// the arc leaves open met it two turns on. Both leans carry the arc over one side of the
/// round's seam or the other, near the world's origin and far from it, on turned axes too.
#[test]
fn a_notch_s_chamfer_stays_on_its_arc_s_turn() {
    // the fill between the wall, the round and the chamfer's lines, each `d` from the arc along
    // the wall and along the round in the plane square to it, integrated outside the kernel; the
    // last two refinements agree to the digits given
    for (lean, r, d, fill) in [
        (-0.06, 0.15, 0.075, 7.7363e-4),
        (-0.06, 0.4, 0.2, 1.46704e-2),
        (0.06, 0.4, 0.2, 1.46703e-2),
        (-0.06, 0.05, 0.025, 2.8653e-5),
        (0.06, 0.05, 0.025, 2.8653e-5),
    ] {
        for home in [
            Point3::ORIGIN,
            Point3::new(100.0, -200.0, 50.0),
            Point3::new(-1234.567, 987.654, -333.333),
            Point3::new(-262_144.0, 131_072.0, 65_536.0),
        ] {
            for (x, y) in [(Vec3::X, Vec3::Y), (-Vec3::X, -Vec3::Y), (Vec3::Z, Vec3::X)] {
                let axes = Frame::new(home, x, y).unwrap();
                let (before, after) = notch_on(&axes, lean, r, d);
                assert_eq!(after.faces().count(), before.faces().count() + 1);
                let measured = |b: &Brep| {
                    let accuracy = RelAccuracy::new(1e-12).unwrap();
                    let budget = &mut Budget::new(20_000_000);
                    volume(b, accuracy, &mut Scratch::new(), budget, &Stop::new()).unwrap()
                };
                let (was, is) = (measured(&before), measured(&after));
                // the resolution over the chamfer's face, no larger than d by the square root
                // of 2 wide and a quarter turn of the outer foot's circle long; the digits
                // given; and the two bodies' rounded coordinates over their 2,400 mm^2
                let face = d * core::f64::consts::SQRT_2 * core::f64::consts::FRAC_PI_2 * (r + d);
                let room = Document::default().resolution().zone().mm() * face
                    + 5e-5 * fill
                    + was.error
                    + is.error
                    + 8.0 * 2400.0 * f64::EPSILON * home.to_vec().length();
                let added = is.value - was.value;
                assert!(
                    (added - fill).abs() <= room,
                    "lean {lean} r {r} d {d} at {home:?} on {x:?}: {added} is not {fill} within {room}"
                );
            }
        }
    }
}
