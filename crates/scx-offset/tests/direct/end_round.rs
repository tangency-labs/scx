// Written for solidcorex. Apache-2.0.
//! The end of a block whose top is rounded on four sides is raised or lowered far from the
//! origin. The moved end's round changes its radius, so it meets its two neighbours as a
//! smaller cylinder touching a larger one from inside, a rounding off the exact touch.
use super::bar::in_both;
use super::*;
use scx_num::{fmath, frame::Sense};
use scx_surface::{Cylinder, Plane};

const R: f64 = 2.25;

/// PF9643 (#622). The top turns about the far round's line of contact and the end round takes
/// the radius that keeps it tangent to the top and the wall. At this place the crossing of the
/// two rounds was left at its allowance, for the distance it stated was too wide. The volumes
/// are solidcore's, for the turned block rounded in one go.
#[test]
fn a_rounded_top_turns_with_its_end_round_far_from_the_origin() {
    in_both(|cx| {
        let away = Affine::translation(Vec3::new(16384., -5734.4, 18022.4));
        let block = cube(cx);
        let lid = top(&block);
        let edges: Vec<_> = block
            .face(lid)
            .unwrap()
            .uses()
            .map(|u| u.edge().id())
            .collect();
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(R)),
            section: Section::Circle,
        };
        let rounded = scx_blend::blend(&block, &[ask], cx).unwrap().done.body;
        let half = 10. - R;
        let end = rounded
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Cylinder(c)
                    if c.frame().origin().x > half - 0.1 && c.frame().z().as_vec().x.abs() < 0.1)
            })
            .unwrap()
            .id();
        let mut edit = rounded.edit();
        edit.transform(&away, cx.doc).unwrap();
        let placed = edit.finish(cx.doc).unwrap().0;
        for (rise, volume) in [(0.75, 8_069.205_675_5), (-0.75, 7_765.313_886_97)] {
            let long = fmath::hypot(2. * half, rise);
            let (sin, cos) = (rise / long, 2. * half / long);
            let r = R / (1. + sin);
            let high = Point3::new(half, 0., 10. + rise);
            let up = Vec3::new(-sin, 0., cos);
            let turned = Plane::new(Frame::new(high, up, Vec3::Y).unwrap());
            let axis = Point3::new(10. - r, 0., high.z - r * cos);
            let round = Cylinder::new(
                Frame::new(axis, Vec3::Y, Vec3::X).unwrap(),
                mm(r),
                Sense::Forward,
            );
            let to = [
                (lid, Surface::Plane(turned)),
                (end, Surface::Cylinder(round.unwrap())),
            ]
            .map(|(f, s)| (f, s.transformed(&away).unwrap().0));
            let made = direct::replace_faces(&placed, &to, cx).unwrap().body;
            let error = (valid(&made, cx) - volume).abs();
            assert!(error < 1e-6, "{rise}: {error}");
            assert_eq!(made.faces().count(), 10);
        }
    });
}
