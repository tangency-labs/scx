// Written for solidcorex. Apache-2.0.
//! The turn whose regions run on past the vertex takes a cylinder's wall by its tangent plane along the
//! edge only where the two part by less than the resolution over the whole part
//! ([`super::super::runs_on_at_turn`], row PF12247).

use scx_surface::Cylinder;

use super::*;

/// A post with a slot out of its side, standing on a bar `bar` long, and its wall's axis leant by
/// `lean`: whether the turn of an upright and the top edge beside it is one that runs on.
fn runs_on(bar: f64, lean: f64) -> bool {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mm = Length::from_mm;
    let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::Y).unwrap();
    let post = scx_make::cylinder(&at(0.0, 0.0, 0.0), mm(10.0), mm(20.0), cx)
        .unwrap()
        .body;
    // the frame's x is along y: 40 long past the wall, 6 wide
    let slot = scx_make::block(&at(40.0, -3.0, 14.0), [6.0, 40.0, 9.0].map(mm), cx)
        .unwrap()
        .body;
    let part = boolean(&post, &slot, BooleanOp::Subtract, cx).unwrap().body;
    let bar = scx_make::block(&at(20.0, -20.0, -5.0), [bar, 40.0, 5.0].map(mm), cx)
        .unwrap()
        .body;
    let part = boolean(&part, &bar, BooleanOp::Union, cx).unwrap().body;
    let mid = |e: &scx_brep::Edge<'_>| e.middle().unwrap();
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
    let upright = part
        .edges()
        .find(|e| near(mid(e).z, 17.0) && near(mid(e).y, 3.0) && mid(e).x > 1.0)
        .unwrap();
    let top = part
        .edges()
        .find(|e| near(mid(e).z, 20.0) && near(mid(e).y, 3.0) && mid(e).x > 1.0)
        .unwrap();
    let v = upright.ends().into_iter().find(|v| top.ends().contains(v));
    let (on, v) = ([upright.id(), top.id()], v.unwrap());
    let wall = upright
        .fins()
        .map(|f| f.face)
        .find(|f| matches!(part.face(*f).unwrap().surface(), Surface::Cylinder(_)))
        .unwrap();
    let mut draft = part.edit();
    draft
        .edit_face(wall, |f| {
            let Surface::Cylinder(c) = &f.surface else {
                panic!("the post's wall is a cylinder")
            };
            let (o, x) = (c.frame().origin(), c.frame().x().as_vec());
            let z = c.frame().z().as_vec() + Vec3::new(0.0, lean, 0.0);
            let leant = Frame::new(o, z, x).unwrap();
            f.surface = Surface::Cylinder(Cylinder::new(leant, c.radius(), c.sense()).unwrap());
        })
        .unwrap();
    let (part, _) = draft.finish(&doc).unwrap();
    runs_on_at_turn(&part, &on, v, &mut Budget::unlimited()).unwrap()
}

/// A lean of 5e-10 is 2e-8 mm over a post of 40 mm and 5e-5 mm over a part of 100 m, five times the
/// resolution.
#[test]
fn a_leaning_wall_is_taken_by_its_plane_only_within_the_resolution() {
    assert!(runs_on(40.0, 0.0));
    assert!(runs_on(40.0, 5e-10));
    assert!(runs_on(1e5, 0.0));
    assert!(!runs_on(1e5, 5e-10));
}
