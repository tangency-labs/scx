// Written for solidcorex. Apache-2.0.
//! A cylinder sheet over one turn shifted a quarter (`[P/4, 5P/4] x [0, 10]`, `face` with
//! `Bound::Box`) and its NURBS twin (`scx_bodyq::nurbs_twin`, PF5973, t2's probe on
//! `381fbcb71f`): the twin took the turn from a start of the periods, `[0, P]`, and left the
//! face's last quarter off its image (`UseEndOffVertex`, 4.497 mm). Each sheet is Full clean,
//! and so is its twin, every face rewritten; the aligned sheet `[0, P]` is the control.
//!
//! And t2's 1220zzKW control: a quarter-turn screw of a circle, whose wall is periodic in `v`
//! (the circle) and has no exact net: its twin keeps the wall (`Kept::Inexact`) and rewrites
//! the caps, where the whole-turn branch had refused the twin (`Image(Procedural(Inexact))`).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::Kept;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, Screw, ScrewAxis, face, screw};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};

fn clean_sheet(body: &Brep, what: &str) {
    let doc = Document::default();
    let found = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Sheet, "{what}");
    assert!(
        found.is_clean(),
        "{what}: {:?} {:?}",
        found.list,
        found.undecided
    );
}

#[test]
fn a_cylinder_sheet_over_a_shifted_turn_has_a_clean_nurbs_twin() {
    let doc = Document::default();
    let c = Cylinder::new(Frame::WORLD, Length::from_mm(8.0), Sense::Forward).unwrap();
    let p = 16.0 * core::f64::consts::PI;
    for at in [0.0, 0.25 * p] {
        let what = format!("[{at}, {at} + P]");
        let uv = Extent2d::from_bounds(at, 0.0, at + p, 10.0).unwrap();
        let made = face(
            &Surface::Cylinder(c),
            &Bound::Box(uv),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        clean_sheet(&made.body, &what);
        let t = scx_bodyq::nurbs_twin(&made.body, &[]).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(t.kept.is_empty(), "{what}: {:?}", t.kept);
        assert_eq!(t.rewritten.len(), made.body.faces().len(), "{what}");
        clean_sheet(&t.body, &format!("{what} twin"));
    }
}

/// t2's control (1220zzKW): `scx_make::screw`, a quarter turn about `+Z` at pitch 4 with no
/// law, the profile's frame at the origin with normal `+Y` and `x` along `+X`, a forward
/// circle centred `(6, 0)` of radius 1. The solid is Full clean; its wall (face 0) is a sweep
/// periodic in `v` with no exact net, so the twin keeps it as `Kept::Inexact` and rewrites
/// the two caps.
#[test]
fn a_quarter_turn_screw_of_a_circle_keeps_its_wall_and_rewrites_its_caps() {
    let doc = Document::default();
    let circle = Segment::circle(Point2::new(6.0, 0.0), 1.0, Sense::Forward);
    let region = Region::new(vec![circle], Vec::new(), doc.resolution()).unwrap();
    let plane = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let axis = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::new(0.0, 0.0, 1.0),
    };
    let motion = Screw {
        pitch: 4.0,
        turns: 0.25,
        law: Vec::new(),
    };
    let made = screw(&region, &plane, axis, &motion, &mut PlainCx::new().cx(&doc)).unwrap();
    let found = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid);
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
    let t = scx_bodyq::nurbs_twin(&made.body, &[]).unwrap_or_else(|e| panic!("twin: {e:?}"));
    let wall = made.body.faces().next().unwrap().id();
    assert!(t.kept.contains(&(wall, Kept::Inexact)), "{:?}", t.kept);
    assert_eq!(t.kept.len(), 1, "{:?}", t.kept);
    assert_eq!(
        t.rewritten.len(),
        made.body.faces().len() - 1,
        "{:?}",
        t.rewritten
    );
}
