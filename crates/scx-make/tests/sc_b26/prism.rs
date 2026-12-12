// Written for solidcorex. Apache-2.0.
//! SolidCraft's prism-measure tests of PF3018 batch B26
//! (`crates/kernel-solidcore/src/prism_measure.rs`), restated over
//! [`scx_bodyq::prism_section`], which proves a body a uniform prism from its own faces and
//! edges and encloses its section's area and volume:
//!
//! - `a_trimmed_tool_reads_as_the_prism_of_its_current_section`: a 10 x 10 tool cut by a pin
//!   of radius 2 standing through it, joined to a plate at z 1 to 2; the lump under the plate
//!   is a prism from 0 to 1 whose section is the square less the pin's circle, `100 - 4 pi`;
//!   the lump above it steps and is no prism. SolidCraft split the lumps into bodies; here
//!   each lump is the body's part in a slab that holds only it, and the body of both is no
//!   prism (a second lump);
//! - `rotated_current_boolean_prism_step_and_wrong_surface_incidence`, its wrong-surface half
//!   (the STEP half is scx-step's `sc_b26_step.rs`): the drilled plate with its wall taken for
//!   one of radius 5 over the same edges is no prism of its section. scx's `finish` already
//!   refuses a wall that is not on its edges, which is the same answer: the body never
//!   exists as a prism.
//! - `actual_drilled_prism_and_step_reopen_are_certified_without_history` is `scx-bodyq`'s
//!   `a_drilled_prism_has_its_section_and_its_volume_enclosed` and scx-step's
//!   `sc_b26_step.rs` for the reopen.

use core::f64::consts::PI;

use scx_bodyq::{Recognition, Why, prism_section};
use scx_boolean::BooleanOp;
use scx_brep::{Brep, Document};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::Segment;
use scx_surface::Surface;

use super::{
    at, boolean_of, cuboid, cut, cyl, frame, near, p2, polygon, prism, region, sound, with_cx,
};

fn section_of(b: &Brep) -> Recognition {
    with_cx(|cx| prism_section(b, &at([0.0; 3]), cx)).unwrap()
}

#[test]
fn a_trimmed_tool_reads_as_the_prism_of_its_current_section() {
    let pin = cyl([25.0, 25.0, 0.0], [0.0, 0.0, 1.0], 2.0, 20.0);
    let stop = cuboid([19.0, 19.0, 1.0], [31.0, 31.0, 2.0]);
    let roof = boolean_of(&pin, &stop, BooleanOp::Union);
    let square = region(
        polygon(&[[20.0, 20.0], [30.0, 20.0], [30.0, 30.0], [20.0, 30.0]]),
        vec![],
    );
    let tool = prism(&square, &at([0.0; 3]), 0.0, 25.0);
    let both = cut(&tool, &roof);
    sound("tool", &both);
    assert_eq!(both.lumps().count(), 2);
    // two lumps are no one prism
    match section_of(&both) {
        Recognition::NotPrism(n) => assert_eq!(n.why, Why::Sides, "{n:?}"),
        Recognition::Prism(s) => panic!("two lumps read as a prism: {s:?}"),
        other => panic!("{other:?}"),
    }
    // the lump under the plate: a prism from 0 to 1 over the square less the pin's circle
    let lower = boolean_of(
        &both,
        &cuboid([0.0, 0.0, -5.0], [50.0, 50.0, 1.5]),
        BooleanOp::Intersect,
    );
    sound("lower lump", &lower);
    assert_eq!(lower.lumps().count(), 1);
    let Recognition::Prism(s) = section_of(&lower) else {
        panic!("the lump under the plate is a prism")
    };
    let c = s.tolerance.mm();
    assert!(
        s.lo.abs() <= c && (s.hi - 1.0).abs() <= c,
        "{} .. {}",
        s.lo,
        s.hi
    );
    assert_eq!(s.holes.len(), 1);
    let want = 100.0 - 4.0 * PI;
    assert!(
        s.area.lo <= want && want <= s.area.hi,
        "{:?} vs {want}",
        s.area
    );
    // the lump above steps: the pin stands up through it to 20, and it is no prism
    let upper = boolean_of(
        &both,
        &cuboid([0.0, 0.0, 1.5], [50.0, 50.0, 40.0]),
        BooleanOp::Intersect,
    );
    sound("upper lump", &upper);
    assert_eq!(upper.lumps().count(), 1);
    assert!(
        matches!(section_of(&upper), Recognition::NotPrism(_)),
        "a stepped lump is no prism"
    );
}

fn drilled(radius: f64) -> Brep {
    let outer = polygon(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]]);
    let hole = vec![Segment::circle(
        p2(10.0, 10.0),
        radius,
        scx_num::frame::Sense::Forward,
    )];
    prism(&region(outer, vec![hole]), &at([0.0; 3]), 0.0, 10.0)
}

/// The drilled plate (radius 6) with its wall put on a cylinder of radius 5 and every edge
/// and cap kept: topology alone would still say prism. The Brep refuses to finish it (the
/// wall is not on its edges), or reads it as no prism of its section.
#[test]
fn rotated_current_boolean_prism_step_and_wrong_surface_incidence() {
    let source = drilled(6.0);
    let narrow = drilled(5.0);
    let wrong = narrow
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .surface()
        .clone();
    let wall = source
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let doc = Document::default();
    let mut d = source.edit();
    d.edit_face(wall, |r| r.surface = wrong).unwrap();
    match d.finish(&doc) {
        Err(_) => {}
        Ok((b, _)) => match section_of(&b) {
            Recognition::NotPrism(_) => {}
            other => panic!("a wall off its edges reads as a prism: {other:?}"),
        },
    }
    let _ = (frame, near);
    let _ = (Point2::ORIGIN, Vec3::X);
}
