// Written for solidcorex. Apache-2.0.
//! A NURBS wall lying exactly on the other body's cylinder, the two touching only along a
//! curve (row `PF2984`). The body is a radius 1 cylinder cut by the plane `z = 3 + y/2`
//! (`3 pi`); the wall is that top face's prism slid 2 along z, extruded along the face's
//! normal and sheared (the sweep's quadric route before PF2973, `2 pi`): its curved faces are
//! rational nets on the same cylinder, over the band from the ellipse up 2, and they meet the
//! body's wall only along the ellipse. Both written by `scx_record::write_text` from
//! `scx-make`'s `sweep_solid` pieces.
//!
//! Before, the union refused `Unsupported(Nurbs RoundOverlap)`: a net read as the cylinder
//! that cannot be walked, and no lattice point inside both faces. The pair now reads as a
//! touch along edges only (`reading::Touching`): a point of the wall is proved outside the
//! body's wall, and no edge of either face runs inside the other. The pin's union keeps both
//! faces (`face_face_coincidence` finds no split faces with one edge set) and builds the
//! slide 5 pi.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

fn close(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-8 * want, "{what}: {got} vs {want}");
}

/// The union is the slide's 5 pi, either operand first, its faces the five of the two
/// operands' outsides (bottom disc, the body's wall, the wall's two nets, the moved top).
/// The full check finds nothing; it cannot yet decide the body's wall against the nets it
/// continues on one cylinder (the general intersector has no coincident answer: the smooth
/// joint's reading as one cylinder is PF2832's planes' kin, not built), so its only
/// undecided pairs are those, refused by the intersector.
#[test]
fn a_net_on_the_other_bodys_cylinder_touching_along_a_curve_unites() {
    let body = read(include_str!("data/pf2984/body.txt"));
    let wall = read(include_str!("data/pf2984/wall.txt"));
    close(vol(&body), 3.0 * PI, "body");
    close(vol(&wall), 2.0 * PI, "wall");
    for (a, b, what) in [(&body, &wall, "body | wall"), (&wall, &body, "wall | body")] {
        let joined = run(a, b, BooleanOp::Union);
        assert_eq!(joined.faces().count(), 5, "{what}");
        close(vol(&joined), 5.0 * PI, what);
        let found = scx_check::check(
            &joined,
            &mut PlainCx::new().cx(&Document::default()),
            Scope::Full,
        )
        .unwrap();
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        assert!(
            found
                .undecided
                .iter()
                .all(|u| matches!(u, Undecided::SsiRefused { .. })),
            "{what}: {:?}",
            found.undecided
        );
    }
}

/// The cut leaves each operand whole, Full clean: the faces share no region.
#[test]
fn a_net_on_the_other_bodys_cylinder_touching_along_a_curve_cuts_nothing() {
    let body = read(include_str!("data/pf2984/body.txt"));
    let wall = read(include_str!("data/pf2984/wall.txt"));
    for (a, b, want, faces, what) in [
        (&body, &wall, 3.0 * PI, 3, "body - wall"),
        (&wall, &body, 2.0 * PI, 4, "wall - body"),
    ] {
        let cut = run(a, b, BooleanOp::Subtract);
        assert_eq!(cut.faces().count(), faces, "{what}");
        close(vol(&cut), want, what);
        let found = scx_check::check(
            &cut,
            &mut PlainCx::new().cx(&Document::default()),
            Scope::Full,
        )
        .unwrap();
        assert!(
            found.is_clean(),
            "{what}: {:?} {:?}",
            found.list,
            found.undecided
        );
    }
}
