// Written for solidcorex. Apache-2.0.
//! Row `PF9117`: a shell's wall run on past its face to where its offset has turned back on
//! itself. A neck narrows up into a plate, so its front bends tighter the farther it runs on under
//! the plate's own wall: `y = -c(z) x^2` offset by `d` folds first on `x = 0`, where its radius is
//! `1 / (2 c(z))` and the offset moves it square to `z`. The cavity's front ends at `z = 3 + d`, so
//! the first wall that folds is the root of `2 d c(3 + d) = 1`, though the neck's own front, which
//! ends at `z = 3`, allows every wall under 1.25.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::Brep;
use scx_brep::op::Done;
use scx_offset::{Join, OffsetError, Shelled, shell};
use scx_planar::Segment;

use crate::sc_b11::{at, block, mm, p2, sound, union, vol, with_cx};

/// A neck 3 high under a plate: the neck's front is `y = -c(z) x^2`, `c` running straight from
/// `foot` at the neck's foot to `head` under the plate, its sides at `x = -2` and `2`.
fn neck(foot: f64, head: f64) -> Brep {
    let section = |c: f64| {
        let e = -4.0 * c;
        let mut s = vec![
            Segment::line(p2(-2.0, e), p2(-2.0, -14.0)),
            Segment::line(p2(-2.0, -14.0), p2(2.0, -14.0)),
            Segment::line(p2(2.0, -14.0), p2(2.0, e)),
        ];
        s.push(Segment::conic(p2(2.0, e), p2(0.0, -e), p2(-2.0, e), 1.0).unwrap());
        s
    };
    let sections = [(foot, 0.0), (head, 3.0)]
        .map(|(c, z)| scx_make::loft::Section::new(at([0.0, 0.0, z]), section(c)));
    let neck = with_cx(|cx| {
        scx_make::loft::loft(
            &sections,
            &scx_make::loft::Loft::new(scx_make::loft::LoftRules::as_saved()),
            cx,
        )
        .unwrap()
        .body
    });
    let plate = block([-6.0, -17.0, 3.0], [12.0, 21.0, 8.0]);
    union(&neck, &plate)
}

fn shelled(body: &Brep, wall: f64) -> Result<Done<Shelled>, OffsetError> {
    with_cx(|cx| shell(body, &[], mm(-wall), Join::Extend, cx))
}

/// Walls short of the fold build, right to the cavity's volume. The volumes are integrals of the
/// offset of `y = -c(z) x^2` by Gauss's rule over the neck, with the plate's box, made apart from
/// the kernel (the same to 1e-6 on half the cells).
#[test]
fn a_wall_run_on_short_of_its_fold_is_right() {
    for (foot, wall, cavity) in [
        (0.1, 0.9, 1_292.788_732),
        (0.2, 1.0, 1_210.188_950),
        (0.3, 1.1, 1_130.661_850),
    ] {
        let body = neck(foot, 0.4);
        let made = shelled(&body, wall).unwrap().body;
        sound(&format!("foot {foot} wall {wall}"), &made);
        let got = vol(&body) - vol(&made);
        assert!(
            (got - cavity).abs() < 1e-5,
            "foot {foot} wall {wall}: {got}"
        );
    }
}

/// Walls past it, all under the 1.25 the neck itself allows, are refused: the front has no edge
/// with the plate's wall there, which the join meets as a crease it cannot make. The roots are at
/// 1, 1.0619 and 1.1416.
#[test]
fn a_wall_run_on_past_its_fold_is_refused() {
    for (foot, wall) in [(0.1, 1.01), (0.1, 1.2), (0.2, 1.07), (0.3, 1.15)] {
        let made = shelled(&neck(foot, 0.4), wall);
        assert!(
            matches!(made, Err(OffsetError::Local(_))),
            "foot {foot} wall {wall}: {:?}",
            made.err()
        );
    }
}
