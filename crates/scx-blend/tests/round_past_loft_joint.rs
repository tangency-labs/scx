// Written for solidcorex. Apache-2.0.
//! A bar of two lofts end to end, its cross-section slightly tapered up to the joint and more
//! steeply past it. The round of the long edge that ends at the joint runs on past it, cut by the
//! two walls beyond, up to where the next long edge pierces it.
//!
//! Truth: the walls are ruled, straight across at every `x`, so the bar's volume is the
//! prismatoid's. What the round takes is the part of each section outside the ball that touches
//! both walls (carried on past the joint), by quadrature, converged to 1e-6.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_planar::Segment;

use crate::sc::{edges_at, frame, p2, round, vol, with_cx};

/// The loft between the sections `(x, corners)`, each corner a `(y, z)`.
fn lofted(ends: [(f64, [[f64; 2]; 4]); 2]) -> Brep {
    let sections = ends.map(|(x, q)| {
        let sides = q
            .iter()
            .zip(q.iter().cycle().skip(1))
            .map(|(a, b)| Segment::line(p2(a[0], a[1]), p2(b[0], b[1])))
            .collect();
        Section::new(
            frame([x, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            sides,
        )
    });
    with_cx(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx))
        .unwrap()
        .body
}

/// The round of 1.5 on the first loft's long edge, the second loft `long` and ending at the section
/// `y` by `z`: one clean solid. The round takes `taken` and is `tube` long up to the next edge or
/// the bar's end.
fn rounded(long: f64, [y, z]: [f64; 2], taken: f64, tube: f64) {
    let first = [[0.0, 0.0], [10.5, 0.0], [10.2, 8.16], [0.0, 8.6]];
    let joint = [[0.0, 0.0], [10.0, 0.0], [10.0, 8.0], [0.0, 8.0]];
    let last = [[0.0, 0.0], [y, 0.0], [y, z], [0.0, z]];
    let parts = [
        lofted([(0.0, first), (20.0, joint)]),
        lofted([(20.0, joint), (20.0 + long, last)]),
    ];
    let bar = with_cx(|cx| boolean(&parts[0], &parts[1], BooleanOp::Union, cx))
        .unwrap()
        .body;
    // the prismatoid's volume: 1/6 of each length by the ends' and four times the middle's area
    let whole = 20.0 / 6.0 * (86.7 + 80.0 + 4.0 * 83.325)
        + long / 6.0 * (80.0 + y * z + (10.0 + y) * (8.0 + z));
    assert!((vol(&bar) - whole).abs() < 1e-8, "{}", vol(&bar));

    let edge = edges_at(&bar, &[[10.0, 10.1, 8.08]]);
    let done = round(&bar, &edge, 1.5).unwrap_or_else(|e| panic!("{e}"));
    let report = with_cx(|cx| scx_check::check(&done, cx, Scope::Full)).unwrap();
    assert!(
        report.class == Class::Solid && report.is_clean() && report.undecided.is_empty(),
        "{report:?}"
    );
    // the round's net, no larger than a quarter tube of that length, lies within half the
    // resolution of the ball's
    let off = tube * core::f64::consts::FRAC_PI_2 * 1.5 * 5e-6;
    let got = whole - vol(&done);
    assert!((got - taken).abs() <= off, "{got}");
}

/// The next long edge meets the round about 2 of its radii past the joint.
#[test]
fn a_round_that_ends_at_a_slight_bend_runs_on_to_the_next_edge() {
    rounded(12.0, [7.0, 5.6], 9.104_288, 22.1);
}

/// A gentler bend: the next long edge meets the round about 5 of its radii past the joint, farther
/// than a round's end is searched for.
#[test]
fn a_round_that_ends_at_a_gentle_bend_runs_on_as_far_as_the_next_edge() {
    rounded(40.0, [7.0, 5.6], 9.977_579, 28.0);
}

/// The bar with the gentle bend cut off 4 past the joint, before the next long edge meets the
/// round: the round runs out through the bar's end.
#[test]
fn a_round_past_a_gentle_bend_runs_out_through_a_nearer_end() {
    rounded(4.0, [9.7, 7.76], 9.844_463, 24.0);
}
