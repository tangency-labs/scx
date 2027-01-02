// Written for solidcorex. Apache-2.0.
//! What goes along with a moved flat face, and what stands, on bodies with rounds (rows PF8500 and PF8810);
//! a pin that would come loose (row PF8788); a face raised level with a bored boss (row PF8790). The volumes
//! are by hand, from the sections' areas.
//!
//! These hold what a saved move does past an end ([`scx_local::PastEnd::AsBefore`]): what a hole holds goes along. By default it stays
//! (Brett's D211 and D212, `stops_at_an_end.rs`).
#![allow(clippy::unwrap_used)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::{Circle, Curve};

use scx_num::cert::Proofs;
use scx_num::fmath::{acos, asin};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use crate::past_an_end::{block, less, mm, moved, plate, refused, run, split, with};

/// An upright rod about (`x`, `y`) from `z[0]` to `z[1]`.
fn rod([x, y]: [f64; 2], r: f64, z: [f64; 2]) -> Brep {
    let at = Frame::new(Point3::new(x, y, z[0]), Vec3::Z, Vec3::X).unwrap();
    run(Proofs::Prove, |cx| {
        scx_make::cylinder(&at, mm(r), mm(z[1] - z[0]), cx)
    })
    .unwrap()
    .body
}

fn meet(a: &Brep, b: &Brep) -> Brep {
    run(Proofs::Prove, |cx| boolean(a, b, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// The block 40 x 40 x 60.
fn tall() -> Brep {
    block([0.; 3], [40., 40., 60.])
}

/// The block with a round hole of radius 8 down to 40.
fn holed() -> Brep {
    less(&tall(), &[rod([20.; 2], 8., [40., 70.])])
}

/// The block with a hole 16 x 16 down to 40.
fn pocket() -> Brep {
    less(&tall(), &[block([12., 12., 40.], [28., 28., 70.])])
}

/// The segment of the rod of radius 8 past the chord `at` from its axis, from `z[0]` to `z[1]`, and its area.
fn segment(at: f64, z: [f64; 2]) -> (Brep, f64) {
    let side = block([20. + at, 0., 0.], [40., 40., 70.]);
    let area = 64. * acos(at / 8.) - at * (64. - at * at).sqrt();
    (meet(&rod([20.; 2], 8., z), &side), area)
}

/// The top at 60 of `b` moved down to each of the heights: `section` is the block's, `hole` the hole's down
/// to 40, and `parts` stand on 40, each an area and a top.
fn stand(b: &Brep, (section, hole): (f64, f64), parts: &[(f64, f64)]) {
    for to in [55., 50., 45., 39., 30.] {
        let from = f64::min(to, 40.);
        let up: f64 = parts.iter().map(|(a, h)| a * (h - from)).sum();
        moved(b, 60., to - 60., section * to - hole * (to - from) + up);
    }
}

/// solidcore 0.68 gives 71387.7687 for the first of these at 45, and refuses past the floor.
#[test]
fn a_segment_behind_a_chord_stands_in_a_round_hole() {
    for at in [4., 0., -2.] {
        let (part, area) = segment(at, [40., 50.]);
        stand(&with(&holed(), &[part]), (1600., 64. * PI), &[(area, 50.)]);
    }
}

#[test]
fn a_pin_and_a_rib_stand_in_a_round_hole() {
    let hole = (1600., 64. * PI);
    let pin = rod([20.; 2], 3., [40., 50.]);
    stand(&with(&holed(), &[pin]), hole, &[(9. * PI, 50.)]);
    let within = |b: Brep| meet(&b, &rod([20.; 2], 8., [30., 70.]));
    let rib = within(block([5., 19., 40.], [35., 21., 50.]));
    let area = 2. * (63_f64.sqrt() + 64. * asin(0.125));
    stand(&with(&holed(), &[rib]), hole, &[(area, 50.)]);
    // On the walls alone it stays until they let it go.
    let bar = within(block([5., 19., 45.], [35., 21., 50.]));
    let hung = with(&holed(), &[bar]);
    for (to, over) in [(48., 5. * area), (45., 0.), (43., 0.), (39., 0.)] {
        let left = f64::max(to - 40., 0.);
        moved(&hung, 60., to - 60., 1600. * to - 64. * PI * left + over);
    }
}

/// A counterbore's shoulder runs the whole way round, and goes along; a boss on it stands, and so does a
/// pin on the floor under it.
#[test]
fn a_shoulder_goes_along_and_what_is_on_it_stands() {
    let bores = [rod([20.; 2], 8., [50., 70.]), rod([20.; 2], 4., [40., 70.])];
    let b = with(
        &less(&tall(), &bores),
        &[
            rod([20.; 2], 1., [40., 55.]),
            rod([26., 20.], 1., [50., 58.]),
        ],
    );
    moved(&b, 60., -15., 72000. - 80. * PI + PI * (15. + 13.));
    moved(&b, 60., -30., 48000. + PI * (25. + 28.));
}

/// The shoulder goes along where a segment stands in the hole under it.
#[test]
fn a_segment_stands_under_a_shoulder() {
    let b = less(
        &tall(),
        &[rod([20.; 2], 8., [50., 70.]), rod([20.; 2], 4., [40., 70.])],
    );
    let side = block([21., 0., 0.], [40., 40., 70.]);
    let part = meet(&rod([20.; 2], 4., [40., 46.]), &side);
    let area = 16. * acos(0.25) - 15_f64.sqrt();
    let b = with(&b, &[part]);
    moved(&b, 60., -11., 1600. * 49. - 144. * PI + 6. * area);
    moved(&b, 60., -17., 1600. * 43. - 48. * PI + 6. * area);
    moved(&b, 60., -30., 48000. + 16. * area);
}

/// A chamber wider than the hole over it, with a pin whose head is wider than that hole too.
#[test]
fn a_headed_pin_stands_in_a_chamber() {
    let spaces = [rod([20.; 2], 8., [30., 45.]), rod([20.; 2], 3., [40., 70.])];
    let pin = [rod([20.; 2], 1., [30., 38.]), rod([20.; 2], 5., [35., 38.])];
    let b = with(&less(&tall(), &spaces), &pin);
    let head = 72. * PI;
    moved(&b, 60., -10., 80000. - PI * (45. + 960.) + 8. * PI + head);
    moved(&b, 60., -24., 1600. * 36. - 384. * PI + 8. * PI + head);
    moved(&b, 60., -31., 1600. * 29. + 9. * PI + head);
}

/// Pin and rib in a square hole, the block with a rounded edge or a bore beside it: solidcore 0.68 gives
/// 71093.0863 and 69907.6550 at 45. A step along a whole wall goes along there, a block in a corner stands.
#[test]
fn a_rib_stands_beside_a_rounded_edge_or_a_bore() {
    let edge = less(
        &block([-5.; 3], [3., 3., 65.]),
        &[rod([3.; 2], 3., [-10., 70.])],
    );
    let bore = rod([34.; 2], 3., [-1., 70.]);
    let parts = |b: &Brep| {
        [
            (
                less(b, core::slice::from_ref(&edge)),
                1600. - (9. - 2.25 * PI),
            ),
            (less(b, core::slice::from_ref(&bore)), 1600. - 9. * PI),
        ]
    };
    let pin = block([17., 17., 40.], [23., 23., 50.]);
    let rib = block([23., 19., 40.], [28., 21., 50.]);
    let corner = block([12., 12., 40.], [18., 22., 50.]);
    for (b, section) in parts(&with(&pocket(), &[pin, rib])) {
        stand(&b, (section, 256.), &[(46., 50.)]);
    }
    for (b, section) in parts(&with(&pocket(), &[corner])) {
        stand(&b, (section, 256.), &[(60., 50.)]);
    }
    let step = block([12., 12., 40.], [18., 28., 50.]);
    for (b, section) in parts(&with(&pocket(), &[step])) {
        moved(&b, 60., -15., section * 45. - 160. * 5.);
        moved(&b, 60., -30., section * 30.);
    }
}

/// A void 3 deep under a pin: the pin stands on what the void leaves, and is refused where it is wider than
/// the pin and the top comes to it (row PF8788).
#[test]
fn a_pin_that_would_come_loose_is_refused() {
    let square = with(&pocket(), &[block([17., 17., 40.], [23., 23., 50.])]);
    let round = with(&holed(), &[rod([20.; 2], 3., [40., 50.])]);
    for (b, pin) in [(&square, 36.), (&round, 9. * PI)] {
        let wide = less(b, &[block([15., 15., 33.], [25., 25., 36.])]);
        moved(&wide, 60., -21., 1600. * 39. - 300. + 11. * pin);
        moved(&wide, 60., -23.9, 1600. * 36.1 - 300. + 13.9 * pin);
        refused(&wide, 60., -25.5);
        refused(&wide, 60., -30.);
    }
    let thin = less(&square, &[block([18., 18., 33.], [22., 22., 36.])]);
    moved(&thin, 60., -30., 1600. * 30. + 36. * 20. - 48.);
}

/// A plate raised to the very height of a boss with a hole in it (row PF8790), and beside it.
#[test]
fn a_plate_lands_level_with_a_bored_boss() {
    let square = less(
        &with(&plate(), &[block([12., 12., 20.], [28., 28., 40.])]),
        &[block([17., 17., 30.], [23., 23., 50.])],
    );
    let round = less(
        &with(&plate(), &[rod([20.; 2], 8., [20., 40.])]),
        &[rod([20.; 2], 3., [30., 50.])],
    );
    for (b, hole) in [(&square, 36.), (&round, 9. * PI)] {
        moved(b, 20., 20., 64000. - 10. * hole);
        moved(b, 20., 21., 65600. - 11. * hole);
    }
}

/// `b` with each circle `which` picks, by its place among them, stored the other way: its frame's z and its
/// sense both turned over, so that every parameter gives the point it gave.
fn stored_over(b: &Brep, which: impl Fn(usize) -> bool) -> Brep {
    let round = |e: scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } => Some((e.id(), *c, *interval)),
        _ => None,
    };
    let circles: Vec<_> = b.edges().filter_map(round).collect();
    assert!(!circles.is_empty());
    let mut d = b.edit();
    for (i, (id, c, interval)) in circles.into_iter().enumerate() {
        if !which(i) {
            continue;
        }
        let f = c.frame();
        let over = Frame::new(f.origin(), -f.z().as_vec(), f.x().as_vec()).unwrap();
        let over = Circle::new(over, c.radius(), c.sense().reversed()).unwrap();
        for t in [0.3, 2.5] {
            assert!((over.point(t) - c.point(t)).length() < 1e-12);
        }
        let curve = Curve::Circle(over);
        d.edge_mut(id).unwrap().shape = EdgeShape::Curve { curve, interval };
    }
    d.finish_checking_all(&Document::default()).unwrap().0
}

/// A block on the floor of a square hole, behind an arc that bows into the hole, stands however the arc is
/// stored, in one piece or in two. So does a segment behind a chord in a round hole.
#[test]
fn the_way_an_arc_is_stored_does_not_matter() {
    let slab = block([12., 12., 40.], [28., 28., 50.]);
    let lens = meet(&slab, &rod([10., 20.], 10., [30., 70.]));
    let turn = 2. * asin(0.8);
    let area = 64. + 50. * (turn - scx_num::fmath::sin(turn));
    let bowed = with(&pocket(), &[lens]);
    let halves = split(&bowed, ([20., 20., 50.], Vec3::Z), ([20.; 3], Vec3::Y));
    let (part, segment) = segment(4., [40., 50.]);
    let behind_chord = with(&holed(), &[part]);
    for (b, hole, area) in [
        (&bowed, 256., area),
        (&halves, 256., area),
        (&behind_chord, 64. * PI, segment),
    ] {
        let volume = 72000. - 5. * hole + 10. * area;
        moved(b, 60., -15., volume);
        moved(&stored_over(b, |_| true), 60., -15., volume);
        moved(&stored_over(b, |i| i % 2 == 0), 60., -15., volume);
    }
}
