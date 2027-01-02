// Written for solidcorex. Apache-2.0.
//! What stands in a hole and touches its wall, where the face round the hole is moved in past its top
//! (row PF8789): it keeps its height, above the hole's floor and past it. A ledge of the hole goes
//! along with the face as before. The volumes are by hand, from the sections' areas.
//!
//! These hold what a saved move does past an end ([`scx_local::PastEnd::AsBefore`]): what a hole holds goes along. By default it stays
//! (Brett's D211 and D212, `stops_at_an_end.rs`).
#![allow(clippy::unwrap_used)]

use std::f64::consts::PI;

use scx_brep::{Brep, Document};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::past_an_end::{block, builds, less, mm, moved, plate, refused, run, split, top, with};

/// The block 40 x 40 x 60 with a hole 16 x 16 from its top down to 40.
fn holed() -> Brep {
    less(
        &block([0.; 3], [40., 40., 60.]),
        &[block([12., 12., 40.], [28., 28., 70.])],
    )
}

/// A bar over the rectangle `x` by `y`, from `z[0]` to `z[1]`.
fn bar(x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> Brep {
    block([x[0], y[0], z[0]], [x[1], y[1], z[1]])
}

/// The top at 60 moved to 45, between the floor at 40 and the ribs' tops, and past the floor to 39
/// and 30. `parts` are what stands on the floor: area and top of each.
fn stand(b: &Brep, parts: &[(f64, f64)]) {
    for (to, hole) in [(45., 256. * 5.), (39., 0.), (30., 0.)] {
        let from = f64::min(to, 40.);
        let ribs: f64 = parts.iter().map(|(a, h)| a * (h - from)).sum();
        moved(b, 60., to - 60., 1600. * to - hole + ribs);
    }
}

fn pin() -> Brep {
    bar([17., 23.], [17., 23.], [40., 50.])
}

/// The rib from the pin to the hole's wall, `h` its top.
fn rib(h: f64) -> Brep {
    bar([23., 28.], [19., 21.], [40., h])
}

fn across() -> Brep {
    with(&holed(), &[bar([12., 28.], [19., 21.], [40., 50.])])
}

#[test]
fn a_rib_from_a_pin_to_the_wall_stays_with_it() {
    let b = with(&holed(), &[pin(), rib(50.)]);
    moved(&b, 60., -5., 1600. * 55. - 256. * 15. + 460.);
    stand(&b, &[(46., 50.)]);
    for low in [45., 47.] {
        stand(
            &with(&holed(), &[pin(), rib(low)]),
            &[(36., 50.), (10., low)],
        );
    }
}

#[test]
fn a_rib_across_the_hole_stays() {
    stand(&across(), &[(32., 50.)]);
    let wide = bar([12., 28.], [15., 25.], [40., 50.]);
    stand(&with(&holed(), &[wide]), &[(160., 50.)]);
}

#[test]
fn ribs_with_a_bend_or_a_branch_stay() {
    let z = [40., 50.];
    let stem = bar([19., 21.], [12., 19.], z);
    let arm = bar([12., 21.], [19., 21.], z);
    stand(&with(&holed(), &[arm.clone(), stem.clone()]), &[(32., 50.)]);
    let short = bar([19., 21.], [15., 19.], z);
    stand(&with(&holed(), &[arm, short]), &[(26., 50.)]);
    let branched = with(&across(), &[stem]);
    stand(&branched, &[(46., 50.)]);
    let crossed = with(&branched, &[bar([19., 21.], [21., 28.], z)]);
    stand(&crossed, &[(60., 50.)]);
}

/// A block on the floor against one wall, or two in a corner, stands. One that fills its wall from
/// neighbour to neighbour is the same shape as a step of the hole, and goes along.
#[test]
fn a_block_on_the_wall_stays_unless_it_fills_it() {
    let z = [40., 50.];
    for y in [[12., 22.], [15., 25.]] {
        let b = with(&holed(), &[bar([12., 18.], y, z)]);
        stand(&b, &[(60., 50.)]);
    }
    for wide in [2., 6.] {
        let b = with(&holed(), &[bar([12., 12. + wide], [12., 28.], z)]);
        moved(&b, 60., -15., 1600. * 45. - (256. - 16. * wide) * 5.);
        moved(&b, 60., -21., 1600. * 39.);
    }
}

/// The hole's wall at x = 12 in two pieces of one plane, cut level at 55, on a slope and twice; a wall at
/// its side cut too; and cut upright.
fn walls_cut(b: &Brep) -> Vec<Brep> {
    let wall = ([12.; 3], Vec3::X);
    let level = |z: f64| ([12., 20., z], Vec3::Z);
    let slope = ([12., 20., 55.], Vec3::new(0., 0.2, 1.));
    let one = split(b, wall, level(55.));
    vec![
        split(&one, wall, level(52.)),
        split(&one, ([12.; 3], Vec3::Y), level(54.)),
        split(b, wall, slope),
        split(b, wall, ([12., 20., 55.], Vec3::Y)),
        one,
    ]
}

/// A wall cut in its own plane is one wall: each body answers as it does uncut.
#[test]
fn a_wall_in_pieces_is_one_wall() {
    let wide = bar([12., 18.], [12., 28.], [40., 50.]);
    let block = with(&holed(), &[wide]);
    let side = ([18.; 3], Vec3::X);
    let own = split(&block, side, ([18., 20., 47.], Vec3::Z));
    let top_cut = split(&block, ([50.; 3], Vec3::Z), ([15., 20., 50.], Vec3::Y));
    let mut blocks = vec![block.clone(), own.clone(), top_cut];
    blocks.extend(walls_cut(&block));
    blocks.extend(walls_cut(&own));
    for b in blocks {
        moved(&b, 60., -15., 71200.);
        moved(&b, 60., -21., 62400.);
    }
    let hung = with(&holed(), &[bar([12., 28.], [19., 21.], [45., 50.])]);
    let own = split(&hung, ([19.; 3], Vec3::Y), ([20., 19., 47.], Vec3::Z));
    let mut bars = vec![hung.clone(), own];
    bars.extend(walls_cut(&hung));
    for b in bars {
        moved(&b, 60., -12., 1600. * 48. - 256. * 8. + 160.);
        moved(&b, 60., -17., 68032.);
        moved(&b, 60., -21., 62400.);
    }
    for b in walls_cut(&with(&hung, &[bar([12., 14.], [19.5, 20.5], [40., 45.])])) {
        moved(&b, 60., -17., 68202.);
        moved(&b, 60., -21., 62572.);
    }
    for b in walls_cut(&across()) {
        stand(&b, &[(32., 50.)]);
    }
}

/// Ledges, each a floor above the hole's own: the face takes them along, so what stays open at 45
/// is the lower hole alone.
#[test]
fn a_ledge_of_the_hole_goes_along() {
    let ledge = |b: &Brep, open: f64| {
        moved(b, 60., -15., 1600. * 45. - open * 5.);
        moved(b, 60., -21., 1600. * 39.);
    };
    let z = [40., 50.];
    let step = with(&holed(), &[bar([22., 28.], [12., 28.], z)]);
    ledge(&step, 160.);
    ledge(&with(&step, &[bar([20., 22.], [20., 28.], z)]), 144.);
    ledge(&with(&step, &[bar([12., 22.], [22., 28.], z)]), 100.);
    let deep = |x, y| bar(x, y, [40., 55.]);
    ledge(&less(&step, &[deep([24., 26.], [19., 21.])]), 164.);
    // A floor at 50 with holes let into it: one with a slot to the wall, and slots from two walls.
    let high = less(
        &block([0.; 3], [40., 40., 60.]),
        &[block([12., 12., 50.], [28., 28., 70.])],
    );
    let slot = deep([24., 28.], [19., 21.]);
    ledge(
        &less(&high, &[deep([16., 24.], [16., 24.]), slot.clone()]),
        72.,
    );
    ledge(&less(&high, &[deep([12., 16.], [19., 21.]), slot]), 16.);
}

/// A floor with a hole in each corner fills no wall of the hole, and is one shape with thick ribs that
/// cross: it stands.
#[test]
fn a_floor_open_in_its_corners_stands() {
    let high = less(
        &block([0.; 3], [40., 40., 60.]),
        &[block([12., 12., 50.], [28., 28., 70.])],
    );
    let at = |x: f64, y: f64| bar([x, x + 4.], [y, y + 4.], [40., 55.]);
    let b = less(
        &high,
        &[at(12., 12.), at(24., 12.), at(12., 24.), at(24., 24.)],
    );
    let crossed = with(
        &holed(),
        &[
            bar([12., 28.], [16., 24.], [40., 50.]),
            bar([16., 24.], [12., 28.], [40., 50.]),
        ],
    );
    // At 45 as much of each wall is left in its corners as the rib's end turns over, 40 of each.
    for b in [b, crossed] {
        for to in [46., 45., 44., 41.] {
            moved(
                &b,
                60.,
                to - 60.,
                1600. * to - 64. * (to - 40.) + 192. * (50. - to),
            );
        }
        moved(&b, 60., -21., 1600. * 39. + 192. * 11.);
        moved(&b, 60., -30., 1600. * 30. + 192. * 20.);
    }
}

/// A lone pin in the hole of a block with one upright edge rounded by 3, the top moved past the hole's
/// floor: the pin stays on the stock under it. Over a void it would come loose.
#[test]
fn a_pin_beside_a_rounded_edge_stays() {
    let at = Frame::new(Point3::new(3., 3., -10.), Vec3::Z, Vec3::X).unwrap();
    let rod = run(Proofs::Prove, |cx| {
        scx_make::cylinder(&at, mm(3.), mm(80.), cx)
    });
    let edge = less(&block([-5.; 3], [3., 3., 65.]), &[rod.unwrap().body]);
    let b = less(&with(&holed(), &[pin()]), &[edge]);
    let section = 1600. - (9. - 2.25 * PI);
    moved(&b, 60., -15., section * 45. - 256. * 5. + 360.);
    moved(&b, 60., -21., section * 39. + 36. * 11.);
    moved(&b, 60., -30., section * 30. + 36. * 20.);
    // A boss on the face itself stands too.
    let bossed = with(&b, &[block([32., 32., 60.], [36., 36., 65.])]);
    moved(&bossed, 60., -21., section * 39. + 36. * 11. + 16. * 26.);
    let hollow = less(&b, &[block([14., 14., 20.], [26., 26., 30.])]);
    moved(&hollow, 60., -25., section * 35. - 1440. + 36. * 15.);
    refused(&hollow, 60., -35.);
}

/// A bar from wall to wall over the floor, from 45 to 50: it stays while the walls hold some of it, and
/// would be loose from its underside on.
#[test]
fn a_hanging_bar_stays_as_long_as_the_walls_hold_it() {
    let b = with(&holed(), &[bar([12., 28.], [19., 21.], [45., 50.])]);
    for (to, over) in [(48., 160.), (46., 160.), (45., 0.), (43., 0.)] {
        moved(&b, 60., to - 60., 1600. * to - 256. * (to - 40.) + over);
    }
}

/// The bar on legs from the floor: wherever a leg stands under it, it is held. A face that stops in the plane
/// of the bar's underside, 45, is refused (`TopologyChanges`): the bar's ends and the face would share an
/// edge alone, four faces at one edge.
#[test]
fn a_bar_on_a_leg_stays() {
    let hung = with(&holed(), &[bar([12., 28.], [19., 21.], [45., 50.])]);
    let leg = |x, y| bar(x, y, [40., 45.]);
    let thin = [19.5, 20.5];
    let at_end = || leg([12., 14.], thin);
    for (legs, area) in [
        (vec![leg([19., 21.], [19., 21.])], 4.),
        (vec![leg([19., 21.], thin)], 2.),
        (vec![at_end()], 2.),
        (vec![at_end(), leg([26., 28.], thin)], 4.),
        (vec![leg([12., 14.], [19., 20.])], 2.),
    ] {
        let b = with(&hung, &legs);
        for to in [48., 46., 43., 42.] {
            let volume = 1600. * to - 256. * (to - 40.) + 160. + area * 5.;
            moved(&b, 60., to - 60., volume);
        }
        moved(&b, 60., -21., 1600. * 39. + 160. + area * 6.);
    }
    // On a pad, and beside a step of the hole, which comes down with the face.
    let pad = bar([18., 22.], [18., 22.], [40., 42.]);
    let b = with(&hung, &[bar([19., 21.], thin, [42., 45.]), pad]);
    moved(&b, 60., -17., 1600. * 43. - 256. * 3. + 160. + 6. + 32.);
    let step = bar([12., 28.], [12., 16.], [40., 44.]);
    let b = with(&hung, &[leg([19., 21.], thin), step]);
    moved(&b, 60., -12., 1600. * 48. - 256. * 8. + 170. + 64. * 4.);
    moved(&b, 60., -17., 1600. * 43. - 192. * 3. + 170.);
    moved(&b, 60., -21., 1600. * 39. + 172.);
}

/// What hangs on the walls together stands as a whole while they hold it, and goes as a whole from its
/// underside on: a bar with a lower strip beside it, on one side, both, or two going down.
#[test]
fn what_hangs_together_goes_together() {
    let x = [12., 28.];
    let hung = with(&holed(), &[bar(x, [19., 21.], [45., 50.])]);
    let strip = |y: [f64; 2], h: f64| bar(x, y, [45., h]);
    let one = strip([21., 23.], 48.);
    for (strips, volume) in [
        (vec![one.clone()], 96.),
        (vec![one.clone(), strip([17., 19.], 48.)], 192.),
        (vec![one.clone(), strip([23., 25.], 46.5)], 144.),
    ] {
        let b = with(&hung, &strips);
        for to in [49., 48., 47., 45.5] {
            moved(
                &b,
                60.,
                to - 60.,
                1600. * to - 256. * (to - 40.) + 160. + volume,
            );
        }
        for to in [45., 43., 42.] {
            moved(&b, 60., to - 60., 1600. * to - 256. * (to - 40.));
        }
        moved(&b, 60., -21., 1600. * 39.);
    }
    // A leg under the strip holds both.
    let leg = bar([19., 21.], [21.5, 22.5], [40., 45.]);
    let held = with(&hung, &[one, leg]);
    moved(&held, 60., -17., 1600. * 43. - 256. * 3. + 266.);
    // A pin on the bar would be left loose over it: nobody picked it, and it cannot go along.
    let pinned = with(&hung, &[bar([19., 21.], [19.5, 20.5], [50., 55.])]);
    refused(&pinned, 60., -17.);
}

/// A lower step on a rib's side is no ledge of the hole.
#[test]
fn a_step_on_a_ribs_side_stays() {
    let b = with(&across(), &[bar([12., 28.], [21., 23.], [40., 47.])]);
    stand(&b, &[(32., 50.), (32., 47.)]);
}

/// The other way about: a plate raised past the floor of a slot in a boss on it, open to its side.
#[test]
fn a_slot_open_to_a_bosss_side_stays_open() {
    let boss = with(&plate(), &[block([12., 12., 20.], [28., 28., 40.])]);
    for (x, area) in [([20., 30.], 16.), ([10., 30.], 32.)] {
        let b = less(&boss, &[bar(x, [19., 21.], [30., 50.])]);
        moved(&b, 20., 15., 1600. * 35. + 256. * 5. - area * 10.);
        moved(&b, 20., 25., 1600. * 45. - area * 15.);
    }
}

#[test]
fn a_turned_body_keeps_its_rib() {
    let doc = Document::default();
    let turn = Affine::rotation(Point3::new(3., -7., 11.), Vec3::new(1., 2., 3.), 0.7).unwrap();
    for (b, area) in [(with(&holed(), &[pin(), rib(50.)]), 46.), (across(), 32.)] {
        let mut draft = b.edit();
        draft.transform(&turn, &doc).unwrap();
        let turned = draft.finish(&doc).unwrap().0;
        // Turning keeps the faces' ids.
        let f = top(&b, 60.);
        builds(&turned, &[(f, -15.)], 1600. * 45. - 256. * 5. + area * 10.);
        builds(&turned, &[(f, -21.)], 1600. * 39. + area * 11.);
    }
}
