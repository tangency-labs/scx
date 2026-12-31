// Written for solidcorex. Apache-2.0.
//! A blend of a round edge, a boss's foot or a disc's rim, that goes on over an opening beside it. Round
//! a circle the opening comes nearest between the edge's two ends, so nothing about it may be measured at
//! one of them alone. Each blend is held against the whole edge's, with the opening cut after it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, hypot, sin};
use scx_planar::Region;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, cut, cylinder, frame, mm, polygon, sound, union, vol, with_cx};

const ROUND: bool = true;
const CHAMFER: bool = false;

/// A cone or cylinder about z from `z` on, of the radii `r` and height `h`, its seam `deg` round from x.
fn upright(z: f64, r: [f64; 2], h: f64, deg: f64) -> Brep {
    let a = deg.to_radians();
    let f = frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [cos(a), sin(a), 0.0]);
    let [low, high] = r.map(mm);
    with_cx(|cx| {
        if r[0] == r[1] {
            scx_make::cylinder(&f, low, mm(h), cx).unwrap().body
        } else {
            scx_make::cone(&f, [low, high], mm(h), cx).unwrap().body
        }
    })
}

/// A boss of radius 20 on a disc of radius 40, its foot at z 12, `top` its radius 30 over that.
fn boss(top: f64, deg: f64) -> Brep {
    let disc = upright(0.0, [40.0; 2], 12.0, deg);
    union(&disc, &upright(12.0, [20.0, top], 30.0, deg))
}

/// The outline `points` in x and y, turned `deg` about z, from z `z0` to `z1`; swept `down` or up.
fn prism(points: &[[f64; 2]], deg: f64, [z0, z1]: [f64; 2], down: bool) -> Brep {
    let (s, c) = (sin(deg.to_radians()), cos(deg.to_radians()));
    let turned = points.iter().map(|[x, y]| [x * c - y * s, x * s + y * c]);
    let (f, points, span): (_, Vec<_>, _) = if down {
        let f = frame([0.0; 3], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]);
        (f, turned.map(|[x, y]| [y, x]).collect(), [-z1, -z0])
    } else {
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        (f, turned.collect(), [z0, z1])
    };
    with_cx(|cx| {
        let region = Region::new(polygon(&points), Vec::new(), cx.doc.resolution()).unwrap();
        let span = Span::new(mm(span[0]), mm(span[1]));
        scx_make::extrude(&region, &f, span, cx).unwrap().body
    })
}

/// The edges of `b` on the circle of radius `r` about z at `z`.
fn circle_at(b: &Brep, r: f64, z: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.3, 0.7, 1.0].iter().all(|t| {
                let p = curve.point(interval.evaluate(*t));
                (hypot(p.x, p.y) - r).abs() < 1e-6 && (p.z - z).abs() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn blended(b: &Brep, ask: BlendAsk, proofs: Proofs) -> Result<Blended, InsertError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
}

/// What is wrong with the blends of the circle `at` (its radius and height) of `whole` once `win` is cut
/// in it, in both proof modes: refused, unsound, or not what the whole circle's leaves once it is cut.
fn faults(
    case: &str,
    (whole, win): (&Brep, &Brep),
    [r, z]: [f64; 2],
    asks: &[(bool, f64)],
) -> Vec<String> {
    let body = cut(whole, win);
    let mut out = Vec::new();
    for &(round, size) in asks {
        // the pieces picked in either order
        let ask = |b: &Brep, back: bool| {
            let mut edges = circle_at(b, r, z);
            if back {
                edges.reverse();
            }
            if round {
                round_ask(edges, size)
            } else {
                chamfer_ask(edges, size)
            }
        };
        let first = blended(whole, ask(whole, false), Proofs::Prove).unwrap();
        let truth = vol(&cut(&first.done.body, win));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{case}, round {round} {size} {proofs:?}");
            match blended(&body, ask(&body, proofs == Proofs::Sample), proofs) {
                Err(e) => out.push(format!("{case}: {e:?}")),
                Ok(done) => {
                    sound(&case, &done.done.body);
                    let off = vol(&done.done.body) - truth;
                    if off.abs() > 1e-5 {
                        out.push(format!("{case}: off by {off}"));
                    }
                }
            }
        }
    }
    out
}

const FOOT: [f64; 2] = [20.0, 12.0];
const RIM: [f64; 2] = [20.0, 10.0];

/// A pocket from above through a boss and the disc under it. Its flat far side is nearest to the boss
/// in the middle, and a blend may pass it there and at neither end: wherever the boss's seam lies.
#[test]
fn a_foot_blend_goes_on_past_the_far_side_of_a_pocket() {
    let mut out = Vec::new();
    for (half, past, size) in [(10.0, 1.5, 2.0), (10.0, 0.5, 4.0), (15.0, 1.0, 4.0)] {
        let win = block([10.0, -half, -1.0], [10.0 + past, 2.0 * half, 60.0]);
        for deg in [0.0, 30.0, 180.0] {
            let case = format!("far side {past} past, seam {deg}");
            let asks = [(ROUND, size), (CHAMFER, size)];
            out.extend(faults(&case, (&boss(20.0, deg), &win), FOOT, &asks));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// The far side at a slant, turned with the pocket, between walls that lean, in two flats that come to
/// the boss or go from it, round, and past all of the blend.
#[test]
fn the_far_side_of_a_pocket_is_measured_all_along_it() {
    let square = [[10.0, -10.0], [21.5, -10.0], [21.5, 10.0], [10.0, 10.0]];
    let slant = [[10.0, -10.0], [20.3, -10.0], [22.1, 10.0], [10.0, 10.0]];
    let leaning = [[10.0, -9.0], [21.4, -11.0], [21.4, 8.0], [10.0, 6.0]];
    let to = [
        [10.0, -10.0],
        [23.0, -10.0],
        [21.0, 1.0],
        [23.0, 10.0],
        [10.0, 10.0],
    ];
    let from = [
        [10.0, -10.0],
        [20.5, -10.0],
        [23.0, 0.0],
        [20.5, 10.0],
        [10.0, 10.0],
    ];
    let mut out = Vec::new();
    for (case, points, deg) in [
        ("at a slant", &slant[..], 0.0),
        ("turned", &square[..], 17.0),
        ("turned far", &square[..], 100.0),
        ("walls that lean", &leaning[..], 0.0),
        ("a corner to the boss", &to[..], 0.0),
        ("a corner from it", &from[..], 0.0),
    ] {
        let win = prism(points, deg, [-1.0, 60.0], false);
        let asks = [(ROUND, 2.0), (CHAMFER, 2.0), (CHAMFER, 3.5)];
        out.extend(faults(case, (&boss(20.0, 30.0), &win), FOOT, &asks));
    }
    let bulge = cut(
        &block([10.0, -8.0, -1.0], [14.0, 16.0, 60.0]),
        &cylinder([31.0, 0.0, -2.0], [0.0, 0.0, 1.0], 10.0, 70.0),
    );
    let asks = [(ROUND, 2.0), (CHAMFER, 3.0)];
    out.extend(faults("bulging", (&boss(20.0, 30.0), &bulge), FOOT, &asks));
    let clear = block([10.0, -10.0, -1.0], [12.0, 20.0, 60.0]);
    let asks = [(ROUND, 1.5), (CHAMFER, 1.9)];
    out.extend(faults("clear", (&boss(20.0, 30.0), &clear), FOOT, &asks));
    assert!(out.is_empty(), "{out:#?}");
}

/// The same at a convex edge, a disc's rim, over a slot in its top and a flat cut into its side. And beside
/// a notch with a hollow floor that the blend does not come down to.
#[test]
fn a_rim_blend_goes_on_over_a_slot_and_a_flat() {
    let mut hollow = cylinder([25.0, 0.0, -1.0], [0.0, 0.0, 1.0], 10.0, 12.0);
    for y in [4.0, -24.0] {
        hollow = cut(&hollow, &block([10.0, y, -2.0], [30.0, 20.0, 14.0]));
    }
    let mut out = Vec::new();
    for deg in [0.0, 30.0, 180.0] {
        let disc = upright(0.0, [20.0; 2], 10.0, deg);
        let asks = [(ROUND, 2.0), (CHAMFER, 2.0)];
        for (case, win) in [
            ("slot", block([10.0, -8.0, 8.5], [20.0, 16.0, 5.0])),
            ("flat", block([19.0, -5.0, -1.0], [5.0, 10.0, 20.0])),
            ("hollow", hollow.clone()),
        ] {
            let case = format!("{case}, seam {deg}");
            out.extend(faults(&case, (&disc, &win), RIM, &asks));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A tooth in the far side that comes within 1 of the boss: one opening, whichever way its outline was
/// swept, though the edges about its walls come in another order.
#[test]
fn a_tooth_in_the_far_side_is_the_same_whichever_way_it_was_drawn() {
    let teeth = [
        [15.0, -3.0],
        [23.0, -3.0],
        [23.0, -1.0],
        [21.0, -1.0],
        [21.0, 1.0],
        [23.0, 1.0],
        [23.0, 3.0],
        [15.0, 3.0],
    ];
    let mut out = Vec::new();
    for down in [false, true] {
        let win = prism(&teeth, 0.0, [-1.0, 22.0], down);
        let asks = [(ROUND, 3.1), (CHAMFER, 3.1)];
        let case = format!("down {down}");
        out.extend(faults(&case, (&boss(20.0, 180.0), &win), FOOT, &asks));
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// Far sides that go round with the boss, about its own axis, hollow and in three flats: across the pocket
/// they lie farther out in the middle than at their feet. And a pocket with a corner within the boss.
#[test]
fn a_far_side_that_goes_round_with_the_boss_is_read() {
    let mut out = Vec::new();
    let asks = [(ROUND, 2.0), (CHAMFER, 2.0)];
    for (case, x, r, half) in [("about it", 0.0, 20.5, 13.0), ("hollow", -8.5, 30.0, 10.0)] {
        let mut win = cylinder([x, 0.0, -1.0], [0.0, 0.0, 1.0], r, 61.0);
        for (at, size) in [
            ([-60.0, -60.0, -2.0], [70.0, 120.0, 70.0]),
            ([-60.0, half, -2.0], [120.0, 60.0, 70.0]),
            ([-60.0, -60.0 - half, -2.0], [120.0, 60.0, 70.0]),
        ] {
            win = cut(&win, &block(at, size));
        }
        out.extend(faults(case, (&boss(20.0, 30.0), &win), FOOT, &asks));
    }
    let flats = [
        [10.0, -12.86],
        [16.25, -12.86],
        [20.5, -5.49],
        [20.5, 5.49],
        [16.25, 12.86],
        [10.0, 12.86],
    ];
    let corner = [[5.0, -23.0], [21.5, -23.0], [21.5, 12.0], [5.0, 12.0]];
    for (case, points) in [("three flats", &flats[..]), ("a corner", &corner[..])] {
        for deg in [0.0, 30.0] {
            let win = prism(points, 0.0, [-1.0, 60.0], false);
            let case = format!("{case}, seam {deg}");
            out.extend(faults(&case, (&boss(20.0, deg), &win), FOOT, &asks));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A pocket with a bay in its far side: read along its near side it is filled to the bay's mouth only,
/// read along the far side to its end. The same whichever way the outline was swept.
#[test]
fn a_bay_in_the_far_side_is_filled_with_the_pocket() {
    let bay = [
        [10.0, -10.0],
        [21.0, -10.0],
        [21.0, -5.0],
        [25.0, -5.0],
        [25.0, 5.0],
        [21.0, 5.0],
        [21.0, 10.0],
        [10.0, 10.0],
    ];
    let mut out = Vec::new();
    for down in [false, true] {
        let win = prism(&bay, 0.0, [-1.0, 60.0], down);
        let asks = [(ROUND, 4.0), (CHAMFER, 4.0)];
        let case = format!("down {down}");
        out.extend(faults(&case, (&boss(20.0, 30.0), &win), FOOT, &asks));
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A notch in a disc's rim wider than the blend's rail goes across: that line of the blend turns back
/// before it is over the notch's ends.
#[test]
fn a_rim_blend_goes_on_over_a_notch_wider_than_its_rail() {
    let notch = [[7.0, -15.1], [25.0, -20.25], [25.0, 20.25], [7.0, 15.1]];
    let win = prism(&notch, 0.0, [-1.0, 12.0], false);
    let mut out = Vec::new();
    for deg in [0.0, 30.0, 180.0] {
        let disc = upright(0.0, [20.0; 2], 10.0, deg);
        let asks = [(ROUND, 5.0), (CHAMFER, 5.0)];
        out.extend(faults(&format!("seam {deg}"), (&disc, &win), RIM, &asks));
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A notch in a disc's rim with a round floor that bulges to the rim between its feet, off the notch's
/// middle: it comes to 18.74 of the axis there, past the rail, and stays under it at both feet and at its
/// own top.
#[test]
fn a_rim_blend_goes_on_over_a_round_floor_nearest_between_its_feet() {
    let notch = [
        [4.2, 17.45],
        [6.77, -11.0],
        [14.0, -25.1],
        [25.0, -25.1],
        [25.0, 17.45],
    ];
    let bar = cylinder([3.0, 3.0, -2.0], [0.0, 0.0, 1.0], 14.5, 16.0);
    let win = cut(&prism(&notch, 0.0, [-1.0, 12.0], false), &bar);
    let mut out = Vec::new();
    for deg in [0.0, 30.0] {
        let disc = upright(0.0, [20.0; 2], 10.0, deg);
        let asks = [(ROUND, 2.0), (CHAMFER, 2.0)];
        out.extend(faults(&format!("seam {deg}"), (&disc, &win), RIM, &asks));
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A window flush with the foot whose round ceiling sags to a tenth over it, under a boss and under one
/// with a draft.
#[test]
fn a_ceiling_that_sags_nearly_to_the_foot_is_read_at_its_lowest() {
    let r = (9.0 + 2.9 * 2.9) / 5.8;
    let win = cut(
        &block([0.0, -3.0, 12.0], [50.0, 6.0, 3.0]),
        &cylinder([-1.0, 0.0, 12.1 + r], [1.0, 0.0, 0.0], r, 60.0),
    );
    let mut out = Vec::new();
    for (top, deg) in [(20.0, 180.0), (20.0, 0.0), (17.0, 180.0)] {
        let asks = [(ROUND, 3.1), (CHAMFER, 3.1)];
        let case = format!("radius {top} at the top, seam {deg}");
        out.extend(faults(&case, (&boss(top, deg), &win), FOOT, &asks));
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// The far side of a pocket touches the boss: exactly in the middle of the gap, where neither the touching
/// side is a piece of the foot nor the foot's short piece outside the pocket, and beside it. The blend goes
/// on past it as where the two are a hair apart, and where the boss is held as splines too.
#[test]
fn a_blend_goes_on_past_a_far_side_that_touches_the_boss() {
    let mut out = Vec::new();
    for (half, aside) in [
        (5.0, 0.0),
        (10.0, 0.0),
        (5.0, 4.0),
        (15.0, 0.0),
        (0.05, 0.0),
    ] {
        let win = block([10.0, aside - half, -1.0], [10.0, 2.0 * half, 60.0]);
        for deg in [0.0, 35.1280, 180.0, 270.0] {
            let whole = boss(20.0, deg);
            let case = format!("{half} {aside}, seam {deg}");
            let asks = [(ROUND, 2.0), (CHAMFER, 2.0), (ROUND, 4.0), (CHAMFER, 0.4)];
            out.extend(faults(&case, (&whole, &win), FOOT, &asks));
            let net = scx_testkit::relations::arcs_as_nets(&cut(&whole, &win)).unwrap();
            for (round, size) in [(ROUND, 4.0), (CHAMFER, 2.0)] {
                let ask = |b: &Brep| {
                    let edges = circle_at(b, FOOT[0], FOOT[1]);
                    if round {
                        round_ask(edges, size)
                    } else {
                        chamfer_ask(edges, size)
                    }
                };
                let first = blended(&whole, ask(&whole), Proofs::Prove).unwrap();
                let truth = vol(&cut(&first.done.body, &win));
                match blended(&net, ask(&net), Proofs::Sample) {
                    Ok(done) => {
                        let off = vol(&done.done.body) - truth;
                        if off.abs() > 1e-6 {
                            out.push(format!(
                                "splines {case}, round {round} {size}: off by {off}"
                            ));
                        }
                    }
                    Err(e) => out.push(format!("splines {case}, round {round} {size}: {e:?}")),
                }
            }
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}
