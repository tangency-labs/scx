// Written for solidcorex. Apache-2.0.
//! The round or chamfer of an inner corner's edge that ends on two flats, one at each wall's foot
//! (row `PF14242`).
//!
//! An L 12 high, its walls `x` = 0 and `y` = 0 meeting in the upright edge at the origin. The feet of the two
//! walls are cut off by the planes `z = a + s y` and `z = b + t x`. Both planes go on under the fill until
//! they meet, so over the fill's footprint its foot is at the lower of the two, and what the fill adds is the
//! integral of `12 - min(a + s y, b + t x)` over that footprint.
//!
//! Where the feet are chamfered one after the other, by unlike sizes, the flats do not reach their common line
//! beside the corner: a wedge with its corner on the edge, `|a - b|` high and as wide each way, is still open.
//! The planes carried on close it, `|a - b|^3 / 6`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendOptions, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, Undecided, Why};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::relations::{self, Map};

use crate::between_faces::moved;
use crate::sc::b3::{chamfer_ask, edge_at, round_ask};
use crate::sc::{block, common, cut, mm, sound, vol, with_cx};

/// The height of the L.
const HIGH: f64 = 12.0;

/// One flat: its height at the corner's edge, and its slope away from its own wall.
type Flat = [f64; 2];

/// The L with its feet as they were.
fn ell() -> Brep {
    cut(
        &block([-10.0, -10.0, 0.0], [40.0, 40.0, HIGH]),
        &block([0.0, 0.0, -1.0], [31.0, 31.0, 14.0]),
    )
}

/// The L with the foot of the wall `y` = 0 chamfered by `a` and that of `x` = 0 by `b`, in that order, or
/// the other way round where `second_first`.
fn chamfered([a, b]: [f64; 2], second_first: bool) -> Brep {
    let mut feet = [
        (Point3::new(15.0, 0.0, 0.0), a),
        (Point3::new(0.0, 15.0, 0.0), b),
    ];
    if second_first {
        feet.reverse();
    }
    feet.iter().fold(ell(), |body, &(at, d)| {
        let ask = chamfer_ask(vec![edge_at(&body, at)], d);
        blended(&body, ask, Proofs::Sample).unwrap()
    })
}

/// All that stands under the plane `z = h + g[0] x + g[1] y`, as far as the L goes.
fn under(h: f64, g: [f64; 2]) -> Brep {
    let down = Vec3::from(Vec3::new(g[0], g[1], -1.0).normalized().unwrap());
    let along = Vec3::from(Vec3::new(1.0, 0.0, g[0]).normalized().unwrap());
    let corner = Point3::new(0.0, 0.0, h) - (along + down.cross(along)) * 100.0;
    let frame = Frame::new(corner, down, along).unwrap();
    with_cx(|cx| scx_make::block(&frame, [200.0, 200.0, 100.0].map(mm), cx))
        .unwrap()
        .body
}

/// The L with all cut off that stands under both planes: the flats meet beside the corner already.
fn under_both([[a, s], [b, t]]: [Flat; 2]) -> Brep {
    cut(&ell(), &common(&under(a, [0.0, s]), &under(b, [t, 0.0])))
}

fn blended(body: &Brep, ask: scx_blend::BlendAsk, proofs: Proofs) -> Result<Brep, String> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = blend_with(body, &[ask], &BlendOptions::default(), &mut cx);
    Ok(made.map_err(|e| e.to_string())?.done.body)
}

/// How far from the wall `x` = 0 the fill of size `r` goes at `y` from the other.
fn across(r: f64, round: bool, y: f64) -> f64 {
    if round {
        r - (r * r - (r - y) * (r - y)).max(0.0).sqrt()
    } else {
        r - y
    }
}

/// What the fill adds over its footprint, by hand (the module's words).
fn added([[a, s], [b, t]]: [Flat; 2], r: f64, round: bool) -> f64 {
    let n = 20_000;
    let mut sum = 0.0;
    for i in 0..n {
        // y = r u^2, in which the round's side is smooth
        let u = (f64::from(i) + 0.5) / f64::from(n);
        let y = r * u * u;
        let x = across(r, round, y);
        // the lower flat's height is linear on either side of where the two cross
        let meet = ((a + s * y - b) / t).clamp(0.0, x);
        let lower = |x: f64| (a + s * y).min(b + t * x);
        let under = meet * lower(0.5 * meet) + (x - meet) * lower(0.5 * (meet + x));
        sum += (HIGH * x - under) * 2.0 * r * u / f64::from(n);
    }
    sum
}

/// Where the two flats and the fill meet: on the flats' line, by halving from the corner to the far side. Where the
/// line leaves the corner beside the fill, along a wall, its end on that wall.
fn meeting([[a, s], [b, t]]: [Flat; 2], r: f64, round: bool) -> Point3 {
    if (a - b) / t >= r {
        return Point3::new((a - b) / t, 0.0, a);
    }
    if (b - a) / s >= r {
        return Point3::new(0.0, (b - a) / s, b);
    }
    let (mut lo, mut hi) = (0.0_f64, r);
    for _ in 0..80 {
        let y = 0.5 * (lo + hi);
        if (a + s * y - b) / t < across(r, round, y) {
            lo = y;
        } else {
            hi = y;
        }
    }
    Point3::new((a + s * lo - b) / t, lo, a + s * lo)
}

/// Whether the flats' line leaves the corner beside a fill of size `r`, or at its very side.
fn narrow([[a, s], [b, t]]: [Flat; 2], r: f64) -> bool {
    (a - b) / t >= r || (b - a) / s >= r
}

/// A solid in which the full check finds nothing. It may leave open whether the fill's end and the flats' fold cross in
/// the farther flat, though they are as far apart as the fill is narrow: it does so for the same part cut with the
/// flats up to their common line, which no blend filled.
fn nothing_found(what: &str, b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    let open = |u: &Undecided| {
        matches!(
            u,
            Undecided::LoopsCross {
                why: Why::AtAllowance,
                ..
            }
        )
    };
    assert!(
        report.class == Class::Solid && report.list.is_empty() && report.undecided.iter().all(open),
        "{what}: {report:?}"
    );
}

/// The upright of `body`, placed by `map`, blended: `want` in all, a corner at the flats' meeting, and one
/// face more.
fn holds(
    what: &str,
    body: &Brep,
    (flats, want): ([Flat; 2], f64),
    (r, round): (f64, bool),
    map: &Map,
    proofs: Proofs,
) -> Option<String> {
    let body = moved(body, &map.affine);
    let what = format!(
        "{what}, {flats:?}, {r} round {round}, {}, {proofs:?}",
        map.name
    );
    let edge = edge_at(&body, map.affine.apply(Point3::new(0.0, 0.0, 6.5)));
    let ask = if round {
        round_ask(vec![edge], r)
    } else {
        chamfer_ask(vec![edge], r)
    };
    let made = match blended(&body, ask, proofs) {
        Ok(made) => made,
        Err(e) => return Some(format!("{what}: {e}")),
    };
    if narrow(flats, r) {
        nothing_found(&what, &made);
    } else {
        sound(&what, &made);
    }
    let off = vol(&made) - want;
    if off.abs() > 1e-5 {
        return Some(format!("{what}: {off:e} off"));
    }
    let at = map.affine.apply(meeting(flats, r, round));
    if !made.vertices().any(|v| (v.point() - at).length() < 1e-6) {
        return Some(format!("{what}: no corner at {at:?}"));
    }
    (made.faces().count() != body.faces().count() + 1).then(|| format!("{what}: a face too many"))
}

/// Chamfers of unlike size at the feet, either made first: the round and the chamfer of the upright end on
/// both, the wedge beside the corner closed, on planes and on nets, sampled and proved, and placed anyhow.
#[test]
fn a_fill_at_an_inner_corner_ends_on_both_foot_chamfers() {
    let mut wrong = Vec::new();
    for [a, b] in [[1.0, 0.8], [0.8, 1.0], [2.0, 1.0], [1.0, 0.3], [1.0, 1.0]] {
        let flats = [[a, 1.0], [b, 1.0]];
        for second_first in [false, true] {
            let planes = chamfered([a, b], second_first);
            let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
            let gap: f64 = a - b;
            for round in [true, false] {
                let want = vol(&planes) + added(flats, 3.0, round) + (gap * gap * gap).abs() / 6.0;
                for (on, body, map, proofs) in [
                    ("planes", &planes, Map::IDENTITY, Proofs::Sample),
                    ("planes", &planes, Map::IDENTITY, Proofs::Prove),
                    ("planes", &planes, relations::turned(), Proofs::Sample),
                    ("planes", &planes, relations::mirrored(), Proofs::Prove),
                    ("nets", &nets, Map::IDENTITY, Proofs::Sample),
                ] {
                    let what = format!("{on}, second first {second_first}");
                    let case = (flats, want);
                    wrong.extend(holds(&what, body, case, (3.0, round), &map, proofs));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A fill so narrow that the flats' common line passes beside it, or meets its very side: all of it ends on the
/// lower flat, and the other wall runs on down to that flat beside it. Chamfers made in either order, on planes and on
/// nets, sampled and proved, and placed anyhow.
#[test]
fn a_narrow_fill_ends_on_the_lower_of_two_foot_chamfers() {
    let mut wrong = Vec::new();
    for [a, b, r] in [
        [2.0, 1.0, 0.5],
        [1.0, 2.0, 0.5],
        [1.0, 0.8, 0.1],
        [5.0, 1.0, 3.0],
        [2.0, 1.0, 1.0],
        [0.3, 1.0, 0.7],
    ] {
        let flats = [[a, 1.0], [b, 1.0]];
        for second_first in [false, true] {
            let planes = chamfered([a, b], second_first);
            let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
            for round in [true, false] {
                let gap: f64 = a - b;
                let want = vol(&planes) + added(flats, r, round) + (gap * gap * gap).abs() / 6.0;
                for (on, body, map, proofs) in [
                    ("planes", &planes, Map::IDENTITY, Proofs::Sample),
                    ("planes", &planes, Map::IDENTITY, Proofs::Prove),
                    ("planes", &planes, relations::turned(), Proofs::Prove),
                    ("planes", &planes, relations::mirrored(), Proofs::Sample),
                    ("nets", &nets, Map::IDENTITY, Proofs::Sample),
                ] {
                    let what = format!("{on}, second first {second_first}");
                    wrong.extend(holds(&what, body, (flats, want), (r, round), &map, proofs));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Flats that rise from their walls at any slope, steep and shallow, cut so that they meet beside the corner already.
#[test]
fn a_fill_at_an_inner_corner_ends_on_both_of_two_flats_of_any_slope() {
    let mut wrong = Vec::new();
    for flats in [
        [[1.0, 1.0], [0.8, 1.0]],
        [[0.8, 1.0], [1.0, 1.0]],
        [[1.0, 2.0], [0.5, 1.5]],
        [[2.0, 0.4], [1.5, 0.7]],
        [[1.0, 0.1], [0.9, 0.2]],
        [[1.0, 5.0], [0.8, 5.0]],
        [[1.0, 3.0], [0.5, 3.0]],
    ] {
        let planes = under_both(flats);
        let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
        for round in [true, false] {
            let want = vol(&planes) + added(flats, 3.0, round);
            for (on, body, proofs) in [
                ("planes", &planes, Proofs::Sample),
                ("planes", &planes, Proofs::Prove),
                ("nets", &nets, Proofs::Sample),
            ] {
                let (case, size) = ((flats, want), (3.0, round));
                wrong.extend(holds(on, body, case, size, &Map::IDENTITY, proofs));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// An opening through the wall `x` = 0 between the two flats' heights there, 0.4 square, is the same cut before
/// the round or after it: 1.6 less than half of it in the wall's 10, and what it takes of the round.
#[test]
fn an_opening_beside_the_flats_is_the_same_before_the_round_and_after() {
    let mut wrong = Vec::new();
    let opening = block([-11.0, 1.5, 1.3], [12.0, 0.4, 0.4]);
    for [a, b] in [[1.0, 0.8], [0.8, 1.0]] {
        let part = chamfered([a, b], false);
        let round = |body: &Brep| {
            let edge = edge_at(body, Point3::new(0.0, 0.0, 6.5));
            blended(body, round_ask(vec![edge], 3.0), Proofs::Sample)
        };
        let after = cut(&round(&part).unwrap(), &opening);
        match round(&cut(&part, &opening)) {
            Ok(before) => {
                sound("the opening first", &before);
                let off = vol(&before) - vol(&after);
                if off.abs() > 1e-6 {
                    wrong.push(format!("{a} {b}: {off:e} off"));
                }
            }
            Err(e) => wrong.push(format!("{a} {b}: {e}")),
        }
        if [a, b] == [1.0, 0.8] && (vol(&after) - 8_394.452_239).abs() > 1e-5 {
            wrong.push(format!("{a} {b}: {} after", vol(&after)));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// One foot alone is chamfered: the other wall's foot is the L's own floor, square to the edge. Its plane never
/// meets the flat under the round, which ends on the flat alone, as it did.
#[test]
fn a_round_beside_one_foot_chamfer_ends_on_it_alone() {
    let ask = |b: &Brep, at: Point3, d: f64| chamfer_ask(vec![edge_at(b, at)], d);
    let body = ell();
    let body = blended(
        &body,
        ask(&body, Point3::new(15.0, 0.0, 0.0), 1.0),
        Proofs::Sample,
    )
    .unwrap();
    let round = round_ask(vec![edge_at(&body, Point3::new(0.0, 0.0, 6.5))], 3.0);
    let made = blended(&body, round, Proofs::Sample).unwrap();
    sound("one foot", &made);
    assert!((vol(&made) - 8_404.951_332).abs() < 1e-5, "{}", vol(&made));
}
