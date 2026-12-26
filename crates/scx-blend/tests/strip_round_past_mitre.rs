// Written for solidcorex. Apache-2.0.
//! A round nearly as wide as the strip it runs on, turning from a short arc into a long one: a
//! wall 1.25 thick on arcs of radius 6.5 and 45 that meet 9 degrees off tangent, its two outer top
//! edges rounded.
//!
//! The rails on the top meet in a mitre, inside the strip for every radius below its width. Run on
//! past the mitre the short arc's rail turns away from the long one's and crosses the strip's inner
//! rim. Nothing is built there, so that is no overflow; the round was refused for it
//! (`blend_unrolled`).

#![allow(clippy::unwrap_used)] // test

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::InsertError;
use scx_brep::{Brep, EdgeId};
use scx_num::fmath;

use crate::sc::{arc, cut, cylinder, edges_at, extrude_xy, line, refused, round, sound, vol};

/// The arcs' radii, the angle they turn by where they meet, and each one's sweep from there.
const SMALL: f64 = 6.5;
const LARGE: f64 = 45.0;
const TURN: f64 = 9.0;
/// A turn at which the short arc's rail, run on, does not reach the inner rim beside the long arc.
const SHARPER: f64 = 20.0;
const SWEEP: [f64; 2] = [55.0, 20.0];
/// The wall's thickness and height.
const WIDE: f64 = 1.25;
const TALL: f64 = 7.0;
/// A tongue on the wall's end: how far in from the outer wall it starts, and its length.
const TONGUE: [f64; 2] = [0.35, 0.8];

/// The small arc's centre; the large one's is the origin, and they meet at `(LARGE, 0)`.
fn centre(turn: f64) -> [f64; 2] {
    let turn = turn.to_radians();
    [LARGE - SMALL * fmath::cos(turn), SMALL * fmath::sin(turn)]
}

/// The point `radius` from `c` at `angle`.
fn at(c: [f64; 2], radius: f64, angle: f64) -> [f64; 2] {
    [
        c[0] + radius * fmath::cos(angle),
        c[1] + radius * fmath::sin(angle),
    ]
}

/// The angles, about the small arc's centre and about the large one's, where the two arcs moved
/// in by `inset` meet: a triangle on the centres with the two radii as its sides.
fn meet(turn: f64, inset: f64) -> [f64; 2] {
    let [x, y] = centre(turn);
    let (a, b) = (SMALL - inset, LARGE - inset);
    let apart = fmath::hypot(x, y);
    let along = fmath::atan2(y, x);
    let to = |near: f64, far: f64| {
        fmath::acos((near * near + apart * apart - far * far) / (2.0 * near * apart))
    };
    [along - PI + to(a, b), along - to(b, a)]
}

/// The angles the two arcs end at, away from each other.
fn ends(turn: f64) -> [f64; 2] {
    [-(turn + SWEEP[0]).to_radians(), SWEEP[1].to_radians()]
}

/// The wall, its long arc's end flat or carrying the tongue, and its two outer top edges.
fn wall(turn: f64, tongue: bool) -> (Brep, Vec<EdgeId>) {
    let (c, o) = (centre(turn), [0.0; 2]);
    let ([from, to], [a, b], [ia, ib]) = (ends(turn), meet(turn, 0.0), meet(turn, WIDE));
    let (r, s) = (SMALL - WIDE, LARGE - WIDE);
    let mut outline = vec![arc(c, SMALL, from, a - from), arc(o, LARGE, b, to - b)];
    if tongue {
        let [inset, long] = TONGUE;
        let on = |[x, y]: [f64; 2]| [x - long * fmath::sin(to), y + long * fmath::cos(to)];
        let (near, far) = (at(o, LARGE - inset, to), at(o, s, to));
        outline.extend([
            line(at(o, LARGE, to), near),
            line(near, on(near)),
            line(on(near), on(far)),
            line(on(far), far),
        ]);
    } else {
        outline.push(line(at(o, LARGE, to), at(o, s, to)));
    }
    outline.extend([
        arc(o, s, to, ib - to),
        arc(c, r, ia, from - ia),
        line(at(c, r, from), at(c, SMALL, from)),
    ]);
    let body = extrude_xy(outline, vec![], 0.0, TALL);
    let middle = |c: [f64; 2], radius: f64, angle: f64| {
        let [x, y] = at(c, radius, angle);
        [x, y, TALL]
    };
    let edges = edges_at(
        &body,
        &[
            middle(c, SMALL, 0.5 * (from + a)),
            middle(o, LARGE, 0.5 * (b + to)),
        ],
    );
    (body, edges)
}

/// What the rounds of radius `r` take: at `inset` from the outer walls, `r - √(r² - (r - inset)²)`
/// deep, times the length there of the two arcs moved in up to where they meet.
fn taken(turn: f64, r: f64) -> f64 {
    let [from, to] = ends(turn);
    // the inset is `r (1 - sin φ)`
    let slice = |phi: f64| {
        let inset = r * (1.0 - fmath::sin(phi));
        let [a, b] = meet(turn, inset);
        let length = (SMALL - inset) * (a - from) + (LARGE - inset) * (to - b);
        r * (1.0 - fmath::cos(phi)) * length * r * fmath::cos(phi)
    };
    let n = 400;
    let step = FRAC_PI_2 / f64::from(n);
    let inner: f64 = (1..n)
        .map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * slice(f64::from(k) * step))
        .sum();
    (slice(0.0) + inner + slice(FRAC_PI_2)) * step / 3.0
}

/// The rounds of `r` on the wall build, and take what they should.
fn builds(tongue: bool, r: f64) {
    let (body, edges) = wall(TURN, tongue);
    let done = round(&body, &edges, r).unwrap();
    sound(&format!("{r}"), &done);
    let removed = vol(&body) - vol(&done);
    assert!(
        (removed - taken(TURN, r)).abs() < 1e-6,
        "{r}: {removed} against {}",
        taken(TURN, r)
    );
}

#[test]
fn a_rail_crossing_the_far_rim_past_its_mitre_is_no_overflow() {
    for r in [0.5, 1.1, 1.2] {
        builds(false, r);
    }
}

/// The long arc's rail runs on past the wall's end over the tongue, and the round is planned again
/// to stop at that end: the mitre's rail stays no overflow there.
#[test]
fn it_is_none_where_the_other_round_runs_out_at_its_end() {
    for r in [0.9, 1.2] {
        builds(true, r);
    }
}

/// Wider than the strip both rails leave it before the mitre.
#[test]
fn a_round_wider_than_the_strip_is_refused() {
    let (body, edges) = wall(TURN, false);
    refused(round(&body, &edges, 1.3));
}

/// As wide as the wall, or narrower by less than the resolution, the rounds use the whole top up:
/// their mitre ends at the inner rim's corner and each rail is one with the rim beside it. The top
/// was left there, a face of no width (at the sharper turn before the crossing past the mitre was
/// dropped too).
#[test]
fn rounds_as_wide_as_the_wall_use_its_top_up() {
    for turn in [TURN, SHARPER] {
        let (body, edges) = wall(turn, false);
        let turned: Vec<EdgeId> = edges.iter().rev().copied().collect();
        for r in [WIDE, WIDE - 1e-9, WIDE - 1e-6] {
            for picks in [&edges, &turned] {
                let done = round(&body, picks, r).unwrap();
                sound(&format!("{turn} {r}"), &done);
                assert_eq!(done.faces().count(), body.faces().count() + 1);
                let removed = vol(&body) - vol(&done);
                let want = taken(turn, r);
                assert!(
                    (removed - want).abs() < 1e-6,
                    "{turn} {r}: {removed} against {want}"
                );
            }
        }
    }
}

/// A hole through the long arc's band, past the mitre where the short arc's rail would cross it: the
/// crossing dropped hides nothing, and the round that takes part of the hole is refused for it.
#[test]
fn a_hole_in_the_band_past_the_mitre_is_still_named() {
    let (body, edges) = wall(TURN, false);
    let [x, y] = at([0.0; 2], LARGE - 0.5, meet(TURN, 0.0)[1] + 0.05);
    let holed = cut(&body, &cylinder([x, y, 3.0], [0.0, 0.0, 1.0], 0.2, 10.0));
    let e = refused(round(&holed, &edges, 1.2));
    assert!(matches!(e, InsertError::Consumed { .. }), "{e}");
}
