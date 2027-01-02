// Written for solidcorex. Apache-2.0.
//! A round of a plate's top edge that ends at a hollow side turning in at a slight angle. The hollow is less deep
//! than the round is wide, so its edge on the top never reaches the round's rail.
//!
//! **Truth.** Along the edge the round takes `r^2 (1 - pi/4)`. Past the edge's end it runs on to the hollow's crown and
//! takes what the hollow leaves of that section.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::fmath::{asin, atan2};
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{arc, edge_at, extrude_xy, line, mm, p2, round, sound, vol};

/// The rounded edge's length, along `y = 0`, and the plate's height.
const LONG: f64 = 64.0;
const HIGH: f64 = 22.0;
/// How far past the edge's end the hollow's crown lies, and how far its axis lies outside the plate.
const CROWN: f64 = 5.0;
const AXIS: f64 = 14.0;

/// The hollow's radius.
fn hollow() -> f64 {
    (CROWN * CROWN + AXIS * AXIS).sqrt()
}

/// How far in the hollow stands `s` past the edge's end.
fn hollow_in(s: f64) -> f64 {
    let c = s - CROWN;
    (hollow() * hollow() - c * c).sqrt() - AXIS
}

/// The plate that ends in the hollow, carried on level from 2 past its crown.
fn hollow_plate() -> Brep {
    let from = atan2(AXIS, -CROWN);
    let to = FRAC_PI_2 - asin(2.0 / hollow());
    let level = hollow_in(CROWN + 2.0);
    let outline = vec![
        line([0.0, 0.0], [LONG, 0.0]),
        arc([LONG + CROWN, -AXIS], hollow(), from, to - from),
        line([LONG + CROWN + 2.0, level], [84.0, level]),
        line([84.0, level], [84.0, 36.0]),
        line([84.0, 36.0], [0.0, 36.0]),
        line([0.0, 36.0], [0.0, 0.0]),
    ];
    extrude_xy(outline, vec![], 0.0, HIGH)
}

/// The part of the round's section that lies deeper than `d`.
fn deeper(r: f64, d: f64) -> f64 {
    let u = (r - d).max(0.0);
    r * u - 0.5 * (u * (r * r - u * u).sqrt() + r * r * asin(u / r))
}

/// What a round of `r` takes: its section along the edge, and past it, as far as the crown, what the hollow leaves
/// (Simpson's rule).
fn taken(r: f64) -> f64 {
    taken_to(r, CROWN, hollow_in)
}

/// [`taken`] past a side that stands `side` in, as far as `crown`.
fn taken_to(r: f64, crown: f64, side: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    let h = crown / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * deeper(r, side(f64::from(i) * h))
        })
        .sum();
    LONG * r * r * (1.0 - FRAC_PI_4) + sum * h / 3.0
}

/// Wider than the hollow is deep: a line through the rail's first stretch puts a crossing far past the crown.
#[test]
fn a_round_wider_than_a_hollow_end_is_deep_ends_at_its_crown() {
    let sizes = [1.0, 1.2, 1.4, 1.6, 1.8, 1.9, 2.0, 2.1, 2.3, 2.5];
    let plate = hollow_plate();
    let whole = vol(&plate);
    let edge = edge_at(&plate, [0.5 * LONG, 0.0, HIGH]);
    let wrong: Vec<String> = sizes
        .iter()
        .filter_map(|&r| match round(&plate, &[edge], r) {
            Ok(done) => {
                sound(&format!("r {r}"), &done);
                let (got, want) = (whole - vol(&done), taken(r));
                ((got - want).abs() > 1e-6 * want).then(|| format!("r {r}: {got} for {want}"))
            }
            Err(e) => Some(format!("r {r}: {e:?}")),
        })
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The same plate written as splines, whole or its arcs alone, takes the same: the sizes the plate itself was wrong at.
#[test]
fn a_round_past_a_hollow_end_written_as_splines_ends_at_its_crown_too() {
    let plate = hollow_plate();
    let copies = [
        ("all", scx_bodyq::nurbs_twin(&plate, &[]).unwrap().body),
        (
            "arcs",
            scx_testkit::relations::arcs_as_nets(&plate).unwrap(),
        ),
    ];
    for (what, plate) in copies {
        let whole = vol(&plate);
        let edge = edge_at(&plate, [0.5 * LONG, 0.0, HIGH]);
        for r in [1.2, 1.9, 2.1] {
            let done = round(&plate, &[edge], r).unwrap_or_else(|e| panic!("{what} {r}: {e:?}"));
            sound(&format!("{what} {r}"), &done);
            let (got, want) = (whole - vol(&done), taken(r));
            assert!(
                (got - want).abs() <= 1e-6 * want,
                "{what} {r}: {got} for {want}"
            );
        }
    }
}

/// The depths of a wavy side's control points, 13 long from the edge's end on: it turns in at 17 degrees, is 0.813
/// deep at 3.89, 0.253 at 7.92 and 1.224 at 12.02.
const WAVE: [f64; 9] = [0.0, 0.5, 1.0, 1.2, 1.8, -3.3, 2.0, 1.4, 1.1];
const WAVE_LONG: f64 = 13.0;

/// How far in the wavy side stands `s` past the edge's end.
fn wave_in(s: f64) -> f64 {
    let t = s / WAVE_LONG;
    let mut at = WAVE.to_vec();
    while at.len() > 1 {
        let next = at.iter().skip(1);
        at = at
            .iter()
            .zip(next)
            .map(|(a, b)| (1.0 - t) * a + t * b)
            .collect();
    }
    at.iter().sum()
}

/// A side with two hollows, the farther one deeper: a round wider than the near one is deep ends at the crown of that
/// one. It neither runs on to the deeper one nor takes from it.
#[test]
fn a_round_past_a_wavy_end_stops_at_the_first_crown() {
    let far = 90.0;
    let points: Vec<_> = (0_u8..)
        .zip(WAVE)
        .map(|(i, y)| p2(LONG + WAVE_LONG * f64::from(i) / 8.0, y))
        .collect();
    let outline = vec![
        line([0.0, 0.0], [LONG, 0.0]),
        Segment::bezier(&points).unwrap(),
        line([LONG + WAVE_LONG, WAVE[8]], [far, WAVE[8]]),
        line([far, WAVE[8]], [far, 36.0]),
        line([far, 36.0], [0.0, 36.0]),
        line([0.0, 36.0], [0.0, 0.0]),
    ];
    let plate = extrude_xy(outline, vec![], 0.0, HIGH);
    let whole = vol(&plate);
    let edge = edge_at(&plate, [0.5 * LONG, 0.0, HIGH]);
    // the first crown: the side is deepest there between the edge's end and the ridge
    let (mut a, mut b) = (0.0, 7.0);
    for _ in 0..100 {
        let (x, y) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
        if wave_in(x) < wave_in(y) {
            a = x;
        } else {
            b = y;
        }
    }
    let crown = f64::midpoint(a, b);
    for r in [1.0, 1.1, 1.5, 2.0, 2.4] {
        let done = round(&plate, &[edge], r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        sound(&format!("{r}"), &done);
        let (got, want) = (whole - vol(&done), taken_to(r, crown, wave_in));
        assert!((got - want).abs() <= 1e-6 * want, "{r}: {got} for {want}");
    }
}

/// The depths of a side's control points, over its length: `7t - 18t^2 + 20t^3 - 8t^4` deep, whose slope
/// `(1 - 2t)^2 (7 - 8t)` is nought at the middle and does not change sign there.
const SHOULDER: [f64; 5] = [0.0, 1.75, 0.5, 1.25, 1.0];

/// How far in that side stands at the share `t` of its length.
fn shoulder_in(t: f64, tilt: f64) -> f64 {
    t * (7.0 + tilt + t * (-18.0 + t * (20.0 - 8.0 * t)))
}

/// The plate that ends in that side, `long` and tilted by `tilt` over its length, or its mirror image, whose side runs the other
/// way.
fn shoulder_plate(long: f64, tilt: f64, mirrored: bool) -> Brep {
    let far = 90.0;
    let way = if mirrored { -1.0 } else { 1.0 };
    let deep = SHOULDER[4] + tilt;
    let mut points: Vec<_> = (0_u8..)
        .zip(SHOULDER)
        .map(|(i, y)| {
            let i = f64::from(i);
            p2(way * (LONG + long * i / 4.0), y + tilt * i / 4.0)
        })
        .collect();
    let mut corners = vec![
        [LONG + long, deep],
        [far, deep],
        [far, 36.0],
        [0.0, 36.0],
        [0.0, 0.0],
        [LONG, 0.0],
    ];
    if mirrored {
        points.reverse();
        corners.reverse();
        for x in &mut corners {
            x[0] = -x[0];
        }
    }
    let mut outline = vec![Segment::bezier(&points).unwrap()];
    outline.extend(
        corners
            .iter()
            .zip(corners.iter().skip(1))
            .map(|(a, b)| line(*a, *b)),
    );
    extrude_xy(outline, vec![], 0.0, HIGH)
}

/// Rounds the edge that ends in the side of [`shoulder_plate`] by each of `sizes`, the side run either way, the
/// plate as it is and written as splines, in either proof mode: what does not take the volume up to `crown`, or does not end there.
fn off_the_crown(long: f64, tilt: f64, crown: f64, sizes: &[f64]) -> Vec<String> {
    let mut wrong = Vec::new();
    for (mirrored, copied) in [(false, false), (true, false), (false, true), (true, true)] {
        let mut plate = shoulder_plate(long, tilt, mirrored);
        if copied {
            plate = scx_bodyq::nurbs_twin(&plate, &[]).unwrap().body;
        }
        let whole = vol(&plate);
        let x = if mirrored { -0.5 * LONG } else { 0.5 * LONG };
        let edge = edge_at(&plate, [x, 0.0, HIGH]);
        for &r in sizes {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{long} {tilt} {mirrored} {copied} {r} {proofs:?}");
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = BlendAsk {
                    edges: vec![edge],
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                };
                let done = match blend(&plate, &[ask], &mut cx) {
                    Ok(done) => done.done.body,
                    Err(e) => {
                        wrong.push(format!("{what}: {e:?}"));
                        continue;
                    }
                };
                sound(&what, &done);
                let want = taken_to(r, crown, |s| shoulder_in(s / long, tilt));
                let got = whole - vol(&done);
                // the corner where the round's edge on the top ends
                let end = done
                    .vertices()
                    .map(scx_brep::Vertex::point)
                    .filter(|p| (p.y - r).abs() < 1e-6 && (p.z - HIGH).abs() < 1e-6)
                    .map(|p| p.x.abs() - LONG)
                    .fold(f64::NEG_INFINITY, f64::max);
                if (got - want).abs() > 1e-6 * want || (end - crown).abs() > 2e-5 {
                    wrong.push(format!("{what}: {got} for {want}, end {end} for {crown}"));
                }
            }
        }
    }
    wrong
}

/// A side that levels off for a moment and goes on deeper has its crown behind the shoulder; tilted by a hundredth
/// one way it has one before it, the other way no level place at all. Either proof mode, the side run either way.
#[test]
fn a_round_past_a_shoulder_ends_at_the_crown_behind_it() {
    let sizes = [1.5, 2.0, 2.4, 3.5];
    let wrong: Vec<_> = [(-0.01, 5.665_779_2), (0.0, 10.5), (0.01, 10.526_356_7)]
        .into_iter()
        .flat_map(|(tilt, crown)| off_the_crown(12.0, tilt, crown, &sizes))
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The side falls away by 3.4e-5 behind its first crown before it goes deeper, over 0.31 of its length on 12 or 0.026
/// on 1, which no sample of a scan need see: the round ends at the first crown, as well where the second one crosses its
/// rail (1.04) as where it does not (2.4). The volume hardly tells the crossing from the crown, the corner does.
#[test]
fn a_round_ends_before_a_short_dip() {
    let first = 0.487_303_211;
    let wrong: Vec<_> = [12.0, 1.0]
        .into_iter()
        .flat_map(|long| off_the_crown(long, -0.002, first * long, &[1.04, 2.4]))
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
