// Written for solidcorex. Apache-2.0.
//! The rim of a flat blended past what stands on the flat, goes round the whole rim: solidcore's tests
//! of tangency-labs/solidcraft#39360, on the body and on its nets. The box that takes the post off can
//! part the rim, and every piece is blended (`pick_pieces`, issue 4101).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{block, common, cut, edge_at, extrude_xy, mm, polygon, rel, union, vol, with_cx};

fn upright(at: [f64; 3], seam: f64) -> Frame {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let at = Point3::new(at[0], at[1], at[2]);
    Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap()
}

fn post(at: [f64; 3], r: f64, high: f64, seam: f64) -> Brep {
    let f = upright(at, seam);
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(high), cx).unwrap().body)
}

/// The ball of radius `r` about the origin below `z = flat`.
fn ball(r: f64, flat: f64) -> Brep {
    let f = upright([0.0; 3], 0.0);
    let whole = with_cx(|cx| scx_make::sphere(&f, mm(r), cx).unwrap().body);
    let above = block([-2.0 * r, -2.0 * r, flat], [4.0 * r, 4.0 * r, 2.0 * r]);
    cut(&whole, &above)
}

/// The edges round the circle of radius `rho` about the z axis at the height `z`.
fn rim(b: &Brep, rho: f64, z: f64) -> Vec<EdgeId> {
    let on: BTreeSet<EdgeId> = (0..24)
        .map(|i| fmath::sin_cos((f64::from(i) * 15.0 + 7.3).to_radians()))
        .map(|(s, c)| edge_at(b, [rho * c, rho * s, z]))
        .collect();
    on.into_iter().collect()
}

/// The blend of `size` of the edges `edges`, one sound solid.
fn blended(
    b: &Brep,
    edges: Vec<EdgeId>,
    (size, round): (f64, bool),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let (size, section) = if round {
        (Size::Radius(mm(size)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(size))), Section::Chord)
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(b, &[ask], &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert!(
        report.class == Class::Solid && report.is_clean(),
        "{report:?}"
    );
    Ok(out)
}

/// `part`'s rim blended, on the body and on its nets, takes `want`: to 1e-5 of it, for a blend's own
/// surface may lie the resolution off. What does not is put in `off`.
fn takes(
    case: &str,
    part: &Brep,
    (rho, z): (f64, f64),
    ask: (f64, bool),
    want: f64,
    off: &mut Vec<String>,
) {
    let net = scx_bodyq::nurbs_twin(part, &[]).unwrap().body;
    for (name, b) in [("planes", part), ("nets", &net)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{case} {ask:?} {name} {proofs:?}");
            match blended(b, rim(b, rho, z), ask, proofs) {
                Ok(out) => {
                    let took = vol(b) - vol(&out);
                    if rel(took, want) >= 1e-5 {
                        off.push(format!("{what}: took {took} for {want}"));
                    }
                }
                Err(e) => off.push(format!("{what}: refused {e:?}")),
            }
        }
    }
}

const BALL: f64 = 17.4;
const FLAT: f64 = 7.0;
/// How far the post's axis is from the ball's: 4 inside the rim.
const POST_AT: f64 = 11.929_846_201_391_9;

/// What the round `r` of the flat's rim takes off the ball, with nothing standing on it: the ring
/// between the ball rolling inside the rim and the sphere, by the midpoint rule on the angle about the
/// rolling ball's centre.
fn ring(r: f64) -> f64 {
    const N: u32 = 200_000;
    let zc = FLAT - r;
    let rc = ((BALL - r) * (BALL - r) - zc * zc).sqrt();
    let low = fmath::asin((zc * BALL / (BALL - r) - zc) / r);
    let h = (0.5 * PI - low) / f64::from(N);
    let at = |i: u32| {
        let (s, c) = fmath::sin_cos(low + (f64::from(i) + 0.5) * h);
        let z = zc + r * s;
        let a = rc + r * c;
        PI * (BALL * BALL - z * z - a * a) * r * c * h
    };
    (0..N).map(at).sum()
}

/// What a post of radius 3 on the flat, its side 1 from the rim, gives back of it.
fn post_gives_back(r: f64) -> f64 {
    const N: u32 = 200_000;
    let c = POST_AT;
    let rc = ((BALL - r) * (BALL - r) - (FLAT - r) * (FLAT - r)).sqrt();
    let long = c + 3.0 - rc;
    let at = |i: u32| {
        let u = (f64::from(i) + 0.5) / f64::from(N);
        let p = c + 3.0 - long * u * u;
        let angle = 2.0 * fmath::acos((p * p + c * c - 9.0) / (2.0 * c * p));
        let deep = r - (r * r - (p - rc) * (p - rc)).sqrt();
        p * angle * deep * 2.0 * long * u / f64::from(N)
    };
    (0..N).map(at).sum()
}

/// solidcore's `a_ball_flat_round_into_a_post_goes_round_the_whole_rim`.
#[test]
fn a_ball_flat_round_into_a_post_goes_round_the_whole_rim() {
    let r = 2.0;
    let want = ring(r) - post_gives_back(r);
    let rho = (BALL * BALL - FLAT * FLAT).sqrt();
    let mut off = Vec::new();
    for degrees in [45.0_f64, 60.0, 120.0, 200.0, 300.0] {
        let (s, c) = fmath::sin_cos(degrees.to_radians());
        let at = [POST_AT * c, POST_AT * s, FLAT];
        let part = union(&ball(BALL, FLAT), &post(at, 3.0, 6.0, 0.0));
        takes(
            &format!("post at {degrees}"),
            &part,
            (rho, FLAT),
            (r, true),
            want,
            &mut off,
        );
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// `wall` stands on the flat of `start`, and `held` is as wide and goes down past the blend: what the
/// blend takes is what the rim's blend takes without the wall, less the part's material within `held`.
fn beside(
    case: &str,
    start: &Brep,
    [wall, held]: [Brep; 2],
    at: (f64, f64),
    ask: (f64, bool),
    off: &mut Vec<String>,
) {
    let part = union(start, &wall);
    let within = common(&part, &held);
    let alone = blended(start, rim(start, at.0, at.1), ask, Proofs::Prove).unwrap();
    let want = vol(&part) - vol(&union(&alone, &within));
    takes(case, &part, at, ask, want, off);
}

/// solidcore's `a_rim_blend_into_a_wall_is_the_rim_blend_with_the_wall_given_back`, without the legs.
#[test]
fn a_rim_blend_into_a_wall_is_the_rim_blend_with_the_wall_given_back() {
    let mut off = Vec::new();
    let f = upright([0.0, 0.0, -8.0], 0.0);
    let cone = with_cx(|cx| {
        scx_make::cone(&f, [mm(14.0), mm(20.0)], mm(8.0), cx)
            .unwrap()
            .body
    });
    let on = |x: f64, low: f64| block([x - 2.1, -2.1, -low], [4.2, 4.2, 6.0 + low]);
    for (x, size) in [(16.7, 1.0), (-17.4, 1.0), (-16.7, 2.0)] {
        for round in [true, false] {
            let walls = [on(x, 0.0), on(x, 2.0 * size)];
            beside(
                &format!("cone, block at {x}"),
                &cone,
                walls,
                (20.0, 0.0),
                (size, round),
                &mut off,
            );
        }
    }
    let turned = |low: f64| {
        let foot = polygon(&[
            [-0.98, -1.12],
            [-1.05, -1.56],
            [-0.61, -1.63],
            [-0.54, -1.19],
        ]);
        extrude_xy(foot, vec![], -low, 1.5)
    };
    let rod = post([0.0, 0.0, -2.7], 2.0, 2.7, 0.0);
    for round in [true, false] {
        let walls = [turned(0.0), turned(0.4)];
        beside("cylinder", &rod, walls, (2.0, 0.0), (0.2, round), &mut off);
    }
    assert!(off.is_empty(), "{off:#?}");
}
