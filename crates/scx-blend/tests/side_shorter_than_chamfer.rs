// Written for solidcorex. Apache-2.0.
//! Issue #3223: a chamfer in an inside corner wider than a short side that then bends away.
//!
//! The part is a profile run 20 deep: a floor, a side 1.5 long that leaves it at 138.5 degrees,
//! and a second side that turns by the bend there. The flat is the line through its two feet, each
//! its setback along its own side's line from the corner. It ends on the floor at its foot, and on
//! the other side where that line meets the profile: what the chamfer adds is the polygon between
//! the two, so its area is by hand.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, cut, edge_at, extrude_in, frame, mm, polygon, rel, sound, vol};

const DEEP: f64 = 20.0;
const SHORT: f64 = 1.5;
/// The way the short side leaves the corner, from the floor's own way carried on.
const RISE: f64 = 41.5;

/// The end of a step of `by` from `p` at `deg` from x.
fn step(p: [f64; 2], by: f64, deg: f64) -> [f64; 2] {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    [p[0] + by * c, p[1] + by * s]
}

fn area(ring: &[[f64; 2]]) -> f64 {
    let next = ring.iter().cycle().skip(1);
    let twice: f64 = ring
        .iter()
        .zip(next)
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
        .sum();
    0.5 * twice.abs()
}

/// The profile from its foot: the corner is the origin.
fn profile(bend: f64) -> Vec<[f64; 2]> {
    let rim = step([0.0; 2], SHORT, RISE);
    let top = step(rim, 12.0, RISE - bend);
    vec![
        [-20.0, -6.0],
        [top[0], -6.0],
        top,
        rim,
        [0.0; 2],
        [-20.0, 0.0],
    ]
}

/// Where the line from `a` on through `b` meets the one from `p` on through `q`.
fn meet(a: [f64; 2], b: [f64; 2], p: [f64; 2], q: [f64; 2]) -> [f64; 2] {
    let (d, e) = ([b[0] - a[0], b[1] - a[1]], [q[0] - p[0], q[1] - p[1]]);
    let t = ((p[0] - a[0]) * e[1] - (p[1] - a[1]) * e[0]) / (d[0] * e[1] - d[1] * e[0]);
    [a[0] + t * d[0], a[1] + t * d[1]]
}

/// The part: x along the floor, z up, run along -y.
fn part(bend: f64) -> Brep {
    let place = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    extrude_in(&place, polygon(&profile(bend)), Vec::new(), 0.0, DEEP)
}

fn chamfered(proofs: Proofs, part: &Brep, wide: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge_at(part, [0.0, -DEEP / 2.0, 0.0])],
        size: Size::Chamfer(Chamfer::Equal(mm(wide))),
        section: Section::Chord,
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(part, &[ask], &mut cx).map(|b| b.done.body)
}

#[test]
fn a_flat_wider_than_a_short_side_lands_on_the_side_past_it() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        // 12 degrees: past what a tangency forgives, and the flat still lands
        for (bend, wide) in [
            (1.0, 2.0),
            (5.0, 1.6),
            (5.0, 2.0),
            (5.0, 2.5),
            (8.0, 2.0),
            (8.0, 2.5),
            (12.0, 2.0),
            (-5.0, 2.0),
        ] {
            let case = format!("bend {bend}, chamfer {wide}, {proofs:?}");
            let ring = profile(bend);
            let (foot, over) = ([-wide, 0.0], step([0.0; 2], wide, RISE));
            let lands = meet(foot, over, ring[3], ring[2]);
            let want = DEEP * (area(&ring) + area(&[[0.0; 2], foot, lands, ring[3]]));
            let made =
                chamfered(proofs, &part(bend), wide).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            let got = vol(&made);
            assert!(rel(got, want) < 1e-9, "{case}: {got} for {want}");
            sound(&case, &made);
        }
    }
}

#[test]
fn a_flat_that_lands_nowhere_is_refused_naming_the_short_side() {
    // the flat rises by half the corner's 41.5 degrees: at a bend of 20 it would land past the
    // side's far end, and at 22 the side falls away from it. (At 25 the side's plane, carried on,
    // crosses the flat before the foot, and what is added ends there.)
    for bend in [20.0, 22.0] {
        let part = part(bend);
        let refused = chamfered(Proofs::Prove, &part, 2.0).unwrap_err();
        let InsertError::TooLarge {
            site: Some(site),
            fits,
            ..
        } = &refused
        else {
            panic!("bend {bend}: {refused:?}");
        };
        assert!((fits - SHORT).abs() < 1e-3, "bend {bend}: fits {fits}");
        // the short side: all of it within its length of the corner
        let named = part.face(site.face).unwrap();
        let far = |x: f64, z: f64| fmath::hypot(x, z);
        for p in named.uses().map(|u| u.start().point()) {
            assert!(far(p.x, p.z) < SHORT + 1e-6, "bend {bend}: {p:?}");
        }
        let said = refused.to_string();
        assert!(said.contains(&format!("face {}", site.face)), "{said}");
    }
}

/// A pocket whose four walls each bend away 1.5 up. The flat beside one wall lands past the bend,
/// where the end walls have bent away too: ended on the planes of their lower parts it would stand
/// off them. The four floor edges together end on each other.
#[test]
fn a_flat_between_end_walls_that_bend_away_is_refused() {
    let rim = step([0.0; 2], SHORT, 80.0);
    let top = step(rim, 9.0, 72.0);
    // the pocket: what two channels square to each other have in common
    let side = [[8.0, 0.0], [8.0 + rim[0], rim[1]], [8.0 + top[0], top[1]]];
    let ring: Vec<_> = side
        .into_iter()
        .chain(side.into_iter().rev().map(|[x, z]| [-x, z]))
        .collect();
    let run = |z: [f64; 3], x: [f64; 3]| {
        extrude_in(
            &frame([0.0; 3], z, x),
            polygon(&ring),
            Vec::new(),
            -20.0,
            20.0,
        )
    };
    let along_y = run([0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let along_x = run([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let pocket = cut(&along_y, &cut(&along_y, &along_x));
    let part = cut(
        &block([-20.0, -20.0, -5.0], [40.0, 40.0, 5.0 + top[1]]),
        &pocket,
    );
    let edges = [
        [8.0, 0.0, 0.0],
        [0.0, 8.0, 0.0],
        [-8.0, 0.0, 0.0],
        [0.0, -8.0, 0.0],
    ];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let ask = |picks: &[[f64; 3]]| {
            let ask = BlendAsk {
                edges: picks.iter().map(|&p| edge_at(&part, p)).collect(),
                size: Size::Chamfer(Chamfer::Equal(mm(2.5))),
                section: Section::Chord,
            };
            let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend(&part, &[ask], &mut cx).map(|b| b.done.body)
        };
        for some in [&edges[..1], &edges[..2]] {
            let got = ask(some);
            assert!(
                matches!(got, Err(InsertError::TooLarge { .. })),
                "{proofs:?}: {got:?}"
            );
        }
        sound("four", &ask(&edges).unwrap());
    }
}
