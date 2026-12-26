// Written for solidcorex. Apache-2.0.
//! A straight edge that runs on smoothly into the end of another round, blended alone (row
//! `PF8645`): a bar 100 x 30 x 10 with a boss of radius 20 and height 20 standing on the middle
//! of its end, the boss's foot rounded 2, then only the bar's top edge along y = -15 rounded.
//!
//! The edge ends at x0 = sqrt(22^2 - 15^2), where the foot's torus touches the top, and runs on
//! there smoothly into the edge between the bar's side and the torus. Only the picked edge is
//! asked, so the round ends there square to it. Before that its ball rolls off the top onto the
//! torus, and leans back: its foot on the torus at the section through the edge's end is still
//! up to 1.6 short of the end's plane. The run on the bar's side passes that plane too and
//! leaves the side at the boss (x = 13.23), and the round was refused `trace_stalled`: its
//! piece on the torus was marched on past the plane until the ball no longer fitted.
//!
//! Truth, kernel-free: the bar and boss are 30000 + 8000 pi less their shared part, with the
//! foot's section integrated about the axis: 49785.098448792. The round takes, for each x from
//! x0 to 100, the area between the top (the plane, or the torus's lower arc) and the envelope
//! of the balls touching the side and the top, whose centre stands at
//! `z = 12 - sqrt((2 + r)^2 - (22 - rho)^2)` where its distance `rho` from the axis is under
//! 22, else at `10 - r`; integrated by Gauss-Legendre points, agreeing to 4e-5 between 24 and
//! 48 stations. The pin's volumes agree with these to 2e-6.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope, Undecided, check};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{block, cylinder, edge_at, mm, rel, sound, union, vol, with_cx};

/// The bar and the boss before the edge is rounded.
const BOSSED: f64 = 49_785.098_448_792;

/// The edge's radius and the part's volume after it (module docs).
const ROUNDED: [(f64, f64); 5] = [
    (1.5, 49_744.660_960),
    (3.3, 49_590.123_031),
    (4.4, 49_439.260_783),
    (4.8, 49_373.841_988),
    (5.6, 49_226.143_596),
];

/// The edge at `at` rounded `r` alone.
fn round(b: &Brep, at: [f64; 3], r: f64, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(b, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut cx)
        .unwrap_or_else(|e| panic!("{at:?} r {r} {proofs:?}: {e:?}"))
        .done
        .body
}

/// The bar and its boss, the foot rounded 2.
fn bossed_bar() -> Brep {
    let bar = block([0.0, -15.0, 0.0], [100.0, 30.0, 10.0]);
    let boss = cylinder([0.0; 3], [0.0, 0.0, 1.0], 20.0, 20.0);
    let b = round(&union(&bar, &boss), [16.0, 12.0, 10.0], 2.0, Proofs::Sample);
    assert!(rel(vol(&b), BOSSED) < 1e-9, "the foot: {}", vol(&b));
    b
}

/// Every size sampled; at 4.4 with proofs too, on either side of the bar (the picked edge starts
/// at the boss, or ends there). The rounds' surfaces are fitted to the body's accuracy, under 1e-6
/// over at most 750 square mm: 1e-8 of the volume.
#[test]
fn the_edge_beside_a_rounded_foot_ends_square_where_the_foot_begins() {
    let b = bossed_bar();
    for (r, truth) in ROUNDED {
        for y in [-15.0, 15.0] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let first = y < 0.0 && matches!(proofs, Proofs::Sample);
                if r != 4.4 && !first {
                    continue;
                }
                let case = format!("y {y} r {r} {proofs:?}");
                let out = round(&b, [60.0, y, 10.0], r, proofs);
                assert!(
                    rel(vol(&out), truth) < 1e-8,
                    "{case}: {} against {truth}",
                    vol(&out)
                );
                // the round in two faces (along the top, on the torus) and the square end
                assert_eq!(out.faces().count(), b.faces().count() + 3, "{case}");
                sound(&case, &out);
            }
        }
    }
}

/// The foot's round a net, as an importer gives it (the corpus case
/// `1207-fillet-bar-top-edge-after-boss-arc-round-partial-chain`): the march reads the crossing
/// onto it itself. Rounded 2 with proofs, truth 49713.28248 (module docs). The full check finds
/// nothing wrong and leaves two pairs undecided: the boss's wall with the foot, as on the bar
/// before, and the foot with the round's piece on it, which touch along their shared rail. That
/// piece stands off the foot's tube everywhere else.
#[test]
fn the_edge_beside_a_foots_round_given_as_a_net_ends_there_too() {
    let b = bossed_bar();
    let foot = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap()
        .id();
    let b = crate::plan::as_nurbs(&b, foot);
    let out = round(&b, [60.0, -15.0, 10.0], 2.0, Proofs::Prove);
    assert!(rel(vol(&out), 49_713.282_48) < 1e-8, "{}", vol(&out));
    assert_eq!(out.faces().count(), b.faces().count() + 3);
    let piece = out
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(_)))
        .unwrap();
    let report = with_cx(|cx| check(&out, cx, Scope::Full).unwrap());
    assert!(report.list.is_empty() && report.class == Class::Solid);
    for u in &report.undecided {
        assert!(
            matches!(u, Undecided::SsiRefused { a, b, .. } if *a == foot || *b == foot),
            "{u:?}"
        );
    }
    let over = piece.uv_box().unwrap();
    let (u, v) = (over.x_interval(), over.y_interval());
    for i in 0..=200 {
        for j in 0..=20 {
            let (s, t) = (f64::from(i) / 200.0, f64::from(j) / 20.0);
            let at = Point2::new(u.min() + s * u.length(), v.min() + t * v.length());
            let q = piece.surface().point(at);
            // the tube of radius 2 about the circle of radius 22 at z = 12
            let off = fmath::hypot(fmath::hypot(q.x, q.y) - 22.0, q.z - 12.0) - 2.0;
            assert!(off > -1e-12, "{off} at {q:?}");
        }
    }
}
